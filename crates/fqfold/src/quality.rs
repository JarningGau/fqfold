//! Static context models and a 16-bit renormalized rANS stream for printable
//! qualities. The previous two qualities reset at each read boundary.
use crate::varint;

const PRINTABLE: usize = 94;
const SCALE_BITS: u32 = 10;
const SCALE: u32 = 1 << SCALE_BITS;
const MIN_STATE: u32 = 1 << 15;
const SMALL: u8 = 0;
const SHORT: u8 = 1;
const CLASSES: usize = 8;
const LANES: usize = 4;

#[derive(Clone, Copy)]
struct Model {
    mode: u8,
    symbols: usize,
    contexts: usize,
}

impl Model {
    fn new(mode: u8, symbols: usize) -> Self {
        let contexts = match mode {
            SMALL => (symbols + 1) * (symbols + 1) * 4 * CLASSES,
            _ => (PRINTABLE + 1) * 24 * 4 * 4,
        };
        Self {
            mode,
            symbols,
            contexts,
        }
    }

    #[inline]
    fn context(self, prev: usize, prev2: usize, position: usize, len: usize, base: u8) -> usize {
        match self.mode {
            SMALL => ((prev * (self.symbols + 1) + prev2) * 4 + area(position, len)) * CLASSES,
            _ => ((prev * 24 + prev2 / 4) * 4 + area(position, len)) * 4 + base_code(base),
        }
    }
}

#[inline]
fn area(position: usize, len: usize) -> usize {
    if position < 12 {
        0
    } else if position < 24 {
        1
    } else if len - position <= 12 {
        3
    } else {
        2
    }
}

#[inline]
fn base_code(base: u8) -> usize {
    usize::from((base >> 1) & 3)
}

#[derive(Clone, Copy, Default)]
struct Token {
    frequency: u16,
    start: u16,
}

#[derive(Clone, Copy, Default)]
struct EncoderToken {
    token: Token,
    reciprocal: u32,
}

pub(crate) fn pack(qualities: &[u8], seq: &[u8], lengths: &[[u32; 3]]) -> Option<Vec<u8>> {
    if qualities.len() < 64 * 1024
        || seq.len() != qualities.len()
        || qualities.len() > lengths.len() * 512
        || lengths.iter().any(|row| row[1] != row[2])
    {
        return None;
    }
    let mut observed = [false; 256];
    for &quality in &qualities[..qualities.len().min(128 * 1024)] {
        observed[quality as usize] = true;
    }
    let mut small: Vec<_> = (b'!'..=b'~').filter(|&q| observed[q as usize]).collect();
    if small.len() <= 8 {
        for &quality in qualities {
            observed[quality as usize] = true;
        }
        small = (b'!'..=b'~').filter(|&q| observed[q as usize]).collect();
    }
    let (mode, alphabet) = if (1..=8).contains(&small.len()) {
        (SMALL, small)
    } else {
        (SHORT, (b'!'..=b'~').collect())
    };
    let model = Model::new(mode, alphabet.len());
    let mut translate = [255_u8; 256];
    for (i, &symbol) in alphabet.iter().enumerate() {
        translate[symbol as usize] = i as u8;
    }

    let mut classes = Vec::new();
    if mode == SMALL {
        classes.reserve_exact(lengths.len());
    }
    let mut counts = vec![0_u32; model.contexts * model.symbols];
    let mut pos = 0;
    for row in lengths {
        let len = row[2] as usize;
        let end = pos + len;
        let quality = qualities[pos..end].strip_suffix(b"\n")?;
        let sequence = &seq[pos..end - 1];
        match mode {
            SMALL => {
                let class = read_class(quality, alphabet[alphabet.len() - 1]);
                classes.push(class as u8);
                count::<SMALL>(&mut counts, model, &translate, quality, sequence, class)?;
            }
            _ => count::<SHORT>(&mut counts, model, &translate, quality, sequence, 0)?,
        }
        pos = end;
    }

    let mut encoder = vec![EncoderToken::default(); counts.len()];
    let mut table = Vec::new();
    let mut next_context = 0;
    for (context, counts) in counts.chunks_exact(model.symbols).enumerate() {
        let sum = counts.iter().map(|&n| u64::from(n)).sum::<u64>();
        if sum == 0 {
            continue;
        }
        let used = counts.iter().filter(|&&n| n != 0).count();
        varint::push(&mut table, (context - next_context) as u64);
        table.push(used as u8);
        next_context = context + 1;

        let available = u64::from(SCALE) - used as u64;
        let mut accumulated = 0;
        let mut start = 0_u32;
        let mut seen = 0;
        for (symbol, &n) in counts.iter().enumerate() {
            if n == 0 {
                continue;
            }
            accumulated += u64::from(n);
            seen += 1;
            let end = (accumulated * available / sum) as u32 + seen;
            let frequency = end - start;
            table.push(symbol as u8);
            if seen < used as u32 {
                varint::push(&mut table, u64::from(frequency));
            }
            let reciprocal = (1_u64 << 32).div_ceil(u64::from(frequency)) as u32;
            encoder[context * model.symbols + symbol] = EncoderToken {
                token: Token {
                    frequency: frequency as u16,
                    start: start as u16,
                },
                reciprocal,
            };
            start = end;
        }
    }
    drop(counts);

    let mut lanes: [EncodingLane; LANES] = std::array::from_fn(|_| EncodingLane {
        data: Vec::with_capacity(qualities.len() / (4 * LANES)),
        state: MIN_STATE,
    });
    for (index, row) in lengths.iter().enumerate().rev() {
        let len = row[2] as usize;
        let start = pos - len;
        let quality = &qualities[start..pos - 1];
        let sequence = &seq[start..pos - 1];
        match mode {
            SMALL => encode::<SMALL>(
                &mut lanes[index % LANES],
                &encoder,
                model,
                &translate,
                quality,
                sequence,
                classes[index] as usize,
            ),
            _ => encode::<SHORT>(
                &mut lanes[index % LANES],
                &encoder,
                model,
                &translate,
                quality,
                sequence,
                0,
            ),
        }
        pos = start;
    }
    let data_len: usize = lanes.iter().map(|lane| lane.data.len()).sum();
    let mut output =
        Vec::with_capacity(48 + alphabet.len() + table.len() + classes.len() + data_len);
    output.extend_from_slice(&[mode, model.symbols as u8]);
    output.extend_from_slice(&alphabet);
    output.append(&mut classes);
    varint::push(&mut output, table.len() as u64);
    output.extend_from_slice(&table);
    for mut lane in lanes {
        varint::push(&mut output, lane.data.len() as u64);
        output.extend_from_slice(&lane.state.to_le_bytes());
        lane.data.reverse();
        output.append(&mut lane.data);
    }
    (output.len() < qualities.len() * 4 / 5).then_some(output)
}

fn read_class(quality: &[u8], dominant: u8) -> usize {
    let above = quality.iter().filter(|&&q| q == dominant).count() * 1000;
    [300, 550, 700, 800, 900, 950, 985]
        .partition_point(|&threshold| threshold * quality.len() <= above)
}

fn count<const MODE: u8>(
    counts: &mut [u32],
    model: Model,
    translate: &[u8; 256],
    quality: &[u8],
    sequence: &[u8],
    class: usize,
) -> Option<()> {
    let model = Model {
        mode: MODE,
        ..model
    };
    let (mut prev, mut prev2) = (model.symbols, model.symbols);
    for (p, (&q, &base)) in quality.iter().zip(sequence).enumerate() {
        let symbol = translate[q as usize] as usize;
        if symbol >= model.symbols {
            return None;
        }
        let context = model.context(prev, prev2, p, quality.len(), base) + class;
        counts[context * model.symbols + symbol] += 1;
        (prev, prev2) = (symbol, prev);
    }
    Some(())
}

struct EncodingLane {
    data: Vec<u8>,
    state: u32,
}

fn encode<const MODE: u8>(
    lane: &mut EncodingLane,
    encoder: &[EncoderToken],
    model: Model,
    translate: &[u8; 256],
    quality: &[u8],
    sequence: &[u8],
    class: usize,
) {
    let model = Model {
        mode: MODE,
        ..model
    };
    let len = quality.len();
    for (p, window) in quality.windows(3).enumerate().rev() {
        let [prev2, prev, symbol] = std::array::from_fn(|i| translate[window[i] as usize] as usize);
        let context = model.context(prev, prev2, p + 2, len, sequence[p + 2]) + class;
        lane.encode_symbol(encoder[context * model.symbols + symbol]);
    }
    for p in (0..len.min(2)).rev() {
        let symbol = translate[quality[p] as usize] as usize;
        let prev = if p == 0 {
            model.symbols
        } else {
            translate[quality[0] as usize] as usize
        };
        let context = model.context(prev, model.symbols, p, len, sequence[p]) + class;
        lane.encode_symbol(encoder[context * model.symbols + symbol]);
    }
}

impl EncodingLane {
    #[inline]
    fn encode_symbol(&mut self, token: EncoderToken) {
        let frequency = u32::from(token.token.frequency);
        let mut value = self.state;
        if value >= frequency << (15 + 16 - SCALE_BITS) {
            self.data.extend_from_slice(&(value as u16).to_be_bytes());
            value >>= 16;
        }
        let quotient = if frequency == 1 {
            value
        } else {
            let rounded = ((u64::from(value) * u64::from(token.reciprocal)) >> 32) as u32;
            rounded - u32::from(rounded * frequency > value)
        };
        self.state =
            (quotient << SCALE_BITS) + value - quotient * frequency + u32::from(token.token.start);
    }
}

pub(crate) fn unpack(
    mut input: &[u8],
    seq: &[u8],
    lengths: &[[u32; 3]],
    size: usize,
) -> Option<Vec<u8>> {
    let header = varint::take_bytes(&mut input, 2)?;
    let mode = header[0];
    let symbols = usize::from(header[1]);
    match mode {
        SMALL if (1..=8).contains(&symbols) => {}
        SHORT if symbols == PRINTABLE => {}
        _ => return None,
    }
    if seq.len() != size || lengths.iter().any(|row| row[1] != row[2]) {
        return None;
    }
    let alphabet = varint::take_bytes(&mut input, symbols)?;
    let classes = if mode == SMALL {
        varint::take_bytes(&mut input, lengths.len())?
    } else {
        &[]
    };
    let model = Model::new(mode, symbols);
    let table_len = varint::read(&mut input)?.try_into().ok()?;
    let mut table = varint::take_bytes(&mut input, table_len)?;
    let mut lanes = [DecodingLane {
        input: &[],
        state: MIN_STATE,
    }; LANES];
    for lane in &mut lanes {
        let bytes = varint::read(&mut input)?.try_into().ok()?;
        lane.state = u32::from_le_bytes(varint::take_bytes(&mut input, 4)?.try_into().ok()?);
        if !(MIN_STATE..(MIN_STATE << 16)).contains(&lane.state) {
            return None;
        }
        lane.input = varint::take_bytes(&mut input, bytes)?;
    }
    if !input.is_empty() {
        return None;
    }

    let mut lookup = Vec::new();
    lookup
        .try_reserve_exact((table_len / 3).min(model.contexts) * SCALE as usize)
        .ok()?;
    let mut contexts = vec![usize::MAX; model.contexts];
    let mut context = 0_usize;
    while !table.is_empty() {
        context = context.checked_add(varint::read(&mut table)?.try_into().ok()?)?;
        if context >= contexts.len() {
            return None;
        }
        let used = usize::from(*varint::take_bytes(&mut table, 1)?.first()?);
        if !(1..=symbols).contains(&used) {
            return None;
        }
        contexts[context] = lookup.len();
        let mut seen = [false; PRINTABLE];
        let mut start = 0;
        for i in 0..used {
            let symbol = *varint::take_bytes(&mut table, 1)?.first()? as usize;
            if symbol >= symbols || seen[symbol] {
                return None;
            }
            let frequency = if i + 1 == used {
                SCALE - start
            } else {
                u32::try_from(varint::read(&mut table)?).ok()?
            };
            if frequency == 0 || frequency > SCALE - start {
                return None;
            }
            seen[symbol] = true;
            let entry = (symbol as u32) << 21 | (frequency << SCALE_BITS);
            lookup.extend((0..frequency).map(|offset| entry | offset));
            start += frequency;
        }
        context += 1;
    }

    let mut output = Vec::new();
    output.try_reserve_exact(size).ok()?;
    output.resize(size, b'\n');
    let mut pos = 0;
    let decoder = Decoder {
        lookup: &lookup,
        contexts: &contexts,
        alphabet,
    };
    for (group, rows) in lengths.chunks(LANES).enumerate() {
        let mut read_sizes = [0; LANES];
        let mut totals = [0; LANES];
        for (i, row) in rows.iter().enumerate() {
            totals[i] = row[2] as usize;
            read_sizes[i] = totals[i].checked_sub(1)?;
        }
        let total = totals.iter().sum::<usize>();
        let class = if mode == SMALL {
            let start = group * LANES;
            let mut group_classes = [0; LANES];
            for (i, &value) in classes[start..start + rows.len()].iter().enumerate() {
                if usize::from(value) >= CLASSES {
                    return None;
                }
                group_classes[i] = usize::from(value);
            }
            group_classes
        } else {
            [0; LANES]
        };
        let bases = &seq[pos..pos + total];
        let qualities = &mut output[pos..pos + total];
        let first = totals[0];
        let second = first + totals[1];
        let third = second + totals[2];
        let (output0, rest) = qualities.split_at_mut(first);
        let (output1, rest) = rest.split_at_mut(totals[1]);
        let (output2, output3) = rest.split_at_mut(totals[2]);
        let out = [
            &mut output0[..read_sizes[0]],
            &mut output1[..read_sizes[1]],
            &mut output2[..read_sizes[2]],
            &mut output3[..read_sizes[3]],
        ];
        let seqs = [
            &bases[..read_sizes[0]],
            &bases[first..first + read_sizes[1]],
            &bases[second..second + read_sizes[2]],
            &bases[third..third + read_sizes[3]],
        ];
        if mode == SMALL {
            decoder.decode::<SMALL>(out, &mut lanes, model, seqs, class)?;
        } else {
            decoder.decode::<SHORT>(out, &mut lanes, model, seqs, class)?;
        }
        pos += total;
    }
    lanes
        .iter()
        .all(|lane| lane.input.is_empty() && lane.state == MIN_STATE)
        .then_some(output)
}

#[derive(Clone, Copy)]
struct DecodingLane<'a> {
    input: &'a [u8],
    state: u32,
}

struct Decoder<'a> {
    lookup: &'a [u32],
    contexts: &'a [usize],
    alphabet: &'a [u8],
}

impl Decoder<'_> {
    fn decode<const MODE: u8>(
        &self,
        output: [&mut [u8]; LANES],
        lanes: &mut [DecodingLane<'_>; LANES],
        model: Model,
        sequence: [&[u8]; LANES],
        class: [usize; LANES],
    ) -> Option<()> {
        let model = Model {
            mode: MODE,
            ..model
        };
        let lengths = sequence.map(|read| read.len());
        let common = *lengths.iter().min()?;
        let mut prev = [model.symbols; LANES];
        let mut prev2 = prev;
        // Four independent rANS states overlap the dependent lookup chains.
        for p in 0..common {
            for i in 0..LANES {
                let context =
                    model.context(prev[i], prev2[i], p, lengths[i], sequence[i][p]) + class[i];
                let symbol = self.symbol(&mut lanes[i], context)?;
                output[i][p] = self.alphabet[symbol];
                (prev[i], prev2[i]) = (symbol, prev[i]);
            }
        }
        for i in 0..LANES {
            for p in common..lengths[i] {
                let context =
                    model.context(prev[i], prev2[i], p, lengths[i], sequence[i][p]) + class[i];
                let symbol = self.symbol(&mut lanes[i], context)?;
                output[i][p] = self.alphabet[symbol];
                (prev[i], prev2[i]) = (symbol, prev[i]);
            }
        }
        Some(())
    }

    #[inline]
    fn symbol(&self, lane: &mut DecodingLane<'_>, context: usize) -> Option<usize> {
        let row = self.contexts[context];
        if row == usize::MAX {
            return None;
        }
        let slot = lane.state & (SCALE - 1);
        let entry = self.lookup[row + slot as usize];
        let frequency = (entry >> SCALE_BITS) & (2 * SCALE - 1);
        let mut state = frequency * (lane.state >> SCALE_BITS) + (entry & (SCALE - 1));
        if state < MIN_STATE {
            let low = varint::take_bytes(&mut lane.input, 2)?;
            state = (state << 16) | u32::from(u16::from_le_bytes(low.try_into().ok()?));
        }
        lane.state = state;
        Some((entry >> 21) as usize)
    }
}
