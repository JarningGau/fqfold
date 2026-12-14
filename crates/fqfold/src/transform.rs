const BASES: &[u8; 4] = b"ACTG";
const CODES: [u8; 256] = {
    let mut codes = [255; 256];
    let mut index = 0;
    while index < 4 {
        codes[BASES[index] as usize] = index as u8;
        index += 1;
    }
    codes
};
pub(crate) const UNPACK: [[u8; 4]; 256] = {
    let mut unpack = [[0; 4]; 256];
    let mut index = 0;
    while index < 256 {
        let mut base = 0;
        while base < 4 {
            unpack[index][base] = BASES[(index >> (base * 2)) & 3];
            base += 1;
        }
        index += 1;
    }
    unpack
};

/// Pack each LF-terminated sequence independently. A byte per read describes
/// a terminal homopolymer omitted from the packed bases. Sparse non-ACGT
/// bytes are stored verbatim with their offsets in the original field.
pub(crate) fn pack_sequences(sequences: &[u8], lengths: &[[u32; 3]]) -> Option<Vec<u8>> {
    let mut packed = Vec::with_capacity(lengths.len() + sequences.len() / 4);
    packed.resize(lengths.len(), 0);
    let mut exceptions = Vec::new();
    let mut offset = 0;
    for (record, len) in lengths.iter().enumerate() {
        let line = &sequences[offset..offset + len[1] as usize];
        let bases = line.strip_suffix(b"\n")?;
        let mut prefix = bases;
        if let Some(&last) = bases.last() {
            let code = CODES[last as usize];
            if code < 4 {
                let run = bases
                    .iter()
                    .rev()
                    .take(63)
                    .take_while(|&&b| b == last)
                    .count();
                if run >= 4 {
                    packed[record] = (code << 6) | run as u8;
                    prefix = &bases[..bases.len() - run];
                }
            }
        }
        for (group, chunk) in prefix.chunks(4).enumerate() {
            let code = |slot| CODES[*chunk.get(slot).unwrap_or(&b'A') as usize];
            let (a, b, c, d) = (code(0), code(1), code(2), code(3));
            if (a | b | c | d) >= 4 {
                for (slot, &base) in chunk.iter().enumerate() {
                    if CODES[base as usize] >= 4 {
                        let position = u32::try_from(offset + group * 4 + slot).ok()?;
                        exceptions.extend_from_slice(&position.to_le_bytes());
                        exceptions.push(base);
                    }
                }
                if exceptions.len() > sequences.len() / 16 {
                    return None;
                }
            }
            packed.push((a & 3) | ((b & 3) << 2) | ((c & 3) << 4) | ((d & 3) << 6));
        }
        offset += line.len();
    }
    packed.extend_from_slice(&exceptions);
    (packed.len() < sequences.len()).then_some(packed)
}

pub(crate) fn unpack_sequences(
    packed: &[u8],
    lengths: &[[u32; 3]],
    raw_size: usize,
) -> Option<Vec<u8>> {
    let (tails, mut packed) = packed.split_at_checked(lengths.len())?;
    let mut decoded = Vec::new();
    decoded.try_reserve_exact(raw_size).ok()?;
    for (&tail, len) in tails.iter().zip(lengths) {
        let run = (tail & 63) as usize;
        let prefix = (len[1] as usize).checked_sub(1 + run)?;
        let (bases, rest) = packed.split_at_checked(prefix.div_ceil(4))?;
        packed = rest;
        let mut remaining = prefix;
        for &byte in bases {
            let count = remaining.min(4);
            decoded.extend_from_slice(&UNPACK[byte as usize][..count]);
            remaining -= count;
        }
        decoded.resize(decoded.len() + run, BASES[(tail >> 6) as usize]);
        decoded.push(b'\n');
    }
    let mut exceptions = packed.chunks_exact(5);
    for patch in &mut exceptions {
        let index = u32::from_le_bytes(patch[..4].try_into().unwrap()) as usize;
        *decoded.get_mut(index)? = patch[4];
    }
    exceptions.remainder().is_empty().then_some(decoded)
}

/// Group bytes from equal-width IDs by column, so the repeated text and
/// individual digits become contiguous in the zstd input.
pub(crate) fn transpose_ids(ids: &[u8], lengths: &[[u32; 3]]) -> Option<Vec<u8>> {
    let width = id_width(lengths)?;
    if lengths.len() < 32 {
        return None;
    }
    let mut transposed = vec![0; ids.len()];
    for start in (0..lengths.len()).step_by(256) {
        let end = (start + 256).min(lengths.len());
        let rows = ids[start * width..end * width].chunks_exact(width);
        for (column, values) in transposed.chunks_exact_mut(lengths.len()).enumerate() {
            for (value, row) in values[start..end].iter_mut().zip(rows.clone()) {
                *value = row[column];
            }
        }
    }
    Some(transposed)
}

pub(crate) fn untranspose_ids(ids: &[u8], lengths: &[[u32; 3]]) -> Option<Vec<u8>> {
    let width = id_width(lengths)?;
    let mut restored = vec![0; ids.len()];
    for start in (0..lengths.len()).step_by(256) {
        let end = (start + 256).min(lengths.len());
        let rows = &mut restored[start * width..end * width];
        for (column, values) in ids.chunks_exact(lengths.len()).enumerate() {
            for (row, &value) in rows.chunks_exact_mut(width).zip(&values[start..end]) {
                row[column] = value;
            }
        }
    }
    Some(restored)
}

fn id_width(lengths: &[[u32; 3]]) -> Option<usize> {
    let width = lengths.first()?[0];
    ((1..=256).contains(&width) && lengths.iter().all(|row| row[0] == width))
        .then_some(width as usize)
}

/// Store run symbols by preceding symbol and run lengths by current symbol.
/// Each length fits in a byte, so longer runs use adjacent tokens.
pub(crate) fn pack_qualities(qualities: &[u8]) -> Option<Vec<u8>> {
    let sample = &qualities[..qualities.len().min(64 * 1024)];
    let changes = sample.windows(2).filter(|pair| pair[0] != pair[1]).count();
    if 3 * changes > sample.len() {
        return None;
    }

    let mut lengths: [Vec<u8>; 256] = std::array::from_fn(|_| Vec::new());
    let mut symbols: [Vec<u8>; 256] = std::array::from_fn(|_| Vec::new());
    let mut remaining = qualities;
    let mut previous = 0;
    let mut count = 0;
    while let Some(&symbol) = remaining.first() {
        let run = run_length(&remaining[..remaining.len().min(255)], symbol);
        symbols[previous].push(symbol);
        previous = symbol as usize;
        lengths[previous].push(run as u8);
        remaining = &remaining[run..];
        count += 1;
        if count > qualities.len() / 2 {
            return None;
        }
    }
    let encoded_size = 4 * 256 + 2 * count;
    if encoded_size >= qualities.len() {
        return None;
    }

    let mut encoded = Vec::with_capacity(encoded_size);
    for stream in &symbols {
        let size = u32::try_from(stream.len()).ok()?;
        encoded.extend_from_slice(&size.to_le_bytes());
    }
    for stream in symbols.into_iter().chain(lengths) {
        encoded.extend_from_slice(&stream);
    }
    Some(encoded)
}

pub(crate) fn unpack_qualities(packed: &[u8], raw_size: usize) -> Option<Vec<u8>> {
    let (table, data) = packed.split_at_checked(4 * 256)?;
    let count = data.len() / 2;
    let (mut symbols, mut runs) = data.split_at(count);
    if count != runs.len() || runs.iter().map(|&n| n as u64).sum::<u64>() != raw_size as u64 {
        return None;
    }
    let mut symbol_streams = [&[][..]; 256];
    for (stream, size) in symbol_streams.iter_mut().zip(table.chunks_exact(4)) {
        let size = u32::from_le_bytes(size.try_into().unwrap()) as usize;
        (*stream, symbols) = symbols.split_at_checked(size)?;
    }
    if !symbols.is_empty() {
        return None;
    }
    let mut sizes = [0; 256];
    for &symbol in &data[..count] {
        sizes[symbol as usize] += 1;
    }
    let run_streams = sizes.map(|size| {
        let (stream, rest) = runs.split_at(size);
        runs = rest;
        stream
    });

    let mut decoded = Vec::new();
    decoded.try_reserve_exact(raw_size).ok()?;
    let mut previous = 0;
    let mut run_cursors = [0; 256];
    for _ in 0..count {
        let (&symbol, rest) = symbol_streams[previous].split_first()?;
        symbol_streams[previous] = rest;
        previous = symbol as usize;
        let cursor = &mut run_cursors[previous];
        decoded.resize(
            decoded.len() + *run_streams[previous].get(*cursor)? as usize,
            symbol,
        );
        *cursor += 1;
    }
    Some(decoded)
}

fn run_length(bytes: &[u8], symbol: u8) -> usize {
    let pattern = u64::from_le_bytes([symbol; 8]);
    let mut groups = bytes.chunks_exact(8);
    for (index, group) in (&mut groups).enumerate() {
        let different = u64::from_le_bytes(group.try_into().unwrap()) ^ pattern;
        if different != 0 {
            return index * 8 + different.trailing_zeros() as usize / 8;
        }
    }
    bytes.len() - groups.remainder().len()
        + groups
            .remainder()
            .iter()
            .take_while(|&&b| b == symbol)
            .count()
}
