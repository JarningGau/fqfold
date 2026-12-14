//! Represent similar short reads as copies from earlier reads with substitutions.
//! Anchor positions are used only by the encoder. The decoder follows explicit
//! references and reconstructs the reads in their original order.
use crate::varint;

const ANCHORS: usize = 8;
const MIN_READ: usize = 22;
const MAX_READ: usize = 512;

#[derive(Clone, Copy, Default)]
struct Anchor {
    hash: u64,
    pos: usize,
    reverse: bool,
}

#[derive(Clone, Copy, Default)]
struct Hit {
    hash: u64,
    record: u32,
    pos: u16,
    reverse: bool,
}

#[derive(Clone, Copy)]
struct Match {
    record: usize,
    start: usize,
    source: usize,
    len: usize,
    errors: usize,
    reverse: bool,
    score: usize,
}

pub(crate) fn pack(sequences: &[u8], lengths: &[[u32; 3]]) -> Option<Vec<u8>> {
    if lengths.len() < 256 || sequences.len() / lengths.len() > 250 {
        return None;
    }
    // Skip the search for long reads or unusual layouts. Literal blocks still
    // use the usual 2-bit transform when they suit it.
    let sample = &lengths[..lengths.len().min(256)];
    if sample.iter().filter(|row| short(row[1] as usize)).count() < sample.len() * 3 / 4 {
        return None;
    }
    let mut offsets: Vec<usize> = Vec::with_capacity(lengths.len() + 1);
    offsets.push(0);
    for row in lengths {
        offsets.push(offsets.last()? + row[1] as usize);
    }

    let table_size = (lengths.len() * 8).next_power_of_two();
    let mut lookup = vec![Hit::default(); table_size];
    let mut ops = Vec::with_capacity(lengths.len());
    let mut spans = Vec::new();
    let mut patches = Vec::new();
    let mut literal = Vec::new();
    let mut reversed = Vec::new();
    let mut covered = 0;
    for (i, offsets_i) in offsets.windows(2).enumerate() {
        let line = &sequences[offsets_i[0]..offsets_i[1]];
        let bases = line.strip_suffix(b"\n")?;
        let mut best = None;
        if short(line.len()) {
            let k = if bases.len() < 48 { 12 } else { 15 };
            let anchors = anchors(bases, k);
            let mut tried = [(0, 0, false); ANCHORS];
            let mut trials = 0;
            for anchor in anchors.into_iter().filter(|seed| seed.hash != u64::MAX) {
                let slot = anchor.hash as usize & (table_size - 1);
                let hit = lookup[slot];
                if hit.record == 0 || hit.hash != anchor.hash {
                    continue;
                }
                let record = hit.record as usize - 1;
                let reference = &sequences[offsets[record]..offsets[record + 1] - 1];
                let reverse = anchor.reverse != hit.reverse;
                let mut source = usize::from(hit.pos);
                if reverse {
                    source = reference.len().checked_sub(source + k)?;
                }
                let shift = source as isize - anchor.pos as isize;
                if tried[..trials].contains(&(record, shift, reverse)) {
                    continue;
                }
                tried[trials] = (record, shift, reverse);
                trials += 1;
                let reference = if reverse {
                    reversed.clear();
                    reversed.extend(reference.iter().rev().map(|&b| complement(b)));
                    reversed.as_slice()
                } else {
                    reference
                };
                let improving =
                    alignment(bases, reference, anchor.pos, source, k).filter(|candidate| {
                        best.is_none_or(|current: Match| candidate.score > current.score)
                    });
                if let Some(mut candidate) = improving {
                    candidate.record = record;
                    candidate.reverse = reverse;
                    best = Some(candidate);
                    if candidate.len == bases.len() && candidate.errors == 0 {
                        break;
                    }
                }
            }
            for anchor in anchors.into_iter().filter(|seed| seed.hash != u64::MAX) {
                lookup[anchor.hash as usize & (table_size - 1)] = Hit {
                    hash: anchor.hash,
                    record: u32::try_from(i + 1).ok()?,
                    pos: anchor.pos as u16,
                    reverse: anchor.reverse,
                };
            }
        }
        if let Some(m) = best {
            let exact = m.start == 0 && m.source == 0 && m.len == bases.len() && m.errors == 0;
            let tagged =
                ((i - m.record) as u64) << 2 | (u64::from(exact) << 1) | u64::from(m.reverse);
            varint::push(&mut ops, tagged);
            if !exact {
                varint::push(&mut spans, m.start as u64);
                varint::push(&mut spans, m.source as u64);
                varint::push(&mut spans, m.len as u64);
                varint::push(&mut spans, m.errors as u64);
            }
            if m.errors != 0 {
                let reference = &sequences[offsets[m.record]..offsets[m.record + 1] - 1];
                let mut previous = 0;
                for (j, &base) in bases[m.start..m.start + m.len].iter().enumerate() {
                    let at = m.source + j;
                    let predicted = if m.reverse {
                        complement(reference[reference.len() - 1 - at])
                    } else {
                        reference[at]
                    };
                    if base != predicted {
                        varint::push(&mut patches, (j - previous) as u64);
                        patches.push(base);
                        previous = j + 1;
                    }
                }
            }
            literal.extend_from_slice(&bases[..m.start]);
            literal.extend_from_slice(&bases[m.start + m.len..]);
            covered += m.score;
        } else {
            ops.push(0);
            literal.extend_from_slice(bases);
        }
    }
    if covered < sequences.len() / 14 {
        return None;
    }

    // Pack across read boundaries so unmatched edges need no per-read padding.
    let mut bases = vec![0; literal.len().div_ceil(4)];
    let mut exceptions = Vec::new();
    let mut previous = 0;
    for (i, base) in literal.into_iter().enumerate() {
        let code = (base >> 1) & 3;
        if b"ACTG"[code as usize] != base {
            varint::push(&mut exceptions, (i - previous) as u64);
            exceptions.push(base);
            previous = i + 1;
        }
        bases[i / 4] |= code << (2 * (i % 4));
    }
    let mut out = Vec::with_capacity(
        24 + ops.len() + spans.len() + patches.len() + bases.len() + exceptions.len(),
    );
    varint::push(&mut out, ops.len() as u64);
    varint::push(&mut out, spans.len() as u64);
    varint::push(&mut out, patches.len() as u64);
    varint::push(&mut out, bases.len() as u64);
    out.extend_from_slice(&ops);
    out.extend_from_slice(&spans);
    out.extend_from_slice(&patches);
    out.extend_from_slice(&bases);
    out.extend_from_slice(&exceptions);
    (out.len() < sequences.len()).then_some(out)
}

pub(crate) fn unpack(mut input: &[u8], lengths: &[[u32; 3]], size: usize) -> Option<Vec<u8>> {
    let ops_size = read_size(&mut input)?;
    let spans_size = read_size(&mut input)?;
    let patches_size = read_size(&mut input)?;
    let bases_size = read_size(&mut input)?;
    let mut ops = varint::take_bytes(&mut input, ops_size)?;
    let mut spans = varint::take_bytes(&mut input, spans_size)?;
    let mut patches = varint::take_bytes(&mut input, patches_size)?;
    let bases = varint::take_bytes(&mut input, bases_size)?;
    let mut literals = Literals {
        bases,
        exceptions: input,
        position: 0,
        exception: None,
    };
    literals.read_exception()?;
    let mut out = Vec::new();
    out.try_reserve_exact(size).ok()?;
    let mut offsets: Vec<usize> = Vec::with_capacity(lengths.len() + 1);
    offsets.push(0);
    for (i, row) in lengths.iter().enumerate() {
        let len = (row[1] as usize).checked_sub(1)?;
        let tagged = varint::read(&mut ops)?;
        if tagged == 0 {
            literals.append(&mut out, len)?;
        } else {
            let distance = usize::try_from(tagged >> 2).ok()?;
            if distance == 0 {
                return None;
            }
            let from = i.checked_sub(distance)?;
            let (start, source, count, errors) = if tagged & 2 == 0 {
                (
                    read_size(&mut spans)?,
                    read_size(&mut spans)?,
                    read_size(&mut spans)?,
                    read_size(&mut spans)?,
                )
            } else {
                (0, 0, len, 0)
            };
            let tail = len.checked_sub(start.checked_add(count)?)?;
            if count == 0 || errors > count {
                return None;
            }
            let reference_len = (offsets[from + 1] - offsets[from]).checked_sub(1_usize)?;
            let source_end = source.checked_add(count)?;
            if source_end > reference_len {
                return None;
            }
            literals.append(&mut out, start)?;
            let begin = out.len();
            let offset = offsets[from];
            if tagged & 1 == 0 {
                out.extend_from_within(offset + source..offset + source_end);
            } else {
                for j in (reference_len - source_end..reference_len - source).rev() {
                    out.push(complement(out[offset + j]));
                }
            }
            let mut previous = 0_usize;
            for _ in 0..errors {
                let at = previous.checked_add(read_size(&mut patches)?)?;
                if at >= count {
                    return None;
                }
                out[begin + at] = *varint::take_bytes(&mut patches, 1)?.first()?;
                previous = at + 1;
            }
            literals.append(&mut out, tail)?;
        }
        out.push(b'\n');
        offsets.push(out.len());
    }
    (ops.is_empty()
        && spans.is_empty()
        && patches.is_empty()
        && literals.exception.is_none()
        && literals.position.div_ceil(4) == bases.len())
    .then_some(out)
}

struct Literals<'a> {
    bases: &'a [u8],
    exceptions: &'a [u8],
    position: usize,
    exception: Option<usize>,
}

impl Literals<'_> {
    fn read_exception(&mut self) -> Option<()> {
        self.exception = if self.exceptions.is_empty() {
            None
        } else {
            Some(
                self.position
                    .checked_add(read_size(&mut self.exceptions)?)?,
            )
        };
        Some(())
    }

    fn append(&mut self, out: &mut Vec<u8>, n: usize) -> Option<()> {
        let end = self.position.checked_add(n)?;
        if end.div_ceil(4) > self.bases.len() {
            return None;
        }
        while self.position < end {
            let stop = self.exception.unwrap_or(end).min(end);
            // Copy complete packed groups when the span has no exceptions.
            while self.position < stop && (self.position & 3 != 0 || stop - self.position < 4) {
                self.append_base(out);
            }
            while stop - self.position >= 4 {
                out.extend_from_slice(
                    &crate::transform::UNPACK[self.bases[self.position / 4] as usize],
                );
                self.position += 4;
            }
            while self.position < stop {
                self.append_base(out);
            }
            if self.position < end {
                out.push(*varint::take_bytes(&mut self.exceptions, 1)?.first()?);
                self.position += 1;
                self.read_exception()?;
            }
        }
        Some(())
    }

    fn append_base(&mut self, out: &mut Vec<u8>) {
        let code = self.bases[self.position / 4] >> (2 * (self.position % 4)) & 3;
        out.push(b"ACTG"[code as usize]);
        self.position += 1;
    }
}

fn read_size(input: &mut &[u8]) -> Option<usize> {
    varint::read(input)?.try_into().ok()
}

fn short(len: usize) -> bool {
    (MIN_READ..=MAX_READ).contains(&len)
}

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'T' => b'A',
        b'G' => b'C',
        _ => base,
    }
}

fn anchors(bases: &[u8], k: usize) -> [Anchor; ANCHORS] {
    let mask = (1 << (2 * k)) - 1;
    let high = 2 * (k - 1);
    let mut forward = 0_u64;
    let mut reverse = 0_u64;
    let mut best = [Anchor {
        hash: u64::MAX,
        ..Anchor::default()
    }; ANCHORS];
    let width = (bases.len() + 1 - k).div_ceil(ANCHORS);
    for (i, &base) in bases.iter().enumerate() {
        let code = u64::from((base >> 1) & 3);
        forward = ((forward << 2) | code) & mask;
        reverse = (reverse >> 2) | ((code ^ 2) << high);
        if i + 1 >= k {
            let pos = i + 1 - k;
            let hash = (forward.min(reverse) | ((k as u64) << 40)).wrapping_mul(0x9e3779b97f4a7c15);
            let hash = hash ^ (hash >> 29);
            let slot = &mut best[pos / width];
            if hash < slot.hash {
                *slot = Anchor {
                    hash,
                    pos,
                    reverse: reverse < forward,
                };
            }
        }
    }
    best
}

fn alignment(bases: &[u8], reference: &[u8], at: usize, source: usize, k: usize) -> Option<Match> {
    let left = at.min(source);
    let right = (bases.len() - at).min(reference.len() - source);
    if right < k {
        return None;
    }
    let a = &bases[at - left..at + right];
    let b = &reference[source - left..source + right];
    let (start, end, errors) = if a == b {
        (0, a.len(), 0)
    } else {
        // Encoded substitutions cost roughly two bytes each. A short exact
        // span can still be useful next to a barcode, UMI, or adapter.
        let (before, errors_before) = extend(a[..left].iter().rev().zip(b[..left].iter().rev()));
        let (after, errors_after) = extend(a[left + k..].iter().zip(&b[left + k..]));
        let in_seed = a[left..left + k]
            .iter()
            .zip(&b[left..left + k])
            .filter(|(x, y)| x != y)
            .count();
        (
            left - before,
            left + k + after,
            errors_before + in_seed + errors_after,
        )
    };
    let len = end - start;
    let score = len.checked_sub(8 * errors)?;
    (score >= 15).then_some(Match {
        record: 0,
        start: at - left + start,
        source: source - left + start,
        len,
        errors,
        reverse: false,
        score,
    })
}

fn extend<'a>(pairs: impl Iterator<Item = (&'a u8, &'a u8)>) -> (usize, usize) {
    let (mut score, mut best, mut errors) = (0_i32, 0, 0);
    let mut result = (0, 0);
    for (i, (a, b)) in pairs.enumerate() {
        if a == b {
            score += 1;
        } else {
            score -= 8;
            errors += 1;
        }
        if score > best {
            best = score;
            result = (i + 1, errors);
        } else if best - score >= 16 {
            break;
        }
    }
    result
}
