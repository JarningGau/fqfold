use std::io::Write;

use crate::varint;

const MAX_COLUMNS: usize = 32;
const MAX_DIGITS: usize = 18;

/// Separate the literal parts of a consistent ID template from its decimal
/// columns. Nearby read numbers and instrument coordinates have small deltas.
pub(crate) fn pack(ids: &[u8], lengths: &[[u32; 3]]) -> Option<Vec<u8>> {
    if lengths.len() < 128 {
        return None;
    }
    let first = ids.get(..lengths[0][0] as usize)?;
    let literals: Vec<_> = first
        .split(|b| b.is_ascii_digit())
        .filter(|part| !part.is_empty())
        .collect();
    // Read IDs start with a literal and end with a literal (the terminator).
    let columns = literals.len().checked_sub(1)?;
    if !(1..=MAX_COLUMNS).contains(&columns) {
        return None;
    }
    let mut previous = [0_i64; MAX_COLUMNS];
    let mut streams: Vec<_> = (0..columns)
        .map(|_| Vec::with_capacity(lengths.len()))
        .collect();
    let mut remaining = ids;
    for row in lengths {
        let line = varint::take_bytes(&mut remaining, row[0] as usize)?;
        let mut part = line.strip_prefix(literals[0])?;
        for (i, (stream, literal)) in streams.iter_mut().zip(&literals[1..]).enumerate() {
            let digits = part.iter().take_while(|b| b.is_ascii_digit()).count();
            if !(1..=MAX_DIGITS).contains(&digits) {
                return None;
            }
            let number = part[..digits]
                .iter()
                .fold(0_i64, |num, byte| num * 10 + i64::from(byte - b'0'));
            let leading = part[..digits - 1]
                .iter()
                .take_while(|&&b| b == b'0')
                .count();
            let delta = varint::zigzag(number - previous[i]);
            // Tag ordinary numbers with an even value. An odd value is
            // followed by the leading-zero count.
            varint::push(stream, delta << 1 | u64::from(leading != 0));
            if leading != 0 {
                stream.push(leading as u8);
            }
            previous[i] = number;
            part = part[digits..].strip_prefix(*literal)?;
        }
        if !part.is_empty() {
            return None;
        }
    }

    let mut encoded = vec![columns as u8];
    for literal in literals {
        varint::push(&mut encoded, literal.len() as u64);
        encoded.extend_from_slice(literal);
    }
    for stream in streams {
        varint::push(&mut encoded, stream.len() as u64);
        encoded.extend_from_slice(&stream);
    }
    (encoded.len() < ids.len()).then_some(encoded)
}

pub(crate) fn unpack(mut input: &[u8], lengths: &[[u32; 3]], size: usize) -> Option<Vec<u8>> {
    let (&columns, rest) = input.split_first()?;
    input = rest;
    let columns = usize::from(columns);
    if !(1..=MAX_COLUMNS).contains(&columns) {
        return None;
    }
    let mut read_stream = || {
        let len = varint::read(&mut input)?.try_into().ok()?;
        varint::take_bytes(&mut input, len)
    };
    let literals: Vec<_> = (0..=columns)
        .map(|_| read_stream())
        .collect::<Option<_>>()?;
    let mut streams: Vec<_> = (0..columns).map(|_| read_stream()).collect::<Option<_>>()?;
    if !input.is_empty() {
        return None;
    }
    let literal_size: usize = literals.iter().map(|part| part.len()).sum();
    let mut decoded = Vec::new();
    decoded.try_reserve_exact(size).ok()?;
    let mut previous = [0_i64; MAX_COLUMNS];
    for row in lengths {
        let expected = row[0] as usize;
        if expected < literal_size + columns {
            return None;
        }
        let start = decoded.len();
        let mut room = expected - literal_size;
        decoded.extend_from_slice(literals[0]);
        for (i, stream) in streams.iter_mut().enumerate() {
            let tagged = varint::read(stream)?;
            let number = previous[i].checked_add(varint::unzigzag(tagged >> 1))?;
            let number_unsigned = u64::try_from(number).ok()?;
            let leading = if tagged & 1 != 0 {
                *varint::take_bytes(stream, 1)?.first()? as usize
            } else {
                0
            };
            let digits = leading + number_unsigned.checked_ilog10().unwrap_or(0) as usize + 1;
            if digits > MAX_DIGITS {
                return None;
            }
            room = room.checked_sub(digits)?;
            write!(decoded, "{number:0digits$}").ok()?;
            decoded.extend_from_slice(literals[i + 1]);
            previous[i] = number;
        }
        if decoded.len() - start != expected {
            return None;
        }
    }
    streams
        .iter()
        .all(|stream| stream.is_empty())
        .then_some(decoded)
}
