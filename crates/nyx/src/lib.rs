use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, Write};
use std::path::Path;

use flate2::read::GzDecoder;
use thiserror::Error;

const MAGIC: &[u8; 8] = b"NYXFQ1\0\0";
const VERSION: u32 = 1;

// Header layout (little-endian):
// [0..8)   magic
// [8..12)  version u32
// [12..16) block_records u32
// [16..20) zstd_level i32
// [20..24) flags u32
// [24..32) orig_uncompressed_size u64
// [32..40) n_records u64

#[derive(Debug, Error)]
pub enum NyxError {
    #[error("I/O error: {0}")]
    Io(#[from] io::Error),

    #[error("Unsupported archive format (bad magic or version)")]
    UnsupportedFormat,

    #[error("Corrupted archive: {0}")]
    Corrupted(String),

    #[error("Invalid FASTQ input: {0}")]
    InvalidFastq(String),
}

#[derive(Debug, Clone)]
pub struct CompressOptions {
    pub zstd_level: i32,
    pub block_records: u32,
    pub threads: usize, // currently unused (single-threaded block encode)
    pub max_mem_mb: u64,
}

impl Default for CompressOptions {
    fn default() -> Self {
        Self {
            zstd_level: 19,
            block_records: 50_000,
            threads: std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1),
            max_mem_mb: 2048,
        }
    }
}

pub fn compress_fastq_path(input_path: &Path, out_path: &Path, opts: &CompressOptions) -> Result<(), NyxError> {
    let input = open_fastq_input(input_path)?;
    let mut out = File::create(out_path)?;
    compress_fastq_reader_to_writer(input, &mut out, opts)?;
    Ok(())
}

pub fn decompress_fastq_path(input_path: &Path, out_path: &Path) -> Result<(), NyxError> {
    let mut input = File::open(input_path)?;
    let mut out = File::create(out_path)?;
    decompress_fastq_reader_to_writer(&mut input, &mut out)?;
    Ok(())
}

pub fn copy_fastq_input_to_writer(input_path: &Path, out: &mut impl Write) -> Result<(), NyxError> {
    let mut input = open_fastq_input(input_path)?;
    io::copy(&mut input, out)?;
    Ok(())
}

fn open_fastq_input(path: &Path) -> Result<Box<dyn Read>, NyxError> {
    let f = File::open(path)?;
    let is_gz = path
        .file_name()
        .and_then(|s| s.to_str())
        .map(|s| s.ends_with(".gz"))
        .unwrap_or(false);
    if is_gz {
        Ok(Box::new(GzDecoder::new(f)))
    } else {
        Ok(Box::new(f))
    }
}

fn read_exact_u32<R: Read>(r: &mut R) -> Result<u32, NyxError> {
    let mut buf = [0u8; 4];
    r.read_exact(&mut buf)?;
    Ok(u32::from_le_bytes(buf))
}

fn read_exact_u64<R: Read>(r: &mut R) -> Result<u64, NyxError> {
    let mut buf = [0u8; 8];
    r.read_exact(&mut buf)?;
    Ok(u64::from_le_bytes(buf))
}

fn write_u32<W: Write>(w: &mut W, v: u32) -> Result<(), NyxError> {
    w.write_all(&v.to_le_bytes())?;
    Ok(())
}

fn write_u64<W: Write>(w: &mut W, v: u64) -> Result<(), NyxError> {
    w.write_all(&v.to_le_bytes())?;
    Ok(())
}

fn write_i32<W: Write>(w: &mut W, v: i32) -> Result<(), NyxError> {
    w.write_all(&v.to_le_bytes())?;
    Ok(())
}

fn zstd_compress_to_vec(data: &[u8], level: i32) -> Result<Vec<u8>, NyxError> {
    use zstd::stream::Encoder;
    let mut enc = Encoder::new(Vec::new(), level)?;
    enc.write_all(data)?;
    let out = enc.finish()?;
    Ok(out)
}

fn zstd_decompress_from_slice(data: &[u8]) -> Result<Vec<u8>, NyxError> {
    use zstd::stream::Decoder;
    let mut dec = Decoder::new(data)?;
    let mut out = Vec::new();
    dec.read_to_end(&mut out)?;
    Ok(out)
}

fn compress_fastq_reader_to_writer<R: Read, W: Write + Seek>(input: R, out: &mut W, opts: &CompressOptions) -> Result<(), NyxError> {
    let mut input = BufReader::new(input);

    // Header with placeholders for orig_size / n_records.
    out.write_all(MAGIC)?;
    write_u32(out, VERSION)?;
    write_u32(out, opts.block_records)?;
    write_i32(out, opts.zstd_level)?;
    write_u32(out, 0)?; // flags
    write_u64(out, 0)?; // orig_size placeholder
    write_u64(out, 0)?; // n_records placeholder

    let mut line_buf: Vec<u8> = Vec::new();

    let mut n_records: u64 = 0;
    let mut orig_size: u64 = 0;

    let mut block_ids = Vec::<u8>::new();
    let mut block_seq = Vec::<u8>::new();
    let mut block_plus = Vec::<u8>::new();
    let mut block_qual = Vec::<u8>::new();

    let mut lens_ids = Vec::<u32>::new();
    let mut lens_seq = Vec::<u32>::new();
    let mut lens_plus = Vec::<u32>::new();
    let mut lens_qual = Vec::<u32>::new();

    let mut block_n: u32 = 0;
    let target_block = opts.block_records.max(1);

    loop {
        // Read a single FASTQ record (4 lines).
        line_buf.clear();
        let n = input.read_until(b'\n', &mut line_buf)?;
        if n == 0 {
            break; // EOF at record boundary
        }

        // Record must have 4 lines; otherwise it's invalid.
        let id_line = line_buf.clone();
        let id_len = id_line.len() as u32;
        orig_size += id_line.len() as u64;

        line_buf.clear();
        if input.read_until(b'\n', &mut line_buf)? == 0 {
            return Err(NyxError::InvalidFastq("unexpected EOF after ID line".into()));
        }
        let seq_line = line_buf.clone();
        let seq_len = seq_line.len() as u32;
        orig_size += seq_line.len() as u64;

        line_buf.clear();
        if input.read_until(b'\n', &mut line_buf)? == 0 {
            return Err(NyxError::InvalidFastq("unexpected EOF after SEQ line".into()));
        }
        let plus_line = line_buf.clone();
        let plus_len = plus_line.len() as u32;
        orig_size += plus_line.len() as u64;

        line_buf.clear();
        if input.read_until(b'\n', &mut line_buf)? == 0 {
            return Err(NyxError::InvalidFastq("unexpected EOF after PLUS line".into()));
        }
        let qual_line = line_buf.clone();
        let qual_len = qual_line.len() as u32;
        orig_size += qual_line.len() as u64;

        // Append to current block.
        block_ids.extend_from_slice(&id_line);
        block_seq.extend_from_slice(&seq_line);
        block_plus.extend_from_slice(&plus_line);
        block_qual.extend_from_slice(&qual_line);

        lens_ids.push(id_len);
        lens_seq.push(seq_len);
        lens_plus.push(plus_len);
        lens_qual.push(qual_len);

        block_n += 1;
        n_records += 1;

        if block_n == target_block {
            encode_and_write_block(
                out,
                opts,
                block_n,
                &lens_ids,
                &lens_seq,
                &lens_plus,
                &lens_qual,
                &block_ids,
                &block_seq,
                &block_plus,
                &block_qual,
            )?;

            // reset
            block_ids.clear();
            block_seq.clear();
            block_plus.clear();
            block_qual.clear();
            lens_ids.clear();
            lens_seq.clear();
            lens_plus.clear();
            lens_qual.clear();
            block_n = 0;
        }
    }

    // Last partial block.
    if block_n > 0 {
        encode_and_write_block(
            out,
            opts,
            block_n,
            &lens_ids,
            &lens_seq,
            &lens_plus,
            &lens_qual,
            &block_ids,
            &block_seq,
            &block_plus,
            &block_qual,
        )?;
    }

    out.seek(io::SeekFrom::Start(24))?;
    write_u64(out, orig_size)?;
    out.seek(io::SeekFrom::Start(32))?;
    write_u64(out, n_records)?;

    Ok(())
}

fn encode_and_write_block<W: Write>(
    out: &mut W,
    opts: &CompressOptions,
    n: u32,
    lens_ids: &[u32],
    lens_seq: &[u32],
    lens_plus: &[u32],
    lens_qual: &[u32],
    ids_bytes: &[u8],
    seq_bytes: &[u8],
    plus_bytes: &[u8],
    qual_bytes: &[u8],
) -> Result<(), NyxError> {
    debug_assert!(lens_ids.len() as u32 == n);
    let mut container = Vec::<u8>::new();

    // Length table.
    container.reserve(16 * (n as usize));
    for i in 0..(n as usize) {
        container.extend_from_slice(&lens_ids[i].to_le_bytes());
        container.extend_from_slice(&lens_seq[i].to_le_bytes());
        container.extend_from_slice(&lens_plus[i].to_le_bytes());
        container.extend_from_slice(&lens_qual[i].to_le_bytes());
    }

    container.extend_from_slice(ids_bytes);
    container.extend_from_slice(seq_bytes);
    container.extend_from_slice(plus_bytes);
    container.extend_from_slice(qual_bytes);

    let compressed = zstd_compress_to_vec(&container, opts.zstd_level)?;
    write_u32(out, n)?;
    write_u64(out, compressed.len() as u64)?;
    out.write_all(&compressed)?;
    Ok(())
}

fn decompress_fastq_reader_to_writer<R: Read, W: Write>(input: &mut R, out: &mut W) -> Result<(), NyxError> {
    let mut magic = [0u8; 8];
    input.read_exact(&mut magic)?;
    if &magic != MAGIC.as_slice() {
        return Err(NyxError::UnsupportedFormat);
    }

    let version = read_exact_u32(input)?;
    if version != VERSION {
        return Err(NyxError::UnsupportedFormat);
    }

    let _block_records = read_exact_u32(input)?;
    let _zstd_level = {
        let mut buf = [0u8; 4];
        input.read_exact(&mut buf)?;
        i32::from_le_bytes(buf)
    };
    let _flags = read_exact_u32(input)?;
    let orig_size = read_exact_u64(input)?;
    let mut expected_n_records = read_exact_u64(input)?;

    let mut decoded_bytes: u64 = 0;
    while expected_n_records > 0 {
        let n_in_block = read_exact_u32(input)?;
        let comp_len = read_exact_u64(input)?;
        if comp_len > (u64::MAX / 2) {
            return Err(NyxError::Corrupted("comp_len overflow".into()));
        }
        let mut comp = vec![0u8; comp_len as usize];
        input.read_exact(&mut comp)?;

        let container = zstd_decompress_from_slice(&comp)?;
        if container.len() < 16 * (n_in_block as usize) {
            return Err(NyxError::Corrupted("container too small for length table".into()));
        }

        let n = n_in_block as usize;
        let mut ids_lens = Vec::with_capacity(n);
        let mut seq_lens = Vec::with_capacity(n);
        let mut plus_lens = Vec::with_capacity(n);
        let mut qual_lens = Vec::with_capacity(n);

        let mut off = 0usize;
        for _ in 0..n {
            let id_len = u32::from_le_bytes(container[off..off + 4].try_into().unwrap());
            off += 4;
            let seq_len = u32::from_le_bytes(container[off..off + 4].try_into().unwrap());
            off += 4;
            let plus_len = u32::from_le_bytes(container[off..off + 4].try_into().unwrap());
            off += 4;
            let qual_len = u32::from_le_bytes(container[off..off + 4].try_into().unwrap());
            off += 4;

            ids_lens.push(id_len);
            seq_lens.push(seq_len);
            plus_lens.push(plus_len);
            qual_lens.push(qual_len);
        }

        let sum_ids: usize = ids_lens.iter().map(|&x| x as usize).sum();
        let sum_seq: usize = seq_lens.iter().map(|&x| x as usize).sum();
        let sum_plus: usize = plus_lens.iter().map(|&x| x as usize).sum();
        let sum_qual: usize = qual_lens.iter().map(|&x| x as usize).sum();
        let required = off + sum_ids + sum_seq + sum_plus + sum_qual;
        if container.len() != required {
            return Err(NyxError::Corrupted(format!(
                "container size mismatch: got {}, expected {}",
                container.len(),
                required
            )));
        }

        let ids_start = off;
        let seq_start = ids_start + sum_ids;
        let plus_start = seq_start + sum_seq;
        let qual_start = plus_start + sum_plus;
        debug_assert_eq!(qual_start + sum_qual, container.len());

        let mut ids_cursor = ids_start;
        let mut seq_cursor = seq_start;
        let mut plus_cursor = plus_start;
        let mut qual_cursor = qual_start;
        for i in 0..n {
            let id_len = ids_lens[i] as usize;
            let seq_len = seq_lens[i] as usize;
            let plus_len = plus_lens[i] as usize;
            let qual_len = qual_lens[i] as usize;

            out.write_all(&container[ids_cursor..ids_cursor + id_len])?;
            ids_cursor += id_len;

            out.write_all(&container[seq_cursor..seq_cursor + seq_len])?;
            seq_cursor += seq_len;

            out.write_all(&container[plus_cursor..plus_cursor + plus_len])?;
            plus_cursor += plus_len;

            out.write_all(&container[qual_cursor..qual_cursor + qual_len])?;
            qual_cursor += qual_len;
        }

        let block_bytes: u64 =
            ids_lens.iter().map(|&x| x as u64).sum::<u64>()
                + seq_lens.iter().map(|&x| x as u64).sum::<u64>()
                + plus_lens.iter().map(|&x| x as u64).sum::<u64>()
                + qual_lens.iter().map(|&x| x as u64).sum::<u64>();
        decoded_bytes += block_bytes;

        expected_n_records -= n_in_block as u64;
    }

    if orig_size != 0 && decoded_bytes != orig_size {
        return Err(NyxError::Corrupted(format!(
            "decompressed size mismatch: got {}, expected {}",
            decoded_bytes, orig_size
        )));
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn roundtrip_small_fastq() {
        let input = b"@r1\nACGTN\n+\n!!!!!\n@r2\nTTTT\n+\n####\n";
        let mut archive = Cursor::new(Vec::<u8>::new());
        let opts = CompressOptions {
            zstd_level: 9,
            block_records: 1,
            threads: 1,
            max_mem_mb: 32,
        };
        compress_fastq_reader_to_writer(Cursor::new(&input[..]), &mut archive, &opts).unwrap();

        let mut dec_out = Vec::new();
        let archive_bytes = archive.into_inner();
        decompress_fastq_reader_to_writer(&mut Cursor::new(&archive_bytes[..]), &mut dec_out).unwrap();
        assert_eq!(dec_out, input);
    }
}

