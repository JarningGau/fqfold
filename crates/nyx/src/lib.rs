use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use flate2::{Compression, bufread::MultiGzDecoder, write::GzEncoder};
use thiserror::Error;
use zstd::zstd_safe::CParameter;

mod ordered;
mod transform;

use ordered::process_ordered;

const MAGIC: &[u8; 8] = b"NYXFQ1\0\0";
const LEGACY_VERSION: u32 = 1;
const STREAM_VERSION: u32 = 2;
const BUFFER_SIZE: usize = 256 * 1024;
const MIB: usize = 1024 * 1024;
pub const DEFAULT_GZIP_LEVEL: u32 = 5;
const PACKED_SEQUENCE: u32 = 1;
const PACKED_QUALITY: u32 = 2;
const TRANSPOSED_IDS: u32 = 4;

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
    pub threads: usize,
    /// Approximate memory budget for blocks in flight and codec workspaces.
    pub max_mem_mb: u64,
}

impl Default for CompressOptions {
    fn default() -> Self {
        Self {
            zstd_level: 15,
            block_records: 50_000,
            threads: default_threads(),
            max_mem_mb: 1024,
        }
    }
}

#[derive(Debug, Clone)]
pub struct DecompressOptions {
    pub threads: usize,
    pub max_mem_mb: u64,
    /// Emit concatenated gzip members at this level when set.
    pub gzip_level: Option<u32>,
}

impl Default for DecompressOptions {
    fn default() -> Self {
        Self {
            threads: default_threads(),
            max_mem_mb: 1024,
            gzip_level: None,
        }
    }
}

fn default_threads() -> usize {
    std::thread::available_parallelism().map_or(1, |n| n.get())
}

pub fn compress_fastq_path(
    input_path: &Path,
    out_path: &Path,
    opts: &CompressOptions,
) -> Result<(), NyxError> {
    let input = open_fastq_input(input_path)?;
    let mut out = BufWriter::with_capacity(BUFFER_SIZE, File::create(out_path)?);
    compress_fastq_reader_to_writer(input, &mut out, opts)
}

pub fn decompress_fastq_path(input_path: &Path, out_path: &Path) -> Result<(), NyxError> {
    let input = File::open(input_path)?;
    let mut out = BufWriter::with_capacity(BUFFER_SIZE, File::create(out_path)?);
    let opts = DecompressOptions {
        gzip_level: out_path
            .extension()
            .is_some_and(|ext| ext == "gz")
            .then_some(DEFAULT_GZIP_LEVEL),
        ..DecompressOptions::default()
    };
    decompress_fastq_reader_to_writer_with_options(input, &mut out, &opts)
}

pub fn copy_fastq_input_to_writer(input_path: &Path, out: &mut impl Write) -> Result<(), NyxError> {
    io::copy(&mut open_fastq_input(input_path)?, out)?;
    Ok(())
}

pub fn is_gzip_path(path: &Path) -> bool {
    path.extension()
        .is_some_and(|ext| ext == "gz" || ext == "bgz")
}

pub fn open_fastq_input(path: &Path) -> Result<Box<dyn Read + Send>, NyxError> {
    fastq_input_reader(File::open(path)?, is_gzip_path(path))
}

/// Transparently unwrap plain FASTQ or gzip detected by magic bytes. Setting
/// `gzip` requires a valid gzip stream even if the magic bytes are absent.
pub fn fastq_input_reader<'a>(
    mut input: impl Read + Send + 'a,
    gzip: bool,
) -> Result<Box<dyn Read + Send + 'a>, NyxError> {
    let mut prefix = Vec::with_capacity(2);
    (&mut input).take(2).read_to_end(&mut prefix)?;
    let gzip = gzip || prefix == [0x1f, 0x8b];
    let input = io::Cursor::new(prefix).chain(input);
    if gzip {
        Ok(Box::new(MultiGzDecoder::new(BufReader::with_capacity(
            BUFFER_SIZE,
            input,
        ))))
    } else {
        Ok(Box::new(input))
    }
}

/// Compress plain FASTQ bytes to a sequential NYXFQ archive.
pub fn compress_fastq_reader_to_writer(
    input: impl Read + Send,
    out: &mut impl Write,
    opts: &CompressOptions,
) -> Result<(), NyxError> {
    // V2 header: magic, version, block record target, zstd level. The footer
    // replaces the size and record count that V1 had to seek back to fill.
    out.write_all(MAGIC)?;
    out.write_all(&STREAM_VERSION.to_le_bytes())?;
    out.write_all(&opts.block_records.to_le_bytes())?;
    out.write_all(&opts.zstd_level.to_le_bytes())?;

    let budget = memory_bytes(opts.max_mem_mb);
    // Higher zstd levels allocate more workspace independently of block size.
    let workspace = if opts.zstd_level >= 15 {
        128 * MIB
    } else {
        24 * MIB
    };
    let workers = worker_count(opts.threads, budget / (workspace + 12 * MIB));
    let block_bytes = (budget / workers / 5).clamp(MIB, 16 * MIB);
    let mut input = BufReader::with_capacity(BUFFER_SIZE, input);
    let mut records = 0_u64;
    let mut plain_bytes = 0_u64;
    process_ordered(
        workers,
        || read_fastq_block(&mut input, opts.block_records.max(1), block_bytes),
        |block| encode_block(block, opts.zstd_level),
        |block| {
            out.write_all(&block.records.to_le_bytes())?;
            out.write_all(&(block.compressed.len() as u64).to_le_bytes())?;
            out.write_all(&block.container_size.to_le_bytes())?;
            out.write_all(&block.compressed)?;
            out.flush()?;
            records += u64::from(block.records);
            plain_bytes += block.plain_size;
            Ok(())
        },
    )?;
    out.write_all(&0_u32.to_le_bytes())?;
    out.write_all(&records.to_le_bytes())?;
    out.write_all(&plain_bytes.to_le_bytes())?;
    out.flush()?;
    Ok(())
}

struct FastqBlock {
    lengths: Vec<[u32; 4]>,
    fields: [Vec<u8>; 4],
    plain_size: usize,
}

fn read_fastq_block(
    input: &mut impl BufRead,
    block_records: u32,
    block_bytes: usize,
) -> Result<Option<FastqBlock>, NyxError> {
    let mut block = FastqBlock {
        lengths: Vec::new(),
        fields: std::array::from_fn(|_| Vec::new()),
        plain_size: 0,
    };
    'records: while block.lengths.len() < block_records as usize && block.plain_size < block_bytes {
        let mut lengths = [0; 4];
        for (index, field) in block.fields.iter_mut().enumerate() {
            let len = input.read_until(b'\n', field)?;
            if len == 0 {
                if index == 0 {
                    break 'records;
                }
                return Err(NyxError::InvalidFastq(
                    "unexpected EOF within a record".into(),
                ));
            }
            lengths[index] = u32::try_from(len)
                .map_err(|_| NyxError::InvalidFastq("a FASTQ line exceeds 4 GiB".into()))?;
            block.plain_size += len;
        }
        block.lengths.push(lengths);
    }
    Ok((!block.lengths.is_empty()).then_some(block))
}

struct EncodedBlock {
    records: u32,
    plain_size: u64,
    container_size: u64,
    compressed: Vec<u8>,
}

fn encode_block(block: FastqBlock, level: i32) -> Result<EncodedBlock, NyxError> {
    let [ids, sequences, plus, qualities] = block.fields;
    let transposed_ids = transform::transpose_ids(&ids, &block.lengths);
    let packed_seq = transform::pack_sequences(&sequences, &block.lengths);
    let packed_qual = transform::pack_qualities(&qualities);
    let flags = (u32::from(packed_seq.is_some()) * PACKED_SEQUENCE)
        | (u32::from(packed_qual.is_some()) * PACKED_QUALITY)
        | (u32::from(transposed_ids.is_some()) * TRANSPOSED_IDS);
    let ids = transposed_ids.unwrap_or(ids);
    let sequences = packed_seq.unwrap_or(sequences);
    let qualities = packed_qual.unwrap_or(qualities);
    let mut container = Vec::with_capacity(
        20 + block.lengths.len() * 16 + ids.len() + sequences.len() + plus.len() + qualities.len(),
    );
    container.extend_from_slice(&flags.to_le_bytes());
    container.extend_from_slice(&(sequences.len() as u64).to_le_bytes());
    container.extend_from_slice(&(qualities.len() as u64).to_le_bytes());
    for lengths in &block.lengths {
        for len in lengths {
            container.extend_from_slice(&len.to_le_bytes());
        }
    }
    for field in [&ids, &sequences, &plus, &qualities] {
        container.extend_from_slice(field);
    }

    let mut encoder = zstd::bulk::Compressor::new(level)?;
    encoder.set_parameter(CParameter::ChecksumFlag(true))?;
    Ok(EncodedBlock {
        records: block.lengths.len() as u32,
        plain_size: block.plain_size as u64,
        container_size: container.len() as u64,
        compressed: encoder.compress(&container)?,
    })
}

pub fn decompress_fastq_reader_to_writer(
    input: impl Read + Send,
    out: &mut impl Write,
) -> Result<(), NyxError> {
    decompress_fastq_reader_to_writer_with_options(input, out, &DecompressOptions::default())
}

pub fn decompress_fastq_reader_to_writer_with_options(
    input: impl Read + Send,
    out: &mut impl Write,
    opts: &DecompressOptions,
) -> Result<(), NyxError> {
    if opts.gzip_level.is_some_and(|level| level > 9) {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "gzip level must be 0–9").into());
    }
    let mut archive = ArchiveReader::new(BufReader::with_capacity(BUFFER_SIZE, input))?;
    let workers = worker_count(opts.threads, memory_bytes(opts.max_mem_mb) / (64 * MIB));
    let mut plain_bytes = 0_u64;
    let mut records = 0_u64;
    process_ordered(
        workers,
        || archive.next_block(),
        |block| {
            let count = block.records;
            let plain = decode_block(block)?;
            let bytes = plain.len() as u64;
            let output = match opts.gzip_level {
                Some(level) => gzip_member(&plain, level)?,
                None => plain,
            };
            Ok((count, bytes, output))
        },
        |(count, bytes, output)| {
            records += u64::from(count);
            plain_bytes += bytes;
            out.write_all(&output)?;
            out.flush()?;
            Ok(())
        },
    )?;

    if archive
        .totals
        .is_some_and(|expected| expected != (records, plain_bytes))
    {
        return Err(corrupted("record count or decompressed size mismatch"));
    }
    if let (0, Some(level)) = (records, opts.gzip_level) {
        out.write_all(&gzip_member(&[], level)?)?;
    }
    out.flush()?;
    Ok(())
}

fn gzip_member(plain: &[u8], level: u32) -> Result<Vec<u8>, NyxError> {
    let mut gzip = GzEncoder::new(Vec::with_capacity(plain.len() / 4), Compression::new(level));
    gzip.write_all(plain)?;
    Ok(gzip.finish()?)
}

struct ArchiveReader<R> {
    input: R,
    legacy_remaining: Option<u64>,
    totals: Option<(u64, u64)>,
}

struct CompressedBlock {
    records: u32,
    container_size: Option<u64>,
    compressed: Vec<u8>,
}

impl<R: BufRead> ArchiveReader<R> {
    fn new(mut input: R) -> Result<Self, NyxError> {
        let mut magic = [0; MAGIC.len()];
        input.read_exact(&mut magic)?;
        if &magic != MAGIC {
            return Err(NyxError::UnsupportedFormat);
        }
        let version = read_u32(&mut input)?;
        let mut header_options = [0; 8];
        input.read_exact(&mut header_options)?;
        let mut archive = Self {
            input,
            legacy_remaining: None,
            totals: None,
        };
        match version {
            STREAM_VERSION => {}
            LEGACY_VERSION => {
                let _flags = read_u32(&mut archive.input)?;
                let size = read_u64(&mut archive.input)?;
                let records = read_u64(&mut archive.input)?;
                archive.legacy_remaining = Some(records);
                archive.totals = (size != 0).then_some((records, size));
            }
            _ => return Err(NyxError::UnsupportedFormat),
        }
        Ok(archive)
    }

    fn next_block(&mut self) -> Result<Option<CompressedBlock>, NyxError> {
        if self.legacy_remaining == Some(0) {
            return Ok(None);
        }
        let records = read_u32(&mut self.input)?;
        if let Some(remaining) = &mut self.legacy_remaining {
            if records == 0 || u64::from(records) > *remaining {
                return Err(corrupted("invalid legacy block record count"));
            }
            *remaining -= u64::from(records);
        } else if records == 0 {
            self.totals = Some((read_u64(&mut self.input)?, read_u64(&mut self.input)?));
            if !self.input.fill_buf()?.is_empty() {
                return Err(corrupted("trailing bytes after archive footer"));
            }
            return Ok(None);
        }

        let compressed_size = read_u64(&mut self.input)?;
        let container_size = if self.legacy_remaining.is_none() {
            Some(read_u64(&mut self.input)?)
        } else {
            None
        };
        if compressed_size == 0 {
            return Err(corrupted("empty compressed block"));
        }
        let mut compressed = Vec::new();
        (&mut self.input)
            .take(compressed_size)
            .read_to_end(&mut compressed)?;
        if compressed.len() as u64 != compressed_size {
            return Err(corrupted("truncated compressed block"));
        }
        Ok(Some(CompressedBlock {
            records,
            container_size,
            compressed,
        }))
    }
}

fn decode_block(block: CompressedBlock) -> Result<Vec<u8>, NyxError> {
    let container = match block.container_size {
        Some(size) if size <= 64 * MIB as u64 => {
            zstd::bulk::decompress(&block.compressed, size as usize)?
        }
        size => {
            let decoder = zstd::stream::read::Decoder::with_buffer(block.compressed.as_slice())?;
            let mut decoded = Vec::new();
            decoder
                .take(size.unwrap_or(u64::MAX).saturating_add(1))
                .read_to_end(&mut decoded)?;
            decoded
        }
    };
    let streaming = block.container_size.is_some();
    let (flags, seq_size, qual_size, payload) = if let Some(size) = block.container_size {
        if container.len() as u64 != size {
            return Err(corrupted("block content size mismatch"));
        }
        let mut data = container.as_slice();
        let flags = read_u32(&mut data)?;
        if flags & !(PACKED_SEQUENCE | PACKED_QUALITY | TRANSPOSED_IDS) != 0 {
            return Err(corrupted("unknown block transform"));
        }
        (
            flags,
            to_usize(read_u64(&mut data)?)?,
            to_usize(read_u64(&mut data)?)?,
            data,
        )
    } else {
        (0, 0, 0, container.as_slice())
    };

    let table_size = (block.records as usize)
        .checked_mul(16)
        .ok_or_else(|| corrupted("oversized length table"))?;
    let (table, fields) = payload
        .split_at_checked(table_size)
        .ok_or_else(|| corrupted("truncated length table"))?;
    let mut lengths = Vec::with_capacity(block.records as usize);
    let mut sums = [0_u64; 4];
    for row in table.chunks_exact(16) {
        let lengths_row =
            std::array::from_fn(|i| u32::from_le_bytes(row[i * 4..i * 4 + 4].try_into().unwrap()));
        for (sum, len) in sums.iter_mut().zip(lengths_row) {
            *sum += u64::from(len);
        }
        lengths.push(lengths_row);
    }
    let plain_size = sums
        .into_iter()
        .try_fold(0_u64, u64::checked_add)
        .ok_or_else(|| corrupted("oversized FASTQ block"))?;
    let [id_sum, seq_sum, plus_sum, qual_sum] = sums;
    let seq_sum = to_usize(seq_sum)?;
    let qual_sum = to_usize(qual_sum)?;
    let (ids, rest) = split_field(fields, to_usize(id_sum)?)?;
    let (seq, rest) = split_field(rest, if streaming { seq_size } else { seq_sum })?;
    let (plus, qual) = split_field(rest, to_usize(plus_sum)?)?;
    if qual.len() != if streaming { qual_size } else { qual_sum } {
        return Err(corrupted("quality field size mismatch"));
    }
    let untransposed_ids;
    let ids = if flags & TRANSPOSED_IDS != 0 {
        untransposed_ids = transform::untranspose_ids(ids, &lengths)
            .ok_or_else(|| corrupted("invalid transposed IDs"))?;
        &untransposed_ids
    } else {
        ids
    };
    let unpacked_seq;
    let seq = if flags & PACKED_SEQUENCE != 0 {
        unpacked_seq = transform::unpack_sequences(seq, &lengths, seq_sum)
            .ok_or_else(|| corrupted("invalid packed sequences"))?;
        &unpacked_seq
    } else {
        seq
    };
    let unpacked_qual;
    let qual = if flags & PACKED_QUALITY != 0 {
        unpacked_qual = transform::unpack_qualities(qual, qual_sum)
            .ok_or_else(|| corrupted("invalid packed qualities"))?;
        &unpacked_qual
    } else {
        qual
    };
    if seq.len() != seq_sum || qual.len() != qual_sum {
        return Err(corrupted("sequence or quality length mismatch"));
    }

    let mut plain = Vec::new();
    plain
        .try_reserve_exact(to_usize(plain_size)?)
        .map_err(io::Error::other)?;
    let mut fields = [ids, seq, plus, qual];
    for [id, seq, plus, qual] in lengths {
        for (field, len) in fields.iter_mut().zip([id, seq, plus, qual]) {
            let (line, rest) = field.split_at(len as usize);
            plain.extend_from_slice(line);
            *field = rest;
        }
    }
    Ok(plain)
}

fn split_field(bytes: &[u8], len: usize) -> Result<(&[u8], &[u8]), NyxError> {
    bytes
        .split_at_checked(len)
        .ok_or_else(|| corrupted("truncated FASTQ field"))
}

fn corrupted(message: &str) -> NyxError {
    NyxError::Corrupted(message.into())
}

fn to_usize(size: u64) -> Result<usize, NyxError> {
    usize::try_from(size).map_err(|_| corrupted("block size exceeds address space"))
}

fn read_u32(input: &mut impl Read) -> Result<u32, NyxError> {
    let mut bytes = [0; 4];
    input.read_exact(&mut bytes)?;
    Ok(u32::from_le_bytes(bytes))
}

fn read_u64(input: &mut impl Read) -> Result<u64, NyxError> {
    let mut bytes = [0; 8];
    input.read_exact(&mut bytes)?;
    Ok(u64::from_le_bytes(bytes))
}

fn memory_bytes(mib: u64) -> usize {
    usize::try_from(mib)
        .unwrap_or(usize::MAX)
        .saturating_mul(MIB)
}

fn worker_count(requested: usize, affordable: usize) -> usize {
    requested.min(affordable).clamp(1, 64)
}

#[cfg(test)]
mod tests;
