use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use flate2::{Compression, bufread::MultiGzDecoder, write::GzEncoder};
use thiserror::Error;
use zstd::zstd_safe::CParameter;

mod ecc;
mod ordered;
mod transform;

pub use ecc::{
    AuditReport, DEFAULT_ECC_PARITY, DamagedStripe, MAX_ECC_PARITY, audit_archive, repair_archive,
};
use ordered::process_ordered;

const MAGIC: &[u8; 8] = b"FQFOLD\0\0";
const FORMAT_VERSION: u32 = 2;
const ECC_ENABLED: u32 = 1;
const HEADER_BYTES: usize = 24;
const ECC_HEADER_BYTES: usize = HEADER_BYTES + 12;
const BLOCK_HEADER_BYTES: usize = 20;
const BUFFER_SIZE: usize = 256 * 1024;
const MIB: usize = 1024 * 1024;
pub const DEFAULT_GZIP_LEVEL: u32 = 5;
const PACKED_SEQUENCE: u32 = 1;
const PACKED_QUALITY: u32 = 2;
const TRANSPOSED_IDS: u32 = 4;

#[derive(Debug, Error)]
pub enum FqFoldError {
    #[error("I/O error: {0}")]
    Io(#[from] io::Error),

    #[error("Unsupported archive format (bad magic or version)")]
    UnsupportedFormat,

    #[error("Corrupted archive: {0}")]
    Corrupted(String),

    #[error("Invalid FASTQ input: {0}")]
    InvalidFastq(String),

    #[error("Cannot unpack ECC archive. Use `fqfold audit` and `fqfold repair`: {0}")]
    EccUnpack(#[source] Box<FqFoldError>),

    #[error("archive has no ECC. Repair requires an archive packed with --ecc")]
    NoEcc,
}

#[derive(Debug, Clone)]
pub struct CompressOptions {
    pub zstd_level: i32,
    pub block_records: u32,
    pub threads: usize,
    /// Approximate memory budget for blocks in flight and codec workspaces.
    pub max_mem_mb: u64,
    /// Parity slices per stripe (0 disables ECC).
    pub ecc_parity: u32,
}

impl Default for CompressOptions {
    fn default() -> Self {
        Self {
            zstd_level: 6,
            block_records: 50_000,
            threads: default_threads(),
            max_mem_mb: 1024,
            ecc_parity: 0,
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
) -> Result<(), FqFoldError> {
    let input = open_fastq_input(input_path)?;
    let mut out = BufWriter::with_capacity(BUFFER_SIZE, File::create(out_path)?);
    compress_fastq_reader_to_writer(input, &mut out, opts)
}

pub fn decompress_fastq_path(input_path: &Path, out_path: &Path) -> Result<(), FqFoldError> {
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

pub fn copy_fastq_input_to_writer(
    input_path: &Path,
    out: &mut impl Write,
) -> Result<(), FqFoldError> {
    io::copy(&mut open_fastq_input(input_path)?, out)?;
    Ok(())
}

pub fn is_gzip_path(path: &Path) -> bool {
    path.extension()
        .is_some_and(|ext| ext == "gz" || ext == "bgz")
}

pub fn open_fastq_input(path: &Path) -> Result<Box<dyn Read + Send>, FqFoldError> {
    fastq_input_reader(File::open(path)?, is_gzip_path(path))
}

/// Transparently unwrap plain FASTQ or gzip detected by magic bytes. Setting
/// `gzip` requires a valid gzip stream even if the magic bytes are absent.
pub fn fastq_input_reader<'a>(
    mut input: impl Read + Send + 'a,
    gzip: bool,
) -> Result<Box<dyn Read + Send + 'a>, FqFoldError> {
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

/// Compress plain FASTQ bytes to a sequential FF archive.
pub fn compress_fastq_reader_to_writer(
    input: impl Read + Send,
    out: &mut impl Write,
    opts: &CompressOptions,
) -> Result<(), FqFoldError> {
    if opts.ecc_parity > MAX_ECC_PARITY {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("ECC parity must be 0–{MAX_ECC_PARITY}"),
        )
        .into());
    }
    if opts.ecc_parity == 0 {
        return write_archive(input, out, opts);
    }
    let mut out = ecc::ParityWriter::new(out, opts.ecc_parity)?;
    write_archive(input, &mut out, opts)?;
    out.finish()
}

fn write_archive(
    input: impl Read + Send,
    out: &mut impl Write,
    opts: &CompressOptions,
) -> Result<(), FqFoldError> {
    out.write_all(MAGIC)?;
    out.write_all(&FORMAT_VERSION.to_le_bytes())?;
    out.write_all(&opts.block_records.to_le_bytes())?;
    out.write_all(&opts.zstd_level.to_le_bytes())?;
    let flags = if opts.ecc_parity == 0 { 0 } else { ECC_ENABLED };
    out.write_all(&flags.to_le_bytes())?;
    if opts.ecc_parity != 0 {
        out.write_all(&(ecc::SLICE_BYTES as u32).to_le_bytes())?;
        out.write_all(&(ecc::DATA_SLICES as u32).to_le_bytes())?;
        out.write_all(&opts.ecc_parity.to_le_bytes())?;
    }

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
            let mut header = [0; BLOCK_HEADER_BYTES];
            header[..4].copy_from_slice(&block.records.to_le_bytes());
            header[4..12].copy_from_slice(&(block.compressed.len() as u64).to_le_bytes());
            header[12..].copy_from_slice(&block.container_size.to_le_bytes());
            out.write_all(&header)?;
            out.write_all(&crc32fast::hash(&header).to_le_bytes())?;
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
) -> Result<Option<FastqBlock>, FqFoldError> {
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
                return Err(FqFoldError::InvalidFastq(
                    "unexpected EOF within a record".into(),
                ));
            }
            lengths[index] = u32::try_from(len)
                .map_err(|_| FqFoldError::InvalidFastq("a FASTQ line exceeds 4 GiB".into()))?;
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

fn encode_block(block: FastqBlock, level: i32) -> Result<EncodedBlock, FqFoldError> {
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
) -> Result<(), FqFoldError> {
    decompress_fastq_reader_to_writer_with_options(input, out, &DecompressOptions::default())
}

pub fn decompress_fastq_reader_to_writer_with_options(
    input: impl Read + Send,
    out: &mut impl Write,
    opts: &DecompressOptions,
) -> Result<(), FqFoldError> {
    if opts.gzip_level.is_some_and(|level| level > 9) {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "gzip level must be 0–9").into());
    }
    let mut archive = ArchiveReader::new(BufReader::with_capacity(BUFFER_SIZE, input))?;
    let archive_parity = archive.parity;
    let ecc_error = |error| {
        if archive_parity == 0 {
            error
        } else {
            FqFoldError::EccUnpack(Box::new(error))
        }
    };
    let workers = worker_count(opts.threads, memory_bytes(opts.max_mem_mb) / (64 * MIB));
    let mut plain_bytes = 0_u64;
    let mut records = 0_u64;
    process_ordered(
        workers,
        || archive.next_block().map_err(ecc_error),
        |block| {
            let count = block.records;
            let plain = decode_block(block).map_err(ecc_error)?;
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

    if archive.totals != Some((records, plain_bytes)) {
        return Err(ecc_error(corrupted(
            "record count or decompressed size mismatch",
        )));
    }
    if let (0, Some(level)) = (records, opts.gzip_level) {
        out.write_all(&gzip_member(&[], level)?)?;
    }
    out.flush()?;
    Ok(())
}

fn gzip_member(plain: &[u8], level: u32) -> Result<Vec<u8>, FqFoldError> {
    let mut gzip = GzEncoder::new(Vec::with_capacity(plain.len() / 4), Compression::new(level));
    gzip.write_all(plain)?;
    Ok(gzip.finish()?)
}

struct ArchiveReader<R> {
    input: ProtectedReader<R>,
    parity: u32,
    totals: Option<(u64, u64)>,
}

struct ProtectedReader<R> {
    input: R,
    seal: Option<ecc::Seal>,
}

impl<R: Read> Read for ProtectedReader<R> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        let count = self.input.read(bytes)?;
        if let Some(seal) = &mut self.seal {
            seal.update(&bytes[..count]);
        }
        Ok(count)
    }
}

struct CompressedBlock {
    records: u32,
    container_size: u64,
    compressed: Vec<u8>,
}

fn read_header(input: &mut impl Read) -> Result<(u32, Option<ecc::Seal>), FqFoldError> {
    let mut bytes = [0; ECC_HEADER_BYTES];
    input.read_exact(&mut bytes[..12])?;
    let mut signature = &bytes[8..12];
    if &bytes[..8] != MAGIC || read_u32(&mut signature)? != FORMAT_VERSION {
        return Err(FqFoldError::UnsupportedFormat);
    }
    input.read_exact(&mut bytes[12..HEADER_BYTES])?;
    let mut flags = &bytes[20..HEADER_BYTES];
    match read_u32(&mut flags)? {
        0 => return Ok((0, None)),
        ECC_ENABLED => {}
        _ => return Err(corrupted("unknown FF v2 header flags")),
    }
    input.read_exact(&mut bytes[HEADER_BYTES..])?;
    let mut geometry = &bytes[HEADER_BYTES..];
    let slice_bytes = read_u32(&mut geometry)?;
    let data_slices = read_u32(&mut geometry)?;
    let parity = read_u32(&mut geometry)?;
    if slice_bytes != ecc::SLICE_BYTES as u32
        || data_slices != ecc::DATA_SLICES as u32
        || !(1..=MAX_ECC_PARITY).contains(&parity)
    {
        return Err(corrupted("invalid FF v2 ECC geometry"));
    }
    let mut seal = ecc::Seal::default();
    seal.update(&bytes);
    Ok((parity, Some(seal)))
}

impl<R: Read> ArchiveReader<R> {
    fn new(mut input: R) -> Result<Self, FqFoldError> {
        let (parity, seal) = read_header(&mut input)?;
        Ok(Self {
            input: ProtectedReader { input, seal },
            parity,
            totals: None,
        })
    }

    fn next_block(&mut self) -> Result<Option<CompressedBlock>, FqFoldError> {
        let mut header = [0; BLOCK_HEADER_BYTES];
        self.input.read_exact(&mut header[..4])?;
        let records = u32::from_le_bytes(header[..4].try_into().unwrap());
        if records == 0 {
            self.totals = Some((read_u64(&mut self.input)?, read_u64(&mut self.input)?));
            if let Some(seal) = self.input.seal.take() {
                ecc::verify_tail(&mut self.input.input, seal.locator(self.parity))?;
            }
            reject_trailing_bytes(&mut self.input.input)?;
            return Ok(None);
        }

        self.input.read_exact(&mut header[4..])?;
        if read_u32(&mut self.input)? != crc32fast::hash(&header) {
            return Err(corrupted("block header CRC mismatch"));
        }
        let mut sizes = &header[4..];
        let compressed_size = read_u64(&mut sizes)?;
        let container_size = read_u64(&mut sizes)?;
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

fn reject_trailing_bytes(input: &mut impl Read) -> Result<(), FqFoldError> {
    if input.take(1).read_to_end(&mut Vec::new())? != 0 {
        return Err(corrupted("trailing bytes after archive footer"));
    }
    Ok(())
}

fn decode_block(block: CompressedBlock) -> Result<Vec<u8>, FqFoldError> {
    let size = block.container_size;
    let container = if size <= 64 * MIB as u64 {
        zstd::bulk::decompress(&block.compressed, size as usize)?
    } else {
        let decoder = zstd::stream::read::Decoder::with_buffer(block.compressed.as_slice())?;
        let mut decoded = Vec::new();
        decoder
            .take(size.saturating_add(1))
            .read_to_end(&mut decoded)?;
        decoded
    };
    if container.len() as u64 != size {
        return Err(corrupted("block content size mismatch"));
    }
    let mut payload = container.as_slice();
    let flags = read_u32(&mut payload)?;
    if flags & !(PACKED_SEQUENCE | PACKED_QUALITY | TRANSPOSED_IDS) != 0 {
        return Err(corrupted("unknown block transform"));
    }
    let seq_size = to_usize(read_u64(&mut payload)?)?;
    let qual_size = to_usize(read_u64(&mut payload)?)?;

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
    let (seq, rest) = split_field(rest, seq_size)?;
    let (plus, qual) = split_field(rest, to_usize(plus_sum)?)?;
    if qual.len() != qual_size {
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

fn split_field(bytes: &[u8], len: usize) -> Result<(&[u8], &[u8]), FqFoldError> {
    bytes
        .split_at_checked(len)
        .ok_or_else(|| corrupted("truncated FASTQ field"))
}

fn corrupted(message: &str) -> FqFoldError {
    FqFoldError::Corrupted(message.into())
}

fn to_usize(size: u64) -> Result<usize, FqFoldError> {
    usize::try_from(size).map_err(|_| corrupted("block size exceeds address space"))
}

fn read_u32(input: &mut impl Read) -> Result<u32, FqFoldError> {
    let mut bytes = [0; 4];
    input.read_exact(&mut bytes)?;
    Ok(u32::from_le_bytes(bytes))
}

fn read_u64(input: &mut impl Read) -> Result<u64, FqFoldError> {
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
