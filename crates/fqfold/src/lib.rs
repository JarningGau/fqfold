use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use flate2::{Compression, bufread::MultiGzDecoder, write::GzEncoder};
use thiserror::Error;
use zstd::zstd_safe::CParameter;

mod ecc;
mod ids;
mod ordered;
mod quality;
mod sequence;
mod transform;
mod varint;

pub use ecc::{
    AuditReport, DEFAULT_ECC_PARITY, DamagedStripe, MAX_ECC_PARITY, MetadataCopy, SalvageRange,
    SalvageReport, audit_archive, repair_archive, salvage_archive,
};
use ordered::process_ordered;

const MAGIC: &[u8; 8] = b"FQFOLD\0\0";
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Version {
    V2 = 2,
    V3 = 3,
}

const FORMAT_VERSION: Version = Version::V3;
const ECC_ENABLED: u32 = 1;
const HEADER_BYTES: usize = 24;
const ECC_HEADER_BYTES: usize = HEADER_BYTES + 12;
const BLOCK_HEADER_BYTES: usize = 20;
const BUFFER_SIZE: usize = 256 * 1024;
const MIB: usize = 1024 * 1024;
const MAX_RECORD_BYTES: usize = 16 * MIB;
const MAX_BLOCK_BYTES: usize = 40 * MIB;
const MAX_BLOCK_RECORDS: u32 = 256_000;
const MAX_RESTORED_BYTES: usize = MAX_BLOCK_BYTES + MAX_RECORD_BYTES;
const MAX_CONTAINER_BYTES: usize = 28 + 12 * MAX_BLOCK_RECORDS as usize + MAX_RESTORED_BYTES;
const MAX_MEMORY_MIB: u64 = 6144;
pub const DEFAULT_GZIP_LEVEL: u32 = 5;
const PACKED_SEQUENCE: u32 = 1;
const PACKED_QUALITY: u32 = 2;
const TRANSPOSED_IDS: u32 = 4;
const REFERENCED_SEQUENCES: u32 = 8;
const NUMERIC_IDS: u32 = 16;
const MODELED_QUALITY: u32 = 32;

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
            block_records: 150_000,
            threads: default_threads(),
            max_mem_mb: 2048,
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
            max_mem_mb: 2048,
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
    out.write_all(&(FORMAT_VERSION as u32).to_le_bytes())?;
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
    // The highest zstd levels allocate hundreds of MiB per compressor.
    let workspace = match opts.zstd_level {
        21.. => 768 * MIB,
        19..=20 => 256 * MIB,
        15..=18 => 96 * MIB,
        _ => 64 * MIB,
    };
    let workers = worker_count(opts.threads, budget / (workspace + 192 * MIB));
    let block_bytes = (budget / workers)
        .saturating_sub(workspace)
        .div_ceil(4)
        .clamp(MIB, MAX_BLOCK_BYTES);
    let block_records = opts.block_records.clamp(1, MAX_BLOCK_RECORDS);
    let mut input = BufReader::with_capacity(BUFFER_SIZE, input);
    let mut records = 0_u64;
    let mut plain_bytes = 0_u64;
    process_ordered(
        workers,
        || read_fastq_block(&mut input, block_records, block_bytes),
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
    lengths: Vec<[u32; 3]>,
    fields: [Vec<u8>; 3],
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
    while block.lengths.len() < block_records as usize && block.plain_size < block_bytes {
        let [ids, sequences, qualities] = &mut block.fields;
        let id_len = read_fastq_line(input, ids, MAX_RECORD_BYTES - 2)?;
        if id_len == 0 {
            break;
        }
        let remaining = MAX_RECORD_BYTES - id_len - 2;
        let seq_len = read_fastq_line(input, sequences, remaining)?;
        let plus_len = input.skip_until(b'\n')?;
        let qual_len = read_fastq_line(input, qualities, remaining - seq_len)?;
        if seq_len == 0 || plus_len == 0 || qual_len == 0 {
            return Err(FqFoldError::InvalidFastq(
                "unexpected EOF within a record".into(),
            ));
        }
        let lengths = [id_len as u32, seq_len as u32, qual_len as u32];
        block.plain_size += id_len + seq_len + 2 + qual_len;
        block.lengths.push(lengths);
    }
    Ok((!block.lengths.is_empty()).then_some(block))
}

fn read_fastq_line(
    input: &mut impl BufRead,
    out: &mut Vec<u8>,
    remaining: usize,
) -> Result<usize, FqFoldError> {
    let len = input.take((remaining + 1) as u64).read_until(b'\n', out)?;
    if len > remaining {
        return Err(FqFoldError::InvalidFastq(
            "a FASTQ record exceeds 16 MiB after normalizing its plus line".into(),
        ));
    }
    Ok(len)
}

struct EncodedBlock {
    records: u32,
    plain_size: u64,
    container_size: u64,
    compressed: Vec<u8>,
}

fn encode_block(block: FastqBlock, level: i32) -> Result<EncodedBlock, FqFoldError> {
    let [ids, sequences, qualities] = block.fields;
    let mut flags = 0;
    let ids = if let Some(numeric) = (level >= 4)
        .then(|| ids::pack(&ids, &block.lengths))
        .flatten()
    {
        flags |= NUMERIC_IDS;
        numeric
    } else if let Some(transposed) = transform::transpose_ids(&ids, &block.lengths) {
        flags |= TRANSPOSED_IDS;
        transposed
    } else {
        ids
    };
    let qualities = if let Some(modeled) = (level >= 4)
        .then(|| quality::pack(&qualities, &sequences, &block.lengths))
        .flatten()
    {
        flags |= MODELED_QUALITY;
        modeled
    } else if let Some(packed) = transform::pack_qualities(&qualities) {
        flags |= PACKED_QUALITY;
        packed
    } else {
        qualities
    };
    let sequences = if let Some(referenced) = (level >= 4)
        .then(|| sequence::pack(&sequences, &block.lengths))
        .flatten()
    {
        flags |= REFERENCED_SEQUENCES;
        referenced
    } else if let Some(packed) = transform::pack_sequences(&sequences, &block.lengths) {
        flags |= PACKED_SEQUENCE;
        packed
    } else {
        sequences
    };
    let mut container = Vec::with_capacity(
        28 + block.lengths.len() * 12 + ids.len() + sequences.len() + qualities.len(),
    );
    container.extend_from_slice(&flags.to_le_bytes());
    container.extend_from_slice(&(ids.len() as u64).to_le_bytes());
    container.extend_from_slice(&(sequences.len() as u64).to_le_bytes());
    container.extend_from_slice(&(qualities.len() as u64).to_le_bytes());
    for lengths in &block.lengths {
        for len in lengths {
            container.extend_from_slice(&len.to_le_bytes());
        }
    }
    for field in [&ids, &sequences, &qualities] {
        container.extend_from_slice(field);
    }

    let mut encoder = zstd::bulk::Compressor::new(level)?;
    if (4..15).contains(&level) {
        encoder.set_parameter(CParameter::WindowLog(25))?;
    }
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
    let workers = worker_count(
        opts.threads,
        (memory_bytes(opts.max_mem_mb) / (256 * MIB)).min(16),
    );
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
    version: Version,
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

struct Header {
    version: Version,
    parity: u32,
    seal: Option<ecc::Seal>,
}

fn read_header(input: &mut impl Read) -> Result<Header, FqFoldError> {
    let mut bytes = [0; ECC_HEADER_BYTES];
    input.read_exact(&mut bytes[..12])?;
    if &bytes[..8] != MAGIC {
        return Err(FqFoldError::UnsupportedFormat);
    }
    let version = match read_u32(&mut &bytes[8..12])? {
        2 => Version::V2,
        3 => Version::V3,
        _ => return Err(FqFoldError::UnsupportedFormat),
    };
    input.read_exact(&mut bytes[12..HEADER_BYTES])?;
    let mut flags = &bytes[20..HEADER_BYTES];
    match read_u32(&mut flags)? {
        0 => {
            return Ok(Header {
                version,
                parity: 0,
                seal: None,
            });
        }
        ECC_ENABLED => {}
        _ => return Err(corrupted("unknown FF header flags")),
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
        return Err(corrupted("invalid FF ECC geometry"));
    }
    let mut seal = ecc::Seal::default();
    seal.update(&bytes);
    Ok(Header {
        version,
        parity,
        seal: Some(seal),
    })
}

impl<R: Read> ArchiveReader<R> {
    fn new(mut input: R) -> Result<Self, FqFoldError> {
        let Header {
            version,
            parity,
            seal,
        } = read_header(&mut input)?;
        Ok(Self {
            input: ProtectedReader { input, seal },
            version,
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
                ecc::verify_tail(
                    &mut self.input.input,
                    seal.locator(self.version, self.parity),
                )?;
            }
            reject_trailing_bytes(&mut self.input.input)?;
            return Ok(None);
        }

        self.input.read_exact(&mut header[4..])?;
        let (compressed_size, container_size) = block_sizes(&header, read_u32(&mut self.input)?)?;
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

fn block_sizes(header: &[u8], crc: u32) -> Result<(u64, u64), FqFoldError> {
    let records = read_u32(&mut &header[..4])?;
    if crc != crc32fast::hash(header) {
        return Err(corrupted("block header CRC mismatch"));
    }
    let mut sizes = &header[4..];
    let compressed_size = read_u64(&mut sizes)?;
    let container_size = read_u64(&mut sizes)?;
    if records == 0
        || records > MAX_BLOCK_RECORDS
        || container_size > MAX_CONTAINER_BYTES as u64
        || compressed_size == 0
        || compressed_size > zstd::zstd_safe::compress_bound(container_size as usize) as u64
    {
        return Err(corrupted("invalid block size"));
    }
    Ok((compressed_size, container_size))
}

fn reject_trailing_bytes(input: &mut impl Read) -> Result<(), FqFoldError> {
    if input.take(1).read_to_end(&mut Vec::new())? != 0 {
        return Err(corrupted("trailing bytes after archive footer"));
    }
    Ok(())
}

fn decode_block(block: CompressedBlock) -> Result<Vec<u8>, FqFoldError> {
    let size = block.container_size;
    let container = zstd::bulk::decompress(&block.compressed, size as usize)?;
    drop(block.compressed);
    if container.len() as u64 != size {
        return Err(corrupted("block content size mismatch"));
    }
    let mut payload = container.as_slice();
    let flags = read_u32(&mut payload)?;
    if flags
        & !(PACKED_SEQUENCE
            | PACKED_QUALITY
            | TRANSPOSED_IDS
            | REFERENCED_SEQUENCES
            | NUMERIC_IDS
            | MODELED_QUALITY)
        != 0
        || flags & (TRANSPOSED_IDS | NUMERIC_IDS) == TRANSPOSED_IDS | NUMERIC_IDS
        || flags & (PACKED_SEQUENCE | REFERENCED_SEQUENCES)
            == PACKED_SEQUENCE | REFERENCED_SEQUENCES
        || flags & (PACKED_QUALITY | MODELED_QUALITY) == PACKED_QUALITY | MODELED_QUALITY
    {
        return Err(corrupted("unknown or conflicting block transforms"));
    }
    let id_size = to_usize(read_u64(&mut payload)?)?;
    let seq_size = to_usize(read_u64(&mut payload)?)?;
    let qual_size = to_usize(read_u64(&mut payload)?)?;

    let table_size = (block.records as usize)
        .checked_mul(12)
        .ok_or_else(|| corrupted("oversized length table"))?;
    let (table, fields) = payload
        .split_at_checked(table_size)
        .ok_or_else(|| corrupted("truncated length table"))?;
    let mut lengths = Vec::with_capacity(block.records as usize);
    let mut sums = [0_u64; 3];
    for row in table.chunks_exact(12) {
        let lengths_row =
            std::array::from_fn(|i| u32::from_le_bytes(row[i * 4..i * 4 + 4].try_into().unwrap()));
        if lengths_row.contains(&0) {
            return Err(corrupted("empty FASTQ line in length table"));
        }
        for (sum, len) in sums.iter_mut().zip(lengths_row) {
            *sum += u64::from(len);
        }
        lengths.push(lengths_row);
    }
    let plain_size = sums
        .into_iter()
        .try_fold(u64::from(block.records) * 2, u64::checked_add)
        .ok_or_else(|| corrupted("oversized FASTQ block"))?;
    if plain_size > MAX_RESTORED_BYTES as u64 {
        return Err(corrupted("restored FASTQ block exceeds the size limit"));
    }
    let [id_sum, seq_sum, qual_sum] = [to_usize(sums[0])?, to_usize(sums[1])?, to_usize(sums[2])?];
    let (ids, rest) = split_field(fields, id_size)?;
    let (seq, qual) = split_field(rest, seq_size)?;
    if qual.len() != qual_size {
        return Err(corrupted("quality field size mismatch"));
    }
    let decoded_ids;
    let ids = if flags & NUMERIC_IDS != 0 {
        decoded_ids =
            ids::unpack(ids, &lengths, id_sum).ok_or_else(|| corrupted("invalid numeric IDs"))?;
        &decoded_ids
    } else if flags & TRANSPOSED_IDS != 0 {
        if ids.len() != id_sum {
            return Err(corrupted("transposed ID field length mismatch"));
        }
        decoded_ids = transform::untranspose_ids(ids, &lengths)
            .ok_or_else(|| corrupted("invalid transposed IDs"))?;
        &decoded_ids
    } else {
        ids
    };
    let decoded_seq;
    let seq = if flags & REFERENCED_SEQUENCES != 0 {
        decoded_seq = sequence::unpack(seq, &lengths, seq_sum)
            .ok_or_else(|| corrupted("invalid referenced sequences"))?;
        &decoded_seq
    } else if flags & PACKED_SEQUENCE != 0 {
        decoded_seq = transform::unpack_sequences(seq, &lengths, seq_sum)
            .ok_or_else(|| corrupted("invalid packed sequences"))?;
        &decoded_seq
    } else {
        seq
    };
    let decoded_qual;
    let qual = if flags & MODELED_QUALITY != 0 {
        decoded_qual = quality::unpack(qual, seq, &lengths, qual_sum)
            .ok_or_else(|| corrupted("invalid modeled qualities"))?;
        &decoded_qual
    } else if flags & PACKED_QUALITY != 0 {
        decoded_qual = transform::unpack_qualities(qual, qual_sum)
            .ok_or_else(|| corrupted("invalid packed qualities"))?;
        &decoded_qual
    } else {
        qual
    };
    if ids.len() != id_sum || seq.len() != seq_sum || qual.len() != qual_sum {
        return Err(corrupted("FASTQ field length mismatch"));
    }

    let mut plain = Vec::new();
    plain
        .try_reserve_exact(to_usize(plain_size)?)
        .map_err(io::Error::other)?;
    let mut fields = [ids, seq, qual];
    for lengths in lengths {
        for (index, (field, len)) in fields.iter_mut().zip(lengths).enumerate() {
            let (line, rest) = field.split_at(len as usize);
            if index == 2 {
                plain.extend_from_slice(b"+\n");
            }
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
    mib.min(MAX_MEMORY_MIB) as usize * MIB
}

fn worker_count(requested: usize, affordable: usize) -> usize {
    requested.min(affordable).clamp(1, 64)
}

#[cfg(test)]
mod tests;
