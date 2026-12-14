use std::fs::{self, File};
use std::io::{self, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

use reed_solomon_simd::ReedSolomonEncoder;

use crate::{
    BUFFER_SIZE, DecompressOptions, ECC_HEADER_BYTES, FORMAT_VERSION, FqFoldError, Version,
    corrupted, decompress_fastq_reader_to_writer_with_options, read_header,
};

mod archive;
pub use archive::{AuditReport, DamagedStripe, MetadataCopy, audit_archive, repair_archive};
pub use archive::{SalvageRange, SalvageReport, salvage_archive};

pub const DEFAULT_ECC_PARITY: u32 = 2;
pub const MAX_ECC_PARITY: u32 = 16;
pub(super) const SLICE_BYTES: usize = 64 * 1024;
pub(super) const DATA_SLICES: usize = 64;
const STRIPE_BYTES: usize = DATA_SLICES * SLICE_BYTES;
const LOCATOR_BYTES: usize = 28;
const MIN_PROTECTED_BYTES: u64 = (ECC_HEADER_BYTES + 20) as u64;
const MAX_CHECKSUM_BYTES: usize = (DATA_SLICES + MAX_ECC_PARITY as usize) * 4;

impl Version {
    fn redundant_ecc(self) -> bool {
        self == Version::V3
    }

    fn locator_magic(self) -> &'static [u8; 8] {
        match self {
            Version::V2 => b"FFECC1\0\0",
            Version::V3 => b"FFECC2\0\0",
        }
    }

    fn ecc_stripe_bytes(self, parity: u32) -> u64 {
        let copies = 1 + usize::from(self.redundant_ecc());
        (copies * ChecksumTable::stored_size(parity) + parity as usize * SLICE_BYTES) as u64
    }
}

#[derive(Default)]
pub(super) struct Seal {
    len: u64,
    hash: crc32fast::Hasher,
}

impl Seal {
    pub(super) fn update(&mut self, bytes: &[u8]) {
        self.len += bytes.len() as u64;
        self.hash.update(bytes);
    }

    pub(super) fn locator(self, version: Version, parity: u32) -> Locator {
        Locator {
            version,
            protected_len: self.len,
            parity,
            protected_crc: self.hash.finalize(),
        }
    }
}

#[derive(Debug, PartialEq, Eq)]
pub(super) struct Locator {
    version: Version,
    protected_len: u64,
    parity: u32,
    protected_crc: u32,
}

impl Locator {
    fn stripes(&self) -> u64 {
        self.protected_len.div_ceil(STRIPE_BYTES as u64)
    }

    fn archive_len(&self) -> Option<u64> {
        let ecc_bytes = self
            .stripes()
            .checked_mul(self.version.ecc_stripe_bytes(self.parity))?;
        let copies = 1 + u64::from(self.version.redundant_ecc());
        self.protected_len
            .checked_add(ecc_bytes)?
            .checked_add(copies * LOCATOR_BYTES as u64)
    }

    fn stripe_offset(&self, stripe: u64) -> u64 {
        let prefix = u64::from(self.version.redundant_ecc()) * LOCATOR_BYTES as u64;
        self.protected_len + prefix + stripe * self.version.ecc_stripe_bytes(self.parity)
    }

    fn redundant_offset(len: u64, parity: u32) -> Option<u64> {
        Self::protected_offset(Version::V3, len, parity)
    }

    fn protected_offset(version: Version, len: u64, parity: u32) -> Option<u64> {
        let entry = version.ecc_stripe_bytes(parity);
        let copies = 1 + u64::from(version.redundant_ecc());
        let bytes = len.checked_sub(copies * LOCATOR_BYTES as u64)?;
        // With n stripes, removing the locators leaves at most n full
        // stripes and entries, and more than n-1 of each.
        let stripes = bytes.div_ceil(STRIPE_BYTES as u64 + entry);
        let protected = bytes.checked_sub(stripes * entry)?;
        (protected >= MIN_PROTECTED_BYTES && protected.div_ceil(STRIPE_BYTES as u64) == stripes)
            .then_some(protected)
    }

    fn read(input: &mut impl Read) -> Result<Self, FqFoldError> {
        let mut bytes = [0; LOCATOR_BYTES];
        input.read_exact(&mut bytes)?;
        let (fields, crc) = bytes.split_at(LOCATOR_BYTES - 4);
        let version = if &fields[..8] == Version::V3.locator_magic() {
            Version::V3
        } else if &fields[..8] == Version::V2.locator_magic() {
            Version::V2
        } else {
            return Err(corrupted("missing or damaged ECC locator"));
        };
        if crc32fast::hash(fields) != u32_at(crc, 0) {
            return Err(corrupted("missing or damaged ECC locator"));
        }
        let locator = Self {
            version,
            protected_len: u64::from_le_bytes(fields[8..16].try_into().unwrap()),
            parity: u32_at(fields, 16),
            protected_crc: u32_at(fields, 20),
        };
        if !(1..=MAX_ECC_PARITY).contains(&locator.parity)
            || locator.protected_len < MIN_PROTECTED_BYTES
        {
            return Err(corrupted("invalid ECC locator geometry"));
        }
        Ok(locator)
    }

    fn write(&self, output: &mut impl Write) -> io::Result<()> {
        let mut bytes = [0; LOCATOR_BYTES];
        bytes[..8].copy_from_slice(self.version.locator_magic());
        bytes[8..16].copy_from_slice(&self.protected_len.to_le_bytes());
        bytes[16..20].copy_from_slice(&self.parity.to_le_bytes());
        bytes[20..24].copy_from_slice(&self.protected_crc.to_le_bytes());
        let crc = crc32fast::hash(&bytes[..24]);
        bytes[24..].copy_from_slice(&crc.to_le_bytes());
        output.write_all(&bytes)
    }
}

fn u32_at(bytes: &[u8], offset: usize) -> u32 {
    u32::from_le_bytes(bytes[offset..offset + 4].try_into().unwrap())
}

#[derive(PartialEq, Eq)]
struct ChecksumTable {
    bytes: [u8; MAX_CHECKSUM_BYTES],
    len: usize,
}

impl ChecksumTable {
    fn size(parity: u32) -> usize {
        (DATA_SLICES + parity as usize) * 4
    }

    fn stored_size(parity: u32) -> usize {
        Self::size(parity) + 4
    }

    fn new(parity: u32) -> Self {
        Self {
            bytes: [0; MAX_CHECKSUM_BYTES],
            len: Self::size(parity),
        }
    }

    fn read(input: &mut impl Read, parity: u32, stripe: u64) -> Result<Self, FqFoldError> {
        let mut table = Self::new(parity);
        let mut crc = [0; 4];
        input
            .read_exact(&mut table.bytes[..table.len])
            .and_then(|()| input.read_exact(&mut crc))
            .map_err(|error| {
                corrupted(&format!(
                    "cannot read stripe {stripe} checksum table: {error}"
                ))
            })?;
        if crc32fast::hash(&table.bytes[..table.len]) != u32::from_le_bytes(crc) {
            return Err(corrupted(&format!(
                "stripe {stripe} checksum table is damaged"
            )));
        }
        Ok(table)
    }

    fn write(&self, output: &mut impl Write) -> io::Result<()> {
        let bytes = &self.bytes[..self.len];
        output.write_all(bytes)?;
        output.write_all(&crc32fast::hash(bytes).to_le_bytes())
    }

    fn set(&mut self, index: usize, slice: &[u8]) {
        let offset = index * 4;
        self.bytes[offset..offset + 4].copy_from_slice(&crc32fast::hash(slice).to_le_bytes());
    }

    fn matches(&self, index: usize, slice: &[u8]) -> bool {
        u32_at(&self.bytes, index * 4) == crc32fast::hash(slice)
    }
}

pub(super) struct ParityWriter<'a, W> {
    output: &'a mut W,
    ecc: BufWriter<File>,
    stripe: Vec<u8>,
    encoder: ReedSolomonEncoder,
    parity: u32,
    seal: Seal,
}

impl<'a, W: Write> ParityWriter<'a, W> {
    pub(super) fn new(output: &'a mut W, parity: u32) -> Result<Self, FqFoldError> {
        Ok(Self {
            output,
            ecc: BufWriter::with_capacity(BUFFER_SIZE, tempfile::tempfile()?),
            stripe: Vec::with_capacity(STRIPE_BYTES),
            encoder: ReedSolomonEncoder::new(DATA_SLICES, parity as usize, SLICE_BYTES)
                .map_err(io::Error::other)?,
            parity,
            seal: Seal::default(),
        })
    }

    fn write_stripe(&mut self) -> io::Result<()> {
        self.stripe.resize(STRIPE_BYTES, 0);
        let mut table = ChecksumTable::new(self.parity);
        for (index, slice) in self.stripe.chunks_exact(SLICE_BYTES).enumerate() {
            table.set(index, slice);
            self.encoder
                .add_original_shard(slice)
                .map_err(io::Error::other)?;
        }

        let recovery = self.encoder.encode().map_err(io::Error::other)?;
        for (index, slice) in recovery.recovery_iter().enumerate() {
            table.set(DATA_SLICES + index, slice);
        }
        table.write(&mut self.ecc)?;
        for slice in recovery.recovery_iter() {
            self.ecc.write_all(slice)?;
        }
        table.write(&mut self.ecc)?;
        self.stripe.clear();
        Ok(())
    }

    pub(super) fn finish(mut self) -> Result<(), FqFoldError> {
        if !self.stripe.is_empty() {
            self.write_stripe()?;
        }
        let mut ecc = self.ecc.into_inner().map_err(|error| error.into_error())?;
        ecc.rewind()?;
        let locator = self.seal.locator(FORMAT_VERSION, self.parity);
        locator.write(self.output)?;
        io::copy(&mut ecc, self.output)?;
        locator.write(self.output)?;
        self.output.flush()?;
        Ok(())
    }
}

impl<W: Write> Write for ParityWriter<'_, W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if self.stripe.len() == STRIPE_BYTES {
            self.write_stripe()?;
        }
        let count = bytes.len().min(STRIPE_BYTES - self.stripe.len());
        let written = self.output.write(&bytes[..count])?;
        self.stripe.extend_from_slice(&bytes[..written]);
        self.seal.update(&bytes[..written]);
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.output.flush()
    }
}

pub(super) fn verify_tail(input: &mut impl Read, expected: Locator) -> Result<(), FqFoldError> {
    if expected.version.redundant_ecc() && Locator::read(input).ok().as_ref() != Some(&expected) {
        return Err(corrupted(
            "redundant ECC locator is damaged or disagrees with protected bytes",
        ));
    }
    let mut slice = vec![0; SLICE_BYTES];
    for stripe in 0..expected.stripes() {
        let table = ChecksumTable::read(input, expected.parity, stripe)?;
        for index in 0..expected.parity as usize {
            input.read_exact(&mut slice)?;
            if !table.matches(DATA_SLICES + index, &slice) {
                return Err(corrupted(&format!(
                    "stripe {stripe} parity slice {index} is damaged"
                )));
            }
        }
        if expected.version.redundant_ecc() {
            let redundant = ChecksumTable::read(input, expected.parity, stripe)
                .map_err(|error| corrupted(&format!("redundant ECC checksum table: {error}")))?;
            if redundant != table {
                return Err(corrupted(&format!(
                    "stripe {stripe} ECC checksum tables disagree"
                )));
            }
        }
    }
    if Locator::read(input)? != expected {
        return Err(corrupted(
            "primary ECC locator and protected bytes do not match",
        ));
    }
    Ok(())
}
