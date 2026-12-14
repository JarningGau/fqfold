//! A forward-only block scan over locally corrected stripes. No index, archive
//! copy or list of recovered reads is kept.
use super::*;
use crate::{BLOCK_HEADER_BYTES, CompressedBlock, HEADER_BYTES, block_sizes, decode_block};
use std::collections::VecDeque;

const PREFIX: usize = BLOCK_HEADER_BYTES + 4;
const FRAME: &[u8; 4] = b"\x28\xb5\x2f\xfd";
const TOTALS: usize = 20;

/// Half-open archive byte offsets. Gaps can contain an unknown number of blocks.
#[derive(Debug)]
pub struct SalvageRange {
    pub start: u64,
    pub end: u64,
    pub blocks: u64,
    pub status: &'static str,
    pub reason: &'static str,
}

#[derive(Default, Debug)]
pub struct SalvageReport {
    pub intact_blocks: u64,
    pub ecc_recovered_blocks: u64,
    pub irrecoverable_blocks: u64,
    pub unverifiable_blocks: u64,
    pub gaps: u64,
    pub recovered_records: u64,
    pub original_records: Option<u64>,
    pub header: &'static str,
    pub locators: &'static str,
    pub footer: &'static str,
    pub protected_crc: &'static str,
    pub primary_tables_damaged: u64,
    pub redundant_tables_damaged: u64,
    pub unusable_tables: u64,
    pub stripes_over_budget: u64,
    pub failed_restores: u64,
    pub damaged_parity_slices: u64,
}

impl SalvageReport {
    pub fn total_blocks(&self) -> u64 {
        self.intact_blocks
            + self.ecc_recovered_blocks
            + self.irrecoverable_blocks
            + self.unverifiable_blocks
    }

    pub fn lost_records(&self) -> Option<u64> {
        self.original_records?.checked_sub(self.recovered_records)
    }

    pub fn complete(&self) -> bool {
        self.lost_records() == Some(0)
            && self.gaps == 0
            && self.irrecoverable_blocks == 0
            && self.unverifiable_blocks == 0
    }

    pub fn status(&self) -> &'static str {
        if self.complete() {
            "complete"
        } else if self.recovered_records > 0 {
            "partial"
        } else {
            "failed"
        }
    }
}

// A cut in the ECC tail moves EOF but leaves the leading v3 locator in place.
// Only accept a CRC-valid locator that identifies its own physical offset.
fn truncated_locator(input: &mut (impl Read + Seek), len: u64) -> io::Result<Option<Locator>> {
    let mut buf = vec![0; BUFFER_SIZE];
    let mut offset = MIN_PROTECTED_BYTES;
    while offset + LOCATOR_BYTES as u64 <= len {
        let n = (len - offset).min(buf.len() as u64) as usize;
        input.seek(SeekFrom::Start(offset))?;
        input.read_exact(&mut buf[..n])?;
        for (i, bytes) in buf[..n].windows(LOCATOR_BYTES).enumerate() {
            if !bytes.starts_with(Version::V3.locator_magic()) {
                continue;
            }
            let Ok(loc) = Locator::read(&mut &bytes[..]) else {
                continue;
            };
            if loc.protected_len == offset + i as u64
                && loc.archive_len().is_some_and(|expected| expected > len)
            {
                return Ok(Some(loc));
            }
        }
        offset += (n + 1 - LOCATOR_BYTES) as u64;
    }
    Ok(None)
}

// When both locators are gone, do not let a length guess alone trim bytes
// from a truncated data stream. Require a valid table or plausible totals at the predicted offset.
fn inferred_layout(
    input: &mut (impl Read + Seek),
    len: u64,
    parity: u32,
    version: Version,
) -> Result<Option<Locator>, FqFoldError> {
    let Some(protected_len) = Locator::protected_offset(version, len, parity) else {
        return Ok(None);
    };
    let loc = Locator {
        version,
        parity,
        protected_len,
        protected_crc: 0,
    };
    for i in 0..loc.stripes() {
        let start = loc.stripe_offset(i);
        let second = loc.stripe_offset(i + 1) - ChecksumTable::stored_size(parity) as u64;
        if read_tables(input, &loc, i, start, second).is_ok() {
            return Ok(Some(loc));
        }
    }
    input.seek(SeekFrom::Start(protected_len - TOTALS as u64))?;
    if crate::read_u32(input)? == 0 {
        let records = crate::read_u64(input)?;
        let plain = crate::read_u64(input)?;
        if (protected_len == MIN_PROTECTED_BYTES && records == 0 && plain == 0)
            || (records > 0
                && records <= plain / 5
                && records
                    <= protected_len.saturating_mul(crate::MAX_BLOCK_RECORDS as u64)
                        / PREFIX as u64)
        {
            return Ok(Some(loc));
        }
    }
    Ok(None)
}

/// Recover complete records in file order. Each range is reported once.
/// An unsuccessful scan still returns its counters. I/O errors are fatal.
pub fn salvage_archive(
    mut input: impl Read + Seek,
    out: &mut impl Write,
    range: impl FnMut(SalvageRange) -> io::Result<()>,
) -> Result<SalvageReport, FqFoldError> {
    let len = input.seek(SeekFrom::End(0))?;
    input.rewind()?;
    let header = read_header(&mut input);
    let mut report = SalvageReport {
        header: if header.is_ok() {
            "readable"
        } else {
            "damaged"
        },
        protected_crc: "unavailable",
        footer: "missing_or_invalid",
        ..Default::default()
    };
    let mut has_crc = true;
    let layout = match locate(&mut input) {
        Ok(Some((loc, damage))) => {
            report.locators = match damage {
                None => "valid",
                Some(MetadataCopy::Primary) => "primary_damaged",
                Some(MetadataCopy::Redundant) => "redundant_damaged",
            };
            if !header
                .as_ref()
                .is_ok_and(|h| h.version == loc.version && h.parity == loc.parity)
            {
                report.header = "damaged";
            }
            Some(loc)
        }
        Ok(None) => {
            report.locators = "no_ecc";
            None
        }
        Err(FqFoldError::Corrupted(_)) => {
            if let Some(loc) = truncated_locator(&mut input, len)? {
                report.locators = "truncated_tail";
                Some(loc)
            } else {
                let Ok(h) = &header else {
                    report.header = "unrecognized_or_damaged";
                    report.locators = "unusable";
                    return Ok(report);
                };
                has_crc = false;
                report.locators = "unusable";
                if h.parity > 0 {
                    inferred_layout(&mut input, len, h.parity, h.version)?
                } else {
                    None
                }
            }
        }
        Err(err) => return Err(err),
    };
    let ecc = layout.is_some() || header.as_ref().is_ok_and(|h| h.parity > 0);
    let start = if ecc { ECC_HEADER_BYTES } else { HEADER_BYTES };
    let limit = layout.as_ref().map_or(len, |l| l.protected_len);
    let mut scan = Scanner::new(start as u64, out, range, report);
    // Once the chain of block boundaries breaks, never resynchronize
    // inside a possible ECC tail. With one physical data slice, parity
    // can literally repeat the original frames. The file may be truncated,
    // so use the largest possible tail for this geometry.
    if let Some(h) = header.ok().filter(|h| layout.is_none() && h.parity > 0) {
        let entry = h.version.ecc_stripe_bytes(h.parity);
        let stripes = len.div_ceil(STRIPE_BYTES as u64 + entry);
        let min_start =
            MIN_PROTECTED_BYTES + u64::from(h.version.redundant_ecc()) * LOCATOR_BYTES as u64;
        scan.resync_limit = len
            .saturating_sub(stripes * entry + LOCATOR_BYTES as u64)
            .max(min_start)
            + ChecksumTable::stored_size(h.parity) as u64;
    }
    let mut seal = Seal::default();
    let mut footer_verified = layout.is_some();
    let mut stripe = Stripe::new(layout.as_ref().map_or(0, |l| l.parity));
    for i in 0..limit.div_ceil(STRIPE_BYTES as u64) {
        let offset = i * STRIPE_BYTES as u64;
        let size = (limit - offset).min(STRIPE_BYTES as u64) as usize;
        let verified = scan.load_stripe(&mut input, &mut stripe, layout.as_ref(), i, size)?;
        let bytes = &stripe.data[..size];
        if has_crc && layout.is_some() {
            seal.update(bytes);
        }
        if offset + size as u64 > limit.saturating_sub(TOTALS as u64) {
            footer_verified &= verified;
        }
        let from = start.saturating_sub(offset as usize);
        scan.pending.extend_from_slice(&bytes[from..]);
        scan.process(offset + size as u64 == limit, layout.is_some())?;
        if scan.found_totals {
            break;
        }
    }
    if let Some(loc) = layout.as_ref().filter(|_| has_crc) {
        scan.report.protected_crc = if verify_seal(seal, loc).is_ok() {
            footer_verified = true;
            "valid"
        } else {
            "mismatch"
        };
    }
    scan.finish(footer_verified)
}

struct Scanner<'a, W, F> {
    out: &'a mut W,
    range: F,
    report: SalvageReport,
    pending: Vec<u8>,
    base: u64,
    expected: u64,
    original: VecDeque<(u64, Vec<u8>)>,
    resync_limit: u64,
    found_totals: bool,
    counted: u64,
    plain_bytes: u64,
    last: Option<SalvageRange>,
}

fn prefix(bytes: &[u8]) -> Option<(u32, usize, u64)> {
    let records = u32_at(bytes, 0);
    if records == 0 || records > crate::MAX_BLOCK_RECORDS {
        return None;
    }
    let (size, container) = block_sizes(
        &bytes[..BLOCK_HEADER_BYTES],
        u32_at(bytes, BLOCK_HEADER_BYTES),
    )
    .ok()?;
    Some((records, size as usize + PREFIX, container))
}

// FF has no block magic. Use the zstd marker solely as a search accelerator,
// and validate the preceding FF header before trusting any sizes.
fn next_header(bytes: &[u8]) -> Option<usize> {
    bytes
        .get(PREFIX..)?
        .windows(4)
        .enumerate()
        .find_map(|(i, magic)| (magic == FRAME && prefix(&bytes[i..]).is_some()).then_some(i))
}

fn matching_totals(bytes: &[u8], counted: u64, plain: u64, recovered: u64) -> bool {
    if bytes.len() < TOTALS || u32_at(bytes, 0) != 0 {
        return false;
    }
    let records = u64::from_le_bytes(bytes[4..12].try_into().unwrap());
    let size = u64::from_le_bytes(bytes[12..20].try_into().unwrap());
    records == counted && size >= plain && (records != recovered || size == plain)
}

fn valid_fastq(plain: &[u8], records: u32, last: bool) -> bool {
    let mut lines = plain.split_inclusive(|b| *b == b'\n');
    let bases = |line: &[u8]| {
        let line = line.strip_suffix(b"\n").unwrap_or(line);
        line.strip_suffix(b"\r").unwrap_or(line).len()
    };
    for i in 0..records {
        let (Some(id), Some(seq), Some(plus), Some(qual)) =
            (lines.next(), lines.next(), lines.next(), lines.next())
        else {
            return false;
        };
        if !id.starts_with(b"@")
            || plus != b"+\n"
            || bases(seq) != bases(qual)
            || !(qual.ends_with(b"\n") || last && i + 1 == records)
        {
            return false;
        }
    }
    lines.next().is_none()
}

impl<'a, W: Write, F: FnMut(SalvageRange) -> io::Result<()>> Scanner<'a, W, F> {
    fn new(start: u64, out: &'a mut W, range: F, report: SalvageReport) -> Self {
        Self {
            out,
            range,
            report,
            base: start,
            expected: start,
            pending: vec![],
            original: VecDeque::new(),
            resync_limit: u64::MAX,
            found_totals: false,
            counted: 0,
            plain_bytes: 0,
            last: None,
        }
    }

    // Return whether this stripe can vouch for totals bytes that overlap it.
    // On any local failure discard partially restored data and scan the source.
    fn load_stripe<R: Read + Seek>(
        &mut self,
        input: &mut R,
        stripe: &mut Stripe,
        layout: Option<&Locator>,
        index: u64,
        size: usize,
    ) -> Result<bool, FqFoldError> {
        let offset = index * STRIPE_BYTES as u64;
        let raw = |input: &mut R, stripe: &mut Stripe| -> Result<bool, FqFoldError> {
            input.seek(SeekFrom::Start(offset))?;
            input.read_exact(&mut stripe.data[..size])?;
            Ok(false)
        };
        let Some(loc) = layout else {
            return raw(input, stripe);
        };
        let damage = match stripe.read(input, loc, index) {
            Ok(damage) => damage,
            Err(FqFoldError::Corrupted(_)) => {
                self.report.unusable_tables += 1;
                return raw(input, stripe);
            }
            Err(err) => return Err(err),
        };
        match damage.damaged_table {
            Some(MetadataCopy::Primary) => self.report.primary_tables_damaged += 1,
            Some(MetadataCopy::Redundant) => self.report.redundant_tables_damaged += 1,
            None => {}
        }
        self.report.damaged_parity_slices += damage.parity_slices.len() as u64;
        if !damage.repairable {
            self.report.stripes_over_budget += 1;
            raw(input, stripe)?;
            return Ok(damage.data_slices.iter().all(|&j| {
                offset + ((j + 1) * SLICE_BYTES) as u64 <= loc.protected_len - TOTALS as u64
            }));
        }
        if damage.data_slices.is_empty() {
            return Ok(true);
        }
        if stripe.restore(&damage, loc.parity).is_err() {
            self.report.failed_restores += 1;
            return raw(input, stripe);
        }
        // Compare just repaired slices with their source. Other blocks
        // sharing a slice may have been intact all along.
        for index in damage.data_slices {
            let pos = index * SLICE_BYTES;
            let mut old = vec![0; (size - pos).min(SLICE_BYTES)];
            if !read_slice(input, offset, index, &mut old)? {
                old.clear();
            }
            self.original.push_back((offset + pos as u64, old));
        }
        Ok(true)
    }

    fn mark(
        &mut self,
        end: u64,
        status: &'static str,
        reason: &'static str,
        blocks: u64,
    ) -> io::Result<()> {
        if let Some(prev) = self
            .last
            .as_mut()
            .filter(|p| p.status == status && p.reason == reason)
        {
            prev.end = end;
            prev.blocks += blocks;
        } else {
            if let Some(prev) = self.last.take() {
                (self.range)(prev)?;
            }
            self.last = Some(SalvageRange {
                start: self.expected,
                end,
                status,
                reason,
                blocks,
            });
        }
        self.expected = end;
        Ok(())
    }

    fn gap(&mut self, end: u64) -> io::Result<()> {
        if end > self.expected {
            self.report.gaps += 1;
            let reason = if end > self.resync_limit {
                "ambiguous_ecc_tail"
            } else {
                "missing_or_invalid_header"
            };
            self.mark(end, "skipped", reason, 0)?;
        }
        Ok(())
    }

    fn corrected(&self, end: u64, bytes: &[u8]) -> bool {
        self.original
            .iter()
            .take_while(|(pos, _)| *pos < end)
            .any(|(pos, old)| {
                let first = self.expected.max(*pos);
                let stop = end.min(*pos + SLICE_BYTES as u64);
                first < stop
                    && (old.is_empty()
                        || old[(first - pos) as usize..(stop - pos) as usize]
                            != bytes
                                [(first - self.expected) as usize..(stop - self.expected) as usize])
            })
    }

    fn valid_records(
        &self,
        plain: &[u8],
        records: u32,
        after: &[u8],
        eof: bool,
        located: bool,
    ) -> bool {
        let last = (eof && after.len() <= TOTALS)
            || (!located
                && self.report.locators == "unusable"
                && matching_totals(
                    after,
                    self.counted + u64::from(records),
                    self.plain_bytes + plain.len() as u64,
                    self.report.recovered_records + u64::from(records),
                ));
        valid_fastq(plain, records, last)
    }

    fn process(&mut self, eof: bool, located: bool) -> io::Result<()> {
        let stop = if eof && located {
            self.pending.len().saturating_sub(TOTALS)
        } else {
            self.pending.len()
        };
        let mut i = 0;
        while stop - i >= PREFIX {
            let bytes = &self.pending[i..stop];
            let Some((records, size, container_size)) = prefix(bytes) else {
                // Parity may contain a verbatim data block. When the tail is
                // unlocated, stop at matching totals on a real boundary.
                if !located
                    && self.report.locators == "unusable"
                    && self.base + i as u64 == self.expected
                    && matching_totals(
                        bytes,
                        self.counted,
                        self.plain_bytes,
                        self.report.recovered_records,
                    )
                {
                    self.pending.truncate(i + TOTALS);
                    self.found_totals = true;
                    break;
                }
                // Keep enough overlap for a header and a split magic at the
                // stripe boundary. A zero count in a damaged header is not EOF.
                let advance = next_header(&bytes[1..]).map_or_else(
                    || {
                        if eof {
                            bytes.len()
                        } else {
                            bytes.len().saturating_sub(PREFIX + 3)
                        }
                    },
                    |pos| pos + 1,
                );
                if advance == 0 {
                    break;
                }
                i += advance;
                continue;
            };
            let start = self.base + i as u64;
            if start > self.expected && start >= self.resync_limit {
                i = stop;
                break;
            }
            if bytes.len() < size + TOTALS && !eof {
                break;
            }
            self.gap(start)?;
            let bytes = &self.pending[i..stop];
            let frame = &bytes[PREFIX..size.min(bytes.len())];
            let mut used = size.min(bytes.len());
            let (status, reason) = if bytes.len() < size
                || !frame.starts_with(FRAME)
                || zstd::zstd_safe::find_frame_compressed_size(frame) != Ok(frame.len())
            {
                // Even a CRC-valid false prefix must not hide a later block.
                let search_end = bytes.len().min(used + PREFIX + 3);
                if let Some(next) = next_header(&bytes[1..search_end]) {
                    used = used.min(next + 1);
                }
                self.report.irrecoverable_blocks += 1;
                (
                    "skipped",
                    if bytes.len() < size {
                        "truncated_frame"
                    } else {
                        "invalid_frame"
                    },
                )
            } else if frame[4] & 4 == 0 {
                self.report.unverifiable_blocks += 1;
                ("skipped", "missing_content_checksum")
            } else {
                let block = CompressedBlock {
                    records,
                    container_size,
                    compressed: frame.to_vec(),
                };
                match decode_block(block) {
                    Err(_) => {
                        self.report.irrecoverable_blocks += 1;
                        ("skipped", "checksum_or_decode_failure")
                    }
                    Ok(plain)
                        if !self.valid_records(&plain, records, &bytes[size..], eof, located) =>
                    {
                        self.report.irrecoverable_blocks += 1;
                        ("skipped", "invalid_fastq")
                    }
                    Ok(plain) => {
                        self.out.write_all(&plain)?;
                        self.plain_bytes += plain.len() as u64;
                        self.report.recovered_records += u64::from(records);
                        if self.corrected(start + size as u64, bytes) {
                            self.report.ecc_recovered_blocks += 1;
                            ("recovered", "ecc")
                        } else {
                            self.report.intact_blocks += 1;
                            ("recovered", "intact")
                        }
                    }
                }
            };
            self.counted += u64::from(records);
            self.mark(start + used as u64, status, reason, 1)?;
            i += used;
        }
        self.pending.drain(..i);
        self.base += i as u64;
        while self
            .original
            .front()
            .is_some_and(|(pos, _)| pos + SLICE_BYTES as u64 <= self.base)
        {
            self.original.pop_front();
        }
        Ok(())
    }

    fn finish(mut self, footer_verified: bool) -> Result<SalvageReport, FqFoldError> {
        let tail = self.pending.len();
        if tail >= TOTALS {
            let mut footer = &self.pending[tail - TOTALS..];
            if crate::read_u32(&mut footer)? == 0 {
                let records = crate::read_u64(&mut footer)?;
                let plain = crate::read_u64(&mut footer)?;
                self.gap(self.base + (tail - TOTALS) as u64)?;
                let all_headers = self.report.gaps == 0 && records == self.counted;
                let agrees = plain >= self.plain_bytes
                    && (records != self.report.recovered_records || plain == self.plain_bytes);
                if (footer_verified || all_headers)
                    && records >= self.report.recovered_records
                    && agrees
                {
                    self.report.original_records = Some(records);
                    self.report.footer = if footer_verified {
                        "verified"
                    } else {
                        "consistent"
                    };
                }
            }
        }
        // Residual bytes at a block boundary may be an incomplete footer.
        // Don't invent an extra skipped block for them.
        self.gap(self.base)?;
        if let Some(prev) = self.last {
            (self.range)(prev)?;
        }
        self.out.flush()?;
        Ok(self.report)
    }
}
