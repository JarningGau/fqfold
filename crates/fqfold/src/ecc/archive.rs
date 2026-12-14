use super::*;

mod salvage;
pub use salvage::{SalvageRange, SalvageReport, salvage_archive};

#[derive(Debug, Default, PartialEq, Eq)]
pub enum AuditReport {
    #[default]
    NoEcc,
    Ecc {
        total_stripes: u64,
        damaged_stripes: u64,
        damaged_slices: u64,
        unrecoverable_stripes: u64,
        damaged_locator: Option<MetadataCopy>,
    },
}

/// Locations are zero-based within the stripe. Data and parity have separate indices.
#[derive(Debug, PartialEq, Eq)]
pub struct DamagedStripe {
    pub index: u64,
    pub data_slices: Vec<usize>,
    pub parity_slices: Vec<usize>,
    pub repairable: bool,
    pub damaged_table: Option<MetadataCopy>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MetadataCopy {
    Primary,
    Redundant,
}

impl std::fmt::Display for MetadataCopy {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Primary => "primary",
            Self::Redundant => "redundant",
        })
    }
}

impl DamagedStripe {
    fn count(&self) -> usize {
        self.data_slices.len() + self.parity_slices.len()
    }
}

/// Check an archive without writing to it. ECC archives are checked at the
/// physical slice level. Archives without ECC are decoded to verify integrity.
pub fn audit_archive(
    mut input: impl Read + Seek + Send,
    mut report_damage: impl FnMut(&DamagedStripe),
) -> Result<AuditReport, FqFoldError> {
    let Some((locator, damaged_locator)) = locate(&mut input)? else {
        input.rewind()?;
        let opts = DecompressOptions {
            threads: 1,
            ..DecompressOptions::default()
        };
        decompress_fastq_reader_to_writer_with_options(input, &mut io::sink(), &opts).map_err(
            |error| {
                corrupted(&format!(
                    "archive has no ECC. Integrity check failed: {error}"
                ))
            },
        )?;
        return Ok(AuditReport::NoEcc);
    };

    let mut seal = Seal::default();
    let mut stripe = Stripe::new(locator.parity);
    let mut damaged_stripes = 0;
    let mut damaged_slices = 0;
    let mut unrecoverable_stripes = 0;
    let mut protected_intact = true;
    for index in 0..locator.stripes() {
        let damage = stripe.read(&mut input, &locator, index)?;
        protected_intact &= damage.data_slices.is_empty();
        if protected_intact {
            seal.update(stripe.protected_bytes());
        }
        if damage.count() != 0 || damage.damaged_table.is_some() {
            damaged_stripes += 1;
            damaged_slices += damage.count() as u64;
            unrecoverable_stripes += u64::from(!damage.repairable);
            report_damage(&damage);
        }
    }
    if protected_intact {
        verify_seal(seal, &locator)?;
    }
    Ok(AuditReport::Ecc {
        total_stripes: locator.stripes(),
        damaged_stripes,
        damaged_slices,
        unrecoverable_stripes,
        damaged_locator,
    })
}

/// Repair an ECC archive and publish the result at a previously unused path.
pub fn repair_archive(input_path: &Path, output_path: &Path) -> Result<(), FqFoldError> {
    let mut input = File::open(input_path)?;
    match fs::symlink_metadata(output_path) {
        Ok(_) => {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                "repair requires a new output path",
            )
            .into());
        }
        Err(error) if error.kind() == io::ErrorKind::NotFound => {}
        Err(error) => return Err(error.into()),
    }
    let (locator, _) = locate(&mut input)?.ok_or(FqFoldError::NoEcc)?;
    let parent = output_path
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let mut temporary = tempfile::NamedTempFile::new_in(parent)?;
    repair_to(&mut input, temporary.as_file_mut(), &locator)?;
    temporary.as_file().sync_all()?;
    temporary
        .persist_noclobber(output_path)
        .map_err(|error| error.error)?;
    Ok(())
}

fn locate(
    input: &mut (impl Read + Seek),
) -> Result<Option<(Locator, Option<MetadataCopy>)>, FqFoldError> {
    let len = input.seek(SeekFrom::End(0))?;
    let mut primary = None;
    if let Some(offset) = len.checked_sub(LOCATOR_BYTES as u64) {
        input.seek(SeekFrom::Start(offset))?;
        primary = Locator::read(input)
            .ok()
            .filter(|locator| locator.archive_len() == Some(len));
    }
    let mut redundant = None;
    // Derive the possible offsets from file size even if the header and EOF
    // locator are both damaged. Each parity count has at most one candidate.
    for parity in 1..=MAX_ECC_PARITY {
        let Some(offset) = Locator::redundant_offset(len, parity) else {
            continue;
        };
        input.seek(SeekFrom::Start(offset))?;
        let Ok(locator) = Locator::read(input) else {
            continue;
        };
        if locator.version.redundant_ecc()
            && locator.parity == parity
            && locator.protected_len == offset
            && redundant.replace(locator).is_some()
        {
            return Err(corrupted("multiple valid redundant ECC locators disagree"));
        }
    }
    match (primary, redundant) {
        (Some(primary), Some(redundant)) if primary == redundant => Ok(Some((primary, None))),
        (Some(_), Some(_)) => Err(corrupted("valid ECC locators disagree")),
        (Some(locator), None) => {
            let damage = locator
                .version
                .redundant_ecc()
                .then_some(MetadataCopy::Redundant);
            Ok(Some((locator, damage)))
        }
        (None, Some(locator)) => Ok(Some((locator, Some(MetadataCopy::Primary)))),
        (None, None) => {
            input.rewind()?;
            match read_header(input) {
                Ok(header) if header.parity == 0 => Ok(None),
                Ok(header) if header.version == Version::V2 => {
                    Err(corrupted("FF v2 ECC locator is missing or damaged"))
                }
                Ok(_) => Err(corrupted("both ECC locators are missing or damaged")),
                Err(error) => Err(corrupted(&format!(
                    "no valid ECC locator or FF header: {error}"
                ))),
            }
        }
    }
}

fn verify_seal(seal: Seal, locator: &Locator) -> Result<(), FqFoldError> {
    if seal.locator(locator.version, locator.parity) != *locator {
        return Err(corrupted(
            "ECC checksum mismatch for protected archive bytes",
        ));
    }
    Ok(())
}

fn verify_header(data: &[u8], locator: &Locator) -> Result<(), FqFoldError> {
    let header = read_header(&mut &data[..])?;
    if header.parity != locator.parity || header.version != locator.version {
        return Err(corrupted("ECC locator does not match archive header"));
    }
    Ok(())
}

fn repair_to(
    input: &mut (impl Read + Seek),
    output: &mut (impl Write + Seek),
    locator: &Locator,
) -> Result<(), FqFoldError> {
    let mut seal = Seal::default();
    let mut stripe = Stripe::new(locator.parity);
    for index in 0..locator.stripes() {
        let damage = stripe.read(input, locator, index)?;
        if !damage.repairable {
            return Err(corrupted(&format!(
                "stripe {index} exceeds parity budget ({} damaged slices, {} parity)",
                damage.count(),
                locator.parity
            )));
        }

        stripe.restore(&damage, locator.parity)?;
        if index == 0 {
            verify_header(stripe.protected_bytes(), locator)?;
        }
        seal.update(stripe.protected_bytes());
        output.seek(SeekFrom::Start(index * STRIPE_BYTES as u64))?;
        output.write_all(stripe.protected_bytes())?;
        if index == 0 && locator.version.redundant_ecc() {
            output.seek(SeekFrom::Start(locator.protected_len))?;
            locator.write(output)?;
        }
        output.seek(SeekFrom::Start(locator.stripe_offset(index)))?;
        stripe.table.write(output)?;
        output.write_all(&stripe.parity)?;
        if locator.version.redundant_ecc() {
            stripe.table.write(output)?;
        }
    }
    verify_seal(seal, locator)?;
    locator.write(output)?;
    output.flush()?;
    Ok(())
}

struct Stripe {
    data: Vec<u8>,
    data_len: usize,
    parity: Vec<u8>,
    table: ChecksumTable,
}

impl Stripe {
    fn new(parity: u32) -> Self {
        Self {
            data: vec![0; STRIPE_BYTES],
            data_len: 0,
            parity: vec![0; parity as usize * SLICE_BYTES],
            table: ChecksumTable::new(parity),
        }
    }

    fn protected_bytes(&self) -> &[u8] {
        &self.data[..self.data_len]
    }

    fn read(
        &mut self,
        input: &mut (impl Read + Seek),
        locator: &Locator,
        index: u64,
    ) -> Result<DamagedStripe, FqFoldError> {
        let start = index * STRIPE_BYTES as u64;
        self.data_len = (locator.protected_len - start).min(STRIPE_BYTES as u64) as usize;

        let ecc_start = locator.stripe_offset(index);
        let parity_start = ecc_start + ChecksumTable::stored_size(locator.parity) as u64;
        let (table, damaged_table) = read_tables(
            input,
            locator,
            index,
            ecc_start,
            parity_start + self.parity.len() as u64,
        )?;
        self.table = table;
        let mut bad_parity = Vec::new();
        for (slice_index, slice) in self.parity.chunks_exact_mut(SLICE_BYTES).enumerate() {
            if !read_slice(input, parity_start, slice_index, slice)?
                || !self.table.matches(DATA_SLICES + slice_index, slice)
            {
                bad_parity.push(slice_index);
            }
        }

        self.data[self.data_len..].fill(0);
        let mut bad_data = Vec::new();
        for (slice_index, slice) in self.data.chunks_exact_mut(SLICE_BYTES).enumerate() {
            let len = self
                .data_len
                .saturating_sub(slice_index * SLICE_BYTES)
                .min(SLICE_BYTES);
            if len == 0 {
                if !self.table.matches(slice_index, slice) {
                    return Err(corrupted(&format!(
                        "stripe {index} has invalid padding checksums"
                    )));
                }
            } else if !read_slice(input, start, slice_index, &mut slice[..len])?
                || !self.table.matches(slice_index, slice)
            {
                bad_data.push(slice_index);
            }
        }

        if index == 0 && !bad_data.contains(&0) {
            verify_header(self.protected_bytes(), locator)?;
        }
        Ok(DamagedStripe {
            index,
            repairable: bad_data.len() + bad_parity.len() <= locator.parity as usize,
            data_slices: bad_data,
            parity_slices: bad_parity,
            damaged_table,
        })
    }

    fn restore(&mut self, damage: &DamagedStripe, parity: u32) -> Result<(), FqFoldError> {
        if !damage.data_slices.is_empty() {
            let intact_data = self
                .data
                .chunks_exact(SLICE_BYTES)
                .enumerate()
                .filter(|(index, _)| !damage.data_slices.contains(index));
            let intact_parity = self
                .parity
                .chunks_exact(SLICE_BYTES)
                .enumerate()
                .filter(|(index, _)| !damage.parity_slices.contains(index));
            let data =
                reed_solomon_simd::decode(DATA_SLICES, parity as usize, intact_data, intact_parity)
                    .map_err(io::Error::other)?;
            for (index, restored) in data {
                if !self.table.matches(index, &restored) {
                    return Err(corrupted(&format!(
                        "stripe {} recovered data slice {index} failed checksum",
                        damage.index
                    )));
                }
                self.data[index * SLICE_BYTES..][..SLICE_BYTES].copy_from_slice(&restored);
            }
        }
        if !damage.parity_slices.is_empty() {
            let recovery = reed_solomon_simd::encode(
                DATA_SLICES,
                parity as usize,
                self.data.chunks_exact(SLICE_BYTES),
            )
            .map_err(io::Error::other)?;
            for &index in &damage.parity_slices {
                let restored = &recovery[index];
                if !self.table.matches(DATA_SLICES + index, restored) {
                    return Err(corrupted(&format!(
                        "stripe {} recovered parity slice {index} failed checksum",
                        damage.index
                    )));
                }
                self.parity[index * SLICE_BYTES..][..SLICE_BYTES].copy_from_slice(restored);
            }
        }
        Ok(())
    }
}

fn read_tables(
    input: &mut (impl Read + Seek),
    locator: &Locator,
    index: u64,
    primary: u64,
    redundant: u64,
) -> Result<(ChecksumTable, Option<MetadataCopy>), FqFoldError> {
    input.seek(SeekFrom::Start(primary))?;
    let first = ChecksumTable::read(input, locator.parity, index);
    if !locator.version.redundant_ecc() {
        return Ok((first?, None));
    }
    input.seek(SeekFrom::Start(redundant))?;
    let second = ChecksumTable::read(input, locator.parity, index);
    match (first, second) {
        (Ok(first), Ok(second)) if first == second => Ok((first, None)),
        (Ok(_), Ok(_)) => Err(corrupted(&format!(
            "stripe {index} valid ECC checksum tables disagree"
        ))),
        (Ok(first), Err(_)) => Ok((first, Some(MetadataCopy::Redundant))),
        (Err(_), Ok(second)) => Ok((second, Some(MetadataCopy::Primary))),
        (Err(_), Err(_)) => Err(corrupted(&format!(
            "stripe {index} both ECC checksum tables are damaged"
        ))),
    }
}

fn read_slice(
    input: &mut (impl Read + Seek),
    start: u64,
    index: usize,
    bytes: &mut [u8],
) -> io::Result<bool> {
    input.seek(SeekFrom::Start(start + (index * SLICE_BYTES) as u64))?;
    // Reading exactly a slice keeps a bad sector in the next slice from
    // invalidating this one through buffered read-ahead.
    Ok(input.read_exact(bytes).is_ok())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CompressOptions, compress_fastq_reader_to_writer};
    use std::io::Cursor;

    #[test]
    fn valid_metadata_disagreements_fail_closed() {
        let opts = CompressOptions {
            ecc_parity: 1,
            threads: 1,
            ..CompressOptions::default()
        };
        let mut original = Vec::new();
        compress_fastq_reader_to_writer(&b""[..], &mut original, &opts).unwrap();
        let protected = MIN_PROTECTED_BYTES as usize;
        let checksum_start = protected + LOCATOR_BYTES;
        let table_bytes = ChecksumTable::stored_size(opts.ecc_parity);
        let dir = tempfile::tempdir().unwrap();
        let source = dir.path().join("source.ff");
        let repaired = dir.path().join("repaired.ff");

        for (offset, len, field, message) in [
            (protected, LOCATOR_BYTES, 20, "valid ECC locators disagree"),
            (
                checksum_start,
                table_bytes,
                0,
                "valid ECC checksum tables disagree",
            ),
        ] {
            let mut damaged = original.clone();
            let bytes = &mut damaged[offset..offset + len];
            bytes[field] ^= 1;
            let crc = crc32fast::hash(&bytes[..len - 4]);
            bytes[len - 4..].copy_from_slice(&crc.to_le_bytes());
            let audit = audit_archive(Cursor::new(&damaged), |_| {}).unwrap_err();
            assert!(audit.to_string().contains(message), "{audit}");
            fs::write(&source, &damaged).unwrap();
            let failure = repair_archive(&source, &repaired).unwrap_err();
            assert!(failure.to_string().contains(message), "{failure}");
            assert!(!repaired.exists());
        }
    }

    #[test]
    fn redundant_locator_offset_accounts_for_stripe_boundaries() {
        let stripe = STRIPE_BYTES as u64;
        for parity in 1..=MAX_ECC_PARITY {
            for protected_len in [
                MIN_PROTECTED_BYTES,
                stripe - 1,
                stripe,
                stripe + 1,
                100 * stripe,
            ] {
                let locator = Locator {
                    version: Version::V3,
                    protected_len,
                    parity,
                    protected_crc: 0,
                };
                let len = locator.archive_len().unwrap();
                assert_eq!(Locator::redundant_offset(len, parity), Some(protected_len));
                if protected_len == stripe {
                    assert_eq!(Locator::redundant_offset(len + 1, parity), None);
                }
            }
        }
    }
}
