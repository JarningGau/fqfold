use super::*;

#[derive(Debug, Default, PartialEq, Eq)]
pub enum AuditReport {
    #[default]
    NoEcc,
    Ecc {
        total_stripes: u64,
        damaged_stripes: u64,
        damaged_slices: u64,
        unrecoverable_stripes: u64,
    },
}

/// Locations are zero-based within the stripe. Data and parity have separate indices.
#[derive(Debug, PartialEq, Eq)]
pub struct DamagedStripe {
    pub index: u64,
    pub data_slices: Vec<usize>,
    pub parity_slices: Vec<usize>,
    pub repairable: bool,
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
    let Some(locator) = locate(&mut input)? else {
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
    for index in 0..locator.stripes() {
        let damage = stripe.read(&mut input, &locator, index)?;
        if damage.count() == 0 {
            seal.update(stripe.protected_bytes());
        } else {
            damaged_stripes += 1;
            damaged_slices += damage.count() as u64;
            unrecoverable_stripes += u64::from(!damage.repairable);
            report_damage(&damage);
        }
    }
    if damaged_stripes == 0 {
        verify_seal(seal, &locator)?;
    }
    Ok(AuditReport::Ecc {
        total_stripes: locator.stripes(),
        damaged_stripes,
        damaged_slices,
        unrecoverable_stripes,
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
    let locator = locate(&mut input)?.ok_or(FqFoldError::NoEcc)?;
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

fn locate(input: &mut (impl Read + Seek)) -> Result<Option<Locator>, FqFoldError> {
    let len = input.seek(SeekFrom::End(0))?;
    let locator = if len >= LOCATOR_BYTES as u64 {
        input.seek(SeekFrom::End(-(LOCATOR_BYTES as i64)))?;
        Locator::read(input).and_then(|locator| {
            if locator.archive_len() != Some(len) {
                return Err(corrupted("ECC locator does not match archive size"));
            }
            Ok(locator)
        })
    } else {
        Err(corrupted("missing ECC locator"))
    };
    match locator {
        Ok(locator) => Ok(Some(locator)),
        Err(error) => {
            input.rewind()?;
            let (parity, _) = read_header(input)?;
            if parity == 0 { Ok(None) } else { Err(error) }
        }
    }
}

fn verify_seal(seal: Seal, locator: &Locator) -> Result<(), FqFoldError> {
    if seal.locator(locator.parity) != *locator {
        return Err(corrupted(
            "ECC checksum mismatch for protected archive bytes",
        ));
    }
    Ok(())
}

fn verify_header(data: &[u8], locator: &Locator) -> Result<(), FqFoldError> {
    let (parity, _) = read_header(&mut &data[..])?;
    if parity != locator.parity {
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
        output.seek(SeekFrom::Start(locator.ecc_offset(index)))?;
        stripe.table.write(output)?;
        output.write_all(&stripe.parity)?;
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

        let ecc_start = locator.ecc_offset(index);
        input.seek(SeekFrom::Start(ecc_start))?;
        self.table = ChecksumTable::read(input, locator.parity, index)?;
        let parity_start = ecc_start + self.table.len as u64 + 4;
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
