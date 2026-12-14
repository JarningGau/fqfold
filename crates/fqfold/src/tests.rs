use super::*;

fn options() -> CompressOptions {
    CompressOptions {
        zstd_level: 3,
        block_records: 40,
        threads: 4,
        ..CompressOptions::default()
    }
}

#[test]
fn gzip_members_and_streaming_archive_roundtrip() {
    let mut fastq = Vec::new();
    for index in 0..95 {
        writeln!(fastq, "@read{index:03} sample").unwrap();
        fastq.extend_from_slice(&[b'A'; 150]);
        fastq.extend_from_slice(b"CGTNcT");
        fastq.extend_from_slice(&[b'T'; 150]);
        fastq.extend_from_slice(b"\n+\n");
        fastq.extend_from_slice(&[b'I'; 297]);
        fastq.extend_from_slice(b"II##!!!II\n");
    }
    // A member boundary inside a FASTQ line, as can happen with bgzip input.
    let (left, right) = fastq.split_at(333);
    let mut gzip = gzip_member(left, 1).unwrap();
    gzip.extend_from_slice(&gzip_member(right, 1).unwrap());

    let source = fastq_input_reader(SingleByte(&gzip), false).unwrap();
    let mut archive = Vec::new();
    compress_fastq_reader_to_writer(source, &mut archive, &options()).unwrap();

    let mut output = Vec::new();
    let opts = DecompressOptions {
        threads: 3,
        gzip_level: Some(1),
        ..DecompressOptions::default()
    };
    decompress_fastq_reader_to_writer_with_options(archive.as_slice(), &mut output, &opts).unwrap();
    let mut restored = Vec::new();
    fastq_input_reader(output.as_slice(), false)
        .unwrap()
        .read_to_end(&mut restored)
        .unwrap();
    assert_eq!(restored, fastq);
}

#[test]
fn preserves_core_fastq_bytes_and_emits_gzip_for_empty_archive() {
    let input = b"@r1\r\nACGTN\r\n+ r1\r\n!!!!!\r\n@long-r2\nTTTT\n+\n\x00#\xff#";
    let expected = b"@r1\r\nACGTN\r\n+\n!!!!!\r\n@long-r2\nTTTT\n+\n\x00#\xff#";
    for (fastq, expected) in [
        (b"".as_slice(), b"".as_slice()),
        (input.as_slice(), expected.as_slice()),
    ] {
        let mut archive = Vec::new();
        compress_fastq_reader_to_writer(fastq, &mut archive, &options()).unwrap();

        let mut output = Vec::new();
        let opts = DecompressOptions {
            threads: 2,
            gzip_level: Some(1),
            ..DecompressOptions::default()
        };
        decompress_fastq_reader_to_writer_with_options(archive.as_slice(), &mut output, &opts)
            .unwrap();
        assert_eq!(&output[..2], &[0x1f, 0x8b]);
        let mut restored = Vec::new();
        fastq_input_reader(output.as_slice(), true)
            .unwrap()
            .read_to_end(&mut restored)
            .unwrap();
        assert_eq!(restored, expected);
    }
}

#[test]
fn writes_ff_version_three_and_rejects_unknown_headers() {
    let fastq = b"@r1\nACTGN\n+\n!!!!!";
    let mut archive = Vec::new();
    compress_fastq_reader_to_writer(fastq.as_slice(), &mut archive, &options()).unwrap();
    assert_eq!(&archive[..12], b"FQFOLD\0\0\x03\0\0\0");

    let mut old_magic = archive.clone();
    old_magic[..8].copy_from_slice(b"NYXFQ1\0\0");
    let mut obsolete_version = archive.clone();
    obsolete_version[8..12].copy_from_slice(&1_u32.to_le_bytes());
    let mut unknown_version = archive;
    unknown_version[8..12].copy_from_slice(&4_u32.to_le_bytes());
    for input in [old_magic, obsolete_version, unknown_version] {
        assert!(matches!(
            decompress_fastq_reader_to_writer(input.as_slice(), &mut Vec::new()),
            Err(FqFoldError::UnsupportedFormat)
        ));
    }
}

#[test]
fn empty_ecc_archive_roundtrips_through_non_seekable_streams() {
    let opts = CompressOptions {
        ecc_parity: 16,
        ..options()
    };
    let mut archive = Vec::new();
    compress_fastq_reader_to_writer(SingleByte(b""), &mut archive, &opts).unwrap();
    assert_eq!(&archive[..12], b"FQFOLD\0\0\x03\0\0\0");
    assert_eq!(&archive[56..64], b"FFECC2\0\0");
    assert_eq!(&archive[archive.len() - 28..][..8], b"FFECC2\0\0");
    let mut fastq = Vec::new();
    decompress_fastq_reader_to_writer(SingleByte(&archive), &mut fastq).unwrap();
    assert!(fastq.is_empty());
    archive.pop();
    assert!(decompress_fastq_reader_to_writer(SingleByte(&archive), &mut fastq).is_err());
}

#[test]
fn rejects_a_damaged_block_size_before_reading_the_payload() {
    let opts = CompressOptions {
        ecc_parity: 2,
        ..options()
    };
    let mut archive = Vec::new();
    compress_fastq_reader_to_writer(&b"@r1\nACTG\n+\n!!!!\n"[..], &mut archive, &opts).unwrap();
    // Change the high bit of compressed_size and provide just the block header.
    archive[ECC_HEADER_BYTES + 11] ^= 0x80;
    archive.truncate(ECC_HEADER_BYTES + 24);
    let error = decompress_fastq_reader_to_writer(SingleByte(&archive), &mut Vec::new())
        .unwrap_err()
        .to_string();
    assert!(error.contains("block header CRC"), "{error}");
    assert!(error.contains("fqfold repair"), "{error}");
}

#[test]
fn rejects_damaged_or_incomplete_streams() {
    let fastq = b"@r1\nACTG\n+\n!!!!\n";
    let mut archive = Vec::new();
    compress_fastq_reader_to_writer(fastq.as_slice(), &mut archive, &options()).unwrap();

    let mut corrupt = archive.clone();
    // Flip the last byte of the zstd frame checksum, before the archive footer.
    let checksum = corrupt.len() - 21;
    corrupt[checksum] ^= 1;
    let mut trailing = archive.clone();
    trailing.push(0);
    for input in [
        corrupt.as_slice(),
        trailing.as_slice(),
        &archive[..archive.len() - 1],
        &archive[..45],
    ] {
        assert!(decompress_fastq_reader_to_writer(input, &mut Vec::new()).is_err());
    }

    let mut gzip = gzip_member(fastq, 1).unwrap();
    gzip.pop();
    let source = fastq_input_reader(gzip.as_slice(), false).unwrap();
    assert!(compress_fastq_reader_to_writer(source, &mut Vec::new(), &options()).is_err());
    assert!(compress_fastq_reader_to_writer(&fastq[..11], &mut Vec::new(), &options()).is_err());
}

#[test]
fn reference_and_quality_models_preserve_variable_width_reads() {
    for broad_quality in [false, true] {
        let mut input = Vec::new();
        let mut expected = Vec::new();
        // Deterministic non-repetitive template with some non-ACGT bytes.
        let mut random = 17_u32;
        let template: Vec<_> = (0..170)
            .map(|_| {
                random = random.wrapping_mul(1664525).wrapping_add(1013904223);
                b"ACGTNN"[(random >> 16) as usize % 6]
            })
            .collect();
        for i in 0..733 {
            let start = i % 15;
            let width = 112 + i % 16;
            let mut sequence = template[start..start + width].to_vec();
            if i % 2 == 1 {
                sequence.reverse();
                for base in &mut sequence {
                    *base = match *base {
                        b'A' => b'T',
                        b'T' => b'A',
                        b'C' => b'G',
                        b'G' => b'C',
                        other => other,
                    };
                }
            }
            sequence[i % width] = b'g';
            let id = format!("@run1.{} sample:00{} length={width}\n", i + 1, i % 11);
            let quality: Vec<_> = (0..width)
                .map(|pos| {
                    if broad_quality {
                        b'!' + ((i + pos) % 26) as u8
                    } else {
                        b'#' + ((i + pos) % 4) as u8
                    }
                })
                .collect();
            input.extend_from_slice(id.as_bytes());
            input.extend_from_slice(&sequence);
            input.extend_from_slice(b"\n+metadata\n");
            input.extend_from_slice(&quality);
            input.push(b'\n');
            expected.extend_from_slice(id.as_bytes());
            expected.extend_from_slice(&sequence);
            expected.extend_from_slice(b"\n+\n");
            expected.extend_from_slice(&quality);
            expected.push(b'\n');
        }
        let opts = CompressOptions {
            threads: 1,
            ..CompressOptions::default()
        };
        let mut archive = Vec::new();
        compress_fastq_reader_to_writer(input.as_slice(), &mut archive, &opts).unwrap();
        let mut reader = ArchiveReader::new(archive.as_slice()).unwrap();
        let block = reader.next_block().unwrap().unwrap();
        let payload =
            zstd::bulk::decompress(&block.compressed, block.container_size as usize).unwrap();
        let flags = read_u32(&mut payload.as_slice()).unwrap();
        assert_eq!(flags, REFERENCED_SEQUENCES | NUMERIC_IDS | MODELED_QUALITY);
        assert_eq!(decode_block(block).unwrap(), expected);
    }
}

#[test]
fn rejects_oversized_fastq_records() {
    let prefix = b"@read\n".as_slice();
    let long = io::repeat(b'A').take(MAX_RECORD_BYTES as u64);
    let input = prefix.chain(long);
    let mut output = Vec::new();
    let error = compress_fastq_reader_to_writer(input, &mut output, &options()).unwrap_err();
    assert!(matches!(error, FqFoldError::InvalidFastq(_)));
    assert!(error.to_string().contains("exceeds 16 MiB"));
}

struct SingleByte<'a>(&'a [u8]);

impl Read for SingleByte<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let len = buf.len().min(1);
        self.0.read(&mut buf[..len])
    }
}
