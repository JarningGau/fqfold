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
fn preserves_unusual_fastq_bytes_and_emits_gzip_for_empty_archive() {
    for fastq in [
        b"".as_slice(),
        b"@r1\r\nACGTN\r\n+ r1\r\n!!!!!\r\n@long-r2\nTTTT\n+\n\x00#\xff#".as_slice(),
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
        assert_eq!(restored, fastq);
    }
}

#[test]
fn reads_version_one_archive() {
    // V1 stores totals in its header and has no block content size or footer.
    let lines = [b"@r1\n".as_slice(), b"ACTGN\n", b"+\n", b"!!!!!"];
    let fastq = lines.concat();
    let mut archive = MAGIC.to_vec();
    for field in [LEGACY_VERSION, 1, 9, 0] {
        archive.extend_from_slice(&field.to_le_bytes());
    }
    archive.extend_from_slice(&(fastq.len() as u64).to_le_bytes());
    archive.extend_from_slice(&1_u64.to_le_bytes());

    let mut block = Vec::new();
    for line in lines {
        block.extend_from_slice(&(line.len() as u32).to_le_bytes());
    }
    block.extend_from_slice(&fastq);
    let compressed = zstd::stream::encode_all(block.as_slice(), 9).unwrap();
    archive.extend_from_slice(&1_u32.to_le_bytes());
    archive.extend_from_slice(&(compressed.len() as u64).to_le_bytes());
    archive.extend_from_slice(&compressed);

    let mut restored = Vec::new();
    decompress_fastq_reader_to_writer(archive.as_slice(), &mut restored).unwrap();
    assert_eq!(restored, fastq);
}

#[test]
fn rejects_damaged_or_incomplete_streams() {
    let fastq = b"@r1\nACTG\n+\n!!!!\n";
    let mut archive = Vec::new();
    compress_fastq_reader_to_writer(fastq.as_slice(), &mut archive, &options()).unwrap();

    let mut corrupt = archive.clone();
    // Flip the last byte of the zstd frame checksum, before the V2 footer.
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

struct SingleByte<'a>(&'a [u8]);

impl Read for SingleByte<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let len = buf.len().min(1);
        self.0.read(&mut buf[..len])
    }
}
