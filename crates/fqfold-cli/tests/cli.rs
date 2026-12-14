use std::fs;
use std::io::Read;
use std::path::Path;
use std::process::{Command, Output};

use fqfold::{fastq_input_reader, open_fastq_input};

const FASTQ: &[u8] = b"@read1\nACGT\n+\nIIII\n";

fn invoke(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_fqfold"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn run(dir: &Path, args: &[&str]) {
    let output = invoke(dir, args);
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn reports_cargo_package_version() {
    let dir = tempfile::tempdir().unwrap();
    let output = invoke(dir.path(), &["--version"]);
    assert!(output.status.success(), "{:?}", output);
    assert_eq!(
        String::from_utf8(output.stdout).unwrap(),
        concat!("fqfold ", env!("CARGO_PKG_VERSION"), "\n")
    );
}

#[test]
fn cli_excludes_the_development_test_command() {
    let dir = tempfile::tempdir().unwrap();
    let help = invoke(dir.path(), &["--help"]);
    assert!(help.status.success());
    assert!(
        !String::from_utf8(help.stdout)
            .unwrap()
            .lines()
            .any(|line| line.split_whitespace().next() == Some("test"))
    );
    let command = invoke(dir.path(), &["test", "--help"]);
    assert_eq!(command.status.code(), Some(2));
}

#[test]
fn packs_to_ff_and_unpacks_to_gzip() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("reads.fq"), FASTQ).unwrap();

    run(path, &["pack", "reads.fq"]);
    let archive = fs::read(path.join("reads.fq.ff")).unwrap();
    assert_eq!(
        i32::from_le_bytes(archive[16..20].try_into().unwrap()),
        6,
        "FF header should record the default zstd level"
    );
    run(path, &["unpack", "reads.fq.ff", "reads.fq.gz"]);

    let mut fastq = Vec::new();
    open_fastq_input(&path.join("reads.fq.gz"))
        .unwrap()
        .read_to_end(&mut fastq)
        .unwrap();
    assert_eq!(fastq, FASTQ);

    fs::remove_file(path.join("reads.fq")).unwrap();
    run(path, &["unpack", "reads.fq.ff"]);
    assert_eq!(fs::read(path.join("reads.fq")).unwrap(), FASTQ);
}

const SLICE_BYTES: usize = 64 * 1024;
const STRIPE_BYTES: usize = 64 * SLICE_BYTES;
const LOCATOR_BYTES: usize = 28;

fn protected_len(archive: &[u8]) -> usize {
    let locator = &archive[archive.len() - LOCATOR_BYTES..];
    u64::from_le_bytes(locator[8..16].try_into().unwrap()) as usize
}

#[test]
fn audits_and_repairs_damaged_stripes_without_touching_source() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let mut fastq = Vec::new();
    let mut random = 123456789_u64;
    for _ in 0..6500 {
        fastq.extend_from_slice(b"@read\n");
        fastq.extend_from_slice(&[b'A'; 1024]);
        fastq.extend_from_slice(b"\n+\n");
        for _ in 0..1024 {
            random ^= random << 13;
            random ^= random >> 7;
            random ^= random << 17;
            fastq.push(b'!' + (random % 94) as u8);
        }
        fastq.push(b'\n');
    }
    fs::write(path.join("reads.fq"), &fastq).unwrap();
    run(
        path,
        &["pack", "--level", "1", "--ecc", "reads.fq", "good.ff"],
    );
    run(path, &["audit", "good.ff"]);

    let original = fs::read(path.join("good.ff")).unwrap();
    let protected_len = protected_len(&original);
    assert!(protected_len > STRIPE_BYTES + SLICE_BYTES);
    let mut damaged = original.clone();
    damaged[0] ^= 1; // Header and data slice 0.
    damaged[SLICE_BYTES..2 * SLICE_BYTES].fill(0);
    damaged[STRIPE_BYTES + 99] ^= 1;
    let table_bytes = 67 * 4;
    let second_stripe_parity =
        protected_len + LOCATOR_BYTES + (2 * table_bytes + 2 * SLICE_BYTES) + table_bytes;
    damaged[second_stripe_parity + 99] ^= 1;
    fs::write(path.join("bad.ff"), &damaged).unwrap();

    let unpack = invoke(path, &["unpack", "bad.ff", "invalid.fq"]);
    assert!(!unpack.status.success());
    assert!(!path.join("invalid.fq").exists());
    assert!(String::from_utf8_lossy(&unpack.stderr).contains("fqfold audit"));
    let audit = invoke(path, &["audit", "bad.ff"]);
    assert!(!audit.status.success());
    let report = String::from_utf8(audit.stdout).unwrap();
    assert!(report.contains("stripe 0: data slices [0, 1]"), "{report}");
    assert!(
        report.contains("stripe 1: data slices [0], parity slices [0]"),
        "{report}"
    );
    assert!(report.contains("2 damaged stripes"), "{report}");

    run(path, &["repair", "bad.ff", "-o", "fixed.ff"]);
    assert_eq!(fs::read(path.join("bad.ff")).unwrap(), damaged);
    assert_eq!(fs::read(path.join("fixed.ff")).unwrap(), original);
    run(path, &["audit", "fixed.ff"]);
    run(path, &["unpack", "fixed.ff", "restored.fq.gz"]);
    let mut restored = Vec::new();
    open_fastq_input(&path.join("restored.fq.gz"))
        .unwrap()
        .read_to_end(&mut restored)
        .unwrap();
    assert_eq!(restored, fastq);

    damaged[2 * SLICE_BYTES + 99] ^= 1;
    fs::write(path.join("bad.ff"), &damaged).unwrap();
    let failure = invoke(path, &["repair", "bad.ff", "-o", "unrecoverable.ff"]);
    assert!(!failure.status.success());
    assert!(String::from_utf8_lossy(&failure.stderr).contains("exceeds parity budget"));
    assert!(!path.join("unrecoverable.ff").exists());
    assert_eq!(fs::read(path.join("bad.ff")).unwrap(), damaged);
}

#[test]
fn audits_and_repairs_ecc_metadata_with_one_parity_slice() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let input = b"@read1\r\nACGT\r\n+ optional name\r\nIIII\r\n";
    let restored = b"@read1\r\nACGT\r\n+\nIIII\r\n";
    fs::write(path.join("reads.fq"), input).unwrap();
    run(path, &["pack", "--ecc-parity", "1", "reads.fq", "good.ff"]);
    let original = fs::read(path.join("good.ff")).unwrap();
    let primary_locator = original.len() - LOCATOR_BYTES;
    let redundant_locator = protected_len(&original);
    let primary_table = redundant_locator + LOCATOR_BYTES;
    let parity = primary_table + 66 * 4;
    let redundant_table = parity + SLICE_BYTES;
    assert_eq!(primary_locator, redundant_table + 66 * 4);

    for (ranges, messages) in [
        (
            vec![(primary_locator, original.len())],
            vec!["primary ECC locator damaged"],
        ),
        (
            vec![(redundant_locator, primary_table)],
            vec!["redundant ECC locator damaged"],
        ),
        (
            vec![(primary_table, parity)],
            vec!["primary ECC checksum table damaged"],
        ),
        (
            vec![(redundant_table, primary_locator)],
            vec!["redundant ECC checksum table damaged"],
        ),
        (
            vec![
                (0, 12),
                (primary_table, parity),
                (primary_locator, original.len()),
            ],
            vec![
                "data slices [0]",
                "primary ECC locator damaged",
                "primary ECC checksum table damaged",
            ],
        ),
        (
            vec![(redundant_locator - 16, parity)],
            vec![
                "data slices [0]",
                "redundant ECC locator damaged",
                "primary ECC checksum table damaged",
            ],
        ),
        (
            vec![(original.len() - SLICE_BYTES, original.len())],
            vec![
                "parity slices [0]",
                "primary ECC locator damaged",
                "redundant ECC checksum table damaged",
            ],
        ),
    ] {
        let mut damaged = original.clone();
        for (start, end) in ranges {
            for byte in &mut damaged[start..end] {
                *byte ^= 0xff;
            }
        }
        fs::write(path.join("bad.ff"), &damaged).unwrap();
        let audit = invoke(path, &["audit", "bad.ff"]);
        assert!(!audit.status.success());
        let report = String::from_utf8(audit.stdout).unwrap();
        for message in messages {
            assert!(report.contains(message), "{message}: {report}");
        }
        let unpack = invoke(path, &["unpack", "bad.ff", "invalid.fq"]);
        assert!(!unpack.status.success());
        assert!(!path.join("invalid.fq").exists());
        run(path, &["repair", "bad.ff", "-o", "fixed.ff"]);
        assert_eq!(fs::read(path.join("fixed.ff")).unwrap(), original);
        assert_eq!(fs::read(path.join("bad.ff")).unwrap(), damaged);
        run(path, &["audit", "fixed.ff"]);
        run(path, &["unpack", "fixed.ff", "restored.fq"]);
        assert_eq!(fs::read(path.join("restored.fq")).unwrap(), restored);
        fs::remove_file(path.join("fixed.ff")).unwrap();
        fs::remove_file(path.join("restored.fq")).unwrap();
    }

    for (offsets, message) in [
        ([primary_locator, redundant_locator], "both ECC locators"),
        ([primary_table, redundant_table], "both ECC checksum tables"),
    ] {
        let mut damaged = original.clone();
        for offset in offsets {
            damaged[offset] ^= 1;
        }
        fs::write(path.join("bad.ff"), &damaged).unwrap();
        for args in [
            &["audit", "bad.ff"][..],
            &["repair", "bad.ff", "-o", "unrecoverable.ff"][..],
        ] {
            let result = invoke(path, args);
            assert!(!result.status.success());
            let error = String::from_utf8_lossy(&result.stderr);
            assert!(error.contains(message), "{error}");
        }
        assert!(!path.join("unrecoverable.ff").exists());
        assert_eq!(fs::read(path.join("bad.ff")).unwrap(), damaged);
    }
}

#[test]
fn audits_unpacks_and_repairs_a_published_ff_v2_archive() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    // FQFold 1.0.0 packed this record with --ecc-parity 1.
    let fixture = include_bytes!("fixtures/ff-v2-ecc.ff.gz");
    let mut original = Vec::new();
    fastq_input_reader(fixture.as_slice(), true)
        .unwrap()
        .read_to_end(&mut original)
        .unwrap();
    assert_eq!(&original[8..12], &2_u32.to_le_bytes());
    fs::write(path.join("legacy.ff"), &original).unwrap();
    run(path, &["audit", "legacy.ff"]);
    run(path, &["unpack", "legacy.ff", "restored.fq"]);
    assert_eq!(
        fs::read(path.join("restored.fq")).unwrap(),
        b"@legacy\r\nACGT\r\n+\nIIII\r\n"
    );

    let mut damaged = original.clone();
    damaged[0] ^= 1;
    fs::write(path.join("legacy-damaged.ff"), &damaged).unwrap();
    let output = invoke(path, &["salvage", "legacy-damaged.ff", "-o", "-"]);
    assert!(output.status.success(), "{output:?}");
    assert_eq!(output.stdout, b"@legacy\r\nACGT\r\n+\nIIII\r\n");
    run(path, &["repair", "legacy-damaged.ff", "-o", "fixed.ff"]);
    assert_eq!(fs::read(path.join("fixed.ff")).unwrap(), original);
}

#[test]
fn ecc_flags_and_repair_destination_rules() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("reads.fq"), FASTQ).unwrap();
    run(
        path,
        &["pack", "--ecc", "--ecc-parity", "0", "reads.fq", "no.ff"],
    );
    let audit = invoke(path, &["audit", "no.ff"]);
    assert!(audit.status.success());
    assert!(String::from_utf8_lossy(&audit.stdout).contains("no ECC"));
    let repair = invoke(path, &["repair", "no.ff", "-o", "new.ff"]);
    assert!(!repair.status.success());
    assert!(String::from_utf8_lossy(&repair.stderr).contains("no ECC"));
    assert!(!path.join("new.ff").exists());

    let invalid = invoke(
        path,
        &["pack", "--ecc-parity", "17", "reads.fq", "invalid.ff"],
    );
    assert!(!invalid.status.success());
    assert!(!path.join("invalid.ff").exists());
    run(path, &["pack", "--ecc-parity", "1", "reads.fq", "one.ff"]);
    let original = fs::read(path.join("one.ff")).unwrap();
    assert_eq!(u32::from_le_bytes(original[32..36].try_into().unwrap()), 1);
    fs::hard_link(path.join("one.ff"), path.join("alias.ff")).unwrap();
    for destination in ["one.ff", "./one.ff", "alias.ff", "reads.fq", "-"] {
        let result = invoke(path, &["repair", "one.ff", "-o", destination]);
        assert!(!result.status.success(), "{destination}");
    }
    assert_eq!(fs::read(path.join("one.ff")).unwrap(), original);
    assert_eq!(fs::read(path.join("reads.fq")).unwrap(), FASTQ);
    let mut corrupted = original;
    // Damage a compressed block while leaving the header readable.
    corrupted[60] ^= 1;
    fs::write(path.join("one.ff"), &corrupted).unwrap();
    let unpack = invoke(path, &["unpack", "one.ff", "invalid.fq"]);
    assert!(!unpack.status.success());
    assert!(String::from_utf8_lossy(&unpack.stderr).contains("fqfold repair"));
    run(path, &["repair", "one.ff", "-o", "new.ff"]);
    run(path, &["unpack", "new.ff", "restored.fq"]);
    assert_eq!(fs::read(path.join("restored.fq")).unwrap(), FASTQ);
}

#[test]
fn preserves_existing_destinations() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("reads.fq"), FASTQ).unwrap();
    run(path, &["pack", "reads.fq"]);
    fs::write(path.join("existing"), b"keep this file").unwrap();

    for (command, input) in [("pack", "reads.fq"), ("unpack", "reads.fq.ff")] {
        let output = invoke(path, &[command, input, "existing"]);
        assert_eq!(output.status.code(), Some(1), "{command}");
        assert_eq!(fs::read(path.join("existing")).unwrap(), b"keep this file");
    }
}

#[test]
fn rejects_force_option() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("reads.fq"), FASTQ).unwrap();
    run(path, &["pack", "reads.fq"]);

    for (command, input) in [("pack", "reads.fq"), ("unpack", "reads.fq.ff")] {
        let output = invoke(path, &[command, "--force", input]);
        assert_eq!(output.status.code(), Some(2), "{command}");
    }
}

#[test]
fn salvage_skips_damage_and_resumes_with_repeated_names() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let records = [
        "@x\nA\n+\n!\n",
        "@x\nC\n+\n#\n",
        "@x\nA\n+\n!\n",
        "@x\nG\n+\n$\n",
    ];
    fs::write(path.join("reads.fq"), records.concat()).unwrap();
    run(
        path,
        &["pack", "--block-records", "1", "reads.fq", "plain.ff"],
    );
    let bytes = fs::read(path.join("plain.ff")).unwrap();
    let mut offsets = vec![24usize];
    for _ in 0..4 {
        let i = *offsets.last().unwrap();
        offsets
            .push(i + 24 + u64::from_le_bytes(bytes[i + 4..i + 12].try_into().unwrap()) as usize);
    }
    for (index, offset) in [offsets[1], offsets[2] - 1].into_iter().enumerate() {
        let mut bad = bytes.clone();
        bad[offset] ^= 1; // zero record sentinel, then a broken content checksum
        fs::write(path.join("bad.ff"), &bad).unwrap();
        let name = format!("recovered{index}.fq");
        let report = format!("report{index}.json");
        let output = invoke(
            path,
            &["salvage", "bad.ff", "-o", &name, "--report", &report],
        );
        assert_eq!(output.status.code(), Some(3), "{output:?}");
        assert_eq!(
            fs::read_to_string(path.join(name)).unwrap(),
            [records[0], records[2], records[3]].concat()
        );
        assert_eq!(fs::read(path.join("bad.ff")).unwrap(), bad);
        let json = fs::read_to_string(path.join(report)).unwrap();
        assert!(json.contains("\"recovered_records\":3"), "{json}");
        assert!(
            json.contains(if index == 0 {
                "\"lost_records\":null"
            } else {
                "\"lost_records\":1"
            }),
            "{json}"
        );
    }
    fs::write(path.join("cut.ff"), &bytes[..offsets[3] + 28]).unwrap();
    let output = invoke(path, &["salvage", "cut.ff", "-o", "-"]);
    assert_eq!(output.status.code(), Some(3));
    assert_eq!(output.stdout, records[..3].concat().as_bytes());
    assert!(String::from_utf8_lossy(&output.stderr).contains("lost_records=unknown"));
    run(path, &["salvage", "plain.ff", "-o", "new.fq"]);
    for args in [
        vec!["salvage", "plain.ff", "-o", "plain.ff"],
        vec!["salvage", "plain.ff", "-o", "new.fq"],
        vec!["salvage", "plain.ff", "-o", "-", "--report", "plain.ff"],
    ] {
        assert_eq!(invoke(path, &args).status.code(), Some(1));
    }
    assert_eq!(fs::read(path.join("plain.ff")).unwrap(), bytes);
}

#[test]
fn salvage_uses_local_ecc_and_independent_frame_checks() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("reads.fq"), FASTQ).unwrap();
    run(path, &["pack", "--ecc", "reads.fq", "good.ff"]);
    let archive = fs::read(path.join("good.ff")).unwrap();
    let end = protected_len(&archive);
    let last = archive.len() - 28;
    let table = end + 28;
    for (changes, cut, recovered) in [
        (vec![60], 0, 1),
        (vec![60], 1, 1),
        (vec![end, last, 60], 0, 1),
        (vec![table, last - 1], 0, 0),
        (vec![end, last], 0, 0),
        (vec![end - 20], 0, 0),
        (vec![], 0, 0),
    ] {
        let mut bad = archive[..archive.len() - cut].to_vec();
        for pos in changes {
            bad[pos] ^= 1;
        }
        fs::write(path.join("bad.ff"), &bad).unwrap();
        let output = invoke(path, &["salvage", "bad.ff", "-o", "-"]);
        assert!(output.status.success(), "{output:?}");
        assert_eq!(output.stdout, FASTQ);
        assert!(
            String::from_utf8_lossy(&output.stderr)
                .contains(&format!("ecc_recovered_blocks={recovered}")),
            "{output:?}"
        );
    }
    let mut bad = archive.clone();
    for pos in [table, last - 1, end - 21] {
        bad[pos] ^= 1;
    }
    fs::write(path.join("bad.ff"), bad).unwrap();
    let output = invoke(path, &["salvage", "bad.ff", "-o", "failed.fq"]);
    assert_eq!(output.status.code(), Some(1));
    assert!(!path.join("failed.fq").exists());
    assert!(String::from_utf8_lossy(&output.stderr).contains("irrecoverable_blocks=1"));
}

#[test]
fn salvage_reports_unrecognized_input_and_incomplete_footer() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("empty.ff"), []).unwrap();
    let failure = invoke(
        path,
        &["salvage", "empty.ff", "-o", "-", "--report", "failed.json"],
    );
    assert_eq!(failure.status.code(), Some(1));
    let failed: serde_json::Value =
        serde_json::from_slice(&fs::read(path.join("failed.json")).unwrap()).unwrap();
    assert_eq!(failed["summary"]["status"], "failed");
    assert!(failed["summary"]["original_records"].is_null());
    fs::write(path.join("reads.fq"), FASTQ).unwrap();
    run(path, &["pack", "reads.fq", "good.ff"]);
    let mut archive = fs::read(path.join("good.ff")).unwrap();
    archive.pop();
    fs::write(path.join("cut.ff"), archive).unwrap();
    let output = invoke(
        path,
        &["salvage", "cut.ff", "-o", "-", "--report", "partial.json"],
    );
    assert_eq!(output.status.code(), Some(3));
    assert_eq!(output.stdout, FASTQ);
    let partial: serde_json::Value =
        serde_json::from_slice(&fs::read(path.join("partial.json")).unwrap()).unwrap();
    assert_eq!(partial["summary"]["status"], "partial");
    assert_eq!(partial["summary"]["gaps"], 0);
    assert_eq!(partial["summary"]["footer"], "missing_or_invalid");
    assert!(partial["summary"]["lost_records"].is_null());
}
