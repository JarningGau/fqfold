use std::fs;
use std::io::Read;
use std::path::Path;
use std::process::{Command, Output};

use fqfold::open_fastq_input;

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

#[cfg(not(feature = "dev-test"))]
#[test]
fn default_cli_excludes_the_development_test_command() {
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
        "FF v1 header should record the default zstd level"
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
    let locator = &original[original.len() - 28..];
    let protected_len = u64::from_le_bytes(locator[8..16].try_into().unwrap()) as usize;
    assert!(protected_len > STRIPE_BYTES + SLICE_BYTES);
    let mut damaged = original.clone();
    damaged[0] ^= 1; // Header and data slice 0.
    damaged[SLICE_BYTES..2 * SLICE_BYTES].fill(0);
    damaged[STRIPE_BYTES + 99] ^= 1;
    let second_stripe_parity = protected_len + (67 * 4 + 2 * SLICE_BYTES) + 67 * 4;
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
