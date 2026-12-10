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

    for (command, input) in [
        ("pack", "reads.fq"),
        ("unpack", "reads.fq.ff"),
        ("test", "reads.fq"),
    ] {
        let output = invoke(path, &[command, "--force", input]);
        assert_eq!(output.status.code(), Some(2), "{command}");
    }
}
