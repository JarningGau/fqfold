use std::fs;
use std::io::Read;
use std::path::Path;
use std::process::Command;

use fqfold::open_fastq_input;

const FASTQ: &[u8] = b"@read1\nACGT\n+\nIIII\n";

fn run(dir: &Path, args: &[&str]) {
    let output = Command::new(env!("CARGO_BIN_EXE_fqfold"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap();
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
