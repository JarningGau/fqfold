use std::fs;
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};

use clap::{Parser, Subcommand};

use nyx::{copy_fastq_input_to_writer, compress_fastq_path, decompress_fastq_path, CompressOptions};

#[derive(Parser, Debug)]
#[command(name = "nyx")]
#[command(about = "NYX portable FASTQ compressor (self-use, lossless)", long_about = None)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Compress a FASTQ/FASTQ.GZ into a .nyxfq archive
    Compress {
        input: PathBuf,
        /// Output archive path (default: derived from input)
        output: Option<PathBuf>,
        #[arg(long, default_value_t = num_cpus::get())]
        threads: usize,
        #[arg(long, default_value_t = 19)]
        level: i32,
        #[arg(long, default_value_t = 50_000)]
        block_records: u32,
        #[arg(long, default_value_t = 2048)]
        max_mem_mb: u64,
        #[arg(short, long, default_value_t = false)]
        force: bool,
    },

    /// Decompress a .nyxfq archive into plain FASTQ
    Decompress {
        input: PathBuf,
        output: Option<PathBuf>,
        #[arg(short, long, default_value_t = false)]
        force: bool,
    },

    /// Compress + decompress + byte-compare (to gzip-decoded input if input ends with .gz)
    Test {
        input: PathBuf,
        #[arg(short, long, default_value_t = false)]
        force: bool,
    },
}

fn main() {
    let cli = Cli::parse();
    let res = match cli.command {
        Command::Compress {
            input,
            output,
            threads,
            level,
            block_records,
            max_mem_mb,
            force,
        } => run_compress(&input, output.as_deref(), threads, level, block_records, max_mem_mb, force),

        Command::Decompress {
            input,
            output,
            force,
        } => run_decompress(&input, output.as_deref(), force),

        Command::Test { input, .. } => run_test(&input),
    };

    if let Err(e) = res {
        eprintln!("nyx: {e}");
        std::process::exit(1);
    }
}

fn default_compressed_output(input: &Path) -> PathBuf {
    let name = input
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("input");
    if let Some(stripped) = name.strip_suffix(".gz") {
        input.with_file_name(format!("{stripped}.nyxfq"))
    } else {
        input.with_file_name(format!("{name}.nyxfq"))
    }
}

fn default_decompressed_output(input_archive: &Path) -> PathBuf {
    let name = input_archive
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("output");
    if let Some(stripped) = name.strip_suffix(".nyxfq") {
        input_archive.with_file_name(stripped)
    } else {
        input_archive.with_file_name(format!("{name}.out.fq"))
    }
}

fn run_compress(
    input: &Path,
    output: Option<&Path>,
    threads: usize,
    level: i32,
    block_records: u32,
    max_mem_mb: u64,
    force: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    let out_path = output.map(|p| p.to_path_buf()).unwrap_or_else(|| default_compressed_output(input));

    if out_path.exists() && !force {
        return Err(format!("output exists: {}", out_path.display()).into());
    }
    if force {
        let _ = fs::remove_file(&out_path);
    }

    let opts = CompressOptions {
        zstd_level: level,
        block_records,
        threads,
        max_mem_mb,
    };
    compress_fastq_path(input, &out_path, &opts)?;

    let in_bytes = fs::metadata(input)?.len();
    let out_bytes = fs::metadata(&out_path)?.len();
    let ratio = if in_bytes == 0 { 0.0 } else { out_bytes as f64 / in_bytes as f64 };
    println!(
        "compressed: {} -> {}\n  gz_bytes={}, nyx_bytes={}, nyx/gz={:.4}",
        input.display(),
        out_path.display(),
        in_bytes,
        out_bytes,
        ratio
    );
    Ok(())
}

fn run_decompress(
    input_archive: &Path,
    output: Option<&Path>,
    force: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    let out_path = output.map(|p| p.to_path_buf()).unwrap_or_else(|| default_decompressed_output(input_archive));

    if out_path.exists() && !force {
        return Err(format!("output exists: {}", out_path.display()).into());
    }
    if force {
        let _ = fs::remove_file(&out_path);
    }

    decompress_fastq_path(input_archive, &out_path)?;
    println!("decompressed: {} -> {}", input_archive.display(), out_path.display());
    Ok(())
}

fn run_test(input: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let tmp_dir = tempfile::TempDir::new()?;

    let archive_path = tmp_dir.path().join("sample.nyxfq");
    let out_fastq_path = tmp_dir.path().join("restored.fq");
    let expected_fastq_path = tmp_dir.path().join("expected.fq");

    // Expected FASTQ bytes are: if input is .gz, gunzip to plain FASTQ; else raw input bytes.
    {
        let mut f = fs::File::create(&expected_fastq_path)?;
        copy_fastq_input_to_writer(input, &mut f)?;
        f.flush()?;
    }

    let opts = CompressOptions {
        zstd_level: 19,
        block_records: 50_000,
        threads: num_cpus::get(),
        max_mem_mb: 2048,
    };
    compress_fastq_path(input, &archive_path, &opts)?;
    decompress_fastq_path(&archive_path, &out_fastq_path)?;

    if !files_equal(&expected_fastq_path, &out_fastq_path)? {
        return Err("roundtrip mismatch (byte compare failed)".into());
    }

    let in_bytes = fs::metadata(input)?.len();
    let nyx_bytes = fs::metadata(&archive_path)?.len();
    let ratio = if in_bytes == 0 { 0.0 } else { nyx_bytes as f64 / in_bytes as f64 };

    println!(
        "test ok: roundtrip matched\n  input_bytes={}, archive_bytes={}, nyx/gz={:.4}",
        in_bytes, nyx_bytes, ratio
    );
    Ok(())
}

fn files_equal(a: &Path, b: &Path) -> Result<bool, io::Error> {
    let meta_a = fs::metadata(a)?;
    let meta_b = fs::metadata(b)?;
    if meta_a.len() != meta_b.len() {
        return Ok(false);
    }

    let mut fa = fs::File::open(a)?;
    let mut fb = fs::File::open(b)?;
    let mut ba = vec![0u8; 8 * 1024 * 1024];
    let mut bb = vec![0u8; 8 * 1024 * 1024];
    loop {
        let na = fa.read(&mut ba)?;
        let nb = fb.read(&mut bb)?;
        if na != nb {
            return Ok(false);
        }
        if na == 0 {
            break;
        }
        if &ba[..na] != &bb[..nb] {
            return Ok(false);
        }
    }
    Ok(true)
}
