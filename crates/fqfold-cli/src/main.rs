use std::ffi::OsStr;
use std::fs::{self, File};
#[cfg(feature = "dev-test")]
use std::io::Seek;
use std::io::{self, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use clap::{Args, Parser, Subcommand};
use fqfold::{
    AuditReport, CompressOptions, DEFAULT_ECC_PARITY, DEFAULT_GZIP_LEVEL, DecompressOptions,
    FqFoldError, MAX_ECC_PARITY, audit_archive, compress_fastq_reader_to_writer,
    decompress_fastq_reader_to_writer_with_options, fastq_input_reader, is_gzip_path,
    repair_archive,
};
#[cfg(feature = "dev-test")]
use fqfold::{decompress_fastq_reader_to_writer, open_fastq_input};

#[derive(Parser, Debug)]
#[command(name = "fqfold", version, about = "Portable lossless FASTQ compressor")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Args, Debug)]
struct Paths {
    /// Input file, or '-' to read from stdin
    input: PathBuf,
    /// New output file, or '-' to write to stdout
    output: Option<PathBuf>,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Pack plain, gzip, or BGZF FASTQ into an .ff archive
    #[command(
        after_help = "If OUTPUT is omitted, append .ff to INPUT after removing a .gz or .bgz suffix.\nWhen INPUT is '-', OUTPUT defaults to stdout."
    )]
    Pack {
        #[command(flatten)]
        paths: Paths,
        /// Requested worker threads (at least 1, up to 64 as memory allows)
        #[arg(long, default_value_t = 1)]
        threads: usize,
        /// Zstd level (1–22, 0 for level 3, -131072 to -1 for fast mode, e.g. --level=-1)
        #[arg(long, next_line_help = true, default_value_t = CompressOptions::default().zstd_level)]
        level: i32,
        /// Maximum FASTQ records per block (0 uses 1)
        #[arg(long, default_value_t = CompressOptions::default().block_records)]
        block_records: u32,
        /// Approximate memory budget in MiB
        #[arg(long, default_value_t = CompressOptions::default().max_mem_mb)]
        max_mem_mb: u64,
        /// Add Reed–Solomon redundancy with 2 parity slices per stripe
        #[arg(long)]
        ecc: bool,
        /// Set parity slices per stripe (1–16 enables ECC, 0 disables it)
        #[arg(long, value_parser = clap::value_parser!(u32).range(0..=i64::from(MAX_ECC_PARITY)))]
        ecc_parity: Option<u32>,
    },

    /// Check an FF archive and report damaged ECC stripes and slices
    Audit { input: PathBuf },

    /// Repair an ECC archive into a new file
    Repair {
        input: PathBuf,
        #[arg(short, long)]
        output: PathBuf,
    },

    /// Unpack an .ff archive to plain or gzipped FASTQ
    #[command(
        after_help = "If OUTPUT is omitted, remove the .ff suffix from INPUT or append .out.fq if\nthere is no .ff suffix. Append .gz if --gzip or --gzip-level is set.\nWhen INPUT is '-', OUTPUT defaults to stdout."
    )]
    Unpack {
        #[command(flatten)]
        paths: Paths,
        /// Write gzip instead of plain FASTQ (automatic for .gz output paths)
        #[arg(short, long)]
        gzip: bool,
        /// Gzip level (0–9, default 5). Setting this enables gzip output
        #[arg(long, value_parser = clap::value_parser!(u32).range(0..=9))]
        gzip_level: Option<u32>,
        /// Requested worker threads (at least 1, up to 64 as memory allows)
        #[arg(long, default_value_t = 1)]
        threads: usize,
        /// Approximate memory budget in MiB
        #[arg(long, default_value_t = DecompressOptions::default().max_mem_mb)]
        max_mem_mb: u64,
    },

    /// Compress, decompress and byte-compare against the original FASTQ
    #[cfg(feature = "dev-test")]
    Test { input: PathBuf },
}

fn main() {
    if let Err(error) = run(Cli::parse().command) {
        eprintln!("fqfold: {error:#}");
        std::process::exit(1);
    }
}

fn run(command: Command) -> Result<()> {
    match command {
        Command::Pack {
            paths,
            threads,
            level,
            block_records,
            max_mem_mb,
            ecc,
            ecc_parity,
        } => {
            let output = paths.destination(default_packed_output);
            let opts = CompressOptions {
                zstd_level: level,
                block_records,
                threads,
                max_mem_mb,
                ecc_parity: ecc_parity.unwrap_or(if ecc { DEFAULT_ECC_PARITY } else { 0 }),
            };
            paths.transcode(&output, |input, out| {
                let input = fastq_input_reader(input, is_gzip_path(&paths.input))?;
                compress_fastq_reader_to_writer(input, out, &opts)?;
                Ok(())
            })?;
            if !is_stdio(&paths.input) && !is_stdio(&output) {
                report_compression(
                    "packed",
                    &paths.input,
                    &output,
                    fs::metadata(&output)?.len(),
                )?;
            }
            Ok(())
        }
        Command::Unpack {
            paths,
            gzip,
            gzip_level,
            threads,
            max_mem_mb,
        } => {
            let gzip = gzip || gzip_level.is_some();
            let output = paths.destination(|input| default_unpacked_output(input, gzip));
            let opts = DecompressOptions {
                threads,
                max_mem_mb,
                gzip_level: (gzip || output.extension() == Some(OsStr::new("gz")))
                    .then_some(gzip_level.unwrap_or(DEFAULT_GZIP_LEVEL)),
            };
            paths.transcode(&output, |input, out| {
                decompress_fastq_reader_to_writer_with_options(input, out, &opts).map_err(
                    |error| match error {
                        FqFoldError::UnsupportedFormat | FqFoldError::Corrupted(_) => {
                            anyhow::anyhow!(error).context(
                                "cannot unpack FF archive. For damage, use `fqfold audit` and `fqfold repair`",
                            )
                        }
                        error => error.into(),
                    },
                )
            })?;
            if !is_stdio(&output) {
                eprintln!(
                    "unpacked: {} -> {}",
                    paths.input.display(),
                    output.display()
                );
            }
            Ok(())
        }
        Command::Audit { input } => run_audit(&input),
        Command::Repair { input, output } => {
            if is_stdio(&input) || is_stdio(&output) {
                bail!("repair requires input and output file paths");
            }
            repair_archive(&input, &output)
                .with_context(|| format!("repair {} to {}", input.display(), output.display()))?;
            eprintln!("repaired: {} -> {}", input.display(), output.display());
            Ok(())
        }
        #[cfg(feature = "dev-test")]
        Command::Test { input } => run_test(&input),
    }
}

fn run_audit(input: &Path) -> Result<()> {
    if is_stdio(input) {
        bail!("audit requires an input file path");
    }
    let file = File::open(input).with_context(|| format!("open {}", input.display()))?;
    let report = audit_archive(file, |damage| {
        let status = if damage.repairable {
            "repairable"
        } else {
            "exceeds parity budget"
        };
        println!(
            "stripe {}: data slices {:?}, parity slices {:?} ({status})",
            damage.index, damage.data_slices, damage.parity_slices
        );
    })?;
    match report {
        AuditReport::NoEcc => println!("audit ok (no ECC)"),
        AuditReport::Ecc {
            total_stripes,
            damaged_stripes: 0,
            ..
        } => println!("audit ok ({total_stripes} ECC stripes)"),
        AuditReport::Ecc {
            total_stripes,
            damaged_stripes,
            damaged_slices,
            unrecoverable_stripes,
        } => {
            println!(
                "{damaged_stripes} damaged stripes out of {total_stripes}, {damaged_slices} damaged slices, {unrecoverable_stripes} stripes over parity budget"
            );
            bail!("audit found archive damage");
        }
    }
    Ok(())
}

impl Paths {
    fn destination(&self, derive: impl FnOnce(&Path) -> PathBuf) -> PathBuf {
        match &self.output {
            Some(output) => output.clone(),
            None if is_stdio(&self.input) => PathBuf::from("-"),
            None => derive(&self.input),
        }
    }

    fn transcode(
        &self,
        output: &Path,
        transcode: impl FnOnce(&mut (dyn Read + Send), &mut BufWriter<&mut dyn Write>) -> Result<()>,
    ) -> Result<()> {
        let input_file = if is_stdio(&self.input) {
            None
        } else {
            Some(
                File::open(&self.input)
                    .with_context(|| format!("open {}", self.input.display()))?,
            )
        };
        let mut stdin = io::stdin();
        let mut file_reader = input_file.as_ref();
        let input: &mut (dyn Read + Send) = match &mut file_reader {
            Some(file) => file,
            None => &mut stdin,
        };
        if is_stdio(output) {
            let mut stdout = io::stdout().lock();
            return transcode(
                input,
                &mut BufWriter::with_capacity(256 * 1024, &mut stdout),
            );
        }

        let mut file = File::create_new(output)
            .with_context(|| format!("create output {}", output.display()))?;
        let result = transcode(input, &mut BufWriter::with_capacity(256 * 1024, &mut file));
        if result.is_err() {
            remove_incomplete_output(output, file);
        }
        result
    }
}

fn remove_incomplete_output(path: &Path, file: File) {
    let created = same_file::Handle::from_file(file);
    let current = same_file::Handle::from_path(path);
    if matches!((created, current), (Ok(created), Ok(current)) if created == current) {
        let _ = fs::remove_file(path);
    }
}

fn is_stdio(path: &Path) -> bool {
    path == Path::new("-")
}

fn default_packed_output(input: &Path) -> PathBuf {
    let base = if is_gzip_path(input) {
        input.file_stem()
    } else {
        input.file_name()
    };
    let mut name = base.unwrap_or(OsStr::new("input")).to_os_string();
    name.push(".ff");
    input.with_file_name(name)
}

fn default_unpacked_output(input: &Path, gzip: bool) -> PathBuf {
    let mut name = if input.extension() == Some(OsStr::new("ff")) {
        input
            .file_stem()
            .unwrap_or(OsStr::new("output"))
            .to_os_string()
    } else {
        let mut name = input
            .file_name()
            .unwrap_or(OsStr::new("output"))
            .to_os_string();
        name.push(".out.fq");
        name
    };
    if gzip {
        name.push(".gz");
    }
    input.with_file_name(name)
}

fn report_compression(label: &str, input: &Path, output: &Path, archive_bytes: u64) -> Result<()> {
    let input_bytes = fs::metadata(input)?.len();
    let ratio = if input_bytes == 0 {
        0.0
    } else {
        archive_bytes as f64 / input_bytes as f64
    };
    eprintln!(
        "{label}: {} -> {}\n  input_bytes={input_bytes}, archive_bytes={archive_bytes}, archive/input={ratio:.4}",
        input.display(),
        output.display(),
    );
    Ok(())
}

#[cfg(feature = "dev-test")]
fn run_test(input: &Path) -> Result<()> {
    let mut archive = tempfile::tempfile()?;
    compress_fastq_reader_to_writer(
        open_fastq_input(input)?,
        &mut BufWriter::new(&mut archive),
        &CompressOptions::default(),
    )?;
    let archive_bytes = archive.stream_position()?;
    archive.rewind()?;

    let mut expected = open_fastq_input(input)?;
    let mut comparison = CompareWriter {
        expected: &mut expected,
        buffer: Vec::new(),
    };
    decompress_fastq_reader_to_writer(archive, &mut comparison)?;
    if expected.read(&mut [0])? != 0 {
        bail!("roundtrip mismatch: decoded FASTQ is shorter than the input");
    }

    let input_bytes = fs::metadata(input)?.len();
    let ratio = if input_bytes == 0 {
        0.0
    } else {
        archive_bytes as f64 / input_bytes as f64
    };
    println!(
        "test ok: byte-exact roundtrip\n  input_bytes={input_bytes}, archive_bytes={archive_bytes}, archive/input={ratio:.4}"
    );
    Ok(())
}

#[cfg(feature = "dev-test")]
struct CompareWriter<'a> {
    expected: &'a mut dyn Read,
    buffer: Vec<u8>,
}

#[cfg(feature = "dev-test")]
impl Write for CompareWriter<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.buffer.resize(bytes.len(), 0);
        self.expected.read_exact(&mut self.buffer)?;
        if bytes != self.buffer {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "roundtrip mismatch",
            ));
        }
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
