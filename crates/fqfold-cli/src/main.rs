use std::ffi::OsStr;
use std::fs::{self, File};
use std::io::{self, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use clap::{Args, Parser, Subcommand};
use fqfold::{
    AuditReport, CompressOptions, DEFAULT_ECC_PARITY, DEFAULT_GZIP_LEVEL, DecompressOptions,
    FqFoldError, MAX_ECC_PARITY, audit_archive, compress_fastq_reader_to_writer,
    decompress_fastq_reader_to_writer_with_options, fastq_input_reader, is_gzip_path,
    repair_archive, salvage_archive,
};

#[derive(Parser, Debug)]
#[command(
    name = "fqfold",
    version,
    about = "Portable FASTQ compressor preserving read names, bases, and qualities"
)]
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
    /// Pack plain, gzip, or BGZF FASTQ into an .ff archive, omitting the plus lines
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
        /// Target maximum records per block (clamped to 1–256,000)
        #[arg(long, default_value_t = CompressOptions::default().block_records)]
        block_records: u32,
        /// Approximate memory budget in MiB (up to 6,144)
        #[arg(long, default_value_t = CompressOptions::default().max_mem_mb)]
        max_mem_mb: u64,
        /// Add Reed–Solomon redundancy with 2 parity slices per stripe
        #[arg(long)]
        ecc: bool,
        /// Set parity slices per stripe (1–16 enables ECC, 0 disables it)
        #[arg(long, value_parser = clap::value_parser!(u32).range(0..=i64::from(MAX_ECC_PARITY)))]
        ecc_parity: Option<u32>,
    },

    /// Check an FF archive and report damaged ECC metadata and slices
    Audit { input: PathBuf },

    /// Repair an ECC archive into a new file
    Repair {
        input: PathBuf,
        #[arg(short, long)]
        output: PathBuf,
    },

    /// Recover verified FASTQ blocks from a damaged archive, using local ECC when available
    #[command(
        after_help = "Exit codes: 0 complete, 3 partial (output kept), 1 failed, 2 usage error.\nRanges on stderr and in JSON are half-open archive byte offsets."
    )]
    Salvage {
        /// Seekable FF input file
        input: PathBuf,
        /// New plain FASTQ file, or '-' for stdout
        #[arg(short, long)]
        output: PathBuf,
        /// New JSON recovery report file
        #[arg(long)]
        report: Option<PathBuf>,
    },

    /// Unpack an .ff archive and restore each separator as a bare plus line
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
        /// Approximate memory budget in MiB (up to 6,144)
        #[arg(long, default_value_t = DecompressOptions::default().max_mem_mb)]
        max_mem_mb: u64,
    },
}

fn main() -> std::process::ExitCode {
    match run(Cli::parse().command) {
        Ok(code) => code.into(),
        Err(error) => {
            eprintln!("fqfold: {error:#}");
            std::process::ExitCode::FAILURE
        }
    }
}

fn run(command: Command) -> Result<u8> {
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
        }
        Command::Audit { input } => run_audit(&input)?,
        Command::Salvage {
            input,
            output,
            report,
        } => return run_salvage(&input, &output, report.as_deref()),
        Command::Repair { input, output } => {
            if is_stdio(&input) || is_stdio(&output) {
                bail!("repair requires input and output file paths");
            }
            repair_archive(&input, &output)
                .with_context(|| format!("repair {} to {}", input.display(), output.display()))?;
            eprintln!("repaired: {} -> {}", input.display(), output.display());
        }
    }
    Ok(0)
}

fn run_audit(input: &Path) -> Result<()> {
    if is_stdio(input) {
        bail!("audit requires an input file path");
    }
    let file = File::open(input).with_context(|| format!("open {}", input.display()))?;
    let report = audit_archive(file, |damage| {
        if let Some(copy) = damage.damaged_table {
            println!(
                "stripe {}: {copy} ECC checksum table damaged (repairable metadata)",
                damage.index
            );
        }
        if damage.data_slices.is_empty() && damage.parity_slices.is_empty() {
            return;
        }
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
            damaged_locator: None,
            ..
        } => println!("audit ok ({total_stripes} ECC stripes)"),
        AuditReport::Ecc {
            total_stripes,
            damaged_stripes,
            damaged_slices,
            unrecoverable_stripes,
            damaged_locator,
        } => {
            if let Some(copy) = damaged_locator {
                println!("{copy} ECC locator damaged (repairable metadata)");
            }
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

fn run_salvage(input: &Path, output: &Path, report: Option<&Path>) -> Result<u8> {
    if is_stdio(input) || report.is_some_and(is_stdio) {
        bail!("salvage requires file paths for the archive and JSON report");
    }
    let source = File::open(input).with_context(|| format!("open {}", input.display()))?;
    let mut file = if is_stdio(output) {
        None
    } else {
        Some(
            File::create_new(output)
                .with_context(|| format!("create output {}", output.display()))?,
        )
    };
    let mut json = None;
    let result = (|| -> Result<u8> {
        if let Some(path) = report {
            let mut writer = BufWriter::new(
                File::create_new(path)
                    .with_context(|| format!("create report {}", path.display()))?,
            );
            writer.write_all(b"{\"ranges\":[")?;
            json = Some(writer);
        }
        let mut stdout = io::stdout().lock();
        let sink: &mut dyn Write = match &mut file {
            Some(f) => f,
            None => &mut stdout,
        };
        let mut first = true;
        let r = salvage_archive(source, &mut BufWriter::new(sink), |range| {
            eprintln!(
                "{} bytes [{}..{}) blocks={} {}",
                range.status, range.start, range.end, range.blocks, range.reason
            );
            if let Some(writer) = &mut json {
                if !first {
                    writer.write_all(b",")?;
                }
                first = false;
                serde_json::to_writer(
                    writer,
                    &serde_json::json!({
                        "start":range.start, "end":range.end, "blocks":range.blocks,
                        "status":range.status, "reason":range.reason
                    }),
                )?;
            }
            Ok(())
        })?;
        let summary = serde_json::json!({
            "status":r.status(), "total_blocks":r.total_blocks(), "intact_blocks":r.intact_blocks,
            "ecc_recovered_blocks":r.ecc_recovered_blocks, "irrecoverable_blocks":r.irrecoverable_blocks,
            "unverifiable_blocks":r.unverifiable_blocks, "gaps":r.gaps,
            "recovered_records":r.recovered_records, "original_records":r.original_records,
            "lost_records":r.lost_records(), "header":r.header, "locators":r.locators,
            "footer":r.footer, "protected_crc":r.protected_crc,
            "primary_tables_damaged":r.primary_tables_damaged, "redundant_tables_damaged":r.redundant_tables_damaged,
            "unusable_tables":r.unusable_tables,"stripes_over_budget":r.stripes_over_budget,
            "failed_restores":r.failed_restores, "damaged_parity_slices":r.damaged_parity_slices
        });
        eprintln!("salvage {}", r.status());
        for (name, value) in summary.as_object().unwrap() {
            if name != "status" {
                eprintln!(
                    "  {name}={}",
                    if value.is_null() {
                        "unknown".into()
                    } else {
                        value.to_string()
                    }
                );
            }
        }
        if let Some(writer) = &mut json {
            writeln!(writer, "],\"summary\":{summary}}}")?;
            writer.flush()?;
        }
        Ok(if r.complete() {
            0
        } else if r.recovered_records == 0 {
            1
        } else {
            3
        })
    })();
    if let (Err(_), Some(path), Some(writer)) = (&result, report, json) {
        remove_incomplete_output(path, writer.into_parts().0);
    }
    if let Some(f) = file.filter(|_| !matches!(result, Ok(0 | 3))) {
        remove_incomplete_output(output, f);
    }
    result
}
