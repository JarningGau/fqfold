use std::ffi::OsStr;
use std::fs::{self, File, OpenOptions};
use std::io::{self, BufWriter, Read, Seek, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use clap::{Args, Parser, Subcommand};
use nyx::{
    CompressOptions, DEFAULT_GZIP_LEVEL, DecompressOptions, compress_fastq_reader_to_writer,
    decompress_fastq_reader_to_writer, decompress_fastq_reader_to_writer_with_options,
    fastq_input_reader, is_gzip_path, open_fastq_input,
};

#[derive(Parser, Debug)]
#[command(name = "nyx", about = "Portable lossless FASTQ compressor")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Args, Debug)]
struct Paths {
    /// Input file, or - for stdin
    input: PathBuf,
    /// Output file, or - for stdout (default: derived from the input)
    output: Option<PathBuf>,
    #[arg(short, long)]
    force: bool,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Compress plain or gzipped FASTQ into a .nyxfq archive
    Compress {
        #[command(flatten)]
        paths: Paths,
        #[arg(long, default_value_t = CompressOptions::default().threads)]
        threads: usize,
        #[arg(long, default_value_t = CompressOptions::default().zstd_level)]
        level: i32,
        #[arg(long, default_value_t = CompressOptions::default().block_records)]
        block_records: u32,
        #[arg(long, default_value_t = CompressOptions::default().max_mem_mb)]
        max_mem_mb: u64,
    },

    /// Decompress a .nyxfq archive to FASTQ or FASTQ.GZ
    Decompress {
        #[command(flatten)]
        paths: Paths,
        /// Output gzip, also selected by a .gz output extension
        #[arg(short, long)]
        gzip: bool,
        /// Gzip compression level (0–9, default 5), implies --gzip
        #[arg(long, value_parser = clap::value_parser!(u32).range(0..=9))]
        gzip_level: Option<u32>,
        #[arg(long, default_value_t = DecompressOptions::default().threads)]
        threads: usize,
        #[arg(long, default_value_t = DecompressOptions::default().max_mem_mb)]
        max_mem_mb: u64,
    },

    /// Compress, decompress and byte-compare against the original FASTQ
    Test {
        input: PathBuf,
        #[arg(short, long, hide = true)]
        force: bool,
    },
}

fn main() {
    if let Err(error) = run(Cli::parse().command) {
        eprintln!("nyx: {error:#}");
        std::process::exit(1);
    }
}

fn run(command: Command) -> Result<()> {
    match command {
        Command::Compress {
            paths,
            threads,
            level,
            block_records,
            max_mem_mb,
        } => {
            let output = paths.destination(default_compressed_output);
            let opts = CompressOptions {
                zstd_level: level,
                block_records,
                threads,
                max_mem_mb,
            };
            paths.transcode(&output, |input, out| {
                let input = fastq_input_reader(input, is_gzip_path(&paths.input))?;
                compress_fastq_reader_to_writer(input, out, &opts)?;
                Ok(())
            })?;
            if !is_stdio(&paths.input) && !is_stdio(&output) {
                report_compression(
                    "compressed",
                    &paths.input,
                    &output,
                    fs::metadata(&output)?.len(),
                )?;
            }
            Ok(())
        }
        Command::Decompress {
            paths,
            gzip,
            gzip_level,
            threads,
            max_mem_mb,
        } => {
            let gzip = gzip || gzip_level.is_some();
            let output = paths.destination(|input| default_decompressed_output(input, gzip));
            let opts = DecompressOptions {
                threads,
                max_mem_mb,
                gzip_level: (gzip || output.extension() == Some(OsStr::new("gz")))
                    .then_some(gzip_level.unwrap_or(DEFAULT_GZIP_LEVEL)),
            };
            paths.transcode(&output, |input, out| {
                decompress_fastq_reader_to_writer_with_options(input, out, &opts)?;
                Ok(())
            })?;
            if !is_stdio(&output) {
                eprintln!(
                    "decompressed: {} -> {}",
                    paths.input.display(),
                    output.display()
                );
            }
            Ok(())
        }
        Command::Test { input, .. } => run_test(&input),
    }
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

        let (mut file, created) = create_output(output, self.force, input_file.as_ref())?;
        let result = transcode(input, &mut BufWriter::with_capacity(256 * 1024, &mut file));
        if result.is_err() && created {
            remove_incomplete_output(output, file);
        }
        result
    }
}

fn create_output(path: &Path, force: bool, input: Option<&File>) -> Result<(File, bool)> {
    let result = OpenOptions::new().write(true).create_new(true).open(path);
    match result {
        Err(err) if err.kind() == io::ErrorKind::AlreadyExists && force => {
            let output = OpenOptions::new()
                .write(true)
                .open(path)
                .with_context(|| format!("open output {}", path.display()))?;
            let source = match input {
                Some(input) => same_file::Handle::from_file(input.try_clone()?)?,
                None => same_file::Handle::stdin()?,
            };
            let target = same_file::Handle::from_file(output.try_clone()?)?;
            if source == target {
                bail!(
                    "input and output refer to the same file: {}",
                    path.display()
                );
            }
            if output.metadata()?.is_file() {
                output.set_len(0)?;
            }
            Ok((output, false))
        }
        Err(err) => Err(err).with_context(|| format!("create output {}", path.display())),
        Ok(file) => Ok((file, true)),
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

fn default_compressed_output(input: &Path) -> PathBuf {
    let base = if is_gzip_path(input) {
        input.file_stem()
    } else {
        input.file_name()
    };
    let mut name = base.unwrap_or(OsStr::new("input")).to_os_string();
    name.push(".nyxfq");
    input.with_file_name(name)
}

fn default_decompressed_output(input: &Path, gzip: bool) -> PathBuf {
    let mut name = if input.extension() == Some(OsStr::new("nyxfq")) {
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
        "{label}: {} -> {}\n  input_bytes={input_bytes}, archive_bytes={archive_bytes}, nyx/input={ratio:.4}",
        input.display(),
        output.display(),
    );
    Ok(())
}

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
        "test ok: byte-exact roundtrip\n  input_bytes={input_bytes}, archive_bytes={archive_bytes}, nyx/input={ratio:.4}"
    );
    Ok(())
}

struct CompareWriter<'a> {
    expected: &'a mut dyn Read,
    buffer: Vec<u8>,
}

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
