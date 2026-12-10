use std::fs;
use std::io::{self, BufWriter, Read, Seek, Write};
use std::path::PathBuf;

use anyhow::{Result, bail};
use clap::Parser;
use fqfold::{
    CompressOptions, compress_fastq_reader_to_writer, decompress_fastq_reader_to_writer,
    open_fastq_input,
};

#[derive(Parser)]
struct Args {
    input: PathBuf,
}

fn main() -> Result<()> {
    let Args { input } = Args::parse();
    let mut archive = tempfile::tempfile()?;
    let mut output = BufWriter::new(&mut archive);
    compress_fastq_reader_to_writer(
        open_fastq_input(&input)?,
        &mut output,
        &CompressOptions::default(),
    )?;
    output.flush()?;
    drop(output);
    let archive_bytes = archive.stream_position()?;
    archive.rewind()?;

    let mut expected = open_fastq_input(&input)?;
    let mut comparison = CompareWriter {
        expected: &mut expected,
        buffer: Vec::new(),
    };
    decompress_fastq_reader_to_writer(archive, &mut comparison)?;
    if expected.read(&mut [0])? != 0 {
        bail!("roundtrip mismatch: decoded FASTQ is shorter than the input");
    }

    let input_bytes = fs::metadata(&input)?.len();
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
