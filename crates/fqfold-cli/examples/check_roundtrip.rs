use std::fs;
use std::io::{self, BufRead, BufReader, BufWriter, Seek, Write};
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

    let mut comparison = CompareWriter {
        expected: BufReader::new(open_fastq_input(&input)?),
        line: Vec::new(),
        matched: 0,
        line_index: 0,
    };
    decompress_fastq_reader_to_writer(archive, &mut comparison)?;
    if comparison.matched != comparison.line.len() || !comparison.expected.fill_buf()?.is_empty() {
        bail!("roundtrip mismatch: decoded FASTQ is shorter than expected");
    }

    let input_bytes = fs::metadata(&input)?.len();
    let ratio = if input_bytes == 0 {
        0.0
    } else {
        archive_bytes as f64 / input_bytes as f64
    };
    println!(
        "test ok: exact read names, sequences, and quality scores\n  input_bytes={input_bytes}, archive_bytes={archive_bytes}, archive/input={ratio:.4}"
    );
    Ok(())
}

struct CompareWriter<R> {
    expected: R,
    line: Vec<u8>,
    matched: usize,
    line_index: usize,
}

impl<R: BufRead> Write for CompareWriter<R> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let mut remaining = bytes;
        while !remaining.is_empty() {
            if self.matched == self.line.len() {
                self.line.clear();
                if self.line_index == 2 {
                    if self.expected.skip_until(b'\n')? != 0 {
                        self.line.extend_from_slice(b"+\n");
                    }
                } else {
                    self.expected.read_until(b'\n', &mut self.line)?;
                }
                self.line_index = (self.line_index + 1) % 4;
                self.matched = 0;
            }
            let len = remaining.len().min(self.line.len() - self.matched);
            if len == 0 || remaining[..len] != self.line[self.matched..self.matched + len] {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "roundtrip mismatch",
                ));
            }
            self.matched += len;
            remaining = &remaining[len..];
        }
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
