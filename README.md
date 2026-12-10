# FQFold

FQFold is a portable Rust CLI for lossless FASTQ compression. It writes streaming
[FF archives (`.ff`)](docs/FORMAT.md).

The field-splitting approach was inspired by the
[NYX paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13648360/).

## What it does

- `pack` reads plain FASTQ, gzip, or BGZF and writes `.ff`.
- `unpack` writes plain FASTQ or gzip-compressed FASTQ.
- `test` compares the restored FASTQ byte for byte against the decoded input.

Compression splits four-line FASTQ records into ID, sequence, plus, and quality
streams. It packs common sequence and quality patterns before zstd compression.
With multiple workers, packing and unpacking use bounded queues to process
independent blocks in parallel and write them to the destination in order.
Gzip input is decoded as it is read.

## Static Linux binary

Build a portable static Linux x86_64 binary with Cargo Zigbuild.

```bash
# needs global rust + cargo-zigbuild, and zig on PATH (e.g. from pixi env)
PATH="$HOME/.cargo/bin:$PWD/.pixi/envs/default/bin:$PATH" \
  cargo zigbuild --locked --release --target x86_64-unknown-linux-musl -p fqfold-cli
```

The executable is written to `target/x86_64-unknown-linux-musl/release/fqfold`.

## Usage

```bash
cargo build --locked --release
export PATH="$PWD/target/release:$PATH"

fqfold pack reads.fq.gz reads.fq.ff
fqfold unpack reads.fq.ff restored.fq.gz
fqfold unpack reads.fq.ff reads.fq

# Pipe an archive between commands. Pack detects gzip input from its header.
fqfold pack - - < reads.fq.gz | fqfold unpack --gzip - - > streamed.fq.gz

# Check a round trip against the decoded FASTQ input.
fqfold test reads.fq.gz
```

With no output argument, `fqfold pack reads.fq.gz` derives `reads.fq.ff`.
Use `fqfold unpack reads.fq.ff -` to stream plain FASTQ to a downstream tool.
FQFold refuses to overwrite existing output files when given a file path.

## Benchmark

The CLI defaults to Zstandard level 6 for `pack` and one worker for both
`pack` and `unpack`. Set `--level` or `--threads` to tune archive size and
throughput. See the [benchmark report](docs/BENCHMARK.md) for the measured
trade-offs.

## License

FQFold is distributed under the [MIT License](LICENSE).
