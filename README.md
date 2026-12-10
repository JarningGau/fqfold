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
streams. It packs common sequence and quality patterns before zstd compression
and processes independent blocks in parallel. Compression and decompression both
stream through bounded batches directly to the destination (no full gzip unpack
into `$TMPDIR`).

## Portable binary

Prebuilt static Linux x86_64 binary:

```bash
./dist/fqfold-x86_64-linux -h
```

Rebuild:

```bash
# needs global rust + cargo-zigbuild, and zig on PATH (e.g. from pixi env)
PATH="$HOME/.cargo/bin:$PWD/.pixi/envs/default/bin:$PATH" \
  cargo zigbuild --release --target x86_64-unknown-linux-musl -p fqfold-cli
mkdir -p dist
cp target/x86_64-unknown-linux-musl/release/fqfold dist/fqfold-x86_64-linux
```

## Usage

```bash
cargo build --release
export PATH="$PWD/target/release:$PATH"

fqfold pack reads.fq.gz reads.fq.ff
fqfold unpack reads.fq.ff restored.fq.gz
fqfold unpack reads.fq.ff reads.fq

# With no output path, pack derives reads.fq.ff from reads.fq.gz.
fqfold pack reads.fq.gz
```
