# FQFold

FQFold is a portable Rust CLI for lossless FASTQ compression. It writes streaming
[FF archives (`.ff`)](docs/FORMAT.md).

The field-splitting approach was inspired by the
[NYX paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13648360/).

## What it does

- `pack` reads plain FASTQ, gzip, or BGZF and writes `.ff`.
- `unpack` writes plain FASTQ or gzip-compressed FASTQ.
- `test` compares the restored FASTQ byte for byte against the decoded input.
- `audit` checks archive integrity and locates damaged ECC slices.
- `repair` uses ECC to restore a damaged archive to a new file.

Compression splits four-line FASTQ records into ID, sequence, plus, and quality
streams. It packs common sequence and quality patterns before zstd compression.
With multiple workers, packing and unpacking use bounded queues to process
independent blocks in parallel and write them to the destination in order.
Gzip input is decoded as it is read.

## Static Linux binary

Build and publish a portable static Linux x86_64 binary with Cargo Zigbuild.

```bash
# needs global rust + cargo-zigbuild, and zig on PATH (e.g. from pixi env)
PATH="$HOME/.cargo/bin:$PWD/.pixi/envs/default/bin:$PATH" \
  bash scripts/publish-dist.sh
```

The script publishes `dist/fqfold-v<VERSION>-x86_64-linux`, using the Cargo
workspace version reported by `fqfold --version`. For version `0.1.0`, run
`./dist/fqfold-v0.1.0-x86_64-linux --version` to verify the published binary.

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

### Cold backups with ECC

```bash
fqfold pack --ecc reads.fq.gz reads.ff
fqfold audit reads.ff

# If the audit reports repairable damage:
fqfold repair reads.ff -o reads.fixed.ff
fqfold unpack reads.fixed.ff restored.fq.gz
```

ECC is off by default. `--ecc` adds about 3.13% to large archives and covers
two damaged 64 KiB slices per stripe. Use `--ecc-parity 1` through
`--ecc-parity 16` to choose a different budget, or `--ecc-parity 0` to
disable ECC. Small archives can see higher relative overhead. ECC packing
uses temporary disk space approximately equal to the ECC region. Set
`TMPDIR` to a location with sufficient space if needed.

`audit` exits with a nonzero status on damage. For a healthy archive packed
without ECC, it verifies decoding and reports `no ECC`. Repair requires an
ECC archive and a new output path, and leaves the source untouched. ECC
covers localized corruption. Keep a second copy for whole-disk loss.

These commands use FF v2. Existing FF v1 files require an FF v1 build to
decode them before they can be repacked.

### Recommended options

The CLI defaults to `--level 6` for `pack`, `--threads 1` for both `pack` and
`unpack`, and `--max-mem-mb 1024`. Based on the [benchmark results](docs/BENCHMARK.md):

```bash
# Multi-core pack: best size/speed balance (9.3% smaller than level 3, +11% time)
fqfold pack --threads 8 --level 9 reads.fq.gz reads.fq.ff

# Fast pack from gzip input (2 workers reach near-peak speedup at level 3)
fqfold pack --threads 2 --level 3 reads.fq.gz reads.fq.ff

# Archival pack: smaller archive at higher CPU cost (level 15 or 19)
fqfold pack --threads 8 --level 15 reads.fq.gz reads.fq.ff

# Fast unpack to plain FASTQ (most gains come by 8 workers)
fqfold unpack --threads 8 reads.fq.ff reads.fq

# Fast unpack to gzip (scales up to 16 workers)
fqfold unpack --threads 16 reads.fq.ff restored.fq.gz
```

- **Single-worker `pack`**: keep the default `--level 6` (8.0% smaller than
  level 3 and 80.5% faster than level 15).
- **Multi-core `pack`**: use `--threads 8 --level 9` for the best balance of
  archive size and speed (54.5% of input gzip with nearly the same pack time as
  level 6, and no restore-time penalty). Use `--threads 2 --level 3` when
  prioritizing speed on `.fq.gz` input, or `--level 15` / `--level 19` for
  long-term archival.
- **Multi-core `unpack`**: use `--threads 8` for plain FASTQ output (4.2×
  speedup; gains flatten past 8–12 workers) and `--threads 8` to `--threads 16`
  for gzip output (6.8×–9.4× speedup).
- **Memory budget (`--max-mem-mb`)**: the default `1024` MiB works well up to
  8–12 workers at levels 1–12. Raise `--max-mem-mb` when using 16+ workers
  (avoids smaller blocks) or levels 15+ with more than 7 compression workers.

## Benchmark

See the [benchmark report](docs/BENCHMARK.md) for the measured compression
ratios, thread scaling, and whole-file gzip round-trip throughput across
`--level`, `--threads`, and `--max-mem-mb` settings.

## Version log

See [docs/VERSIONS.md](docs/VERSIONS.md) for the release history.

## License

FQFold is distributed under the [MIT License](LICENSE).
