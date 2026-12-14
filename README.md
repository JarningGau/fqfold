# FQFold

FQFold is a portable Rust CLI for compressing short-read FASTQ. It writes
streaming [FF v3 archives (`.ff`)](docs/FORMAT.md) and preserves full read
names, sequences, quality scores, and read order.

The field-splitting approach was inspired by the
[NYX paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13648360/).

## What it does

- `pack` reads plain FASTQ, gzip, or BGZF and writes `.ff`.
- `unpack` writes plain FASTQ or gzip-compressed FASTQ.
- `audit` checks archive integrity and locates damaged slices and ECC metadata.
- `repair` uses ECC to restore a damaged archive to a new file.
- `salvage` writes verified FASTQ blocks even when exact repair fails.

Compression splits four-line FASTQ records into ID, sequence, and quality
streams. It models regular read names, similar sequences, and quality
patterns before zstd compression. Unpack writes a bare `+` line with an LF
terminator for every record. The other three lines retain their original
bytes. Multiple workers process independent blocks in parallel through
bounded queues. Gzip input is decoded as it is read.

## Static Linux binary

Build and publish a portable static Linux x86_64 binary with Cargo Zigbuild.

```bash
# needs global rust + cargo-zigbuild, and zig on PATH (e.g. from pixi env)
PATH="$HOME/.cargo/bin:$PWD/.pixi/envs/default/bin:$PATH" \
  bash scripts/publish-dist.sh
```

The script writes the binary to `dist/fqfold-v<VERSION>-x86_64-linux`
using the Cargo workspace version.

```bash
./dist/fqfold-v2.1.0-x86_64-linux --version
./dist/fqfold-v2.1.0-x86_64-linux --help
```

## Usage

```bash
cargo build --locked --release
export PATH="$PWD/target/release:$PATH"

fqfold pack reads.fq.gz reads.fq.ff
fqfold unpack reads.fq.ff restored.fq.gz
fqfold unpack reads.fq.ff reads.fq

# Pipe an archive between commands. Pack detects gzip input from its header.
fqfold pack - - < reads.fq.gz | fqfold unpack --gzip - - > streamed.fq.gz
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

ECC is off by default. `--ecc` adds about 3.14% to large archives and covers
two damaged 64 KiB slices per stripe. Use `--ecc-parity 1` through
`--ecc-parity 16` to choose a different budget, or `--ecc-parity 0` to
disable ECC. Small archives can see higher relative overhead. ECC packing
uses temporary disk space approximately equal to the ECC region. Set
`TMPDIR` to a location with sufficient space if needed.

`audit` exits with a nonzero status on damage, including when an intact copy
of the ECC metadata is available for repair. For a healthy archive packed
without ECC, it verifies decoding and reports `no ECC`. FF v3 keeps two
copies of the locator and each checksum table, at least 64 KiB apart within
each pair. Repair uses the surviving copy and fails if both copies are
unusable or two valid copies disagree. Changing the file length prevents
repair. Repair writes a new archive and leaves the source untouched.

The current binary also reads, audits, and repairs FF v2 archives with
their original ECC layout. Repack the restored FASTQ with `--ecc` to get
the redundant metadata in FF v3. Keep a second copy for whole-disk loss.

### Recover reads when repair fails

```bash
fqfold salvage damaged.ff -o recovered.fastq --report recovery.json
```

Use a seekable FF v2 or v3 input and a new plain FASTQ output path, or
`-o -` for stdout. The JSON file is optional. The archive stays unchanged.
Salvage tries ECC stripe by stripe, scans past damage and verifies each
block header CRC, zstd content checksum and decoded records before writing.
It keeps repeated reads in their original order. Check the exit status
before using the output.

| Exit | Meaning |
|---:|---|
| 0 | Complete FASTQ recovery, including a verified empty archive |
| 3 | Partial recovery or uncertain completeness. Keep the recovered reads |
| 1 | No verified reads or a fatal error. No new named FASTQ is retained |
| 2 | Invalid command usage |

The stderr summary and JSON report distinguish recovered and skipped byte
ranges, metadata damage and unknown record counts. A complete FASTQ result
can still come from a damaged archive. See the [salvage report](SALVAGE_REPORT.md)
for validation results and [format notes](docs/FORMAT.md#85-salvage) for limits.

### Recommended options

The CLI defaults to `--level 6` for `pack`, one worker for both commands,
and a 2,048 MiB working-memory budget. Use multiple workers when you have
CPU cores available.

```bash
fqfold pack --threads 8 reads.fq.gz reads.fq.ff
fqfold unpack --threads 8 reads.fq.ff reads.fq

# Faster compression with the simpler block transforms at level 3.
fqfold pack --threads 8 --level 3 reads.fq.gz reads.fq.ff
```

The working-memory budget controls block sizing and worker count. FQFold
caps the effective budget at 6,144 MiB and limits concurrent work further
for unpack and high compression levels. Pack accepts normalized records
of up to 16 MiB, including line terminators.

Use the 0.1.0 binary to unpack FF v1 archives. To migrate an archive, pipe
that version's plain FASTQ output into the current version's `pack`.

## Benchmark

The [fault-injection benchmark](docs/FAULT_BENCHMARK.md) describes nine
damage models and shows the measured ECC boundary, metadata redundancy and
partial read recovery. Each run produces an offline `index.html` report,
publication figures and TSV data.

The [benchmark report](docs/BENCHMARK.md) includes FF v3 ECC measurements,
the 8-thread comparison of FQFold 0.1.0, FQFold 1.0.0, SPRING and DSRC, the
short-read follow-up, and earlier parameter sweeps.

## Version log

See [docs/VERSIONS.md](docs/VERSIONS.md) for the release history.

## License

FQFold is distributed under the [MIT License](LICENSE).
