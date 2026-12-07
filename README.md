# nyx-rust

Portable Rust CLI for lossless FASTQ compression (self-use format, **not** compatible with upstream OpenZL/NYX `.nyx`).

Inspired by:
- https://pmc.ncbi.nlm.nih.gov/articles/PMC13648360/
- https://github.com/Georgakopoulos-Soares-lab/compression/

## What it does

- `compress`: `.fastq` / `.fq` / `.fastq.gz` / `.fq.gz` → `.nyxfq`
- `decompress`: `.nyxfq` → plain FASTQ (not original `.gz` bytes)
- `test`: compress → decompress → byte-compare against gunzipped input

Compression strategy: split FASTQ into ID/SEQ/PLUS/QUAL streams, then zstd (default level 19).

## Portable binary

Prebuilt static Linux x86_64 binary:

```bash
./dist/nyx-x86_64-linux --help
```

No install / no shared-library deps (`ldd` reports statically linked).

Rebuild:

```bash
# needs global rust + cargo-zigbuild, and zig on PATH (e.g. from pixi env)
PATH="$HOME/.cargo/bin:$PWD/.pixi/envs/default/bin:$PATH" \
  cargo zigbuild --release --target x86_64-unknown-linux-musl -p nyx-cli
mkdir -p dist
cp target/x86_64-unknown-linux-musl/release/nyx dist/nyx-x86_64-linux
```

## Usage (`nyx-rust`)

```bash
./target/release/nyx compress   reads.fq.gz [out.nyxfq]   # default out: reads.fq.nyxfq
./target/release/nyx decompress archive.nyxfq [out.fq]
./target/release/nyx test       reads.fq.gz

# options
./target/release/nyx compress reads.fq.gz --level 19 --block-records 50000 --force
```

## Usage (upstream NYX / FASTQ)

Compress FASTQ with OpenZL-backed `~/software/nyx` (output `.nyx`, **not**
compatible with this repo’s `.nyxfq`):

```bash
# compress: .fastq / .fq / .fastq.gz / .fq.gz -> .nyx
~/software/nyx compress data/M3_R1.fq.gz                 # -> data/M3_R1.fq.nyx
~/software/nyx compress data/M3_R1.fq.gz /tmp/M3_R1.nyx  # explicit output
~/software/nyx compress data/M3_R1.fq.gz --verify        # round-trip check
~/software/nyx compress data/M3_R1.fq.gz --threads 8 --max-mem-mb 500

# decompress / inspect / test
~/software/nyx decompress data/M3_R1.fq.nyx [out.fq]     # plain FASTQ, not .gz
~/software/nyx info       data/M3_R1.fq.nyx
~/software/nyx test       data/M3_R1.fq.gz               # compress+decompress+cmp; keeps nothing
```

Gzipped input is gunzipped first: the archive stores plain FASTQ bytes, so
decompress yields `.fq`, not the original `.gz`. Format is detected from
content (`--format fastq` if needed). Defaults: all CPU threads, FASTQ memory
budget 500 MB.

## Validation on `data/`

Measured with `./target/release/nyx test` (roundtrip byte-identical):

| file | gz_bytes | nyx_bytes | nyx/gz |
|------|----------|-----------|--------|
| `data/M3_R1.fq.gz` | 62,195,602 | 34,684,880 | 0.5577 |
| `data/M3_R2.fq.gz` | 59,201,033 | 29,021,305 | 0.4902 |
| `data/Z252_R1.fq.gz` | 61,606,960 | 34,575,895 | 0.5612 |

All measured archives are smaller than the input `.fq.gz`, with byte-exact roundtrip.
