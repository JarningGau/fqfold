# nyx-rust

Portable Rust CLI for lossless FASTQ compression. It writes streaming **NYXFQ v2**
archives (`.nyxfq`) and reads NYXFQ v1 and v2.

NYXFQ is an **independent** format. It is **not** wire-compatible with upstream
OpenZL NYX (`.nyx`). Use the upstream [`nyx`](https://github.com/Georgakopoulos-Soares-lab/compression/)
tool for `.nyx` files. The on-disk layout, flags, and transforms are documented
in **[docs/FORMAT.md](docs/FORMAT.md)** so others can review or reimplement the
format without reading the Rust sources.

Inspired by ideas in the [NYX paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13648360/)
(format-aware stream splitting); the container and codec stack here are separate.

## What it does

- `compress` reads plain FASTQ, gzip, or BGZF and writes `.nyxfq`.
- `decompress` writes plain FASTQ or gzip-compressed FASTQ.
- `test` compares the restored FASTQ byte for byte against the decoded input.

Compression splits four-line FASTQ records into ID, sequence, plus, and quality
streams. It packs common sequence and quality patterns before zstd compression
and processes independent blocks in parallel. Compression and decompression both
stream through bounded batches directly to the destination (no full gzip unpack
into `$TMPDIR`).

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

## Usage

```bash
cargo build --release
nyx=./target/release/nyx

"$nyx" compress reads.fq.gz                  # writes reads.fq.nyxfq
"$nyx" decompress reads.fq.nyxfq restored.fq.gz
"$nyx" decompress reads.fq.nyxfq reads.fq
"$nyx" test reads.fq.gz

# Use - for stdin or stdout. Gzip input is recognized by its header.
cat reads.fq.gz | "$nyx" compress - - > reads.fq.nyxfq
cat reads.fq.nyxfq | "$nyx" decompress --gzip - - > restored.fq.gz
cat reads.fq.gz | "$nyx" compress - - | "$nyx" decompress --gzip - - > restored.fq.gz
```

A `.gz` output name selects gzip automatically. Use `--gzip` to request gzip on
stdout or with another output name. The output uses concatenated gzip members.
After gzip decoding, it contains exactly the original FASTQ bytes. The gzip
container is created afresh with `--gzip-level` (default 5).

Both commands accept `--threads` and an approximate `--max-mem-mb` worker budget
(default 1024 MiB). Compression defaults to zstd `--level 15` and at most
`--block-records 50000` per block. Individual very large records can exceed the
block memory target. Use `--force` to overwrite an existing destination.

## Usage (upstream NYX / FASTQ)

The OpenZL-backed `~/software/nyx` writes upstream `.nyx` archives.

```bash
# compress: .fastq / .fq / .fastq.gz / .fq.gz -> .nyx
~/software/nyx compress data/M3_R1.fq.gz                 # -> data/M3_R1.fq.nyx
~/software/nyx compress data/M3_R1.fq.gz /tmp/M3_R1.nyx  # explicit output
~/software/nyx compress data/M3_R1.fq.gz --verify        # round-trip check
~/software/nyx compress data/M3_R1.fq.gz --threads 8 --max-mem-mb 500

# decompress / inspect / test
~/software/nyx decompress data/M3_R1.fq.nyx [out.fq]     # plain FASTQ
~/software/nyx info       data/M3_R1.fq.nyx
~/software/nyx test       data/M3_R1.fq.gz               # compress+decompress+cmp; keeps nothing
```

The upstream CLI stages gzip input under `$TMPDIR` and restores plain FASTQ.
Format is detected from content (`--format fastq` if needed). By default it
uses all CPU threads and a FASTQ memory budget of 500 MB.

## Benchmark on `data/`

Each sample expands to 391,000,000 FASTQ bytes. Times are medians of three
sequential trials on an Intel i9-13900K host with 20 visible logical CPUs.
The comparison uses release builds and default options, with upstream NYX
checked out at `c8ed66d`. Compression includes reading gzip and writing the
archive. Plain FASTQ output goes to `/dev/null` for both tools. For the gzip
comparison, upstream NYX streams into `pigz -5 -p 20` and both paths write a
`.fq.gz` file. All restored gzip files passed `gzip -t` and their decoded FASTQ
matched the input byte for byte.

| Sample | Rust archive (bytes) | Upstream archive (bytes) | Compress (s), Rust / upstream | Plain decode (s), Rust / upstream | Gzip decode (s), Rust / upstream |
|---|---:|---:|---:|---:|---:|
| `M3_R1` | 34,664,473 | 34,544,597 | 1.75 / 5.88 | 0.09 / 0.13 | 0.35 / 0.77 |
| `M3_R2` | 30,140,926 | 30,819,652 | 1.27 / 6.10 | 0.09 / 0.14 | 0.33 / 0.75 |
| `Z252_R1` | 34,620,537 | 34,836,802 | 1.60 / 5.76 | 0.09 / 0.14 | 0.35 / 0.76 |
| `Z252_R2` | 30,297,401 | 30,982,808 | 1.20 / 6.18 | 0.08 / 0.14 | 0.34 / 0.75 |

The Rust archives are 50.9–56.2% of their original gzip sizes. Median peak RSS
during compression was 630–640 MiB for Rust and 1,357–1,364 MiB for upstream.
The Rust commands created only the requested output files. The upstream gzip
input path also staged a plain FASTQ copy.
