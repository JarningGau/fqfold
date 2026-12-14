# FQFold design goals

## Target use case

FQFold helps sequencing labs store raw FASTQ data in less space and use it
again in their existing analysis pipelines. FQFold targets short-read FASTQ.
Its primary users are labs that
produce large volumes of sequencing data and rely on external drives for
long-term storage. In our lab, even gzip-compressed FASTQ takes up substantial
space in cold storage.

A lab archives a `fastq.gz` file as `.ff` and later either restores a
`fastq.gz` file or pipes FASTQ directly into an analysis tool that accepts
standard input.

## Design goals

- **Compact, lossless archives.** Use the [FF format](FORMAT.md) to reduce
  storage usage compared with `fastq.gz`. Restoration preserves full read
  names, bases, qualities, and order. FASTQ separators are normalized to `+`
  followed by LF.
- **Competitive performance.** Keep archiving and restoring fast enough for
  routine use. Aim for archive sizes comparable to those of open-source FASTQ
  compressors.
- **Streaming I/O.** Support standard input and output for both compression and
  decompression. Provide plain or gzip-compressed FASTQ on output so compatible
  downstream tools can read from a pipe without an intermediate file on disk.
- **Recovery from limited corruption.** FF v2 uses block checksums to detect
  corruption. Optional Reed–Solomon parity protects the on-disk header,
  compressed blocks, and totals. A seekable audit locates damaged slices,
  and repair reconstructs slices within each stripe's parity budget in a new
  archive.
- **Easy adoption.** Provide a static Linux x86_64 CLI, release the source under
  the [MIT License](../LICENSE), and publish the [FF format](FORMAT.md).

## Benchmark baselines

Use the original `fastq.gz` files as the storage baseline. On the same inputs
and hardware, measure archive size, time to compress from `fastq.gz`, and time
to restore both plain FASTQ and `fastq.gz`. Verify that each round trip
preserves the expected FASTQ with normalized plus lines. When comparing another tool such as NYX, record
its revision, settings, and any staging or gzip processing in the timed path.

The [benchmark report](BENCHMARK.md) records the parameter sweep on four
`data/small-test` inputs and the whole-file gzip round-trip results available
in the local benchmark workspace.
