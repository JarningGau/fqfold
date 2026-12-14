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
- **Recovery from limited corruption.** FF v3 uses block checksums to detect
  corruption. Optional Reed–Solomon parity protects the on-disk header,
  compressed blocks, and totals. Physically separated copies protect the
  ECC locators and checksum tables. A seekable audit locates damage, and
  repair restores metadata and slices within the recovery limits in a new
  archive.
- **Easy adoption.** Provide a static Linux x86_64 CLI, release the source under
  the [MIT License](../LICENSE), and publish the [FF format](FORMAT.md).

## Benchmark baselines

Use the original `fastq.gz` files as the storage baseline. Archive percentage
divides archive bytes by those original gzip bytes. The current 8-thread
comparison times conversion between plain FASTQ and the archive; gzip decoding
and SHA-256 checks run outside the timer and must be recorded when they are
excluded. Verify that each FQFold round trip preserves full read names,
sequences, qualities, and order, with plus lines normalized to `+\n`. When
comparing another tool such as SPRING, DSRC, or NYX, record its revision,
settings, and any staging or gzip processing in the timed path.

The [benchmark report](BENCHMARK.md) records the 8-thread FQFold 0.1.0 /
1.0.0, SPRING and DSRC comparison on `data/benchmark-1M-subsets`, the
short-read follow-up, the parameter sweep on four `data/small-test` inputs,
and the whole-file gzip round-trip results available in the local benchmark
workspace.
