# fqfold design goals

## Target use case

fqfold helps sequencing labs store raw FASTQ data in less space and use it
again in their existing analysis pipelines. Its primary users are labs that
produce large volumes of sequencing data and rely on external drives for
long-term storage. In our lab, even gzip-compressed FASTQ takes up substantial
space in cold storage.

A lab archives a `fastq.gz` file as `.ff` and later either restores a
`fastq.gz` file or pipes FASTQ directly into an analysis tool that accepts
standard input.

## Design goals

- **Compact, lossless archives.** Use the [FF format](FORMAT.md) to reduce
  storage usage compared with `fastq.gz`. Restoring a gzip file must reproduce
  the original FASTQ bytes after decompression.
- **Competitive performance.** Keep archiving and restoring fast enough for
  routine use. Aim for archive sizes comparable to those of open-source FASTQ
  compressors.
- **Streaming I/O.** Support standard input and output for both compression and
  decompression. Provide plain or gzip-compressed FASTQ on output so compatible
  downstream tools can read from a pipe without an intermediate file on disk.
- **Recovery from limited corruption.** FF v1 uses block checksums to detect
  corruption. A future goal is to add error-correcting redundancy that can
  repair limited damage to an archive stored on an ordinary drive.
- **Easy adoption.** Distribute a portable CLI that labs can run without a
  complex setup. Keep the tool free to use and open source, and document the
  archive format publicly.

## Benchmark baselines

Use the original `fastq.gz` files as the storage baseline and compare against
upstream NYX as the first open-source benchmark. On the same inputs and
hardware, measure archive size, time to compress from `fastq.gz`, and time to
restore both plain FASTQ and `fastq.gz`. Verify that every round trip preserves
the FASTQ bytes.

In the four samples measured so far, `.ff` archives occupied 50.9–56.2% of
the original gzip sizes and were close in size to the upstream NYX archives.
[Repository benchmark](../README.md#benchmark-on-data).
