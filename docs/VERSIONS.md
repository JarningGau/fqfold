# Version log

Release history for FQFold. Entries follow the Cargo workspace version in the
root `Cargo.toml`. Append a new section when that version is bumped; do not
rewrite published release notes.

## 0.1.0 — 2026-12-10

Initial release.

- Portable Rust CLI with `pack`, `unpack`, `audit`, and `repair`.
- Streaming FF v1 archives (`.ff`) with optional Reed–Solomon ECC.
- Reads plain FASTQ, gzip, or BGZF; writes plain FASTQ or gzip-compressed FASTQ.
- Parallel pack/unpack with bounded queues and ordered block writes.
- Static Linux x86_64 binary via `scripts/publish-dist.sh`.

## 1.0.0 — 2026-12-14

- Introduced FF v2 for lossless storage of full read names, sequences, and
  quality scores in input order. Unpack reconstructs each plus line as `+\n`.
- Improved short-read compression with numeric read-name templates, in-block
  sequence references, and context models for quality scores.
- Raised the default memory budget to 2 GiB and added limits on block sizes
  and parallel work. The new binary reads FF v2 archives. Use FQFold 0.1.0
  to restore existing FF v1 archives.

## 2.0.0 — 2026-12-14

- Writes FF v3 archives. Optional ECC now stores two separated copies of the
  locator and each stripe's checksum table. Audit reports metadata damage,
  and repair reconstructs missing copies when the other copy is valid.
- Reads, audits, and repairs existing FF v2 archives in their original
  format. FF v3 archives require a version 3 reader.
- Preserves full read names, sequences, quality scores, and read order.
  Unpack reconstructs each plus line as `+\n`.

## 2.1.0 — 2026-12-14

- Added `fqfold salvage INPUT -o OUTPUT [--report FILE]` for FF v2 and v3.
  It recovers independently verified FASTQ blocks in order and uses local
  ECC where possible. Partial output is retained with exit status 3.
- Added salvage to fault injection, with record-level correctness, peak RSS
  and comparisons against the healthy block layout. The FF format is unchanged.
