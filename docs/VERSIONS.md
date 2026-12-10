# Version log

Release history for FQFold. Entries follow the Cargo workspace version in the
root `Cargo.toml`. Append a new section when that version is bumped; do not
rewrite published release notes.

## 0.1.0 — 2026-12-10

Initial release.

- Portable Rust CLI: `pack`, `unpack`, `test`, `audit`, and `repair`.
- Streaming FF v2 archives (`.ff`) with optional Reed–Solomon ECC.
- Reads plain FASTQ, gzip, or BGZF; writes plain FASTQ or gzip-compressed FASTQ.
- Parallel pack/unpack with bounded queues and ordered block writes.
- Static Linux x86_64 binary via `scripts/publish-dist.sh`.
