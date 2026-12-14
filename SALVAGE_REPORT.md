# FQFold 2.1.0 salvage validation

2026-12-14 · Linux x86_64 · FF v2 and v3 · unchanged archive format

On the million-read `M3_R1.fq.gz` dataset, salvage recovered **892,728 correct
reads** when one stripe exceeded its ECC budget and another needed a local
repair. Exact repair failed and direct unpack emitted no reads in this trial.
Salvage recovered the full set of independently recoverable blocks.

## Implementation

```bash
fqfold salvage damaged.ff -o recovered.fastq --report recovery.json
```

The new [scanner](crates/fqfold/src/ecc/archive/salvage.rs) feeds locally
corrected stripes to the existing FF decoder. It reuses locator and table
selection, slice verification, Reed–Solomon reconstruction and block size
checks. When stripe repair fails it checks blocks independently, including
blocks that share a slice. It verifies a CRC-checked header, exactly one
checksummed zstd frame, the container and complete FASTQ records before
writing in file order. The scanner holds a bounded block window and stripe
workspace. It streams byte ranges and keeps repeated reads.

The [CLI](crates/fqfold-cli/src/main.rs) opens the archive read-only, refuses
existing destinations and writes plain FASTQ. Exit 0 means complete, 3 keeps
partial or uncertain output, 1 means failure, and 2 indicates a usage error.
The optional JSON contains `ranges` and `summary`. Gaps can hide multiple
blocks. Unknown counts are null. See [verification rules](docs/FORMAT.md#85-salvage).

## Results

One trial per condition, seed 20261214. The [harness](docs/FAULT_BENCHMARK.md)
checked a healthy unpack against the original, ignoring only the plus line.
It compared full names, sequences and qualities in order with multiplicity,
including failed command streams. The 4,800 synthetic reads reuse names.

| Dataset | Workflow rows | Salvage complete | Partial | Failed | Median salvage time | Max salvage RSS |
|---|---:|---:|---:|---:|---:|---:|
| Synthetic, p = 0, 1, 2, 4, 8 | 290 | 73 | 26 | 2 | 5.48 ms | 24,152 KiB |
| M3_R1, p = 2 | 57 | 14 | 5 | 0 | 0.989 s | 120,180 KiB |

Across **347 workflow rows** there were zero incorrect, unexpected, duplicate,
out-of-order or malformed records and zero silent corruptions. All 115 salvage
cases with an independent block prediction matched it exactly. The remaining
five lacked a prediction. The two failed synthetic salvages lost FF identity
without ECC or had all eight blocks damaged at p = 8. Four mixed-stripe
conditions did not fit the single-stripe synthetic archive. The real-data run
covered mixed stripes at p = 2.

Selected results show correct output records, including bytes emitted before
a direct unpack error. The last column weights healthy block counts after
discounting edits in correctable stripes. A failed repair contributes zero.

| Input and damage, p = 2 | Direct | Audit + repair + unpack | Salvage | Predicted fraction |
|---|---:|---:|---:|---:|
| Synthetic, 3 damaged slices | 600 | 0 | 3,000 | 62.5% |
| M3, intact | 1,000,000 | 1,000,000 | 1,000,000 | 100% |
| M3, 2 damaged slices | 0 | 1,000,000 | 1,000,000 | 100% |
| M3, 3 damaged slices | 536,360 | 0 | 892,728 | 89.2728% |
| M3, mixed stripes | 0 | 0 | 892,728 | 89.2728% |
| M3, primary table damaged | 1,000,000 | 1,000,000 | 1,000,000 | 100% |
| M3, both tables of one stripe damaged | 1,000,000 | 0 | 1,000,000 | 100% |
| M3, both locators damaged | 1,000,000 | 0 | 1,000,000 | 100% |
| M3, totals damaged | 1,000,000 | 1,000,000 | 1,000,000 | 100% |
| M3, one byte cut | 1,000,000 | 0 | 1,000,000 | 100% |
| M3, 15% tail cut | 858,176 | 0 | 858,176 | 85.8176% |
| M3, false header | 858,176 | 0 | 892,728 | 89.2728% |

The 15% cut removed the totals. Salvage correctly reported unknown loss.
The independent reference established 141,824 missing reads. Detailed
counts, rates, wall times, peak RSS and edits are in the
[synthetic trials](docs/salvage-results/synthetic/trials.tsv) and
[summary](docs/salvage-results/synthetic/summary.tsv), and the
[real trials](docs/salvage-results/real/trials.tsv) and
[summary](docs/salvage-results/real/summary.tsv).

## Verification and limits

The locked release build, static publish script, formatting, Clippy, Ruff,
28 Rust tests and 12 Python tests passed. Tests include a published v2 archive,
checksumless and concatenated frames, truncated metadata, duplicate names,
cross-stripe resynchronization, parity containing copies of real blocks and
refusal to overwrite files. Reproduce the runs in the benchmark environment
with fresh output directories.

```bash
python scripts/fault_benchmark/run.py --parity 0 1 2 4 8 --trials 1 \
  --severity truncate=1,0.5 --out target/validation/synthetic
python scripts/fault_benchmark/run.py --mode full --input data/small-test/M3_R1.fq.gz \
  --threads 2 --parity 2 --trials 1 --models stripe mixed metadata truncate false-header block \
  --severity block=1 --severity truncate=1,0.15 --out target/validation/real
```

No FF, compression or ECC change was needed. Missing ECC tables prevent
local reconstruction but leave block checks available. Without a trusted
block header or frame checksum, no reads from that block are emitted. If
a broken chain could lead into unlocated parity, the scanner may omit valid
reads to prevent duplicates. FF has no authenticated block ordinal or
per-read checksum. Whole valid block substitution and checksum collisions
are outside the tested accidental-damage model. These functional runs do
not measure failure probabilities, physical device read errors or throughput
at scale.
