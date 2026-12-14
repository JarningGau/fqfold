# FQFold fault-injection benchmark

[The Python harness](../scripts/fault_benchmark/run.py) measures how much of
a known FASTQ survives specified damage. It uses the public FF v3 writer and
recovery commands. It neither links to the Rust library nor changes the archive
format. See [FORMAT.md, section 8](FORMAT.md#8-optional-stripe-ecc) for the
ECC layout and [BENCHMARK.md](BENCHMARK.md) for compression measurements.

For FQFold 2.1.0, see the [salvage validation report](../SALVAGE_REPORT.md)
and the [record-level results](salvage-results/). The 2.0.0 observations
below describe the earlier two-workflow experiment.

## What did we test?

Start with the per-run **`index.html`**. The first table gives the action,
purpose and observed counts for each model. The next table links each
question to its answer and figure. Open the workflow details for individual
FASTQ and read recovery measurements. Datasets have separate sections.

| Experiment | Change to the archive | Question |
|---|---|---|
| Healthy control | Keep the archive intact at each parity setting | Does the validation pipeline recover every original record? |
| Random bit flips | Flip one bit in each selected byte | Does audit notice even isolated changes? |
| Contiguous burst | Invert one continuous interval | How do span and slice alignment affect repair? |
| Distributed damage | Invert several separated intervals | Can small, scattered edits exhaust the parity budget? |
| Truncation | Remove a suffix | Can repair handle a change in file length? |
| Whole blocks | Destroy a compressed block including its header | How much of the read stream survives? |
| Single stripe | Change one byte in each of p − 1, p or p + 1 slices | Where does exact repair stop working? |
| Metadata | Target fields and one or both redundant copies | Which changes are detected, and when does a surviving copy suffice? |
| Mixed stripes | Exceed parity in one stripe and damage another within budget | Can salvage still use local ECC? |
| False header | Plant a CRC-valid decoy with invalid frame data | Does the scan reject it and resume at a real block? |

The first four damage models use only file length. The last five target
FF v3 structures. Each changed archive contributes one audit observation,
one direct unpack, one salvage run and, with ECC, one repair attempt. Exact repair
requires a byte-identical FF and successful recovery of all FASTQ records.

## Historical 2.0.0 smoke observations on 2026-12-14

The original smoke run used FQFold 2.0.0, Python 3.12.16 and Matplotlib
3.11.2 with seed 20261214. The parity-zero archive was 702,987 bytes. The
run produced 333 workflow rows, including 9 healthy rows and 4 rows for
the two zero-edit stripe controls. All controls restored all 4,800 reads.

| Parity | Extra storage | Changed archives detected | Exact repairs with full FASTQ |
|---:|---:|---:|---:|
| 0 | 0% | 18/20 | N/A |
| 1 | 9.41% | 36/36 | 22/36 |
| 2 | 18.73% | 38/38 | 27/38 |
| 4 | 37.38% | 38/38 | 30/38 |
| 8 | 74.67% | 38/38 | 30/38 |

These totals describe the selected mix of trials. Stripe severities vary
with parity and metadata tests require ECC. Use the per-severity summaries
for comparisons.

- All 14 nonzero at-or-below-budget stripe cases repaired exactly. All
  eight over-budget cases were detected and repair failed explicitly.
- All 32 single-copy locator or table faults repaired. All 16 paired-copy
  faults were detected and prevented repair.
- Audit missed two changes to informational hints without ECC. Both
  unpacks preserved all reads. No silent corruption was observed.
- Of 168 failed direct unpacks, 65 emitted a proper nonempty subset of
  reads and 79 emitted all reads. The other 24 emitted none. These counts
  describe the streaming interface, with no salvage command available.

### Where does repair stop?

Columns give the number of damaged slices relative to parity p. At p = 1,
the p − 1 case belongs to the controls. Numbers show successes / attempts.

![Exact repair within one stripe](../figures/fault-benchmark/stripe.svg)

### Does one intact metadata copy suffice?

Each row fixes the target and parity. Both-copy damage hits the same
relative byte in both copies.

![Repair after damage to one or both metadata copies](../figures/fault-benchmark/copies.svg)

### How does damage type affect repair?

At p = 2, both 4 KiB bursts repaired and both 128 KiB bursts failed.
All tested settings failed after one byte of truncation. Each cell covers
only two injections.

![Repair outcomes by damage and parity](../figures/fault-benchmark/damage.svg)

### What did unsuccessful unpacks emit?

The denominator is the number of failed direct unpacks. An output containing
all original reads can still be followed by an error exit.

![Correct reads in failed direct unpack streams](../figures/fault-benchmark/streams.svg)

## Historical 2.0.0 real-data spot check

The 1,000,000-read `M3_R1.fq.gz` run used p = 2 and one trial per condition.
All six changes were detected. Repair restored both the archive and FASTQ
after damage to one or two slices, or either checksum table copy alone.
Three damaged slices or loss of both table copies caused explicit failures.
The test covered the checksum table only among the redundant metadata
targets. It gives one observation per condition.

## Run it

Use the locked Python and Matplotlib environment in `benchmark/` with GNU
`cp` and `/usr/bin/time` on Linux. From the repository root, `pixi run --locked --manifest-path
benchmark/pixi.toml` installs that environment and runs the commands below.
The default executable is the current Cargo release in `dist/`. Use
`--binary target/release/fqfold` after `cargo build --locked --release` to
select a local build instead. Use a fresh output directory for each experiment.

```bash
pixi run --locked --manifest-path benchmark/pixi.toml \
  python scripts/fault_benchmark/run.py --out target/fault-report/smoke
# Unit and CLI integration tests use the current dist executable
pixi run --locked --manifest-path benchmark/pixi.toml \
  python -m unittest discover -s scripts/fault_benchmark -v
```

Smoke mode creates 4,800 deterministic 128-base reads, with repeated full
names and nonempty plus lines. Level 1 and 600 records per block give eight
blocks. Every selected parity has one healthy control. Each damage scenario
runs twice by default, using the same archive for all workflows.

To repeat the earlier real-data conditions with all three workflows, run

```bash
pixi run --locked --manifest-path benchmark/pixi.toml \
  python scripts/fault_benchmark/run.py --mode full \
  --input data/small-test/M3_R1.fq.gz --threads 2 --parity 2 --trials 1 \
  --models stripe metadata --severity metadata=table-primary,table-redundant,table-both \
  --out target/fault-report/real
```

For a larger study, supply one or more nonempty FASTQ, gzip or BGZF files
with distinct basenames. Full mode uses normal pack settings and ten trials
per scenario by default. This example selects a subset of the models.

```bash
pixi run --locked --manifest-path benchmark/pixi.toml \
  python scripts/fault_benchmark/run.py --mode full \
  --input reads_R1.fq.gz --input reads_R2.fq.gz \
  --parity 0 1 2 4 8 --threads 8 --trials 30 --seed 42 \
  --models bit burst stripe metadata truncate \
  --severity bit=1,10,100 --severity burst=4096,65536,262144 \
  --severity stripe=p-1,p,p+1 --severity truncate=1,0.01 \
  --tmp /scratch/fqfold --out target/fault-full
```

Omit `--models` for all nine. One `--severity` per model replaces that
model's defaults. Parity accepts 0 through 16. Pack and unpack use the
requested thread count. Audit, repair and salvage have no worker option. Parity zero
is always packed once per dataset for the storage baseline, even if excluded
from the trial matrix.

### Rebuild the report from a completed run

This reads the original SQLite checkpoint in read-only mode and regenerates
`index.html` and the figure files. It also works with prior runs after a
plotting change. Keep the run directory together when sharing the report.

```bash
pixi run --locked --manifest-path benchmark/pixi.toml \
  python scripts/fault_benchmark/report.py target/fault-report/smoke
```

### Resume and reproduce

Repeat the same command with `--resume`. Each completed injection and its
workflows commit together to `checkpoint.sqlite`. A restart skips
completed trials, regenerates only archives with pending work and verifies
their SHA-256 before continuing. A completed run can regenerate its tables
and figures without rerunning the workflows. Use one process per output
directory. Keep the input files and benchmark code unchanged.

`config.json` records the effective grid, seed, pack settings, thread count,
software versions and SHA-256 hashes for inputs, scripts and binary. Resume
rejects a changed configuration. The default seed is 20261214. Each trial
uses the first eight bytes, big-endian, of SHA-256 over Python's default
JSON serialization of `[seed, input_sha256, parity, model, resolved_level, trial_id]`.
Levels are strings. Trial IDs start at 1, with 0 reserved for the healthy
control. Changing the run order does not change a trial's edits. For replay
on another host use the same software versions and compare archive hashes.

Inputs and healthy archives are read-only to the injector. The harness
keeps one dataset and parity active at a time. It reuses a private archive
copy, requesting a reflink where possible, restores only edited ranges, and
checks the restored copy's digest at the end. Allow space for up to three
archives, the plain canonical FASTQ and one streamed output, plus packer's
ECC scratch space. `--tmp` also sets the child processes' temporary directory.
Scratch files are removed on normal exit.

## Fault models

The first four models need only the file length. All byte offsets refer to
the healthy archive, including its ECC region. Except for bit flips, decoy frame bytes and
truncation, the injector inverts each targeted byte so that every intended
byte changes.

| Model | Severity and placement | Smoke | Full defaults |
|---|---|---|---|
| `bit` | One random bit per randomly chosen distinct byte | 1 | 1, 8, 64, 512 |
| `burst` | Bytes in one contiguous overwrite | 4096, 131072 | 4096, 65536, 131072, 262144, 524288 |
| `distributed` | Region count × bytes, with at least one untouched byte between regions | 2x128 | 2x128, 4x128, 8x128, 16x128 |
| `truncate` | Tail bytes as integers or fractions in (0,1) rounded up to whole bytes | 1 | 1, 65536, 0.001, 0.01, 0.1 |
| `stripe` | One random byte in each of N distinct physical slices of one eligible stripe | p-1, p, p+1 | same |
| `metadata` | One byte per selected copy, target names below | all applicable | same |
| `block` | Random whole blocks including their 24-byte headers and compressed frames | 1 | 1, 2, 4 |
| `mixed` | p + 1 edits in distinct data slices of stripe 0, one edit in each additional selected stripe | 2 stripes if available | 2 stripes |
| `false-header` | Break a non-final block header, insert a decoy inside it and damage all parity slices of its stripe to force scanning | 1 | 1 |

The last five models parse the healthy FF v3 layout first. Metadata targets
are `header` (magic or version), `hints` (record or level hint), `totals`,
`block-header`, `locator-primary`, `locator-redundant`, `locator-both`,
`table-primary`, `table-redundant` and `table-both`. Paired edits hit the same
relative byte in both copies. Table damage targets one random stripe.
Parity zero omits stripe and ECC metadata tests. Impossible sizes such as
four blocks in a two-block file appear in `skipped.tsv` when applicable.

### Expected boundary

ECC is disabled by default. The CLI's `--ecc` enables **p = 2**. A stripe
contains 64 data slices of 65,536 bytes and p parity slices. With correct
damage localization, sufficient metadata and unchanged length, Reed–Solomon
can restore up to p failed slices **per stripe**, counting data and parity
together. Multiple changes within one slice consume a single slot. Stripe
trials prefer data slices and use parity for any shortfall on small archives.
Conceptual padding is never edited. Numeric stripe severities are also valid.
At p = 1 the below-budget case is a clean zero-edit control.

A surviving locator or checksum table can replace its damaged twin without
spending a parity slot. Loss of both copies, a length change, or more than p
failed slices in one stripe falls outside this guarantee. Burst size alone
cannot predict recoverability because alignment matters. CRC detection,
metadata selection and decoder behavior are empirical parts of the test.

## Validation and interpretation

For each selected archive, a healthy unpack generates the canonical FASTQ.
It must match the original full names, sequences, qualities and relative
order, including stored line endings. The entire third line is ignored.
Each trial audits once. **Direct** captures `unpack ... -` even on failure,
since the CLI deletes incomplete named outputs. **Audit + repair** always
attempts repair when ECC is enabled, then unpacks any successful repair.
A failed repair contributes zero recovered reads to that workflow. It has
no bearing on what direct unpack emitted.

**Salvage** runs `salvage INPUT -o - --report FILE` on the same input.
The runner records complete, partial and failed outcomes as `ok`, `partial`
and `failed`, independently compares the emitted stream, and checks the
reported counts and status. All three workflows retain output measurements
even on failure. A failed direct unpack may have written every read before
an ECC check failed.

An identical SHA-256 of the canonical and emitted FASTQ is a fast path.
Otherwise ordered subsequences are checked record by record. Complex cases
use the longest common subsequence of complete record fingerprints, preserving
multiplicity even when names or whole records repeat.

- **Correct** counts the maximum in-order exact matches. **Reordered**
  counts other exact matches up to the original multiplicity. Excess copies
  of an exact record are **duplicates**.
- **Incorrect** counts emitted records without an exact reference match,
  excluding excess copies tracked separately. These include changed fields
  paired by full name up to unmatched original multiplicity, and the
  **unexpected** subset with no such partner. Other unmatched originals
  are **missing**. Incomplete four-line tails count as `malformed_records`.
- `read_recovery_rate` and `missing_read_rate` divide by original records.
  `incorrect_read_rate` divides incorrect records by recovered records.
  A zero denominator gives `NA`. The runner requires nonempty input.
- `recoverable_fraction` uses the healthy block record counts and edit
  offsets, independently of CLI output. Discount edits in locally correctable
  stripes and count every block intersecting residual edits as lost. For
  truncation count only blocks ending before or at the cut. `recovery_gap`
  subtracts observed correct recovery from this fraction. This is a block
  model, so a change to unused bits could leave a block readable. Cases
  without a supported bound use `NA`.
- `records_match` requires all original records in order and no extras or
  malformed tail. Full FASTQ recovery additionally requires exit 0
  from unpack or salvage. Full archive recovery requires successful repair and an exact
  SHA-256 match to the original FF. Require **both** for a complete repair.
- Damage detection is the fraction of actually changed archives rejected by
  audit. Use one workflow per injection to avoid double counting. A missed
  hint change with identical reads is a detection miss.
- Silent corruption means a successful unpack or salvage with wrong records, or a
  successful repair with a wrong FF digest. Explicit failures and any
  reported salvage omissions are excluded. A silent event is critical. It
  causes a nonzero benchmark exit after export, as do bad clean controls,
  missed targeted ECC damage and failed within-budget controlled repairs.
  Any incorrect, duplicate, malformed or out-of-order output is a violation,
  including on partial runs. Salvage shortfalls against the block model also
  fail the run. Unexpected process or system errors interrupt the run.
- Runtime is wall time in seconds for unpack, salvage including its report,
  or audit plus repair and any subsequent unpack. `peak_rss_kib` uses GNU
  time per process and the maximum across sequential workflow stages.
  Validation, hashing and injection are excluded.
  ECC overhead is `(archive_size - size_without_ecc) / size_without_ecc`.

## Reading the results

- **Design and overview** show the nine selected models when all were
  exercised. Detection counts each changed archive once. Repair denominators
  include only ECC-enabled attempts. Zero-edit trials appear with controls.
- **Main figures** isolate the audit misses, single-stripe boundary,
  redundant metadata, damage patterns, archive fields, output from failed
  processes and storage trade-off. Only applicable sections appear. The
  storage comparison fixes a severity with the most parity settings, preferring
  the largest tied burst. It uses direct unpack at zero parity and repair
  followed by unpack with ECC. Percent overhead is measured for this input.
- **Workflow details** show the fraction of complete FASTQs and the mean
  percentage of correct reads for each condition. When exact repair, FF
  identity and complete FASTQ match trial by trial, one panel represents
  those identical outcomes. For individual rates and SEs use `summary.tsv`.
- **Publication files** live under `figures/<dataset>/<question>/`. Each
  figure has an editable SVG, a PDF with embedded TrueType text and a
  600 dpi PNG. Single-column figures use 89 mm width, 7 pt sans-serif text
  and variable height. Large grids split across figures. Dashes mark cells
  without damaged trials. [Nature figure sizing and typography](https://research-figure-guide.nature.com/figures/building-and-exporting-figure-panels/)

### Machine-readable tables

`trials.tsv` has one row per injection and applicable workflow. The rows for
a given injection share a seed and audit result. `NA` marks unavailable
values, including a digest comparison when no repaired file exists.
`edits` contains JSON triples `[start, exclusive_end, XOR_mask]` with
mask 0 denoting tail deletion and hex strings denoting replacement bytes. Block and stripe ID arrays are zero-based.
Headers count toward their block, tables toward their stripe, global
locators toward no stripe. `corrupted_bytes` counts targeted bytes, including
deletions and the full replacement span of each decoy.

`summary.tsv` gives means and sample standard errors across trials within
each dataset, parity, model, severity and workflow. One trial has undefined
SE. Unlike the figures, the tables include every control and every workflow.

### Implementation map

| File in `scripts/fault_benchmark/` | Responsibility |
|---|---|
| `experiments.py` | Severity defaults, applicable scenarios, experimental questions and figure axes |
| `faults.py` | FF layout, edit planning, mutation and restoration |
| `records.py` | FASTQ validation and silent corruption checks |
| `run.py` | CLI execution, checkpointing, tabulation and acceptance checks |
| `report.py`, `report.html` | Per-dataset findings, navigation and workflow details |
| `plots.py`, `theme_nature.py` | Chart layout and publication output |

### Limitations

Smoke results exercise mechanisms. They do not estimate media lifetime,
failure frequencies or population reliability. Repeated deterministic cuts
or destruction of the same only block add timing samples but no placement
variation. Small samples and zero sample SE give weak evidence about rare
failures. A short last stripe pays the full parity cost. Disk caches, CPU
load and filesystem behavior affect timing. The models omit correlated
device failures, write interruption and adversarial checksum collisions.
The parser assumes four-line FASTQ framing. Ambiguous matches cannot
identify which identical physical read was lost. Complex mismatches keep
record fingerprints in RAM and alignment can be slow with many identical
records. The common ordered path streams records in bounded memory.
