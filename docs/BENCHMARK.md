# FQFold benchmarks

## FF v3 ECC metadata

On December 14, 2026, we compared the static FQFold 1.0.0 and 2.0.0
binaries on `ERR4169179_1.1M.fastq.gz` and `SRR10517906_1.1M.fastq.gz`
from `data/benchmark-1M-subsets`. Both versions used level 6, four workers for
pack and unpack, and two parity slices per stripe (`--ecc`). All commands
were pinned to logical CPUs 0, 2, 4, and 6 on an Intel Core i9-13900K under
WSL, with plain FASTQ, archives, restored files, and ECC temporary files on
local ext4. Each phase ran three times per input and version with alternating
version order. Wall times include file I/O and repair's output sync. GNU
`time` measured peak resident memory. The timings reflect warm filesystem
caches.

For the damaged audit and repair, both versions had one byte flipped in
the archive header and one in the first parity slice. The FF v3 trials also
had a byte flipped in the EOF locator and the first redundant checksum
table. Every restored FASTQ matched its input after plus-line normalization,
and every repaired archive matched its original healthy archive byte for
byte. Input staging, corruption injection, and SHA-256 checks ran outside
the timings.

| Input | Stripes | FF v2 bytes | FF v3 bytes | Added bytes | Increase over FF v2 |
|---|---:|---:|---:|---:|---:|
| ERR4169179_1 | 12 | 48,762,768 | 48,766,012 | 3,244 | 0.0067% |
| SRR10517906_1 | 3 | 10,679,985 | 10,680,817 | 832 | 0.0078% |

Pack and unpack throughput use plain FASTQ bytes divided by median wall
time. Audit and repair use median wall time directly. Peak RSS is the highest
of three trials for each phase.

| Phase | ERR4169179_1 FF v2 | FF v3 | SRR10517906_1 FF v2 | FF v3 |
|---|---:|---:|---:|---:|
| Pack (MiB/s) | 542 | 549 | 500 | 478 |
| Unpack (MiB/s) | 1,164 | 1,357 | 1,356 | 1,326 |
| Healthy audit (ms) | 13.3 | 13.0 | 8.4 | 8.7 |
| Damaged audit (ms) | 12.1 | 11.5 | 7.3 | 7.8 |
| Repair (ms) | 84.2 | 75.2 | 30.0 | 29.4 |
| Pack peak RSS (MiB) | 360.0 | 359.0 | 261.3 | 260.8 |
| Unpack peak RSS (MiB) | 307.1 | 303.9 | 165.5 | 159.6 |
| Audit peak RSS (MiB) | 5.7 | 5.7 | 5.7 | 5.7 |
| Repair peak RSS (MiB) | 22.4 | 22.4 | 22.4 | 22.4 |

For `SRR10517906_1`, the three FF v2 repair runs ranged from 29.4 to
473.7 ms. The FF v3 repair runs ranged from 28.8 to 33.0 ms.

## FF v2 short-read comparison with SPRING

On December 14, 2026, we retested the 24 short-read files in
`data/benchmark-1M-subsets` with the static FQFold 0.1.0 and 1.0.0 binaries.
Each version ran three times per file with eight workers, level 6, ECC off,
and that version's default memory budget. We alternated version order, pinned
both to the same logical CPUs as the original run (0, 2, 4, 6, 8, 10, 12, 14),
and timed plain FASTQ and archive I/O on the local ext4 filesystem. FQFold
throughput uses the sum of per-file median wall times. Peak RSS uses the
highest observed value. These FQFold speeds are three-trial medians and can
differ from the later single-trial four-tool table. The SPRING row comes from
the original comparison's single trial per file using those same inputs and
CPU affinity.

Input preparation and SHA-256 validation ran outside the timer. Every
FQFold 1.0.0 restore matched the source FASTQ with its third lines replaced
by `+\n`. This check covers full read names, sequences, qualities, and record
order. FQFold 0.1.0 matched the original input bytes. The follow-up targets
short reads.

| Tool | Archive / gzip | Pack MiB/s | Unpack MiB/s | Pack peak RSS MiB | Unpack peak RSS MiB |
|---|---:|---:|---:|---:|---:|
| FQFold 0.1.0 | 75.21% | 971.6 | 2,226.5 | 272.6 | 289.5 |
| FQFold 1.0.0 | 59.21% | 723.1 | 1,113.6 | 644.3 | 647.1 |
| SPRING 1.1.1 | 55.37% | 31.2 | 69.5 | 2,243.5 | 1,708.2 |

FQFold 1.0.0 produced 21.3% fewer archive bytes than 0.1.0 and 6.9% more
than SPRING. Five of the 24 archives beat SPRING and 14 were at most 10%
larger. The largest gap was 35.0% on
`5k_pbmc_protein_v3_gex_S1_L001_R2_001`. Compared with FQFold 0.1.0,
throughput fell 25.6% for pack and 50.0% for unpack. FQFold 1.0.0 packed
23.2 times as fast as SPRING and unpacked 16.0 times as fast on these files.

For a speed comparison, a single `--level 3` trial per file produced
archives totaling 74.87% of input gzip bytes. Pack throughput was
1,281.7 MiB/s and unpack throughput was 2,085.4 MiB/s. The same
normalized FASTQ SHA-256 checks passed for all 24 files.
[Level 3 measurements](../benchmark/results/fqfold-v1.0.0-short-2026-12-14/level3-trials.csv)

A separate streaming stress test used five copies of the
`SRR5528637_2` FASTQ (2.95 GiB), requested 64 workers and an 8 GiB memory
budget, and imposed an 8 GiB address-space limit on the process. The decoded
SHA-256 matched the concatenated input, and peak RSS was 700.7 MiB for pack
and 1,143.4 MiB for unpack.

The [per-trial CSV](../benchmark/results/fqfold-v1.0.0-short-2026-12-14/trials.csv)
and [summary CSV](../benchmark/results/fqfold-v1.0.0-short-2026-12-14/summary.csv)
are in the local benchmark results.

## Eight-thread comparison with SPRING and DSRC

On December 14, 2026, we measured each file in `data/benchmark-1M-subsets`
once per tool on an Intel Core i9-13900K under WSL2. Each mate ran
independently. All commands requested eight threads and used the same
CPU set (0, 2, 4, 6, 8, 10, 12, 14). FQFold 0.1.0, SPRING and DSRC ran
sequentially, rotating the first tool across inputs. FQFold 1.0.0 was
measured later the same day on the same inputs, CPU set and timing rules,
without interleaving it with the other tools. We used the following builds
and settings.

- FQFold 0.1.0 from `dist/`, level 6, 1,024 MiB budget and ECC off
- FQFold 1.0.0 from `dist/`, level 6, 2,048 MiB budget and ECC off
- SPRING 1.1.1 (Bioconda h4ac6f70_3), ordered, lossless qualities and
  `-l` for ONT only
- DSRC 2.02 (Bioconda 2015.06.04 hdcf5f25_8), default DNA and quality
  modes, all fields retained

Each tool used its default compression strength. Timed commands read or
wrote plain FASTQ and included regular-file I/O through process exit with
normal filesystem caching. Gzip decoding and validation ran outside the
timer. Archive percentage divides total archive bytes by the corresponding
original gzip bytes. Throughput divides total original FASTQ MiB by total
wall seconds. Each RSS column shows the highest per-process peak recorded
by GNU time across that group. Single trials can be sensitive to system load.
FQFold 1.0.0 unpack writes `+\n` on every third line.

### Short reads with byte-identical restoration by all four tools

| Tool | Files | Archive / gzip | Saved | Pack MiB/s | Unpack MiB/s | Pack RSS MiB | Unpack RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| FQFold 0.1.0 | 13 | 75.65% | 24.35% | 948.4 | 2,180.1 | 256.0 | 242.7 |
| FQFold 1.0.0 | 13 | 63.63% | 36.37% | 686.1 | 828.2 | 646.3 | 653.9 |
| SPRING | 13 | 58.34% | 41.66% | 26.0 | 59.0 | 2,243.5 | 1,708.2 |
| DSRC | 13 | 79.18% | 20.82% | 1,079.2 | 1,092.6 | 356.5 | 311.4 |

### All 24 short-read files

| Tool | Files | Archive / gzip | Saved | Pack MiB/s | Unpack MiB/s | Pack RSS MiB | Unpack RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| FQFold 0.1.0 | 24 | 75.21% | 24.79% | 971.3 | 2,112.5 | 269.4 | 282.3 |
| FQFold 1.0.0 | 24 | 59.21% | 40.79% | 709.7 | 967.5 | 646.3 | 653.9 |
| SPRING | 24 | 55.37% | 44.63% | 31.2 | 69.5 | 2,243.5 | 1,708.2 |
| DSRC | 24 | 75.31% | 24.69% | 1,156.4 | 1,233.5 | 356.5 | 317.1 |

FQFold 0.1.0 and DSRC restored all 24 files byte for byte. FQFold 1.0.0
and SPRING matched 13 original FASTQ hashes. For the other 11, the
restored SHA-256 matched the input after replacing the repeated header on
each third line with just `+`. The table includes these native outputs
without any extra steps to restore the third lines. FQFold 1.0.0 archives
were 21.3% smaller than 0.1.0 and 6.9% larger than SPRING on these files.

### ONT long reads

The single ONT file (`SRR24715155_1.1M.fastq.gz`, 600,000 reads) accounted
for 75.2% of the input gzip bytes. FQFold 0.1.0 restored the original FASTQ
exactly. FQFold 1.0.0 and SPRING changed only the third lines. DSRC aborted
during compression with an assertion in `FastqStream.cpp:96`. Retrying with
64 and 256 MB buffers also failed, so DSRC has no ONT throughput or archive
size.

| Tool | Files | Archive / gzip | Saved | Pack MiB/s | Unpack MiB/s | Pack RSS MiB | Unpack RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| FQFold 0.1.0 | 1 | 88.13% | 11.87% | 1,075.8 | 1,213.9 | 252.8 | 211.8 |
| FQFold 1.0.0 | 1 | 87.75% | 12.25% | 1,080.3 | 1,640.1 | 734.3 | 427.1 |
| SPRING | 1 | 79.89% | 20.11% | 56.1 | 62.1 | 9,792.4 | 8,963.7 |

## Parameter sweep on `data/small-test`

The December 10, 2026 run used four gzip inputs (`M3_R1`, `M3_R2`, `Z252_R1`,
and `Z252_R2`) totaling 242.2 MB compressed and 1,564 MB decoded. It used
FQFold at git `0e3872d`, built in release mode before the FF v2 1.0.0 defaults,
and an Intel Core i9-13900K on WSL2. That binary restored the original FASTQ
bytes, including plus-line headers. Each timed command ran with the same CPU
affinity across 16 visible logical CPUs, a 1,024 MiB approximate memory budget,
and a target of 50,000 records per block. The reported thread counts are
requested workers. At a 1,024 MiB budget, levels 15 and above use at most seven
compression workers. Current FQFold 1.0.0 defaults are level 6, a 2,048 MiB
budget, 150,000 records per block, and plus-line normalization on unpack.

Each file and configuration ran three times in shuffled order. All three
timed operations wrote regular files on the same filesystem. The timer
included command startup and file I/O through process exit, with normal
filesystem caching. Both restored outputs were checked against the original
decoded FASTQ SHA-256 after timing. Each time in the tables sums the four
per-file medians. Archive percentages divide the total `.ff` bytes by the
total input gzip bytes. All 144 timed round trips passed both SHA-256 checks.

### Default for single-worker compression

| Zstd level | FF / input gzip | Pack (s) |
| ---: | ---: | ---: |
| 3 | 60.16% | 4.24 |
| 6 | 55.35% | 6.03 |
| 9 | 54.54% | 7.79 |
| 12 | 54.11% | 12.77 |
| 15 | 53.55% | 30.86 |

Level 6 is the new default. On these samples, it used 80.5% less pack time
than level 15 and produced archives 3.4% larger. Compared with level 3, it
saved 8.0% in archive bytes at a 42% increase in pack time. Advancing to
level 9 with one worker saved another 1.5% in bytes and took 29% longer.
The CLI starts with one worker. These figures use the level 3 result from
the thread sweep and 48 additional pack trials, each verified by restoring
plain FASTQ and comparing SHA-256.

### Compression level at eight requested workers

| Zstd level | FF / input gzip | Pack (s) | Restore FASTQ (s) | Restore gzip (s) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 68.28% | 1.70 | 0.61 | 1.82 |
| 3 | 60.16% | 1.73 | 0.64 | 1.79 |
| 6 | 55.35% | 1.85 | 0.64 | 1.79 |
| 9 | 54.54% | 1.92 | 0.60 | 1.76 |
| 12 | 54.11% | 2.51 | 0.63 | 1.75 |
| 15 | 53.55% | 5.62 | 0.76 | 1.79 |
| 19 | 52.05% | 11.10 | 0.77 | 1.73 |

Level 9 produced a 9.3% smaller archive than level 3 with 11% more pack
time. Going from level 9 to 15 saved another 1.8% in bytes and took 2.9× as
long to pack. Gzip restore times were close across the tested levels.

### Thread scaling at level 3

| Requested workers | Pack (s / speedup) | Restore FASTQ (s / speedup) | Restore gzip (s / speedup) |
| ---: | ---: | ---: | ---: |
| 1 | 4.24 / 1.00× | 2.70 / 1.00× | 12.19 / 1.00× |
| 2 | 1.72 / 2.46× | 1.39 / 1.95× | 6.24 / 1.95× |
| 4 | 1.70 / 2.49× | 0.77 / 3.51× | 3.22 / 3.79× |
| 8 | 1.73 / 2.46× | 0.64 / 4.19× | 1.79 / 6.81× |
| 12 | 1.72 / 2.47× | 0.59 / 4.60× | 1.45 / 8.40× |
| 16 | 1.74 / 2.43× | 0.66 / 4.07× | 1.30 / 9.40× |

On these inputs, two workers delivered nearly all the measured pack speedup.
Most of the gain for plain FASTQ restore came by eight workers. Gzip restore
continued to improve up to sixteen workers. The archive was 60.16% of input
gzip for 1–12 workers and 60.54% for sixteen, where the memory budget reduced
the target block size.

### Reproducing the sweep

These commands describe the December 10 protocol. Reproducing the published
tables requires the `0e3872d` binary, the 1,024 MiB budget, the 50,000-record
block target, and exact SHA-256 checks against the original decoded FASTQ.
A current FQFold 1.0.0 build uses different defaults and writes `+\n` on every
third line, so the archive sizes, times, and checksums will not match the
tables above.

Build with `cargo build --locked --release -p fqfold-cli` only when measuring
the current source. Sweep levels 1, 3, 6, 9, 12, 15, and 19 at eight requested
workers. At level 3, sweep 1, 2, 4, 8, 12, and 16 requested workers. For the
single-worker level comparison, also measure pack time at levels 6, 9, 12,
and 15. Use new output paths in each trial. The commands for one configuration
are shown below.

```bash
fqfold=./target/release/fqfold
input=data/small-test/M3_R1.fq.gz
threads=8
level=3

time "$fqfold" pack --threads "$threads" --max-mem-mb 1024 \
  --block-records 50000 --level "$level" "$input" reads.ff
time "$fqfold" unpack --threads "$threads" --max-mem-mb 1024 reads.ff plain.fq
time "$fqfold" unpack --threads "$threads" --max-mem-mb 1024 \
  --gzip-level 5 reads.ff restored.fq.gz

gzip -dc "$input" | sha256sum
sha256sum plain.fq
gzip -dc restored.fq.gz | sha256sum
```

## Whole-file gzip round trips

The separate whole-file run on December 10, 2026 used FQFold at git
`d676895` on ten gzip inputs totaling 128.3 GB. That binary predates FF v2
1.0.0. Pack used Zstandard level 3. Unpack restored gzip at level 5. Each
decoded restore had to match the original FASTQ SHA-256. All 40 combinations
of file, requested worker count, and memory budget passed that check. The
archives totaled 69.5 GB, or 54.2% of the original gzip size. At a 1 GiB
budget, eight requested workers gave 1.61× the single-worker pack throughput
and 3.78× the throughput when restoring gzip at level 5. Those speedups
include regular-file I/O. The whole-file run measured FQFold pack and gzip
restore. The matching [prefix](../benchmark/results/prefix-1m/report.md) and
[whole-file](../benchmark/results/full/report.md) reports are in the local
gzip harness results. Current 1.0.0 defaults, plus-line normalization, and
the 8-thread plain-FASTQ comparison are recorded in the sections above.
