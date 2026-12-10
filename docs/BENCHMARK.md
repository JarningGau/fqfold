# FQFold benchmarks

## Parameter sweep on `data/small-test`

The December 10, 2026 run used four gzip inputs (`M3_R1`, `M3_R2`, `Z252_R1`,
and `Z252_R2`) totaling 242.2 MB compressed and 1,564 MB decoded. It used
FQFold at `0e3872d`, built in release mode, and an Intel Core i9-13900K on WSL2.
Each timed command ran with the same CPU affinity across 16 visible logical
CPUs, a 1,024 MiB approximate memory budget, and a target of 50,000 records
per block. The reported thread counts are requested workers. At a 1,024 MiB
budget, levels 15 and above use at most seven compression workers.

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

Build with `cargo build --locked --release -p fqfold-cli`. Sweep levels 1, 3,
6, 9, 12, 15, and 19 at eight requested workers. At level 3, sweep 1, 2, 4,
8, 12, and 16 requested workers. For the single-worker level comparison,
also measure pack time at levels 6, 9, 12, and 15. Use new output paths in
each trial. The commands for one configuration are shown below.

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

The separate whole-file run used FQFold at `d676895` on ten gzip inputs
totaling 128.3 GB. All 40 combinations of file, requested worker count, and
memory budget passed the FASTQ SHA-256 check. With Zstandard level 3, the
archives totaled 69.5 GB, or 54.2% of the original gzip size. At a 1 GiB
budget, eight requested workers gave 1.61× the single-worker pack throughput
and 3.78× the throughput when restoring gzip at level 5. Those speedups
include regular-file I/O. The whole-file run measured FQFold pack and gzip
restore.
