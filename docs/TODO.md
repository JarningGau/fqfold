# TODO: Optional stripe ECC + audit/repair

## Goal

Cold-archive workflow (no need to keep today’s FF v1 wire-compatible; repo is pre-production):

```text
fqfold pack --ecc reads.fq.gz reads.ff
# years later, copy to HPC …
fqfold unpack reads.ff reads.fq.gz          # fails on bitrot / bad sectors
fqfold audit reads.ff                       # report damaged slices/stripes
fqfold repair reads.ff -o reads.fixed.ff    # write a new file; never mutate source
fqfold unpack reads.fixed.ff reads.fq.gz    # success
```

## Decisions (locked)

- True repair (Reed-Solomon), not detect-only / salvage-skip.
- ECC **off by default**; cold backup opts in via `pack --ecc` / `--ecc-parity N`.
- Default overhead **~3–5%** (mirror fqcore-ish: 64 KiB slices, 64 data + **2** parity ≈ 3.125%).
- `repair` always writes a **new** output path; source `.ff` stays read-only.
- **No FF v1 compatibility.** Replace/bump to **FF v2** in `docs/FORMAT.md` and code (`FORMAT_VERSION = 2`).
- ECC protects **on-disk archive bytes** (compressed blocks / file payload), not decoded FASTQ.

## Format sketch (FF v2)

```text
[header]
  magic FQFOLD\0\0
  version = 2
  flags (ECC_ENABLED, …)
  ecc params when enabled: slice_bytes, data_slices_per_stripe, parity_slices
  existing hints: block_records, zstd_level, …

[data region]
  independent zstd blocks (same field-split container idea as today)

[ecc region]   # only if ECC_ENABLED
  stripe RS over fixed physical slices of the protected byte range
  per-stripe parity + small directory / checksums for audit localization

[footer]
  totals + optional whole-archive seal for fast integrity check
```

Open detail for implementer: exact protected range (e.g. data region only vs header+data) and directory layout—keep it simple, document in `FORMAT.md`.

## CLI

| Command | Behavior |
|---------|----------|
| `pack --ecc` | Enable ECC with default parity 2 |
| `pack --ecc-parity N` | Implies ECC; `N` in a small range (e.g. 1..=16); `N=0` = off |
| `audit <in.ff>` | Read-only; exit 0 if healthy; non-zero if damage / missing ECC when needed; print stripe/slice report |
| `repair <in.ff> -o <out.ff>` | Require ECC archive; reconstruct repairable damage; refuse in-place; leave source untouched |
| `unpack` | Unchanged UX; on ECC archives, fail clearly if data region is corrupt (point user to `audit`/`repair`) |

Non-ECC v2 archives: no ecc region; `audit` reports “no ECC”; `repair` errors with a clear message.

## Implementation checklist

1. Spec: rewrite `docs/FORMAT.md` for FF v2 + optional ECC region; note in `docs/design.md` that recovery is no longer “future only”.
2. Library: ECC encode path during `pack` when enabled; decode/verify helpers for `audit`/`repair` (crate like `reed-solomon-simd` is fine).
3. CLI: wire `audit` + `repair`; extend `pack` flags; keep defaults so non-`--ecc` packs stay lean.
4. Tests: synthetic bit flips / zeroed slices within repair budget → `repair` then byte-identical FASTQ; beyond budget → clear failure; no-ECC `repair` rejected; source file unchanged after `repair`.
5. Docs: short README section for the cold-backup workflow above; mention ~3% default overhead and that ECC does **not** replace a second copy for whole-disk loss.
6. Follow repo `AGENTS.md`: after code changes, update docs and refresh `dist/` binaries.

## Out of scope (this pass)

- fqcore multi-channel, `exec`, `resume`, `slice`
- In-place repair
- Sidecar `.ff.ecc`
- Guaranteeing recovery of large contiguous wipe or total drive failure
