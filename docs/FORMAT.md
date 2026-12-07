# NYXFQ archive format

**Status:** descriptive specification of the on-disk format implemented by this
repository.  
**Language:** all multi-byte integers are little-endian unless noted.  
**Scope:** lossless FASTQ only. This format is **not** the upstream OpenZL NYX
`.nyx` archive and is **not** wire-compatible with it.

NYXFQ was inspired by ideas in the
[NYX paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13648360/) (format-aware
stream splitting before a general codec). The container, transforms, and
entropy backend here are independent.

| | This format (`.nyxfq`) | Upstream NYX (`.nyx`) |
|---|---|---|
| Magic / product | `NYXFQ1` | OpenZL-backed NYX container |
| Entropy codec | zstd frames | OpenZL graphs / models |
| Writer in this repo | yes (v2) | no — use upstream `nyx` |

Readers and alternative implementations SHOULD treat this document as the
contract. When this document and the Rust code disagree, open an issue; the
intent is for both to converge on this text.

## 1. Stability policy

1. **Writers in this repository emit version 2 only.**
2. **Readers MUST accept version 1 and version 2.**
3. Existing v2 field layouts and flag bit meanings are frozen. New optional
   transforms use previously unused flag bits. Incompatible layout changes
   require a new `version` value; old readers MUST reject unknown versions.
4. Unknown flag bits in a block MUST cause a hard decode failure (do not ignore).
5. Gzip wrapping of input or output is outside the archive. The archive always
   stores **plain FASTQ bytes** (byte-exact round trip of the FASTQ text).

## 2. Magic number

Every archive begins with an 8-byte magic:

```text
4e 59 58 46 51 31 00 00   =  "NYXFQ1\0\0"
```

If the magic does not match, the file is not NYXFQ. File extensions (`.nyxfq`)
are conventional; detectors MUST use the magic.

## 3. Version 2 layout (current writer)

```text
[header 16 bytes]
  magic[8]
  version_u32          = 2
  block_records_u32    // encoder hint: target records per block (informational)
  zstd_level_i32       // encoder hint: zstd level used (informational)

[block]*
  records_u32          // > 0
  compressed_size_u64
  container_size_u64   // uncompressed size of the zstd payload
  compressed[compressed_size]   // one zstd frame, content checksum enabled

[footer 20 bytes]
  records_u32          = 0      // end sentinel
  total_records_u64
  total_plain_bytes_u64
```

Notes:

- `block_records` and `zstd_level` in the header are **hints**. Decoders MUST
  not require them to match block contents.
- A block with `records == 0` is the footer. After the footer, the stream MUST
  end (no trailing bytes).
- `compressed_size` MUST be greater than zero.
- After decoding all blocks, `total_records` and `total_plain_bytes` MUST equal
  the sums over blocks. `total_plain_bytes` counts restored FASTQ bytes.

### 3.1 Empty input

Zero FASTQ records produce: header, then footer with
`total_records = 0` and `total_plain_bytes = 0` (no data blocks).

## 4. Version 1 layout (legacy, read-only)

```text
[header]
  magic[8]
  version_u32          = 1
  block_records_u32
  zstd_level_u32       // same 8-byte options slot as v2
  flags_u32            // archive-level; readers MAY ignore
  total_plain_size_u64 // 0 means “do not validate size”
  total_records_u64

[block]*               // exactly total_records records across all blocks
  records_u32
  compressed_size_u64
  compressed[compressed_size]
```

Differences from v2:

- Totals live in the header; there is **no** footer.
- Blocks have **no** `container_size` field.
- Uncompressed containers have **no** transform header (see §5); flags are
  treated as zero (raw ID / sequence / plus / quality payloads).

## 5. Uncompressed block container (v2)

Each zstd frame decompresses to one container:

```text
flags_u32
seq_payload_len_u64     // size of the sequence field as stored (packed or raw)
qual_payload_len_u64    // size of the quality field as stored (packed or raw)
length_table[records][4] of u32
  // per record: [id_len, seq_len, plus_len, qual_len]
  // each length includes the line terminator bytes as stored in the FASTQ
ids || sequences || plus || qualities
```

Field concatenation order is always ID stream, sequence stream, plus stream,
quality stream. Lengths in the table describe the **restored** (unpacked /
untransposed) line sizes, including terminators.

### 5.1 Flag bits

| Bit | Mask | Name | Meaning when set |
|----:|-----:|------|------------------|
| 0 | `0x1` | `PACKED_SEQUENCE` | Sequence payload uses §6.1 packing |
| 1 | `0x2` | `PACKED_QUALITY` | Quality payload uses §6.2 packing |
| 2 | `0x4` | `TRANSPOSED_IDS` | ID payload uses §6.3 transpose |

Any other bit set → corrupt archive.

Writers MAY leave a transform unset when the packed form is not smaller or the
eligibility rules fail. Plus lines are never transformed.

### 5.2 Reconstructing FASTQ

For each record `i` in order, emit four slices from the four restored streams
with lengths from `length_table[i]`. The concatenation MUST equal the original
FASTQ bytes for that record (including `\n` or `\r\n` as present).

## 6. Optional transforms

Transforms are reversible and applied before zstd. Decoder algorithms below are
normative; encoder eligibility heuristics MAY be stricter (skip when not
profitable) but MUST produce payloads the decoder accepts.

### 6.1 Sequence packing (`PACKED_SEQUENCE`)

Alphabet for packed bases: `A=0, C=1, T=2, G=3` (note: **ACTG** order, not ACGT).

Each record’s sequence field MUST end with a single `0x0A` (`\n`) byte for
packing to apply. The payload layout is:

```text
tail[records]                 // 1 byte per record
packed_bases...               // 2-bit groups for each record’s prefix
exception*                    // 0 or more patches: u32_le offset + u8 byte
```

Per record:

1. Let `bases` be the sequence line without the final `\n`.
2. Optionally encode a **terminal homopolymer** of length `run` (`4 ≤ run ≤ 63`)
   of base `b ∈ {A,C,T,G}`:
   - `tail = (code(b) << 6) | run`
   - The packed prefix is `bases` without that trailing run.
   - If no such run is used, `tail = 0` and the prefix is all of `bases`.
3. Pack the prefix in groups of 4 bases into bytes:
   `byte = c0 | (c1<<2) | (c2<<4) | (c3<<6)`.
   Missing bases in the last group are treated as `A` for packing only.
4. Any non-`ACTG` byte in the prefix is still packed with its low 2 bits masked
   during step 3, then corrected by an **exception**: little-endian `u32`
   offset into the fully restored sequence stream (including `\n` bytes of
   prior records), followed by the original byte.

Decode: expand 2-bit groups for each record’s prefix length
`seq_len - 1 - run`, append `run` copies of `BASES[tail>>6]`, append `\n`, then
apply exceptions in order.

### 6.2 Quality packing (`PACKED_QUALITY`)

Markov-style run-length coding over the entire quality stream (including `\n`):

```text
symbol_stream_size[256] of u32_le
symbol_streams[0..255]          // concatenation; stream i has symbol_stream_size[i] bytes
run_length_streams[0..255]      // same total token count as all symbol streams
```

Encoding model:

- Start with `previous = 0`.
- Repeatedly take the next run of identical byte `symbol`, length `run` with
  `1 ≤ run ≤ 255` (longer runs become adjacent tokens).
- Append `symbol` to `symbols[previous]`.
- Append `run` to `lengths[symbol]`.
- Set `previous = symbol`.

Decoding walks the same state machine until the expanded length equals the
sum of quality lengths from the length table.

### 6.3 ID transpose (`TRANSPOSED_IDS`)

Eligible only when every ID length equals `width` with `1 ≤ width ≤ 256` and
the block has at least 32 records (encoder heuristic; decoder only needs equal
widths if the flag is set).

IDs are stored column-major over the block, in tiles of at most 256 records:

- Logical rows are consecutive ID lines of `width` bytes each.
- For each tile `[start, end)`, column `c`’s bytes for those rows are written
  contiguously into the column-major buffer at the positions corresponding to
  those rows.

Decode inverts the same tiling.

## 7. zstd framing

- Each block’s `compressed` field is a complete zstd frame.
- Writers enable zstd **content checksum**.
- `container_size` (v2) is the exact uncompressed container length. Readers
  MUST verify it after decompression when the field is present.

## 8. FASTQ input model

- Records are four successive reads of `read_until(0x0A)`.
- Line lengths include the terminating `\n` when present. A CR before LF is
  part of the line bytes and is preserved.
- Truncation mid-record is invalid input for writers.
- Parallelism and block sizing are encoder choices; they do not change the
  container grammar above.

## 9. Conformance checklist for alternate implementations

A decoder is NYXFQ-compatible if it:

1. Rejects bad magic and unknown versions.
2. Reads v1 and v2 as specified.
3. Rejects unknown flag bits.
4. Restores plain FASTQ **byte-identical** to the encoder input for all
   archives produced by this repository’s release writer.
5. Validates v2 footer totals (and v1 totals when `total_plain_size ≠ 0`).

A writer is NYXFQ v2-compatible if its archives decode under those rules and
use only the flag bits defined here.

## 10. Document history

| Date | Change |
|------|--------|
| 2026-12-08 | Initial public specification matching the Rust implementation (v1 read / v2 write). |
