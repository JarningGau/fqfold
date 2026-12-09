# FF archive format

FF (`.ff`) stores lossless FASTQ in independently compressed zstd blocks. All
multi-byte integers are little-endian.

## 1. Format version

Writers emit version 1. Readers MUST reject unknown versions and block flags.
The format is under development and may change. Gzip wrapping of input or output
is outside the archive. The decoded archive contains the original plain FASTQ
bytes.

## 2. Magic number

Every archive begins with this 8-byte signature.

```text
46 51 46 4f 4c 44 00 00   =  "FQFOLD\0\0"
```

Readers MUST identify FF by the signature. `.ff` is the conventional filename
extension.

## 3. Version 1 layout

```text
[header 20 bytes]
  magic[8]
  version_u32          = 1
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

## 4. Uncompressed block container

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

### 4.1 Flag bits

| Bit | Mask | Name | Meaning when set |
|----:|-----:|------|------------------|
| 0 | `0x1` | `PACKED_SEQUENCE` | Sequence payload uses §5.1 packing |
| 1 | `0x2` | `PACKED_QUALITY` | Quality payload uses §5.2 packing |
| 2 | `0x4` | `TRANSPOSED_IDS` | ID payload uses §5.3 transpose |

Any other bit set → corrupt archive.

Writers MAY leave a transform unset when the packed form is not smaller or the
eligibility rules fail. Plus lines are never transformed.

### 4.2 Reconstructing FASTQ

For each record `i` in order, emit four slices from the four restored streams
with lengths from `length_table[i]`. The concatenation MUST equal the original
FASTQ bytes for that record (including `\n` or `\r\n` as present).

## 5. Optional transforms

Transforms are reversible and applied before zstd. Decoder algorithms below are
normative; encoder eligibility heuristics MAY be stricter (skip when not
profitable) but MUST produce payloads the decoder accepts.

### 5.1 Sequence packing (`PACKED_SEQUENCE`)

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

### 5.2 Quality packing (`PACKED_QUALITY`)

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

### 5.3 ID transpose (`TRANSPOSED_IDS`)

Eligible only when every ID length equals `width` with `1 ≤ width ≤ 256` and
the block has at least 32 records (encoder heuristic; decoder only needs equal
widths if the flag is set).

IDs are stored column-major over the block, in tiles of at most 256 records:

- Logical rows are consecutive ID lines of `width` bytes each.
- For each tile `[start, end)`, column `c`’s bytes for those rows are written
  contiguously into the column-major buffer at the positions corresponding to
  those rows.

Decode inverts the same tiling.

## 6. zstd framing

- Each block’s `compressed` field is a complete zstd frame.
- Writers enable zstd **content checksum**.
- `container_size` is the exact uncompressed container length. Readers
  MUST verify it after decompression when the field is present.

## 7. FASTQ input model

- Records are four successive reads of `read_until(0x0A)`.
- Line lengths include the terminating `\n` when present. A CR before LF is
  part of the line bytes and is preserved.
- Truncation mid-record is invalid input for writers.
- Parallelism and block sizing are encoder choices; they do not change the
  container grammar above.

## 8. Conformance checklist for alternate implementations

An FF v1 decoder meets the following requirements.

1. Rejects an invalid signature, version, or block flag.
2. Reads the header, blocks, and footer as specified.
3. Restores the FASTQ bytes provided to the encoder.
4. Validates the footer totals and rejects trailing bytes.

An FF v1 writer emits archives that meet these rules and uses only the flags
defined in this specification.

## 9. Document history

| Date | Change |
|------|--------|
| 2026-12-10 | FQFold adopts `.ff`, a new signature, and version 1 for its streaming archive. |
