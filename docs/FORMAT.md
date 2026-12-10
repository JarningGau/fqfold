# FF archive format

FF (`.ff`) stores lossless FASTQ in independently compressed zstd blocks. All
multi-byte integers are little-endian.

## 1. Format version

Writers emit version 2. Readers MUST reject other versions, including FF v1,
and unknown header or block flags. The format is under development and may
change. Gzip wrapping of input or output is outside the archive. The decoded
archive contains the original plain FASTQ bytes.

## 2. Magic number

Every archive begins with this 8-byte signature.

```text
46 51 46 4f 4c 44 00 00   =  "FQFOLD\0\0"
```

Readers MUST identify FF by the signature. `.ff` is the conventional filename
extension.

## 3. Version 2 layout

```text
[header 24 bytes, or 36 with ECC]
  magic[8]
  version_u32          = 2
  block_records_u32    // encoder hint: target records per block (informational)
  zstd_level_i32       // encoder hint: zstd level used (informational)
  flags_u32            // bit 0: ECC_ENABLED
  if ECC_ENABLED:
    slice_bytes_u32    = 65536
    data_slices_u32    = 64
    parity_slices_u32  // 1 through 16

[block]*
  records_u32          // > 0
  compressed_size_u64
  container_size_u64   // uncompressed size of the zstd payload
  header_crc32_u32      // CRC-32/ISO-HDLC of the three preceding fields
  compressed[compressed_size]   // one zstd frame, content checksum enabled

[totals 20 bytes]
  records_u32          = 0      // end sentinel
  total_records_u64
  total_plain_bytes_u64

if ECC_ENABLED:
  [ECC stripe entry]*
  [ECC locator 28 bytes]
```

Notes:

- `block_records` and `zstd_level` in the header are **hints**. Decoders MUST
  not require them to match block contents.
- A record count of zero marks the start of the totals. The stream MUST end
  immediately after the totals for archives without ECC, or after the ECC
  locator for archives with ECC.
- ECC is optional. With flags zero, both the geometry fields in the header and
  the ECC region are absent.
- `compressed_size` MUST be greater than zero.
- Readers MUST verify the block header CRC before using the sizes to read or
  decompress a block.
- After decoding all blocks, `total_records` and `total_plain_bytes` MUST equal
  the sums over blocks. `total_plain_bytes` counts restored FASTQ bytes.

### 3.1 Empty input

With zero FASTQ records, the header is followed immediately by totals with
`total_records = 0` and `total_plain_bytes = 0`. An empty ECC archive still
contains one stripe entry and a locator.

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
4. For each non-`ACTG` byte in the prefix, FQFold uses placeholder code `3`
   and appends an exception. The exception contains a little-endian `u32`
   offset into the restored sequence stream, counting the `\n` bytes of
   prior records, followed by the original byte.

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

With this flag set, every ID length must equal `width` with `1 ≤ width ≤ 256`.
The writer uses the transform only for blocks with at least 32 records.

The payload is column-major across the entire block. Byte `c` of ID line `r`
is stored at offset `c * records + r`, using zero-based indices and including
the ID line terminators. The implementation processes up to 256 rows at a
time when copying bytes to and from these offsets.

## 6. zstd framing

- Each block’s `compressed` field is a complete zstd frame.
- Writers enable zstd **content checksum**.
- `container_size` is the exact uncompressed container length. Readers
  MUST verify it after decompression.

## 7. FASTQ input model

- Records are four successive reads of `read_until(0x0A)`.
- Line lengths include the terminating `\n` when present. A CR before LF is
  part of the line bytes and is preserved.
- Truncation mid-record is invalid input for writers.
- Parallelism and block sizing are encoder choices; they do not change the
  container grammar above.

## 8. Optional stripe ECC

### 8.1 Protected bytes and parity

The protected region starts at file offset zero and ends immediately after
`total_plain_bytes`. It includes the archive header, every block header and
compressed payload, and the totals. Divide these bytes into consecutive
65,536-byte slices, then group them into stripes of 64 data slices. For the
final stripe, append conceptual zero bytes up to 4 MiB. The padding is used
for parity and checksums and takes no space in the file.

Each stripe has the configured number of Reed–Solomon parity slices of
65,536 bytes. Parity uses the systematic GF(2¹⁶) Leopard-RS encoding from
[`reed-solomon-simd` 3.1](https://docs.rs/reed-solomon-simd/3.1.0/reed_solomon_simd/),
with its default rate, using data slices in file order. Parity slices are
stored in encoder index order.

### 8.2 ECC region

The ECC region starts at the end of the protected region. Stripe entries
are laid out in stripe order, starting at index zero. All CRC fields use
CRC-32/ISO-HDLC (the same CRC polynomial and parameters used by gzip).

```text
[stripe entry]
  data_crc32[64]                   // CRC per zero-padded data slice
  parity_crc32[parity_slices]      // CRC per full parity slice
  table_crc32_u32                  // CRC of the two arrays as stored
  parity[parity_slices][65536]

[locator 28 bytes]
  magic[8]                         = "FFECC2\0\0"
  protected_len_u64                // bytes from offset 0 up to the first stripe entry
  parity_slices_u32                // must match the archive header
  protected_crc32_u32              // CRC over the complete protected region
  locator_crc32_u32                // CRC of the preceding 24 locator bytes
```

The number of entries is `ceil(protected_len / 4194304)`. The stored entry
size is `4 * (65 + parity_slices) + 65536 * parity_slices`. Entry `i` begins
at `protected_len + i * entry_size`. The locator must be at EOF and its size
calculation must match the actual file length.

### 8.3 Validation and repair

- Streaming unpack validates the zstd frames, decoded totals, ECC table
  and parity CRCs, locator, and CRC of the protected bytes. It can emit
  FASTQ before reaching the end of the archive. Callers using stdout must
  check the command's exit status.
- A seekable reader can find the ECC region using the locator even if the
  archive header is damaged. Audit checks each on-disk data and parity
  slice. It reports stripe and slice indices starting at zero, with separate
  data and parity indices. If slices match, audit also checks the protected
  region CRC.
- Each mismatched or unreadable slice uses one slot of the stripe's parity
  budget. Repair reconstructs missing data and regenerates missing parity,
  checks recovered CRCs, and writes to a new file only. The checksum tables
  and locator must be readable and pass their CRCs for repair.
- The default of two parity slices adds about 3.13% per full stripe, plus one
  locator per file. A short final stripe uses the same ECC entry size as a
  full stripe, so very small archives incur a larger relative overhead.

## 9. Conformance checklist for alternate implementations

An FF v2 decoder meets the following requirements.

1. Rejects an invalid signature, version, or block flag.
2. Reads the header, blocks, totals, and any ECC region as specified.
3. Restores the FASTQ bytes provided to the encoder.
4. Validates the totals and rejects trailing bytes.
5. For ECC archives, verifies the protected bytes and ECC region.

An FF v2 writer emits archives that meet these rules and uses only the flags
defined in this specification.

## 10. Document history

| Date | Change |
|------|--------|
| 2026-12-10 | FF v2 adds optional stripe ECC for archive auditing and repair. |
| 2026-12-10 | FQFold adopts `.ff`, a new signature, and version 1 for its streaming archive. |
