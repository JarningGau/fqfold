# FF archive format

FF (`.ff`) preserves full read names, sequences, and quality scores in order.
Each block is an independent zstd frame. Fixed-width integers are little-endian.

## 1. Format version

Writers emit version 3. Readers support versions 2 and 3 and MUST reject
unknown versions and unknown header or block flags. Version 3 changes the
ECC layout only. Gzip wrapping of input or output is outside the archive.
Each restored record includes a generated `+\n` line.

## 2. Magic number

Every archive begins with this 8-byte signature.

```text
46 51 46 4f 4c 44 00 00   =  "FQFOLD\0\0"
```

Readers MUST identify FF by the signature. `.ff` is the conventional filename
extension.

## 3. Archive layout

```text
[header 24 bytes, or 36 with ECC]
  magic[8]
  version_u32          = 3      // also accept 2 with the layout in section 8.3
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
  [redundant ECC locator 28 bytes]
  [ECC stripe entry]*
  [primary ECC locator 28 bytes]
```

Notes:

- `block_records` and `zstd_level` in the header are **hints**. Decoders MUST
  not require them to match block contents.
- A record count of zero marks the start of the totals. The stream MUST end
  immediately after the totals for archives without ECC, or after the ECC
  primary locator for archives with ECC.
- ECC is optional. With flags zero, both the geometry fields in the header and
  the ECC region are absent.
- `records` MUST be at most 256,000. A block may restore at most 56 MiB.
  `container_size` is limited to 56 MiB plus 28 bytes and 12 bytes for each
  of the maximum 256,000 records. `compressed_size` MUST be greater than
  zero and at most the zstd single-frame compression bound for
  `container_size`.
- Readers MUST verify the block header CRC before using the sizes to read or
  decompress a block.
- After decoding all blocks, `total_records` and `total_plain_bytes` MUST equal
  the sums over blocks. `total_plain_bytes` counts restored FASTQ bytes.

### 3.1 Empty input

With zero FASTQ records, the header is followed immediately by totals with
`total_records = 0` and `total_plain_bytes = 0`. An empty ECC archive still
contains one stripe entry and both locators in version 3.

## 4. Uncompressed block container

Each zstd frame decompresses to one container:

```text
flags_u32
id_payload_len_u64
seq_payload_len_u64
qual_payload_len_u64
length_table[records][3] of u32
  // per record: [id_len, seq_len, qual_len]
  // each length includes any stored line terminator
ids || sequences || qualities
```

The payload lengths describe the stored streams. The table describes the
restored lengths. All three restored lengths in every row are positive.

### 4.1 Flag bits

| Bit | Mask | Name | Meaning when set |
|----:|-----:|------|------------------|
| 0 | `0x01` | `PACKED_SEQUENCE` | Sequence packing in `5.1 |
| 1 | `0x02` | `PACKED_QUALITY` | Quality run-length coding in `5.2 |
| 2 | `0x04` | `TRANSPOSED_IDS` | ID transposition in `5.3 |
| 3 | `0x08` | `REFERENCED_SEQUENCES` | In-block sequence references in `5.4 |
| 4 | `0x10` | `NUMERIC_IDS` | Numeric ID templates in `5.5 |
| 5 | `0x20` | `MODELED_QUALITY` | Quality context modeling in `5.6 |

Each stream uses at most one transform. A stream with no transform is
stored raw. Unknown flags and conflicting transforms are invalid.

### 4.2 Reconstructing FASTQ

For each record, emit its ID and sequence slices, the two bytes `0x2B 0x0A`,
and its quality slice. The ID, sequence, and quality slices preserve the
input bytes and their terminators. The footer includes two restored bytes
per record for the generated plus line.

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

### 5.4 In-block sequence references (`REFERENCED_SEQUENCES`)

The payload begins with four unsigned varints giving the byte sizes of
the command, span, substitution, and packed literal streams, in that
order. The streams follow in that order, then the literal exceptions.
All varints in ``5.4–5.6 use unsigned LEB128.

Each sequence line ends in LF. Read one command varint per record.
A command of zero is literal. Otherwise the upper bits (`command >> 2`)
give the positive record distance to an already decoded sequence. Bit 0
chooses its reverse complement and bit 1 indicates a full copy from
source offset zero. Reverse complementation exchanges `A/T` and `C/G`,
reverses the byte order, and leaves other byte values unchanged.

For a full copy, copy `seq_len - 1` bases from the chosen orientation. For
other references read four span varints: destination start, oriented
source start, copy length, and substitution count. Decode literal bases
before and after the copied span. For each substitution read a varint
position delta followed by the replacement byte. The first delta is
relative to the start of the copied span. Later deltas are relative to
the previous substitution position plus one. Append LF to each sequence.

Literal bases form one continuous stream using the `ACTG` 2-bit alphabet
from `5.1, low bits first. The final byte is padded if needed. The
exception stream contains pairs of a varint position delta and a literal
byte. Positions count only literal bases, and deltas use the same
first-position and later-position rules as substitutions.

### 5.5 Numeric ID templates (`NUMERIC_IDS`)

The first byte gives the number of decimal columns (1–32). The template
stores one more literal fragment than columns. Each fragment and then
each numeric column is prefixed by its byte length as a varint.

Reconstruct an ID by alternating template fragments and decimal values
from the columns. Each column starts with previous value zero. For each
record read a tagged varint. The upper bits (`tag >> 1`) store the
ZigZag-coded difference from the previous column value. The low bit
indicates an additional byte giving the leading-zero count. Update the
previous value, write any leading zeros, then write the ordinary decimal
representation of the value. Each resulting numeric field is at most
18 digits.

### 5.6 Quality context modeling (`MODELED_QUALITY`)

The quality and sequence lengths agree for each record. Each quality
line ends in LF. Only bytes before that LF enter the model. The payload
starts with a mode byte and an alphabet-size byte. The alphabet follows
as a table from symbol indices to original bytes. Mode 0 supports up to
8 symbols. Mode 1 uses the 94 printable Phred bytes in ASCII order
(`!` through `~`). For mode 0, one class byte (0–7) follows the alphabet
for each record. These are encoder classification hints stored explicitly.

Next comes the model table byte length as a varint and then the table.
Each active context contains a varint index gap and a one-byte count of
symbols with positive frequency. The first gap is relative to zero.
Later gaps are relative to the previous context index plus one. Each
symbol is stored as a byte index. Its frequency follows as a varint,
except for the last symbol, whose frequency brings the row total to 1024.
Cumulative frequencies follow the stored order of symbols.

The two previous symbol indices (`p1`, `p2`) start at the alphabet size for
each record. The position area is 0 for positions below 12, 1 for positions
12–23, 3 for the final 12 positions after those tests, and 2 otherwise.
Positions are zero-based. The context index is computed as follows.

- Mode 0 uses `((p1 * (alphabet_size + 1) + p2) * 4 + area) * 8 + class`.
- Mode 1 uses `((p1 * 24 + floor(p2 / 4)) * 4 + area) * 4 + base`, where
  `base` is `(sequence_byte >> 1) & 3` at the current position.

Four rANS streams follow the table. Each stores the renormalization
byte count as a varint, the initial `u32` state, and the indicated bytes.
Stream `i` handles records whose zero-based index modulo 4 is `i`. For
each symbol, let `slot = state & 1023` and find the symbol whose frequency
interval contains `slot`. Update the state to
`freq * (state >> 10) + slot - cumulative_freq`. If the result is below
32,768, shift it left 16 bits and insert the next little-endian `u16`
from that stream. After the expected records, each stream must be fully
consumed and have state 32,768.

## 6. zstd framing

- Each block’s `compressed` field is a complete zstd frame.
- Writers enable zstd **content checksum**.
- `container_size` is the exact uncompressed container length. Readers
  MUST verify it after decompression.

## 7. FASTQ input model

- Records consist of four successive lines. The encoder consumes the
  whole third line and omits it from storage.
- Stored line lengths include the terminating `\n` when present. A CR
  before LF on a stored line is preserved.
- Truncation mid-record is invalid input for writers. A normalized record
  may use at most 16 MiB, counting the generated plus line.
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

### 8.2 Version 3 ECC region

The ECC region starts at the end of the protected region with the redundant
locator. Stripe entries follow in stripe order, starting at index zero.
The primary locator ends at EOF. All CRC fields use
CRC-32/ISO-HDLC (the same CRC polynomial and parameters used by gzip).

```text
[stripe entry]
  primary_table[table_size]
  parity[parity_slices][65536]
  redundant_table[table_size]

[checksum table]
  data_crc32[64]                   // CRC per zero-padded data slice
  parity_crc32[parity_slices]      // CRC per full parity slice
  table_crc32_u32                  // CRC of the two arrays as stored

[locator 28 bytes]
  magic[8]                         = "FFECC2\0\0"
  protected_len_u64                // bytes from offset 0 through the end of the totals
  parity_slices_u32                // must match the archive header
  protected_crc32_u32              // CRC over the complete protected region
  locator_crc32_u32                // CRC of the preceding 24 locator bytes
```

Both locators have identical bytes. A stripe's two tables also have identical
bytes. Each pair of tables and the pair of locators have at least 65,536
intervening bytes, even with one parity slice. A contiguous overwrite of at
most 65,536 bytes cannot hit both copies of the same metadata. The affected
data and parity slices still count toward their stripe's recovery budget.

The table size is `4 * (65 + parity_slices)` bytes. The entry size is
`2 * table_size + 65536 * parity_slices` bytes. There are
`ceil(protected_len / 4194304)` entries, and entry `i` begins at
`protected_len + 28 + i * entry_size`. The file length must equal
`protected_len + entry_count * entry_size + 56`.

To find the redundant locator independently of the header and primary
locator, subtract 56 from the file length to obtain `B`. For each of the 16
supported parity counts, compute `n = ceil(B / (4194304 + entry_size))` and
`L = B - n * entry_size`. Probe offset `L` if `L >= 56` and
`ceil(L / 4194304) == n`. A valid candidate must have the version 3
locator magic, a matching CRC, the probed length and parity, and geometry
that accounts for the complete file length.

### 8.3 Version 2 ECC region

Version 2 uses one table immediately before each stripe's parity slices
and a single locator at EOF with magic `FFECC1\0\0`. The entry size is
`table_size + 65536 * parity_slices`. Entry `i` begins at
`protected_len + i * entry_size`, and the file length must equal
`protected_len + entry_count * entry_size + 28`. The table fields, locator
fields, and Reed–Solomon encoding otherwise follow sections 8.1 and 8.2.
A damaged version 2 locator or table prevents repair.

### 8.4 Validation and repair

- Streaming unpack validates the zstd frames, decoded totals, all copies of
  the ECC metadata, parity CRCs, and CRC of the protected bytes. Unpack
  rejects damaged metadata and may emit FASTQ before reaching the end of
  the archive. Callers using stdout must check the command's exit status.
- Audit and repair use the intact copy if the other is unreadable, fails its
  CRC, or, for a locator, has invalid geometry. When two valid copies
  disagree, both copies are unusable, or multiple valid redundant locator
  candidates are found, audit and repair fail explicitly. Repair requires
  the original file length.
- Audit reports damaged metadata copies along with affected stripes and
  slices. Stripe and slice indices start at zero, with separate data and
  parity indices. If data slices match, audit also checks the protected
  region CRC.
- Each mismatched or unreadable slice uses one slot of the stripe's parity
  budget. Repair reconstructs missing data and regenerates missing parity,
  verifies the reconstructed slices and the protected-region CRC, and
  regenerates the metadata in a new file with the original format version.
  Metadata replacement uses no parity slots.
- The default of two parity slices adds about 3.14% per full stripe, plus 56
  bytes per archive. Compared with version 2 ECC, the additional cost is
  268 bytes per stripe and 28 bytes per archive at default parity. A short
  final stripe uses a full ECC entry.

### 8.5 Salvage

Salvage is a recovery operation on existing v2 and v3 files. It does not
declare the input archive valid. The requirements for normal unpack, audit
and repair remain unchanged.

1. Establish FF identity through a supported header or validated ECC locator.
   Use the ordinary locator selection first. A cut v3 tail can leave a
   CRC-valid redundant locator at its own protected length. With neither
   locator usable, try the header geometry and length, checking for a
   valid table or plausible totals at predicted offsets. Inferred geometry
   supplies no protected CRC.
2. For each located stripe use the existing table selection, slice CRCs,
   parity budget and recovery checks. Discard failed reconstructions. Raw
   bytes from a stripe with unusable tables or excess damage remain eligible
   for independent block validation. A failed slice can overlap multiple
   blocks even if only one block changed.
3. Scan forward across stripe boundaries. FF has no block signature. When a
   header is lost, search for zstd magic and check the preceding 24 bytes.
   Require the FF header CRC and size limits, exactly one checksummed zstd
   frame, successful checksum verification during decompression, the exact
   container size, valid transforms and complete FASTQ records. Require
   identifiers beginning with `@` and equal sequence and quality lengths
   excluding line endings. Write the entire verified block in physical order
   or skip it. Never deduplicate by name or read content.
4. Exclude the ECC tail from block scanning. In particular, parity can
   contain copies of real blocks. If the tail cannot be located, use matching
   totals at a block boundary and disallow resynchronization in the possible
   parity region. This can sacrifice reads after combined damage and truncation.

The CLI streams coalesced ranges to stderr and optionally to the JSON
`ranges` array. `start` is inclusive and `end` exclusive in archive bytes.
Each range has a status, reason and identified block count. A gap has
`blocks=0` because it can hide an unknown number of headers. In `summary`,
`total_blocks` counts identified blocks only. `ecc_recovered_blocks` counts
blocks whose own bytes needed correction. A structurally readable frame
without its required checksum is unverifiable. Failed frame, transform and
FASTQ checks are irrecoverable.

Totals are trusted when verified by covering slice checksums or the
protected CRC, or corroborated by a continuous chain of CRC-checked headers
and consistent restored sizes. A missing or inconsistent count yields JSON
`null` for original and lost records. Exit 0 indicates complete FASTQ recovery,
3 retains partial or uncertain output, 1 means failure and 2 means invalid
usage. Checksums detect accidental damage. FF has no authenticated block
identity, ordinal or per-record checksum to verify a deliberate substitution,
reordering or the contents of a broken frame.

## 9. Conformance checklist for alternate implementations

An FF decoder meets the following requirements.

1. Rejects an invalid signature, version, or block flag.
2. Reads the header, blocks, totals, and any ECC region as specified.
3. Restores names, sequences, and qualities in order with generated plus lines.
4. Validates the totals and rejects trailing bytes.
5. For ECC archives, verifies the protected bytes and ECC region.

An FF v3 writer emits archives that meet these rules and uses only the flags
defined in this specification.

## 10. Document history

| Date | Change |
|------|--------|
| 2026-12-10 | FF v1 specifies the streaming archive with optional stripe ECC. |
| 2026-12-14 | FF v2 omits the plus stream and adds ID, sequence, and quality transforms. |
| 2026-12-14 | FF v3 adds redundant ECC locators and per-stripe checksum tables. |
