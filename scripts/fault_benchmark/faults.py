"""Construct disjoint half-open byte edits against a healthy FF v3 layout."""

import math
import random
import struct
import zlib
from contextlib import contextmanager
from dataclasses import dataclass
from decimal import Decimal
from typing import NamedTuple

SLICE = 65536
STRIPE = 64 * SLICE
COPIES = ("primary", "redundant", "both")
METADATA = ["header", "hints", "totals", "block-header"] + [
    f"{kind}-{copy}" for kind in ("locator", "table") for copy in COPIES
]
INDEPENDENT = {"bit", "burst", "distributed", "truncate"}


class Inapplicable(Exception):
    """A valid request that cannot fit this archive."""


@dataclass
class Layout:
    protected: int
    parity: int
    blocks: list

    @property
    def stripes(self):
        return (self.protected + STRIPE - 1) // STRIPE if self.parity else 0

    @property
    def table(self):
        return 4 * (65 + self.parity)

    @property
    def entry(self):
        return 2 * self.table + self.parity * SLICE

    def entry_start(self, i):
        return self.protected + 28 + i * self.entry

    @property
    def size(self):
        return self.entry_start(self.stripes) + 28 if self.parity else self.protected

    @classmethod
    def read(cls, path, parity):
        blocks = []
        with path.open("rb") as f:
            magic, version, _, _, flags = struct.unpack("<8sIIII", f.read(24))
            if (magic, version, flags) != (b"FQFOLD\0\0", 3, int(parity > 0)):
                raise ValueError("expected FF v3 with requested ECC flags")
            if parity and struct.unpack("<III", f.read(12)) != (SLICE, 64, parity):
                raise ValueError("unexpected ECC geometry")
            while True:
                start = f.tell()
                records = struct.unpack("<I", f.read(4))[0]
                if not records:
                    break
                length, plain, crc = struct.unpack("<QQI", f.read(20))
                if (
                    not length
                    or zlib.crc32(struct.pack("<IQQ", records, length, plain)) != crc
                ):
                    raise ValueError("invalid healthy block header")
                f.seek(length, 1)
                blocks.append((start, f.tell()))
            layout = cls(start + 20, parity, blocks)
            if layout.size != path.stat().st_size:
                raise ValueError("unexpected FF length")
            if parity:
                f.seek(layout.protected)
                locator = f.read(28)
                f.seek(-28, 2)
                if locator != f.read(28) or struct.unpack("<8sQI", locator[:20]) != (
                    b"FFECC2\0\0",
                    layout.protected,
                    parity,
                ):
                    raise ValueError("invalid FF v3 locators")
            return layout


class Edit(NamedTuple):
    start: int
    end: int
    mask: int = 255  # XOR; zero means delete the tail


def plan(layout, model, level, seed):
    rng = random.Random(seed)
    size = layout.size
    if model == "healthy":
        return []
    if model == "metadata":
        if level == "header":
            start = rng.randrange(12)
        elif level == "hints":
            start = rng.randrange(12, 20)
        elif level == "totals":
            start = rng.randrange(layout.protected - 16, layout.protected)
        elif level == "block-header":
            start = rng.choice(layout.blocks)[0] + rng.randrange(24)
        else:
            kind, copy = level.split("-")
            if kind == "locator":
                pair = (size - 28, layout.protected)
                offset = rng.randrange(28)
            else:
                start = layout.entry_start(rng.randrange(layout.stripes))
                pair = (start, start + layout.entry - layout.table)
                offset = rng.randrange(layout.table)
            return sorted(
                Edit(pos + offset, pos + offset + 1)
                for pos, which in zip(pair, COPIES)
                if copy in (which, "both")
            )
        return [Edit(start, start + 1)]
    if model == "distributed":
        count, width = map(int, level.split("x"))
        # Choose gaps by sampling compressed coordinates without replacement.
        if count * width + count - 1 > size:
            raise Inapplicable("regions do not fit")
        offsets = sorted(rng.sample(range(size - count * width + 1), count))
        return [Edit(x + i * width, x + (i + 1) * width) for i, x in enumerate(offsets)]
    if model == "truncate":
        n = math.ceil(Decimal(level) * size) if "." in level else int(level)
        if n > size:
            raise Inapplicable("truncation exceeds length")
        return [Edit(size - n, size, 0)]
    n = int(level)
    if model == "bit":
        if n > size:
            raise Inapplicable("more flips than bytes")
        return sorted(
            Edit(x, x + 1, 1 << rng.randrange(8)) for x in rng.sample(range(size), n)
        )
    if model == "burst":
        if n > size:
            raise Inapplicable("burst exceeds length")
        start = rng.randrange(size - n + 1)
        return [Edit(start, start + n)]
    if model == "block":
        if n > len(layout.blocks):
            raise Inapplicable("too few blocks")
        return sorted(Edit(a, b) for a, b in rng.sample(layout.blocks, n))
    if model == "stripe":
        if n == 0:
            return []
        # Prefer data slices. If even the longest stripe is too short, use
        # parity slices for the remainder. Never target implicit zero padding.
        available = min(64, (layout.protected + SLICE - 1) // SLICE)
        if n > available + layout.parity:
            raise Inapplicable("too few physical slices")
        data = min(available, n)
        last = (layout.protected - 1 - (data - 1) * SLICE) // STRIPE
        i = rng.randint(0, last)
        base = i * STRIPE
        stop = min(base + STRIPE, layout.protected)
        starts = rng.sample(range(base, stop, SLICE), data)
        positions = [rng.randrange(s, min(stop, s + SLICE)) for s in starts]
        parity_start = layout.entry_start(i) + layout.table
        for j in rng.sample(range(layout.parity), n - data):
            positions.append(parity_start + j * SLICE + rng.randrange(SLICE))
        return sorted(Edit(x, x + 1) for x in positions)
    raise ValueError(model)


def affected(layout, edits):
    """Global locators belong to no stripe. A table counts toward its stripe."""
    blocks = []
    stripes = set()
    k = 0
    for start, end, _ in edits:
        while k < len(layout.blocks) and layout.blocks[k][1] <= start:
            k += 1
        while k < len(layout.blocks) and layout.blocks[k][0] < end:
            blocks.append(k)
            k += 1
        if layout.parity:
            if start < layout.protected:
                stripes.update(
                    range(
                        start // STRIPE, (min(end, layout.protected) - 1) // STRIPE + 1
                    )
                )
            lo = max(start, layout.entry_start(0))
            hi = min(end, layout.entry_start(layout.stripes))
            if lo < hi:
                stripes.update(
                    range(
                        (lo - layout.entry_start(0)) // layout.entry,
                        (hi - 1 - layout.entry_start(0)) // layout.entry + 1,
                    )
                )
    return blocks, sorted(stripes) if layout.parity else None


@contextmanager
def mutate(original, scratch, edits):
    """Reuse one private copy. Restore just the changed bytes after each trial."""
    if original.samefile(scratch):
        raise ValueError("scratch aliases the original")
    with original.open("rb") as src, scratch.open("r+b") as dst:

        def apply(restore):
            for start, end, mask in edits:
                if not mask and not restore:
                    dst.truncate(start)
                    continue
                src.seek(start)
                dst.seek(start)
                table = bytes(x ^ mask for x in range(256)) if not restore else None
                for pos in range(start, end, 1 << 20):
                    chunk = src.read(min(end - pos, 1 << 20))
                    if not restore:
                        chunk = chunk.translate(table)
                    dst.write(chunk)
            dst.flush()

        apply(False)
        try:
            yield
        finally:
            apply(True)
