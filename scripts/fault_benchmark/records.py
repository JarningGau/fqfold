"""FASTQ field and occurrence comparison. Names are never used as unique keys."""

import gzip
from bisect import bisect_left
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import zip_longest


def records(path):
    with path.open("rb") as raw:
        with gzip.GzipFile(fileobj=raw) if raw.peek(2)[:2] == b"\x1f\x8b" else raw as f:
            for name in f:
                seq, _plus, qual = f.readline(), f.readline(), f.readline()
                if not qual:
                    yield None
                    return
                yield name, seq, qual


def verify_source(source, canonical):
    count = 0
    for a, b in zip_longest(records(source), records(canonical)):
        if a is None or a != b:
            raise ValueError(f"healthy FASTQ mismatch at record {count + 1}")
        count += 1
    if not count:
        raise ValueError("empty FASTQ cannot measure read recovery")
    return count


def key(record):
    return sha256(record[0]).digest(), sha256(b"".join(record[1:])).digest()


def align(reference, output):
    # Hunt-Szymanski LCS over complete records. Reverse traversal prevents
    # one occurrence in output from matching multiple reference positions.
    positions = defaultdict(list)
    for i, record in enumerate(records(reference)):
        positions[key(record)].append(i)
    tails = []
    emitted = Counter()
    for record in records(output):
        if record is None:
            continue
        token = key(record)
        emitted[token] += 1
        for i in reversed(positions.get(token, ())):
            j = bisect_left(tails, i)
            if j == len(tails):
                tails.append(i)
            else:
                tails[j] = i
    exact = duplicates = 0
    absent = Counter()
    for token, indices in positions.items():
        n = emitted.pop(token, 0)
        exact += min(len(indices), n)
        duplicates += max(0, n - len(indices))
        absent[token[0]] += max(0, len(indices) - n)
    novel = Counter()
    for (name, _), n in emitted.items():
        novel[name] += n
    incorrect = sum((absent & novel).values())
    return (
        len(tails),
        exact - len(tails),
        duplicates,
        incorrect,
        sum(novel.values()) - incorrect,
    )


def counts(
    total, correct, reordered=0, duplicate=0, incorrect=0, unexpected=0, malformed=0
):
    missing = total - correct - reordered - incorrect
    recovered = correct + reordered + duplicate + incorrect + unexpected
    return dict(
        original_reads=total,
        recovered_reads=recovered,
        correct_reads=correct,
        incorrect_reads=incorrect + unexpected,
        missing_reads=missing,
        duplicate_reads=duplicate,
        unexpected_reads=unexpected,
        reordered_reads=reordered,
        malformed_records=malformed,
        records_match=int(total == correct == recovered and not malformed),
        read_recovery_rate=correct / total if total else None,
        missing_read_rate=missing / total if total else None,
        incorrect_read_rate=(incorrect + unexpected) / recovered if recovered else None,
    )


def compare(reference, output, total=None):
    # Constant memory for complete output, prefixes and ordered subsequences.
    original = records(reference)
    seen = found = malformed = 0
    ordered = True
    for record in records(output):
        if record is None:
            malformed += 1
            continue
        for expected in original:
            seen += 1
            if record == expected:
                found += 1
                break
        else:
            ordered = False
    if total is None:
        total = seen + sum(1 for _ in original)
    original.close()
    if ordered:
        return counts(total, found, malformed=malformed)
    return counts(total, *align(reference, output), malformed=malformed)


def silent(unpack_status, records_match, digest_match):
    return int(digest_match == 0 or (unpack_status == "ok" and not records_match))
