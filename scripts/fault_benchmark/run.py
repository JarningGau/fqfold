#!/usr/bin/env python3
"""Reproducible fault injection against the public FQFold CLI."""

import argparse
import csv
import hashlib
import json
import math
import os
import platform
import random
import re
import sqlite3
import statistics
import subprocess
import tempfile
import time
from collections import defaultdict
from contextlib import closing
from importlib.metadata import version
from pathlib import Path

from experiments import MODELS, scenarios
from faults import (
    INDEPENDENT,
    METADATA,
    Inapplicable,
    Layout,
    affected,
    mutate,
    plan,
    recoverable_fraction,
)
from records import compare, counts, silent, verify_source

ROOT = Path(__file__).resolve().parents[2]
GROUP = (
    "dataset",
    "ecc_parity",
    "corruption_model",
    "corruption_severity",
    "recovery_method",
)
METRICS = dict(
    damage_detected="damage_detection_rate",
    full_archive_recovery="full_archive_recovery_rate",
    full_fastq_recovery="full_fastq_recovery_rate",
    read_recovery_rate="read_recovery_rate",
    missing_read_rate="missing_read_rate",
    incorrect_read_rate="incorrect_read_rate",
    silent_corruption="silent_corruption_rate",
    runtime_seconds="runtime_seconds",
    peak_rss_kib="peak_rss_kib",
    recoverable_fraction="recoverable_fraction",
    recovery_gap="recovery_gap",
    **{
        k: k
        for k in (
            "original_reads",
            "recovered_reads",
            "correct_reads",
            "incorrect_reads",
            "missing_reads",
            "duplicate_reads",
            "reordered_reads",
            "malformed_records",
            "unexpected_reads",
        )
    },
)


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["smoke", "full"], default="smoke")
    parser.add_argument(
        "--binary",
        type=Path,
        help="FQFold executable (default: current workspace release in dist/)",
    )
    parser.add_argument(
        "--input",
        action="append",
        type=Path,
        default=[],
        help="repeat for independent FASTQ files in full mode",
    )
    parser.add_argument("--parity", nargs="+", type=int, default=[0, 1, 2, 4, 8])
    parser.add_argument("--models", choices=MODELS, nargs="+", default=list(MODELS))
    parser.add_argument(
        "--severity", action="append", default=[], metavar="MODEL=VALUE[,VALUE...]"
    )
    parser.add_argument("--trials", type=int, help="per severity (smoke 2, full 10)")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--seed", type=int, default=20261214)
    parser.add_argument(
        "--out", type=Path, required=True, help="empty results directory for a new run"
    )
    parser.add_argument(
        "--tmp", type=Path, help="parent of the private scratch directory"
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="reuse the checkpoint in --out with identical settings",
    )
    args = parser.parse_args()
    smoke = args.mode == "smoke"
    if bool(args.input) == smoke:
        parser.error("use --input only in full mode, with at least one file")
    if args.trials is None:
        args.trials = 2 if smoke else 10
    if (
        not 1 <= args.threads <= 64
        or args.trials < 1
        or any(not 0 <= p <= 16 for p in args.parity)
    ):
        parser.error("threads 1..64, trials >=1 and parity 0..16 required")
    args.parity = list(dict.fromkeys(args.parity))
    args.levels = {
        m: MODELS[m][:1] if smoke and m not in ("metadata", "stripe") else MODELS[m]
        for m in args.models
    }
    if smoke and "burst" in args.models:
        args.levels["burst"] = ["4096", "131072"]
    for item in args.severity:
        model, _, levels = item.partition("=")
        if model not in args.levels:
            parser.error(f"model not selected: {model}")
        for val in levels.split(","):
            if model == "metadata":
                valid = val in METADATA
            elif model == "mixed":
                valid = val.isdigit() and int(val) >= 2
            elif model == "false-header":
                valid = val == "1"
            elif model == "distributed":
                valid = (
                    re.fullmatch(r"[1-9]\d*x[1-9]\d*", val)
                    and int(val.split("x")[0]) >= 2
                )
            elif model == "stripe":
                valid = val in ("p-1", "p", "p+1", "0") or re.fullmatch(
                    r"[1-9]\d*", val
                )
            elif model == "truncate" and "." in val:
                valid = re.fullmatch(r"0\.\d+", val) and float(val) > 0
            else:
                valid = re.fullmatch(r"[1-9]\d*", val)
            if not valid:
                parser.error(f"invalid {model} severity: {val}")
        args.levels[model] = levels.split(",")
    if not args.binary:
        version = re.search(
            r'^version = "([^"]+)"', (ROOT / "Cargo.toml").read_text(), re.M
        )[1]
        args.binary = ROOT / "dist" / f"fqfold-v{version}-x86_64-linux"
    args.binary = args.binary.resolve(strict=True)
    if args.tmp:
        args.tmp = args.tmp.resolve()
    args.input = [p.resolve(strict=True) for p in args.input]
    if len(args.input) != len({p.name for p in args.input}):
        parser.error("use distinct dataset filenames")
    args.pack_options = ["--level", "1", "--block-records", "600"] if smoke else []
    return args


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(1 << 20), b""):
            digest.update(buf)
    return digest.hexdigest()


def synthetic(path, seed):
    rng = random.Random(seed)
    with path.open("xb") as f:
        for i in range(4800):
            name = f"@synthetic:{i // 3} mate 1\n".encode()
            seq = bytes(rng.choices(b"ACGT", k=128))
            qual = bytes(rng.choices(range(33, 127), k=128))
            f.write(name + seq + b"\n+ optional identifier\n" + qual + b"\n")


def invoke(args, *cmd, output=None, required=False):
    # GNU time reports each child independently (RUSAGE_CHILDREN would
    # carry a high water mark across all earlier trials).
    with tempfile.NamedTemporaryFile() as usage:
        start = time.perf_counter()
        result = subprocess.run(
            ["/usr/bin/time", "-q", "-f", "%M", "-o", usage.name, args.binary, *cmd],
            stdout=output or subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        elapsed = time.perf_counter() - start
        peak = int(usage.read())
    error = result.stderr.decode(errors="replace").strip()
    if (
        cmd[0] == "salvage"
        and result.returncode in (0, 1, 3)
        and "salvage " in error
        and "total_blocks=" in error
    ):
        return (
            {0: "ok", 1: "failed", 3: "partial"}[result.returncode],
            elapsed,
            error[:2000],
            peak,
        )
    # Audit must explicitly diagnose damage. Unpack may expose arbitrary
    # zstd decoder diagnostics through Rust's I/O error wrapper.
    decoder_error = (
        cmd[0] == "unpack" and "I/O error:" in error and "(os error " not in error
    )
    damaged = decoder_error or any(
        msg in error
        for msg in (
            "Corrupted archive:",
            "Unsupported archive format",
            "audit found archive damage",
            "Cannot unpack ECC archive",
        )
    )
    if result.returncode and (
        required or result.returncode != 1 or not damaged or "(os error " in error
    ):
        raise RuntimeError(f"{cmd} exited {result.returncode}: {error}")
    message = (result.stdout or b"").decode(errors="replace").strip()
    if result.returncode:
        message += " " + error.replace(os.environ.get("TMPDIR", "/tmp"), "<tmp>")
    return (
        ("failed" if result.returncode else "ok"),
        elapsed,
        message.strip()[:2000],
        peak,
    )


def recover(args, archive, output, canonical, total, canonical_sha, *, salvage=False):
    report = output.with_suffix(".json")
    cmd = (
        ("salvage", archive, "-o", "-", "--report", report)
        if salvage
        else ("unpack", "--threads", str(args.threads), archive, "-")
    )
    with output.open("wb") as f:
        status, duration, note, peak = invoke(args, *cmd, output=f)
    if (
        output.stat().st_size == canonical.stat().st_size
        and sha(output) == canonical_sha
    ):
        stats = counts(total, total)
    else:
        stats = compare(canonical, output, total)
    output.unlink()
    if salvage and report.exists():
        summary = json.loads(report.read_text())["summary"]
        report.unlink()
        if (
            summary["recovered_records"] != stats["recovered_reads"]
            or summary["original_records"] not in (None, total)
            or summary["status"] != ("complete" if status == "ok" else status)
        ):
            raise ValueError(f"inconsistent recovery report: {summary}")
        note = json.dumps(summary, separators=(",", ":"))
    elif salvage and status != "failed":
        raise ValueError("missing salvage report")
    return dict(
        stats,
        peak_rss_kib=peak,
        unpack_status=None if salvage else status,
        unpack_report=None if salvage else note or None,
        salvage_status=status if salvage else None,
        salvage_report=note if salvage else None,
        full_fastq_recovery=int(status == "ok" and stats["records_match"]),
        runtime_seconds=duration,
    )


def evaluate(args, src, base, canonical, canonical_sha, total):
    tmp = src.parent
    audit, t_audit, report, audit_rss = invoke(args, "audit", src)
    base.update(
        audit_status=audit,
        audit_report=report,
        audit_seconds=t_audit,
        damage_detected=int(audit == "failed") if base["corrupted_bytes"] else None,
        salvage_status=None,
        salvage_report=None,
        repair_status=None,
        repair_report=None,
        archive_digest_match=None,
        repaired_sha256=None,
        full_archive_recovery=None,
    )
    output = tmp / "output.fq"
    direct = recover(args, src, output, canonical, total, canonical_sha)
    rows = [dict(base, **direct, recovery_method="direct")]
    if base["ecc_parity"]:
        repaired = tmp / "repaired.ff"
        status, t_repair, note, repair_rss = invoke(args, "repair", src, "-o", repaired)
        fixed = dict(
            base,
            recovery_method="audit_repair",
            repair_status=status,
            repair_report=note or None,
            full_archive_recovery=0,
        )
        if status == "ok":
            fixed["repaired_sha256"] = sha(repaired)
            match = int(fixed["repaired_sha256"] == base["archive_sha256"])
            fixed.update(archive_digest_match=match, full_archive_recovery=match)
            fixed.update(
                recover(args, repaired, output, canonical, total, canonical_sha)
            )
            repaired.unlink()
        else:
            fixed.update(
                counts(total, 0),
                unpack_status=None,
                unpack_report=None,
                full_fastq_recovery=0,
                runtime_seconds=0,
                peak_rss_kib=0,
            )
        fixed["runtime_seconds"] += t_audit + t_repair
        fixed["peak_rss_kib"] = max(audit_rss, repair_rss, fixed["peak_rss_kib"])
        rows.append(fixed)
    salvaged = recover(args, src, output, canonical, total, canonical_sha, salvage=True)
    rows.append(dict(base, **salvaged, recovery_method="salvage"))
    for row in rows:
        bound = row["recoverable_fraction"]
        row["recovery_gap"] = (
            bound - row["read_recovery_rate"] if bound is not None else None
        )
        row["silent_corruption"] = silent(
            row["unpack_status"] or row["salvage_status"],
            row["records_match"],
            row["archive_digest_match"],
        )
    return rows


def trial(layout, model, level, seed, trial_id):
    edits = plan(layout, model, level, seed)
    blocks, stripes = affected(layout, edits)
    kind = (
        "control"
        if model == "healthy"
        else ("independent" if model in INDEPENDENT else "FF-v3")
    )
    base = dict(
        archive_size=layout.size,
        ecc_parity=layout.parity,
        corruption_model=model,
        corruption_severity=level,
        scope=kind,
        corrupted_bytes=sum(e.end - e.start for e in edits),
        affected_blocks=len(blocks),
        recoverable_fraction=recoverable_fraction(layout, model, level, edits),
        affected_stripes=len(stripes) if stripes is not None else None,
        random_seed=seed,
        trial_id=trial_id,
        edits=edits,
        block_ids=blocks,
        stripe_ids=stripes,
    )
    return edits, base


def summarize(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in GROUP)].append(row)
    summary = []
    for group, items in groups.items():
        stats = dict(
            zip(GROUP, group), trials=len(items), ecc_overhead=items[0]["ecc_overhead"]
        )
        for field, label in METRICS.items():
            vals = [r[field] for r in items if r.get(field) is not None]
            stats[label] = statistics.mean(vals) if vals else None
            stats[label + "_se"] = (
                statistics.stdev(vals) / math.sqrt(len(vals)) if len(vals) > 1 else None
            )
        summary.append(stats)
    return summary


def write_table(path, rows):
    def render(value):
        if value is None:
            return "NA"
        if isinstance(value, list):
            return json.dumps(value, separators=(",", ":"))
        return str(value).replace("\n", r"\n").replace("\t", r"\t")

    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: render(v) for k, v in row.items()})


def run_dataset(db, args, source, digest, tmp):
    name = source.name
    baseline = None
    for parity in dict.fromkeys([0, *args.parity]):
        todo = [("healthy", "0", 0)]
        if parity in args.parity:
            todo.extend(
                (model, value, i)
                for model, value in scenarios(args.levels, parity)
                for i in range(1, args.trials + 1)
            )
        done = set(
            db.execute(
                "SELECT model,level,trial FROM completed WHERE dataset=? AND parity=?",
                (name, parity),
            )
        )
        todo = [case for case in todo if case not in done]
        saved = db.execute(
            "SELECT size,digest FROM archives WHERE dataset=? AND parity=?",
            (name, parity),
        ).fetchone()
        if not todo:
            if not parity:
                baseline = saved[0]
            continue
        print(f"{name}  parity={parity}  pending={len(todo)}", flush=True)
        good, bad, ref = tmp / "original.ff", tmp / "scratch.ff", tmp / "reference.fq"

        invoke(
            args,
            "pack",
            "--ecc-parity",
            str(parity),
            "--threads",
            str(args.threads),
            *args.pack_options,
            source,
            good,
            required=True,
        )
        layout = Layout.read(good, parity)
        archive_sha = sha(good)
        if saved and saved != (layout.size, archive_sha):
            raise ValueError("regenerated archive differs from checkpoint")
        if not parity:
            baseline = layout.size
        with db:
            db.execute(
                "INSERT OR IGNORE INTO archives VALUES(?,?,?,?)",
                (name, parity, layout.size, archive_sha),
            )
        if parity not in args.parity:
            # Only the size of the unrequested parity-zero baseline is needed.
            with db:
                db.execute(
                    "INSERT INTO completed VALUES(?,?,?,?,?,?)",
                    (name, parity, "healthy", "0", 0, json.dumps(dict(rows=[]))),
                )
            good.unlink()
            continue
        invoke(args, "unpack", "--threads", str(args.threads), good, ref, required=True)
        total = verify_source(source, ref)
        canonical_sha = sha(ref)
        if any(model != "healthy" for model, _, _ in todo):
            subprocess.run(["cp", "--reflink=auto", good, bad], check=True)
        for model, level, i in todo:
            identity = json.dumps([args.seed, digest, parity, model, level, i])
            seed = int.from_bytes(hashlib.sha256(identity.encode()).digest()[:8], "big")
            try:
                edits, base = trial(layout, model, level, seed, i)
            except Inapplicable as exc:
                result = dict(skipped=str(exc))
            else:
                base.update(
                    dataset=name,
                    archive_sha256=archive_sha,
                    canonical_sha256=canonical_sha,
                    ecc_overhead=(layout.size - baseline) / baseline,
                )
                if model == "healthy":
                    rows = evaluate(args, good, base, ref, canonical_sha, total)
                else:
                    with mutate(good, bad, edits):
                        rows = evaluate(args, bad, base, ref, canonical_sha, total)
                result = dict(rows=rows)
            with db:
                db.execute(
                    "INSERT INTO completed VALUES(?,?,?,?,?,?)",
                    (name, parity, model, level, i, json.dumps(result)),
                )
        if bad.exists():
            if sha(bad) != archive_sha:
                raise RuntimeError("scratch restoration failed")
            bad.unlink()
        ref.unlink()
        good.unlink()


def failures(rows):
    for row in rows:
        model = row["corruption_model"]
        level = row["corruption_severity"]
        parity = row["ecc_parity"]
        ok = row["full_fastq_recovery"]
        repaired = row["full_archive_recovery"]
        if any(
            row[k]
            for k in (
                "incorrect_reads",
                "duplicate_reads",
                "reordered_reads",
                "malformed_records",
            )
        ):
            yield "incorrect, duplicate, reordered or malformed output", row
        if row["recovery_method"] == "salvage":
            if (row["recovery_gap"] or 0) > 1e-12:
                yield "missed recoverable records", row
            if (
                model in ("stripe", "metadata")
                and parity
                and row["recoverable_fraction"] == 1
                and not ok
            ):
                yield "incomplete controlled recovery", row
        if row["silent_corruption"]:
            yield "CRITICAL silent corruption", row
        if model == "healthy" or not row["corrupted_bytes"]:
            if not ok or repaired == 0 or row["audit_status"] != "ok":
                yield "failed clean control", row
        elif model in ("metadata", "stripe") and parity:
            if not row["damage_detected"]:
                yield "missed controlled damage", row
            if row["recovery_method"] == "audit_repair":
                beyond = (model == "stripe" and int(level) > parity) or level.endswith(
                    "-both"
                )
                if not beyond and not (ok and repaired):
                    yield "failed within ECC budget", row


def read_results(db):
    rows = []
    skipped = []
    for dataset, p, model, level, i, payload in db.execute(
        "SELECT * FROM completed ORDER BY rowid"
    ):
        result = json.loads(payload)
        if "skipped" in result:
            skipped.append(
                dict(
                    dataset=dataset,
                    ecc_parity=p,
                    corruption_model=model,
                    corruption_severity=level,
                    trial_id=i,
                    reason=result["skipped"],
                )
            )
        else:
            rows.extend(result["rows"])
    return rows, skipped


def export(db, args):
    rows, skipped = read_results(db)
    summary = summarize(rows)
    write_table(args.out / "trials.tsv", rows)
    write_table(args.out / "summary.tsv", summary)
    if skipped:
        write_table(args.out / "skipped.tsv", skipped)
    issues = list(failures(rows))
    for reason, row in issues:
        print(reason, *(row[f] for f in GROUP), "trial", row["trial_id"])
    print(
        f"{len(rows)} workflow rows, {len(skipped)} inapplicable trials, {len(issues)} violations"
    )
    from report import render

    render(rows, skipped, args.out)
    if issues:
        raise SystemExit(1)


def main():
    args = arguments()
    if args.tmp:
        args.tmp.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=args.tmp) as work:
        tmp = Path(work)
        os.environ["TMPDIR"] = str(tmp.resolve())
        os.environ.setdefault("MPLCONFIGDIR", work)

        matplotlib_version = version("matplotlib")
        if args.mode == "smoke":
            args.input = [tmp / "synthetic.fq"]
            synthetic(args.input[0], args.seed)
        help_text = subprocess.check_output([args.binary, "--help"], text=True)
        if not re.search(r"^\s+salvage\s", help_text, re.M):
            raise ValueError("benchmark requires a binary with fqfold salvage")
        sources = {p: sha(p) for p in args.input}
        config = dict(
            mode=args.mode,
            pack_options=args.pack_options,
            binary=str(args.binary),
            version=subprocess.check_output(
                [args.binary, "--version"], text=True
            ).strip(),
            binary_sha256=sha(args.binary),
            python=platform.python_version(),
            matplotlib=matplotlib_version,
            parity=args.parity,
            levels=args.levels,
            seed=args.seed,
            trials=args.trials,
            threads=args.threads,
            salvage="local_ecc_and_scan",
            inputs={
                str(p) if args.mode == "full" else p.name: s for p, s in sources.items()
            },
            scripts={
                p.name: sha(p)
                for p in Path(__file__).parent.iterdir()
                if p.suffix in (".py", ".html") and not p.name.startswith("test")
            },
        )
        args.out.mkdir(parents=True, exist_ok=True)
        manifest = args.out / "config.json"
        if args.resume:
            if json.loads(manifest.read_text()) != config:
                raise ValueError(
                    "resume configuration, inputs, scripts or binary differ"
                )
        elif any(args.out.iterdir()):
            raise ValueError("choose an empty output directory or pass --resume")
        else:
            manifest.write_text(json.dumps(config, indent=2) + "\n")
        with closing(sqlite3.connect(args.out / "checkpoint.sqlite")) as db:
            db.executescript("""
                CREATE TABLE IF NOT EXISTS archives(dataset,parity,size,digest,PRIMARY KEY(dataset,parity));
                CREATE TABLE IF NOT EXISTS completed(dataset,parity,model,level,trial,payload,
                    PRIMARY KEY(dataset,parity,model,level,trial));
            """)
            for source, digest in sources.items():
                run_dataset(db, args, source, digest, tmp)
            export(db, args)


if __name__ == "__main__":
    main()
