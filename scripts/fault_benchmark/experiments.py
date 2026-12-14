"""Experimental conditions shared by the runner and the results report."""

from collections import defaultdict
from decimal import Decimal

from faults import METADATA

MODELS = {
    "bit": ["1", "8", "64", "512"],
    "burst": ["4096", "65536", "131072", "262144", "524288"],
    "distributed": ["2x128", "4x128", "8x128", "16x128"],
    "stripe": ["p-1", "p", "p+1"],
    "metadata": METADATA,
    "mixed": ["2"],
    "false-header": ["1"],
    "block": ["1", "2", "4"],
    "truncate": ["1", "65536", "0.001", "0.01", "0.1"],
}
# Action and motivation for each model, in the order used by the report.
DESIGN = {
    "mixed": ("多条带损伤", "验证一条带超限时仍能纠正其他条带"),
    "false-header": ("植入伪块头", "验证扫描拒绝伪帧并继续恢复后续块"),
    "bit": ("随机翻转单个位", "检查微小改动能否被发现和修复"),
    "burst": ("连续覆盖一段字节", "观察连续损伤扩大后，修复能否覆盖整个区间"),
    "distributed": ("分散覆盖多段字节", "检查多处小损伤能否耗尽同一条带的纠错能力"),
    "truncate": ("从文件末尾截断", "检查长度改变后能否还原归档"),
    "block": ("破坏完整压缩块", "测量块丢失后仍能正确读出多少记录"),
    "stripe": ("在同一条带逐片注入损伤", "验证校验片数量与可纠正损伤数的关系"),
    "metadata": (
        "修改归档字段和冗余副本",
        "检查关键字段的保护范围及备用副本能否接替受损副本",
    ),
}
FIELDS = {
    "header": "Archive header",
    "hints": "Record / level hints",
    "totals": "Archive totals",
    "block-header": "Block header",
}
COPIES = {"primary": "Primary", "redundant": "Backup", "both": "Both"}


def scenarios(levels, parity):
    for model, values in levels.items():
        if model in ("stripe", "mixed") and not parity:
            continue
        boundary = {"p-1": parity - 1, "p": parity, "p+1": parity + 1}
        for val in dict.fromkeys(str(boundary.get(v, v)) for v in values):
            if (
                model == "metadata"
                and not parity
                and val.startswith(("locator", "table"))
            ):
                continue
            yield model, val


def family(row):
    model = row["corruption_model"]
    if model == "metadata":
        return "fields" if row["corruption_severity"] in FIELDS else "copies"
    if model in ("stripe", "healthy"):
        return model
    return "damage"


def condition(row):
    model, level = row["corruption_model"], row["corruption_severity"]
    if model == "metadata":
        if level in FIELDS:
            return FIELDS[level]
        target, copy = level.split("-")
        return f"{target.title()} · {COPIES[copy]}"
    if model == "distributed":
        return level.replace("x", " × ") + " B regions"
    if model == "truncate" and "." in level:
        return f"Tail cut · {Decimal(level) * 100:f}%"
    if model in ("burst", "truncate"):
        size = int(level)
        amount = f"{size // 1024} KiB" if size % 1024 == 0 else f"{size} B"
        return ("Burst" if model == "burst" else "Tail cut") + f" · {amount}"
    if model == "mixed":
        return f"Mixed · {level} stripes"
    if model == "false-header":
        return "False header"
    unit = {"block": "block", "bit": "bit flip", "stripe": "slice"}[model]
    return f"{level} {unit}" + ("" if level == "1" else "s")


def order(row):
    model, level = row["corruption_model"], row["corruption_severity"]
    if model == "metadata":
        rank = METADATA.index(level)
    else:
        rank = tuple(Decimal(x) for x in level.split("x"))
    return list(MODELS).index(model), "." in level, rank, row["ecc_parity"]


def grid(rows, metric):
    """Order each axis independently so skipped conditions never move columns."""
    cells = defaultdict(list)
    kind = family(rows[0])
    corner = {"stripe": "Parity", "damage": "Damage"}.get(kind, "Target")
    row_order, col_order = {}, {}
    for row in rows:
        p = row["ecc_parity"]
        parity = f"p = {p}" if p else "Off"
        if kind == "stripe":
            delta = int(row["corruption_severity"]) - p
            column = "p" if not delta else f"p {delta:+}".replace("-", "−")
            label = parity
            row_order[label], col_order[column] = p, delta
        elif kind == "copies":
            target, copy = row["corruption_severity"].split("-")
            label, column = f"{target.title()} · {parity}", COPIES[copy]
            row_order[label] = target, p
            col_order[column] = list(COPIES).index(copy)
        else:
            label, column = condition(row), parity
            row_order[label], col_order[column] = order(row)[:-1], p
        cells[label, column].append(row[metric])
    labels = sorted(row_order, key=row_order.get)
    columns = sorted(col_order, key=col_order.get)
    return corner, labels, columns, cells
