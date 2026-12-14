"""Build a question-led report for a new or completed FQFold benchmark."""

import argparse
import json
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from html import escape
from pathlib import Path
from urllib.parse import quote

import plots
import theme_nature
from experiments import DESIGN, condition, family, grid, order


def panel(path, caption):
    url = quote(path.relative_to(path.parents[3]).as_posix())
    return f"""<figure><img src="{url}.svg" loading="lazy" alt="{caption}">
    <figcaption>{caption}
    <span><a href="{url}.pdf">PDF</a> · <a href="{url}.svg">SVG</a> ·
    <a href="{url}.png">PNG</a></span></figcaption></figure>"""


def matrix(folder, name, title, caption, rows, metric):
    if not rows:
        return ""
    figures = plots.matrix(
        folder / name,
        title,
        *grid(rows, metric),
        continuous=metric == "read_recovery_rate",
    )
    return "".join(panel(path, caption) for path in figures)


def detail(label, content):
    return f"<details><summary>{label}</summary>{content}</details>" if content else ""


def ratio(rows, field):
    if not rows:
        return "未测试"
    return f"{sum(r[field] for r in rows):,}/{len(rows):,}"


def by_method(rows, method):
    return [r for r in rows if r["recovery_method"] == method]


def design_table(rows, repair):
    table = "<table class=design><tr><th>注入操作</th><th>试验目的</th><th>检出</th><th>精确修复</th></tr>"
    for model, (action, purpose) in DESIGN.items():
        batch = [r for r in rows if r["corruption_model"] == model]
        if batch:
            if model == "metadata":
                targets = {family(r) for r in batch}
                if targets == {"copies"}:
                    action, purpose = "修改冗余副本", "验证仅剩一份副本时能否修复归档"
                elif targets == {"fields"}:
                    action, purpose = "修改归档字段", "检查归档字段的保护范围"
            attempts = [r for r in repair if r["corruption_model"] == model]
            table += f"""<tr><td>{action}</td><td>{purpose}</td>
            <td>{ratio(batch, "damage_detected")}</td><td>{ratio(attempts, "exact")}</td></tr>"""
    return table + "</table>"


def detection(folder, direct):
    missed = Counter(
        (r["ecc_parity"], condition(r)) for r in direct if not r["damage_detected"]
    )
    result = f"检出 {ratio(direct, 'damage_detected')}"
    if missed:
        result += f"（漏检 {sum(missed.values())} 次）"
    description = "每份损坏归档只计一次。audit 报告损坏即算检出，解包结果另行核对。"
    if missed:
        description += (
            " 漏检条件为"
            + "、".join(
                f" p = {p}，{name}（{n} 次）" for (p, name), n in missed.items()
            )
            + "。"
        )
    body = ""
    for kind, label in [
        ("fields", "归档字段"),
        ("damage", "数据损伤与截断"),
        ("stripe", "条带损伤"),
        ("copies", "冗余副本"),
    ]:
        subset = [r for r in direct if family(r) == kind]
        if all(r["damage_detected"] for r in subset):
            continue
        graph = matrix(
            folder,
            kind,
            "Damage detected by audit",
            label + "的检出次数 / 试验次数",
            subset,
            "damage_detected",
        )
        body += graph
    return "损伤检测", "哪些损伤能被 audit 发现？", result, description, body


def recovery(folder, kind, rows):
    repaired = by_method(rows, "audit_repair")
    direct = by_method(rows, "direct")
    result = (
        f"精确修复 {ratio(repaired, 'exact')}"
        if repaired
        else f"直接解包成功且完整 {ratio(direct, 'full_fastq_recovery')}"
    )
    if kind == "stripe":
        title = "单条带纠错"
        question = "同一条带损坏多少片后无法修复？"
        within = [
            r for r in repaired if int(r["corruption_severity"]) <= r["ecc_parity"]
        ]
        beyond = [
            r for r in repaired if int(r["corruption_severity"]) > r["ecc_parity"]
        ]
        result = (
            f"上限内修复 {ratio(within, 'exact')}，超限修复 {ratio(beyond, 'exact')}"
        )
        description = (
            "在同一条带的不同切片各改一个字节。定位正确、长度及元数据完好时，"
            "理论上最多可修复 p 个损坏切片。列标题表示损坏片数。"
        )
        if any(r["ecc_parity"] == 1 for r in rows):
            description += "p = 1 时，p − 1 为零损伤，归入对照组。"
        if beyond:
            description += f" 超限时检出 {ratio(beyond, 'damage_detected')}，repair 明确报错 {sum(r['repair_status'] == 'failed' for r in beyond)}/{len(beyond)}。"
        headline = "Exact repair by damaged slices in one stripe"
    elif kind == "copies":
        title = "元数据冗余"
        targets = {r["corruption_severity"].split("-")[0] for r in rows}
        names = "和".join(
            {"locator": "定位器", "table": "校验表"}[t] for t in sorted(targets)
        )
        question = f"{names}的副本受损后还能修复吗？"
        both = [r for r in repaired if r["corruption_severity"].endswith("-both")]
        single = [r for r in repaired if not r["corruption_severity"].endswith("-both")]
        result = (
            f"损坏单份修复 {ratio(single, 'exact')}，双份修复 {ratio(both, 'exact')}"
        )
        description = (
            "每行固定一个目标和 p 值。Primary 和 Backup 表示单独修改主副本或备用副本，"
            "Both 表示同时修改两份的相同字节。"
        )
        headline = "Exact repair by damaged metadata copy"
    elif kind == "fields":
        title = "归档字段"
        question = "哪些字段受损后能恢复原始归档？"
        if not repaired:
            question = "哪些字段受损后仍能完整解包？"
        description = "每次只改动一个字段中的一个字节，核对输出的全部记录。"
        headline = "Exact repair by damaged archive field"
    else:
        title = "不同损伤形态"
        question = "损伤范围和位置如何影响恢复？"
        description = (
            "每行固定一种损伤及其强度，横向比较不同 p。bit flip 为随机位翻转，Burst 为连续覆盖，"
            "regions 为区域数 × 每段字节数，block 为整块数，Tail cut 为尾部截断量。"
            "连续损伤跨过切片边界时，受损切片数可能增加。"
        )
        headline = "Exact repair by damage and parity"
    body = matrix(
        folder,
        "exact",
        headline,
        "归档和 FASTQ 均完整恢复的次数 / 修复试验次数",
        repaired,
        "exact",
    )
    salvaged = by_method(rows, "salvage")
    if salvaged:
        result += f"，salvage 完整恢复 {ratio(salvaged, 'full_fastq_recovery')}"
    body += workflow_details(folder, direct, repaired, salvaged)
    return title, question, result, description, body


def workflow_details(folder, direct, repaired, salvaged):
    body = ""
    for method, batch, label, english in [
        ("direct", direct, "直接解包", "Direct unpack"),
        ("repair", repaired, "审计并修复", "ECC repair"),
        ("salvage", salvaged, "按块抢救", "Salvage"),
    ]:
        if not batch:
            continue
        graphs = ""
        if method != "repair" or any(
            r["full_fastq_recovery"] != r["exact"] for r in batch
        ):
            graphs += matrix(
                folder,
                method + "-fastq",
                english + " · complete FASTQ",
                label + "后完整恢复 FASTQ 的次数 / 试验次数",
                batch,
                "full_fastq_recovery",
            )
        else:
            graphs += "<p>每次修复的 FASTQ 完整性结果均与上方精确修复图一致。</p>"
        graphs += matrix(
            folder,
            method + "-reads",
            english + " · correct reads",
            label + "后按原顺序匹配的 reads 占比",
            batch,
            "read_recovery_rate",
        )
        if method == "repair":
            if any(r["full_archive_recovery"] != r["exact"] for r in batch):
                graphs += matrix(
                    folder,
                    "archive",
                    "ECC repair · byte-identical archives",
                    "修复后归档 SHA-256 一致的次数 / 试验次数",
                    batch,
                    "full_archive_recovery",
                )
            else:
                graphs += "<p>每次修复的归档摘要核对结果也与精确修复图一致。</p>"
        body += detail(label + "的分项结果", graphs) if repaired else graphs
    return body


def streams(folder, failed):
    complete = sum(r["correct_reads"] == r["original_reads"] for r in failed)
    empty = sum(r["correct_reads"] == 0 for r in failed)
    partial = len(failed) - complete - empty
    graph = plots.failed_streams(folder / "failed-unpacks", [empty, partial, complete])
    return (
        "失败后的输出",
        "直接解包报错前输出了多少正确 reads？",
        f"{len(failed)} 次失败中，{partial} 次输出部分，{complete} 次输出全部",
        f"只看返回失败的直接解包，逐条对照参考 FASTQ。{empty} 次没有输出正确 reads。"
        "即使所有 reads 都已输出，后续校验仍可能失败。这里只统计直接解包的标准输出。",
        panel(graph, "按正确 reads 的覆盖程度对失败进程计数"),
    )


def storage(folder, direct, repaired):
    # Fix one absolute dose across settings. Relative stripe doses vary with p.
    groups = defaultdict(lambda: defaultdict(list))
    for row in sorted(direct + repaired, key=order):
        if row["ecc_parity"] and row["recovery_method"] == "direct":
            continue
        if family(row) != "damage":
            continue
        groups[condition(row)][row["ecc_parity"]].append(row)
    comparable = [name for name, group in groups.items() if len(group) >= 2]
    if not comparable:
        return None

    def priority(name):
        group = groups[name]
        first = next(iter(group.values()))[0]
        return len(group), first["corruption_model"] == "burst", order(first)

    chosen = max(comparable, key=priority)
    settings = []
    for p, batch in sorted(groups[chosen].items()):
        settings.append(
            (p, batch[0]["ecc_overhead"], [r["full_fastq_recovery"] for r in batch])
        )
    graphs = "".join(
        panel(
            plots.cost(folder / f"overhead-{i}", chosen, part),
            "固定损伤条件下的额外存储和完整 FASTQ 恢复率",
        )
        for i, part in enumerate(plots.chunks(settings, 10), 1)
    )
    first, last = settings[0], settings[-1]
    result = f"{chosen}，完整恢复 {sum(first[2])}/{len(first[2])} 至 {sum(last[2])}/{len(last[2])}"
    comparison = f"从 p = {first[0]} 到 p = {last[0]}，额外空间从 {first[1]:.2%} 增至 {last[1]:.2%}。"

    return (
        "存储开销",
        "相同损伤下，增加校验片能换来多少恢复能力？",
        result,
        comparison + "选取覆盖最多配置的条件，优先展示连续损伤中范围最大的一档。"
        "左侧列出相对关闭 ECC 的实测额外空间。关闭时直接解包，开启时先审计、修复再解包。"
        "小归档的末条带仍需存储完整校验片，开销会偏高。",
        graphs,
    )


def control_section(rows):
    controls = [r for r in rows if not r["corrupted_bytes"]]
    healthy = [r for r in controls if r["corruption_model"] == "healthy"]
    zeros = len(controls) - len(healthy)
    ok = sum(
        r["audit_status"] == "ok"
        and r["full_fastq_recovery"]
        and r["full_archive_recovery"] != 0
        for r in controls
    )
    control_table = "<table><tr><th>校验片 p</th><th>归档字节数</th><th>额外空间</th><th>直接解包正确 reads</th></tr>"
    for r in sorted(by_method(healthy, "direct"), key=lambda r: r["ecc_parity"]):
        control_table += f"""<tr><td>{r["ecc_parity"]}</td><td>{r["archive_size"]:,}</td>
        <td>{r["ecc_overhead"]:.2%}</td><td>{r["correct_reads"]:,}/{r["original_reads"]:,}</td></tr>"""
    return (
        "无损对照",
        "无损时能否还原全部记录？",
        f"{ok}/{len(controls)} 条流程通过",
        f"健康归档有 {len(healthy)} 条流程，另有 {zeros} 条零损伤流程。"
        "每条流程都要求审计通过、解包成功、记录完全一致。执行修复时还要求归档 SHA-256 一致。",
        control_table + "</table>",
    )


def dataset_report(out, name, rows, index):
    folder = out / "figures" / name
    settings = sorted({r["ecc_parity"] for r in rows})
    damaged = [r for r in rows if r["corrupted_bytes"]]
    direct_damage = by_method(damaged, "direct")
    repair = by_method(damaged, "audit_repair")
    for row in repair:
        row["exact"] = int(row["full_archive_recovery"] and row["full_fastq_recovery"])
    failures = [r for r in direct_damage if r["unpack_status"] == "failed"]
    sections = [control_section(rows)]
    if direct_damage:
        sections.append(detection(folder / "detection", direct_damage))
    for kind in ["stripe", "copies", "damage", "fields"]:
        subset = [r for r in damaged if family(r) == kind]
        if subset:
            sections.append(recovery(folder / kind, kind, subset))
    if failures:
        sections.append(streams(folder / "streams", failures))
    tradeoff = storage(folder / "storage", direct_damage, repair)
    if tradeoff:
        sections.append(tradeoff)

    silent = sum(r["silent_corruption"] for r in rows)
    models = len({r["corruption_model"] for r in direct_damage})
    intro = f"""<h2 id="data-{index}">{escape(name)}</h2>
    <p>{rows[0]["original_reads"]:,} 条 reads · {models} 类故障 · {len(direct_damage)} 次实际损伤 · {len(rows)} 条流程记录</p>
    <h3>试验设计</h3>
    <p>每条带校验片数 p 取 {", ".join(map(str, settings))}，0 表示关闭 ECC。
    检出按实际损伤次数统计。精确修复只统计启用 ECC 的试验，要求归档 SHA-256 一致且 FASTQ 完整。</p>
    {design_table(direct_damage, repair) if direct_damage else "<p>本组只有无损对照。</p>"}
    <h3 id="results-{index}">结果总览</h3>
    <p>每次损伤分别评估各恢复流程，启用 ECC 时也尝试精确修复。<strong class="{"alert" if silent else ""}">静默损坏 {silent} 次。</strong></p>"""
    overview = "<table><tr><th>试验</th><th>要回答的问题</th><th>实测结果</th></tr>"
    body = ""
    for k, (title, question, result, description, content) in enumerate(sections):
        anchor = f"study-{index}-{k}"
        overview += f'<tr><td><a href="#{anchor}">{title}</a></td><td>{question}</td><td>{result}</td></tr>'
        body += f"""<section id="{anchor}"><a class="top" href="#results-{index}">返回总览 ↑</a>
        <h3>{question}</h3><p><strong>{result}</strong></p><p>{description}</p>{content}</section>"""
    notes = """<p>图中分数为成功次数 / 试验次数，横线表示该组合没有损伤试验。
    正确 reads 比例和存储开销对比图在有重复试验时给出均值和标准误（SE）。
    每组损伤条件和次数不同，汇总结果仅描述本次试验，不能推算长期故障率。</p>"""
    return intro + overview + "</table>" + notes + body


def render(rows, skipped, out):
    theme_nature.apply_theme()
    config = json.loads((out / "config.json").read_text())
    datasets = defaultdict(list)
    for row in rows:
        datasets[row["dataset"]].append(row)
    head = Path(__file__).with_name("report.html").read_text()
    html = (
        head
        + f"""<header><h1>FQFold 归档损伤与恢复</h1>
    <p>{escape(config["version"])} · {config["mode"]} · 每个损伤条件 {config["trials"]} 次 · 随机种子 {config["seed"]}</p>
    <nav><a href="trials.tsv">逐次记录</a> · <a href="summary.tsv">分组统计</a> · <a href="config.json">试验配置</a>"""
    )
    if skipped:
        html += f' · <a href="skipped.tsv">跳过 {len(skipped)} 次</a>'
    if len(datasets) > 1:
        html += (
            "<p>"
            + " · ".join(
                f'<a href="#data-{i}">{escape(name)}</a>'
                for i, name in enumerate(datasets)
            )
            + "</p>"
        )
    html += """</nav></header>"""
    for index, (name, batch) in enumerate(datasets.items()):
        html += dataset_report(out, name, batch, index)
    (out / "index.html").write_text(html + "</main></body></html>\n")
    print(f"Report: {out / 'index.html'}")


if __name__ == "__main__":
    from run import read_results

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    out = parser.parse_args().out
    if not (out / "trials.tsv").is_file():
        parser.error("a completed benchmark run is required")
    uri = (out / "checkpoint.sqlite").resolve().as_uri() + "?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as db:
        rows, skipped = read_results(db)
    render(rows, skipped, out)
