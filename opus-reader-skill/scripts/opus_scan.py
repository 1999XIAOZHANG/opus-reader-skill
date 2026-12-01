#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""批量体检：扫描目录下的 OPUS 光谱文件，逐个检查并汇总。

命令行：
    python opus_scan.py 目录                          检查结果（JSON）打印到屏幕
    python opus_scan.py 目录 --out 输出目录           另存 scan_files.csv 和 scan_summary.json
    python opus_scan.py 目录 --block a_2              换一个数据块来检查
    python opus_scan.py 目录 --fast                   只读元数据，不读光谱数据（更快）

检查项（flags 列，多个用分号分隔）：
    unreadable        读不了：不是 OPUS 文件、文件被截断，或缺少生成横轴所需的信息
    missing_block     没有指定的数据块
    no_data           文件里没有可用的数据块
    no_absorbance     没有 a 块，已改用别的数据块
    bad_values        光谱里含 NaN 或 Inf
    flat              光谱是平线
    minmax_mismatch   实际最值与状态块记录的不一致
    time_gap          与同组上一个文件的测量时间间隔异常
    warning           解析时有警告（见 warnings 列）
    long_path         路径超过 Windows 普通上限，已用长路径方式读取
"""
import argparse
import calendar
import csv
import io
import json
import os
import sys
import time

from opus_reader import (OpusError, OpusFile, batch_datetimes, find_opus_files, is_file,
                         is_long_path, spectrum_stats, write_text_file)

FLAG_LABELS = {
    "unreadable": "读不了：不是 OPUS 文件、文件被截断，或缺少生成横轴所需的信息",
    "missing_block": "没有指定的数据块",
    "no_data": "文件里没有可用的数据块",
    "no_absorbance": "没有 a 块，已改用别的数据块",
    "bad_values": "光谱里含 NaN 或 Inf",
    "flat": "光谱是平线（最大值与最小值几乎相等）",
    "minmax_mismatch": "实际最值与状态块记录的不一致，文件可能被改动或损坏",
    "time_gap": "与同组上一个文件的测量时间间隔异常",
    "warning": "解析时有警告，见 warnings 列",
    "long_path": "路径超过 Windows 普通上限，已用长路径方式读取",
}
COLUMNS = ["file", "status", "flags", "error", "block", "npt", "x_start", "x_end", "x_step",
           "x_unit", "y_min", "y_max", "y_mean", "n_nan", "n_inf", "flat", "minmax_ok",
           "values_in_block", "datetime", "datetime_raw", "sample_name", "operator", "instrument",
           "size_bytes", "long_path", "time_gap_seconds", "median_interval_seconds", "warnings"]


def _flag(row, name):
    if name not in row["_flags"]:
        row["_flags"].append(name)


def check_file(path, root, block=None, fast=False):
    """检查一个文件，返回一行结果（字典）。"""
    row = {"file": os.path.relpath(path, root).replace(os.sep, "/"), "status": "ok", "error": "",
           "long_path": is_long_path(path), "_flags": []}
    if row["long_path"]:
        _flag(row, "long_path")
    try:
        op = OpusFile(path)
        key = block or op.default_block()
        kp = op.key_params()
        row.update(size_bytes=op.size, date=kp.get("date"), time=kp.get("time"),
                   datetime_raw=kp.get("datetime_raw"), sample_name=kp.get("sample_name"),
                   operator=kp.get("operator"),
                   instrument=kp.get("instrument") or kp.get("instrument_type"))
        if op.warnings:
            row["warnings"] = "; ".join(op.warnings)
            _flag(row, "warning")
        if key is None:
            _flag(row, "no_data")
        elif block and block not in op.spectra:
            row["error"] = "没有名为 {!r} 的数据块，可用的有: {}".format(block, ", ".join(op.spectra))
            _flag(row, "missing_block")
        else:
            sp = op.spectra[key]
            row.update(block=key, npt=sp.npt, x_start=sp.fxv, x_end=sp.lxv, x_step=sp.x_step,
                       x_unit=sp.x_unit, values_in_block=sp.values_in_block)
            if not block and key != "a":
                _flag(row, "no_absorbance")
            if fast:
                row.update(y_min=sp.status_params.get("MNY"), y_max=sp.status_params.get("MXY"))
            else:
                sp.load(path)
                stats = spectrum_stats(sp)
                row.update(y_min=stats["y_min"], y_max=stats["y_max"], y_mean=stats["y_mean"],
                           n_nan=stats["n_nan"], n_inf=stats["n_inf"], flat=stats["flat"],
                           minmax_ok=stats["minmax_matches_status"])
                if stats["n_nan"] or stats["n_inf"]:
                    _flag(row, "bad_values")
                if stats["flat"]:
                    _flag(row, "flat")
                if stats["minmax_matches_status"] is False:
                    _flag(row, "minmax_mismatch")
    except OpusError as e:
        row["status"], row["error"] = "error", str(e)
        _flag(row, "unreadable")
    return row


def _stamp(text):
    """把 'YYYY-MM-DD HH:MM:SS' 转成秒数；解析不了返回 None。"""
    try:
        return calendar.timegm(time.strptime(text[:19], "%Y-%m-%d %H:%M:%S"))
    except (TypeError, ValueError):
        return None


def _flag_time_gaps(rows, gap_minutes):
    """同一横轴的文件按测量时间排序，间隔明显偏大的标记出来。"""
    groups = {}
    for row in rows:
        stamp = _stamp(row.get("datetime")) if row.get("block") else None
        if stamp is not None:
            groups.setdefault((row["block"], row["npt"], row["x_start"], row["x_end"]), []).append(
                (stamp, row))
    for items in groups.values():
        if len(items) < 3:
            continue
        items.sort(key=lambda item: item[0])
        gaps = sorted(b[0] - a[0] for a, b in zip(items, items[1:]))
        median = gaps[len(gaps) // 2]
        limit = max(5 * median, gap_minutes * 60)
        for before, after in zip(items, items[1:]):
            if after[0] - before[0] > limit:
                after[1]["time_gap_seconds"] = after[0] - before[0]
                after[1]["median_interval_seconds"] = median
                _flag(after[1], "time_gap")


def scan(root, block=None, fast=False, extensions=(".0",), gap_minutes=30.0, progress=None,
         list_limit=20, date_format=None):
    """扫描目录，返回 (逐文件结果列表, 汇总字典)。

    日期写法（日/月/年 还是 月/日/年）默认从整批数据里判断；date_format 给了 'dmy' 或 'mdy' 时以它为准。
    """
    started = time.time()
    files, dir_errors = find_opus_files(root, extensions)
    base = os.path.dirname(root) if is_file(root) else root
    rows = []
    for i, path in enumerate(files, 1):
        rows.append(check_file(path, base, block, fast))
        if progress and i % 2000 == 0:
            progress(i, len(files))
    rows.sort(key=lambda r: r["file"])
    stamps, date_order, date_note = batch_datetimes(
        [(r.get("date"), r.get("time")) for r in rows], date_format)
    for row, stamp in zip(rows, stamps):
        row["datetime"] = stamp
    _flag_time_gaps(rows, gap_minutes)
    for row in rows:
        row["flags"] = ";".join(row["_flags"])
        del row["_flags"]
    return rows, summarize(root, rows, block, fast, time.time() - started, dir_errors, list_limit,
                           (date_order, date_note))


def _has_issue(flags):
    """除了长路径提示之外，是否还有别的标记。"""
    return any(name != "long_path" for name in flags.split(";") if name)


def summarize(root, rows, block, fast, elapsed, dir_errors, list_limit=20, date_info=(None, "")):
    ok = [r for r in rows if r["status"] == "ok"]
    grids = {}
    for r in ok:
        if r.get("npt") is None:
            continue
        g = grids.setdefault((r["block"], r["npt"], r["x_start"], r["x_end"]), {
            "block": r["block"], "npt": r["npt"], "x_start": r["x_start"], "x_end": r["x_end"],
            "x_step": r["x_step"], "x_unit": r["x_unit"], "files": 0, "files_with_flags": 0})
        g["files"] += 1
        if _has_issue(r["flags"]):
            g["files_with_flags"] += 1
    flags = {}
    for r in rows:
        for name in filter(None, r["flags"].split(";")):
            entry = flags.setdefault(name, {"description": FLAG_LABELS.get(name, name),
                                            "count": 0, "files": []})
            entry["count"] += 1
            if len(entry["files"]) < list_limit:
                entry["files"].append(r["file"])
    unreadable = [{"file": r["file"], "error": r["error"]}
                  for r in rows if "unreadable" in r["flags"].split(";")][:list_limit]
    hints = []
    if len(rows) - len(ok):
        hints.append("先处理读不了的文件：看 unreadable 里的原因，必要时重新拷贝或重新测量。")
    if len(grids) > 1:
        hints.append("各文件的横轴不一致。要拼成矩阵，用 opus_export.py 加 --xrange 和 --npt 统一重采样，"
                     "或者按 x_grids 分组处理。")
    if date_info[0] is None and any(r.get("date") is not None for r in rows):
        hints.append("日期是 日/月/年 还是 月/日/年 没有判断出来，时间断档的检查没有做。"
                     "确认仪器电脑的日期写法后，加 --date-format dmy 或 --date-format mdy 重跑。")
    flagged = sum(1 for r in rows if _has_issue(r["flags"]))
    if not hints:
        hints.append("没有发现结构问题，可以用 opus_export.py 导出光谱矩阵。")
    return {
        "root": root,
        "block": block or "a（没有 a 时取第一个可用的数据块）",
        "mode": "fast" if fast else "full",
        "files_found": len(rows),
        "ok": len(ok),
        "error": len(rows) - len(ok),
        "flagged_files": flagged,
        "elapsed_sec": round(elapsed, 2),
        "date_format": {"order": date_info[0], "note": date_info[1]},
        "unreadable": unreadable,
        "flags": flags,
        "x_grids": sorted(grids.values(), key=lambda g: -g["files"]),
        "x_grids_consistent": len(grids) <= 1,
        "directory_errors": dir_errors,
        "next_step": hints,
    }


def _short(value):
    return "{:.4f}".format(value).rstrip("0").rstrip(".")


def brief_summary(summary):
    """把汇总压缩成适合屏幕阅读的精简版。"""
    date = summary["date_format"]
    out = {
        "files_found": summary["files_found"],
        "ok": summary["ok"],
        "error": summary["error"],
        "flagged_files": summary["flagged_files"],
        "date_format": "{}：{}".format(date["order"] or "无法判断", date["note"]),
        "unreadable": {u["file"]: u["error"] for u in summary["unreadable"]},
        "flags": {k: v["count"] for k, v in summary["flags"].items()},
        "x_grids": ["{}: {} 点, {} -> {}, 步长 {}（{} 个文件）".format(
            g["block"], g["npt"], _short(g["x_start"]), _short(g["x_end"]),
            _short(g["x_step"]), g["files"]) for g in summary["x_grids"]],
        "next_step": summary["next_step"],
    }
    return out


def rows_to_csv(rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=COLUMNS, extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: ("" if row.get(k) is None else row.get(k)) for k in COLUMNS})
    return buf.getvalue()


def main(argv=None):
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass
    ap = argparse.ArgumentParser(description="批量体检：扫描目录下的 OPUS 光谱文件，逐个检查并汇总")
    ap.add_argument("root", help="目录（或单个文件）")
    ap.add_argument("--block", help="要检查的数据块，如 a、a_2（默认：a，没有则取第一个可用的）")
    ap.add_argument("--out", metavar="DIR", help="把结果另存到这个目录：scan_files.csv 和 scan_summary.json")
    ap.add_argument("--fast", action="store_true", help="只读元数据，不读光谱数据")
    ap.add_argument("--ext", default=".0", help="要扫描的扩展名，逗号分隔（默认 .0）")
    ap.add_argument("--gap-minutes", type=float, default=30.0, help="时间断档的门槛，分钟（默认 30）")
    ap.add_argument("--list", type=int, default=20, help="每类问题最多列出多少个文件")
    ap.add_argument("--date-format", choices=("dmy", "mdy"),
                    help="斜杠分隔的日期按 日/月/年（dmy）还是 月/日/年（mdy）解读；"
                         "不给时从整批数据里自动判断，判断不了会在结果里提示")
    ap.add_argument("--rows", action="store_true", help="在 JSON 里附带逐文件结果")
    ap.add_argument("--brief", action="store_true",
                    help="精简输出：只保留计数、读不了的原因、各类标记数和横轴组，适合屏幕阅读和节省上下文")
    ap.add_argument("--indent", type=int, default=2, help="JSON 缩进（0 表示压缩成一行）")
    args = ap.parse_args(argv)

    def progress(done, total):
        if sys.stderr.isatty():
            print(f"\r已检查 {done}/{total}", end="", file=sys.stderr)

    extensions = [e.strip() for e in args.ext.split(",") if e.strip()]
    try:
        rows, summary = scan(args.root, args.block, args.fast, extensions, args.gap_minutes,
                             progress, args.list, args.date_format)
        if args.out:
            summary["output_csv"] = os.path.join(args.out, "scan_files.csv")
            write_text_file(summary["output_csv"], rows_to_csv(rows))
            if args.rows:
                summary["files"] = rows
            summary["output_json"] = os.path.join(args.out, "scan_summary.json")
            write_text_file(summary["output_json"],
                            json.dumps(summary, ensure_ascii=False, indent=2), (".json",))
    except OpusError as e:
        print(json.dumps({"root": args.root, "error": str(e)}, ensure_ascii=False))
        return 2
    if args.rows and not args.out:
        summary["files"] = rows
    if args.brief:
        summary = brief_summary(summary)
    if sys.stderr.isatty() and summary["files_found"] >= 2000:
        print(file=sys.stderr)
    print(json.dumps(summary, ensure_ascii=False, indent=None if args.indent == 0 else args.indent))
    return 0


if __name__ == "__main__":
    sys.exit(main())
