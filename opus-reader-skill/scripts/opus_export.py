#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""导出光谱矩阵：把一批 OPUS 文件的光谱拼成 CSV，每行一个文件，每列一个横坐标点。

命令行：
    python opus_export.py 目录 --out 输出目录                               导出
    python opus_export.py 目录 --out 输出目录 --xrange 4000 800 --npt 801    统一重采样后导出
    python opus_export.py 目录 --out 输出目录 --block a_2                    导出其他数据块

输出：
    spectra*.csv           第一列是文件，后面每列一个横坐标点；读不了的文件整行留空
    meta.csv               每个文件的元数据
    export_summary.json    汇总

横轴：
    各文件横轴一致时拼成一个文件；不一致时按横轴分组，每组一个文件。
    用 --xrange 和 --npt 指定目标横轴时，全部线性插值到这个横轴上；
    落在原范围之外的点留空，并在 meta.csv 里记上 partial_overlap。
"""
import argparse
import csv
import io
import json
import os
import sys
import time

from opus_reader import (OpusError, OpusFile, batch_datetimes, find_opus_files, is_file,
                         is_long_path, linspace, open_text_output, resample, write_text_file)

INF = float("inf")
META_COLUMNS = ["file", "block", "status", "flags", "error", "npt", "x_start", "x_end", "x_step",
                "source_npt", "source_x_start", "source_x_end", "points_out_of_range", "n_nan",
                "y_min", "y_max", "datetime", "datetime_raw", "sample_name", "operator", "instrument",
                "size_bytes", "long_path"]


def _num(value):
    return "{:.4f}".format(value).rstrip("0").rstrip(".")


def _text(value):
    return "" if value is None or value != value or abs(value) == INF else repr(float(value))


def _probe(path, root, block):
    """第一遍：只读元数据，确定每个文件用哪个数据块、横轴是什么。"""
    info = {"path": path, "file": os.path.relpath(path, root).replace(os.sep, "/"),
            "status": "ok", "error": "", "flags": [], "long_path": is_long_path(path)}
    if info["long_path"]:
        info["flags"].append("long_path")
    try:
        op = OpusFile(path)
        key = block or op.default_block()
        if key is None:
            raise OpusError("文件里没有可用的数据块")
        if block and block not in op.spectra:
            raise OpusError("没有名为 {!r} 的数据块".format(block))
        sp = op.spectra[key]
        if (not isinstance(sp.npt, int) or sp.npt < 2 or sp.fxv is None or sp.lxv is None):
            raise OpusError("状态块里缺少生成横轴所需的信息（点数或起止值）")
        if sp.values_in_block < sp.npt:
            raise OpusError("数据块里的值少于点数")
        kp = op.key_params()
        info.update(key=key, grid=(sp.npt, round(sp.fxv, 4), round(sp.lxv, 4)),
                    source_npt=sp.npt, source_x_start=sp.fxv, source_x_end=sp.lxv,
                    date=kp.get("date"), time=kp.get("time"), datetime_raw=kp.get("datetime_raw"),
                    sample_name=kp.get("sample_name"),
                    operator=kp.get("operator"),
                    instrument=kp.get("instrument") or kp.get("instrument_type"),
                    size_bytes=op.size)
        if not block and key != "a":
            info["flags"].append("no_absorbance")
        if op.warnings:
            info["flags"].append("warning")
    except OpusError as e:
        info.update(status="error", error=str(e))
    return info


def export(root, out_dir, block=None, target=None, extensions=(".0",), max_groups=20,
           prefix="spectra", progress=None, date_format=None):
    """导出目录下的光谱。target 是 (起始, 结束, 点数)，给出时统一重采样。返回汇总字典。"""
    started = time.time()
    files, dir_errors = find_opus_files(root, extensions)
    base = os.path.dirname(root) if is_file(root) else root
    infos = []
    for i, path in enumerate(files, 1):
        infos.append(_probe(path, base, block))
        if progress and i % 2000 == 0:
            progress(i, len(files))
    stamps, date_order, date_note = batch_datetimes(
        [(info.get("date"), info.get("time")) for info in infos], date_format)
    for info, stamp in zip(infos, stamps):
        info["datetime"] = stamp
    usable = [info for info in infos if info["status"] == "ok"]
    if target:
        groups = {"{}pt_{}_{}".format(target[2], _num(target[0]), _num(target[1])): (target, usable)}
    else:
        by_grid = {}
        for info in usable:
            by_grid.setdefault(info["grid"], []).append(info)
        if len(by_grid) > max_groups:
            raise OpusError("横轴组合太多（{} 种）。请用 --xrange 和 --npt 指定统一重采样目标。".format(
                len(by_grid)))
        groups = {}
        for (npt, x_start, x_end), members in sorted(by_grid.items(), key=lambda kv: -len(kv[1])):
            groups["{}pt_{}_{}".format(npt, _num(x_start), _num(x_end))] = (
                (x_start, x_end, npt), members)

    outputs = []
    for name, (grid, members) in groups.items():
        x_start, x_end, npt = grid
        csv_path = os.path.join(out_dir, "{}_{}.csv".format(prefix, name))
        failed = 0
        with open_text_output(csv_path) as fh:
            writer = csv.writer(fh)
            writer.writerow(["file"] + [repr(v) for v in linspace(x_start, x_end, npt)])
            for info in members:
                try:
                    sp = OpusFile(info["path"]).spectrum(info["key"])
                    values = sp.y
                    if target:
                        _, values = resample(sp.x, sp.y, x_start, x_end, npt)
                        outside = sum(1 for v in values if v is None)
                        if outside:
                            info["flags"].append("partial_overlap")
                        info["points_out_of_range"] = outside
                    info["n_nan"] = sum(1 for v in values if v is not None and v != v)
                    finite = [float(v) for v in values
                              if v is not None and v == v and abs(v) != INF]
                    if finite:
                        info["y_min"], info["y_max"] = min(finite), max(finite)
                    writer.writerow([info["file"]] + [_text(v) for v in values])
                except OpusError as e:
                    info.update(status="error", error=str(e))
                    writer.writerow([info["file"]])
                    failed += 1
        for info in members:
            info.update(npt=npt, x_start=x_start, x_end=x_end, x_step=(x_end - x_start) / (npt - 1),
                        block=info["key"])
        outputs.append({"group": name, "output": csv_path, "npt": npt, "x_start": x_start,
                        "x_end": x_end, "x_step": (x_end - x_start) / (npt - 1),
                        "files": len(members), "failed": failed})

    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=META_COLUMNS, extrasaction="ignore")
    writer.writeheader()
    for info in infos:
        row = {k: info.get(k) for k in META_COLUMNS}
        row["flags"] = ";".join(info["flags"])
        writer.writerow({k: ("" if v is None else v) for k, v in row.items()})
    meta_path = os.path.join(out_dir, "meta.csv")
    write_text_file(meta_path, buf.getvalue())

    failed = [info for info in infos if info["status"] != "ok"]
    summary = {
        "root": root,
        "block": block or "a（没有 a 时取第一个可用的）",
        "target": None if not target else {"x_start": target[0], "x_end": target[1], "npt": target[2]},
        "date_format": {"order": date_order, "note": date_note},
        "files_found": len(infos),
        "exported": sum(g["files"] - g["failed"] for g in outputs),
        "failed": len(failed),
        "groups": outputs,
        "meta_csv": meta_path,
        "failed_files": [{"file": i["file"], "error": i["error"]} for i in failed[:20]],
        "directory_errors": dir_errors,
        "elapsed_sec": round(time.time() - started, 2),
    }
    summary["summary_json"] = os.path.join(out_dir, "export_summary.json")
    write_text_file(summary["summary_json"],
                    json.dumps(summary, ensure_ascii=False, indent=2), (".json",))
    return summary


def brief_summary(summary):
    """把汇总压缩成适合屏幕阅读的精简版。"""
    out = {}
    target = summary.get("target")
    if target:
        out["target"] = "{} -> {}, {} 点".format(
            _num(target["x_start"]), _num(target["x_end"]), target["npt"])
    out.update({
        "files_found": summary["files_found"],
        "exported": summary["exported"],
        "failed": summary["failed"],
        "groups": ["{}：{} 点，{} -> {}，{} 个文件".format(
            os.path.basename(g["output"]), g["npt"], _num(g["x_start"]),
            _num(g["x_end"]), g["files"]) for g in summary["groups"]],
        "meta_csv": summary["meta_csv"],
        "failed_files": {f["file"]: f["error"] for f in summary["failed_files"]},
    })
    date = summary["date_format"]
    out["date_format"] = "{}：{}".format(date["order"] or "无法判断", date["note"])
    return out


def main(argv=None):
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass
    ap = argparse.ArgumentParser(description="导出光谱矩阵：每行一个文件，每列一个横坐标点")
    ap.add_argument("root", help="目录（或单个文件）")
    ap.add_argument("--out", required=True, metavar="DIR", help="输出目录")
    ap.add_argument("--block", help="要导出的数据块，如 a、a_2（默认：a，没有则取第一个可用的）")
    ap.add_argument("--xrange", nargs=2, type=float, metavar=("START", "END"),
                    help="统一重采样的横轴起止值")
    ap.add_argument("--npt", type=int, help="统一重采样后的点数（与 --xrange 一起使用）")
    ap.add_argument("--ext", default=".0", help="要导出的扩展名，逗号分隔（默认 .0）")
    ap.add_argument("--max-groups", type=int, default=20,
                    help="横轴不一致时最多分几组，超过就报错并提示重采样（默认 20）")
    ap.add_argument("--prefix", default="spectra", help="输出文件名前缀（默认 spectra）")
    ap.add_argument("--date-format", choices=("dmy", "mdy"),
                    help="斜杠分隔的日期按 日/月/年（dmy）还是 月/日/年（mdy）解读；"
                         "不给时从整批数据里自动判断，判断不了会在汇总里提示")
    ap.add_argument("--indent", type=int, default=2, help="JSON 缩进（0 表示压缩成一行）")
    ap.add_argument("--brief", action="store_true",
                    help="精简输出：只保留计数、分组和读不了的文件，适合屏幕阅读和节省上下文")
    args = ap.parse_args(argv)

    if (args.xrange is None) != (args.npt is None):
        ap.error("重采样需要同时给出 --xrange START END 和 --npt N")
    target = (args.xrange[0], args.xrange[1], args.npt) if args.xrange else None

    def progress(done, total):
        if sys.stderr.isatty():
            print("\r已读取 {}/{}".format(done, total), end="", file=sys.stderr)

    try:
        summary = export(args.root, args.out, args.block, target,
                         [e.strip() for e in args.ext.split(",") if e.strip()],
                         args.max_groups, args.prefix, progress, args.date_format)
    except OpusError as e:
        print(json.dumps({"root": args.root, "error": str(e)}, ensure_ascii=False))
        return 2
    if args.brief:
        summary = brief_summary(summary)
    if sys.stderr.isatty() and summary["files_found"] >= 2000:
        print(file=sys.stderr)
    print(json.dumps(summary, ensure_ascii=False, indent=None if args.indent == 0 else args.indent))
    return 0


if __name__ == "__main__":
    sys.exit(main())
