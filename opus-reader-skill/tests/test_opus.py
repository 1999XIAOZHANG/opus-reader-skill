# tests/test_opus.py — opus-reader-skill 的自测脚本（不需要 pytest）
"""自测脚本。

运行方式（在 skill 目录根下）：

    python tests/test_opus.py

覆盖：合成文件的写出与读回、与 brukeropus 的交叉核对（装了才跑）、横轴生成与重采样、
Windows 超长路径、各类错误文件、批量体检、导出矩阵、日期写法判断。
"""
import csv
import os
import shutil
import sys
import tempfile
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent          # skill 目录
sys.path.insert(0, str(ROOT / "scripts"))               # 四个脚本放在 scripts/ 下

import opus_export as E           # noqa: E402
import opus_scan as S             # noqa: E402
import opus_writer as W           # noqa: E402
from opus_reader import (OpusError, OpusFile, detect_date_order, find_opus_files,  # noqa: E402
                         fs_path, linspace, resample, spectrum_stats, write_bytes_file,
                         write_text_file)

CASES = []


def case(func):
    CASES.append(func)
    return func


def temp_dir():
    return Path(tempfile.mkdtemp(prefix="opus_skill_test_"))


def make_demo_dir():
    """在临时目录里生成一整套演示文件（脚本会建 data 子目录并放两个单文件），测试用完即删。"""
    folder = temp_dir()
    W.make_demo_dir(str(folder))
    return folder


def remove_tree(folder):
    """删除测试用的临时目录。目录里的文件路径都很短，直接删即可。"""
    shutil.rmtree(str(folder), ignore_errors=True)
    if folder.exists():
        print("      （临时目录没能删干净: {}）".format(folder))


def expect_error(func, word):
    try:
        func()
    except OpusError as e:
        assert word in str(e), str(e)
        return
    raise AssertionError(f"应该报错，错误信息里含“{word}”")


@case
def test_roundtrip():
    """合成文件写出去再读回来，数值与命名一致。"""
    folder = temp_dir()
    try:
        path = folder / "roundtrip.0"
        write_bytes_file(str(path), W.make_file("nir", seed=3, sample="t_roundtrip"))
        op = OpusFile(str(path), load_data=True)
        assert op.keys() == ["a", "a_2", "sm", "rf"], op.keys()
        for key, (_, _, npt, fxv, lxv) in W.PRESETS["nir"]["grids"].items():
            sp = op.spectra[key]
            assert sp.npt == npt and sp.values_in_block == npt + 1
            assert abs(sp.x[0] - fxv) < 1e-9 and abs(sp.x[-1] - lxv) < 1e-9
            stats = spectrum_stats(sp)
            assert stats["minmax_matches_status"] is True and stats["n_nan"] == 0
        assert op.key_params()["sample_name"] == "t_roundtrip"
        assert op.default_block() == "a"
    finally:
        remove_tree(folder)


@case
def test_cross_check_brukeropus():
    """装了 brukeropus 时，与它逐点对比。"""
    try:
        from brukeropus import read_opus
    except ImportError:
        print("      （未安装 brukeropus，跳过交叉核对）")
        return
    folder = temp_dir()
    try:
        path = str(folder / "synthetic_mir.0")
        write_bytes_file(path, W.make_file("mir", seed=1, sample="t_cross"))
        mine, ref = OpusFile(path, load_data=True), read_opus(path)
        assert set(ref.data_keys) == set(mine.spectra)
        for key in ref.data_keys:
            a, b = getattr(ref, key), mine.spectra[key]
            assert len(a.x) == len(b.x)
            assert max(abs(float(u) - float(v)) for u, v in zip(a.x, b.x)) < 1e-9
            assert max(abs(float(u) - float(v)) for u, v in zip(a.y.flatten(), b.y)) < 1e-12
    finally:
        remove_tree(folder)


@case
def test_x_axis_and_resample():
    """横轴由起止值和点数生成；重采样后与原网格吻合，范围外留空。"""
    folder = temp_dir()
    try:
        path = str(folder / "synthetic_mir.0")
        write_bytes_file(path, W.make_file("mir", seed=2, sample="t_grid"))
        op = OpusFile(path, load_data=True)
        a, a2 = op.spectra["a"], op.spectra["a_2"]
        assert len(a.x) == 1599 and abs(a.x_step + 2.0) < 1e-12
        assert linspace(4000, 800, 5) == [4000.0, 3200.0, 2400.0, 1600.0, 800.0]
        xs, ys = resample(a2.x, a2.y, a.fxv, a.lxv, a.npt)
        diff = max(abs(u - v) for u, v in zip(ys, a.y))
        assert all(v is not None for v in ys) and diff < 0.05, diff
        xs, ys = resample(a.x, a.y, 12000, 4000, 5)
        assert all(v is None for v in ys)
        xs, ys = resample(a.x[::-1], a.y[::-1], 3900, 900, 3)      # 横轴反过来给也一样
        assert len(ys) == 3 and abs(xs[1] - 2400.0) < 1e-9
    finally:
        remove_tree(folder)


@case
def test_long_path():
    """路径超过 259 个字符的文件也能读。"""
    if os.name != "nt":
        print("      （非 Windows，跳过）")
        return
    folder = temp_dir()
    try:
        long_dir = os.path.join(str(folder), "d" * 250)       # 单级目录名就足以超过 259 个字符
        name = os.path.join(long_dir, "DEMO_20260101_080000.0")
        assert len(long_dir) > 259 and len(name) > 300
        write_bytes_file(name, W.make_file("mir", seed=5, time_=80000))
        op = OpusFile(name, load_data=True)
        assert op.spectra["a"].npt == 1599
        found, walk_errors = find_opus_files(str(folder))      # 目录路径超长时也不能漏
        assert [os.path.basename(p) for p in found] == ["DEMO_20260101_080000.0"], found
        assert walk_errors == []
        rows, summary = S.scan(name)
        assert summary["ok"] == 1 and rows[0]["flags"] == "long_path", rows[0]["flags"]
        assert rows[0]["file"] == "DEMO_20260101_080000.0"
        rows, summary = S.scan(str(folder))
        assert summary["ok"] == 1
        assert rows[0]["file"] == "d" * 250 + "/DEMO_20260101_080000.0"   # 汇总里的路径统一用 /
    finally:
        for target, remove in ((name, os.remove), (long_dir, os.rmdir)):   # 超长路径带前缀逐个删
            try:
                remove(fs_path(target))
            except OSError:
                pass
        remove_tree(folder)


@case
def test_error_cases():
    """不是 OPUS 的、被截断的、含 .. 的路径、不合法的输出文件名。"""
    folder = temp_dir()
    try:
        data = W.make_file("mir")
        (folder / "text.0").write_bytes(b"this is not an opus file")
        (folder / "cut.0").write_bytes(data[:int(len(data) * 0.45)])
        expect_error(lambda: OpusFile(str(folder / "text.0")), "不是 OPUS")
        expect_error(lambda: OpusFile(str(folder / "cut.0")), "截断")
        expect_error(lambda: OpusFile(str(folder / "sub" / ".." / "text.0")), "..")
        expect_error(lambda: write_text_file(str(folder / "notes.txt"), "x"), ".csv")
        expect_error(lambda: write_bytes_file(str(folder / "x.csv"), b"x"), ".0")
    finally:
        remove_tree(folder)


@case
def test_scan_demo():
    """批量体检：演示数据里故意放的几类问题都能查出来。"""
    demo = make_demo_dir()
    try:
        rows, summary = S.scan(str(demo / "data"))
        counts = {k: v["count"] for k, v in summary["flags"].items()}
        assert (summary["files_found"], summary["ok"], summary["error"]) == (14, 12, 2), summary
        assert counts["no_absorbance"] == 1 and counts["time_gap"] == 1, counts
        assert not summary["x_grids_consistent"] and summary["date_format"]["order"] == "ymd"
        normal = next(r for r in rows if r["file"].startswith("DEMO-MIR-03"))
        assert normal["flags"] == "" and normal["datetime"] == "2026-01-01 08:01:20"
        assert normal["minmax_ok"] is True and normal["npt"] == 1599
    finally:
        remove_tree(demo)


@case
def test_export_demo():
    """导出：横轴不一致时分组，指定目标横轴时合成一个矩阵，范围外的点留空。"""
    demo = make_demo_dir()
    folder = temp_dir()
    try:
        grouped = E.export(str(demo / "data"), str(folder), prefix="g")
        assert len(grouped["groups"]) == 3 and grouped["exported"] == 12
        one = E.export(str(demo / "data"), str(folder / "one"), target=(4000.0, 800.0, 801))
        with open(one["groups"][0]["output"], encoding="utf-8-sig") as fh:
            matrix = list(csv.reader(fh))
        assert len(matrix) == 13 and len(matrix[0]) == 802
        nir = next(r for r in matrix[1:] if r[0].startswith("DEMO-NIR-01"))
        assert sum(1 for v in nir[1:] if v == "") == 800
        mir = next(r for r in matrix[1:] if r[0].startswith("DEMO-MIR-01"))
        assert sum(1 for v in mir[1:] if v == "") == 1
        with open(one["meta_csv"], encoding="utf-8-sig") as fh:
            meta = {m["file"]: m for m in csv.DictReader(fh)}
        row = meta["DEMO-NIR-01_20260101_090000.0"]
        assert "partial_overlap" in row["flags"] and row["points_out_of_range"] == "800"
        assert row["datetime"] == "2026-01-01 09:00:00"
    finally:
        remove_tree(folder)
        remove_tree(demo)


@case
def test_date_order():
    """日期写法：日或月大于 12 才能判断，判断不了就返回 None。"""
    assert detect_date_order(["03/04/2026", "25/04/2026"])[0] == "dmy"
    assert detect_date_order(["03/04/2026", "03/25/2026"])[0] == "mdy"
    assert detect_date_order(["03/04/2026", "04/03/2026"])[0] is None
    assert detect_date_order(["03/04/2026"], "mdy")[0] == "mdy"
    assert detect_date_order([20260101])[0] == "ymd"
    folder = temp_dir()
    try:
        path = str(folder / "synthetic_mir.0")
        write_bytes_file(path, W.make_file("mir", seed=7, time_=80000))
        op = OpusFile(path)
        assert op.key_params()["datetime"] == "2026-01-01 08:00:00"
    finally:
        remove_tree(folder)


def main():
    failed = 0
    for func in CASES:
        print(f"[运行] {func.__name__}: {func.__doc__}")
        try:
            func()
            print("      通过")
        except Exception:  # noqa: BLE001
            failed += 1
            print("      失败")
            traceback.print_exc()
    print(f"\n共 {len(CASES)} 项，失败 {failed} 项")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
