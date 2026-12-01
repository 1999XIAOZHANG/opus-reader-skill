#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""按 OPUS 文件结构生成合成的光谱文件，用于演示和自测。

文件里的光谱、样品名、人员、仪器全部由程序合成，不包含任何真实测量数据。
结构参照实测文件：数据块比点数多放 1 个值；同时带取整网格（a）和仪器网格（a_2）两份吸光度。

命令行：
    python opus_writer.py 输出.0 --preset mir         生成单个合成文件
    python opus_writer.py --demo-dir demo/data          生成整套演示文件（含几种有问题的文件）"""
import argparse
import math
import os
import random
import struct
import sys

from opus_reader import linspace, write_bytes_file

MAGIC = b"\x0a\x0a\xfe\xfe"
OPUS_FORMAT_VERSION = 920622.0      # 文件头里的版本字段（格式字段，与数据来源无关）
HEADER_SIZE = 24
MAX_BLOCKS = 40
DEMO_DATE = 20260101

# 两种预设：中红外和近红外。grids 是 {数据块名: (数据块类型, 状态块类型, 点数, 起始, 结束)}
PRESETS = {
    "mir": {
        "resolution": 4.0, "velocity": 20.0, "scans": 32, "noise": 0.002,
        "peaks": [(2925, 0.35, 25), (2855, 0.22, 22), (1735, 0.55, 30), (1450, 0.12, 35),
                  (1250, 0.45, 45), (1080, 0.60, 40), (815, 0.30, 30)],
        "peak_down": 2, "peak_up": 5,             # 随"反应进度"下降 / 上升的峰
        "sc_center": 2500.0, "sc_width": 1800.0,
        "grids": {
            "a":   (0x0000100F, 0x0000101F, 1599, 3996.0, 800.0),
            "a_2": (0x4000100F, 0x4000101F, 1659, 3996.196189880371, 798.4677715301514),
            "sm":  (0x40000407, 0x40000417, 1659, 3996.196189880371, 798.4677715301514),
            "rf":  (0x4000040B, 0x4000041B, 1665, 4003.9108543395996, 794.6104393005371),
        },
    },
    "nir": {
        "resolution": 8.0, "velocity": 10.0, "scans": 16, "noise": 0.001,
        "peaks": [(6880, 0.12, 160), (5780, 0.25, 140), (5200, 0.30, 180),
                  (4740, 0.10, 80), (4330, 0.35, 130), (4260, 0.50, 90)],
        "peak_down": 2, "peak_up": 3,
        "sc_center": 7500.0, "sc_width": 3500.0,
        "grids": {
            "a":   (0x0000100F, 0x0000101F, 1999, 11992.0, 4000.0),
            "a_2": (0x4000100F, 0x4000101F, 2074, 11995.4834, 3999.7801),
            "sm":  (0x40000407, 0x40000417, 2074, 11995.4834, 3999.7801),
            "rf":  (0x4000040B, 0x4000041B, 2080, 12010.9117, 3992.0660),
        },
    },
}
# 文件里的先后顺序：同名数据块靠后的用基础名，所以 a 放在最后
GRID_ORDER = ("a_2", "sm", "rf", "a")

# 演示文件清单：(文件名, 生成参数)
DEMO_SET = [
    ("DEMO-MIR-01_20260101_080000.0", dict(preset="mir", seed=1, sample="demo_mir_01", time_=80000, progress=0.0)),
    ("DEMO-MIR-02_20260101_080040.0", dict(preset="mir", seed=2, sample="demo_mir_02", time_=80040, progress=0.25)),
    ("DEMO-MIR-03_20260101_080120.0", dict(preset="mir", seed=3, sample="demo_mir_03", time_=80120, progress=0.5)),
    ("DEMO-MIR-04_20260101_080200.0", dict(preset="mir", seed=4, sample="demo_mir_04", time_=80200, progress=0.75)),
    ("DEMO-MIR-05_20260101_080240.0", dict(preset="mir", seed=5, sample="demo_mir_05", time_=80240, progress=1.0)),
    ("DEMO-MIR-06_FLAT_20260101_080320.0",
     dict(preset="mir", seed=6, sample="demo_mir_06", time_=80320, flat=True)),
    ("DEMO-MIR-07_NAN_20260101_080400.0",
     dict(preset="mir", seed=7, sample="demo_mir_07", time_=80400, nan_at=0.5)),
    ("DEMO-MIR-08_NO_ABSORBANCE_20260101_080440.0",
     dict(preset="mir", seed=8, sample="demo_mir_08", time_=80440, drop=("a", "a_2"))),
    ("DEMO-NIR-01_20260101_090000.0", dict(preset="nir", seed=11, sample="demo_nir_01", time_=90000, progress=0.0)),
    ("DEMO-NIR-02_20260101_090040.0", dict(preset="nir", seed=12, sample="demo_nir_02", time_=90040, progress=0.25)),
    ("DEMO-NIR-03_20260101_120000.0", dict(preset="nir", seed=13, sample="demo_nir_03", time_=120000, progress=0.5)),
    ("DEMO-NIR-04_20260101_120040.0", dict(preset="nir", seed=14, sample="demo_nir_04", time_=120040, progress=0.75)),
]
TRUNCATED_NAME = "DEMO-MIR-09_TRUNCATED_20260101_080480.0"
NOT_OPUS_NAME = "NOT_OPUS_20260101_080520.0"
NOT_OPUS_TEXT = "This is not an OPUS file. It only has the .0 extension.\n"


def record(key, value):
    """一条参数记录：[3 字符键][填充][int16 类型][int16 长度(字)][值]。0 = int32，1 = float64，其余 = 字符串。"""
    if isinstance(value, int):
        dtype, payload = 0, struct.pack("<i", value)
    elif isinstance(value, float):
        dtype, payload = 1, struct.pack("<d", value)
    else:
        payload = str(value).encode("cp1252") + b"\x00"
        payload += b"\x00" * (-len(payload) % 2)
        dtype = 3 if len(payload) <= 4 else 2
    return key.encode("ascii")[:3].ljust(3, b" ") + b"\x00" + struct.pack(
        "<2h", dtype, len(payload) // 2) + payload


def param_block(items):
    return b"".join(record(k, v) for k, v in items) + b"END\x00\x00\x00\x00\x00"


def build_file(blocks):
    """blocks 是 [(块类型, 内容字节)]，返回完整的文件字节。"""
    padded = [(t, p + b"\x00" * (-len(p) % 4)) for t, p in blocks]
    max_blocks = max(MAX_BLOCKS, len(padded))
    header = MAGIC + struct.pack("<diii", OPUS_FORMAT_VERSION, HEADER_SIZE, max_blocks, len(padded))
    offset = HEADER_SIZE + 12 * max_blocks
    directory, body = b"", b""
    for type_int, payload in padded:
        directory += struct.pack("<iii", type_int, len(payload) // 4, offset)
        body += payload
        offset += len(payload)
    directory += struct.pack("<iii", 0, 0, 0) * (max_blocks - len(padded))
    return header + directory + body


def _peaks(config, progress):
    peaks = []
    for i, (center, height, width) in enumerate(config["peaks"]):
        if i == config["peak_down"]:
            height *= 1.0 - 0.6 * progress
        elif i == config["peak_up"]:
            height *= 0.6 + 0.4 * progress
        peaks.append((center, height, width))
    return peaks


def _absorbance(x_values, peaks, noise, rng):
    out = []
    for x in x_values:
        y = 0.0
        for center, height, width in peaks:
            y += height * math.exp(-((x - center) / width) ** 2)
        if noise:
            y += rng.gauss(0.0, noise)
        out.append(y)
    return out


def _single_channel(x_values, center, width, gain, noise, rng):
    return [gain * math.exp(-((x - center) / width) ** 2) + (rng.gauss(0.0, noise) if noise else 0.0)
            for x in x_values]


def make_file(preset="mir", seed=1, sample="demo_sample", date=DEMO_DATE, time_=80000,
              progress=0.0, flat=False, nan_at=None, drop=()):
    """生成一个合成文件的字节。

    progress 是 0~1 的"反应进度"，用来让峰高随批次变化；flat 生成平线；
    nan_at 在吸光度里放一个 NaN（0~1 的位置比例）；drop 指定不生成的数据块名。
    """
    cfg = PRESETS[preset]
    rng = random.Random(seed)
    peaks = _peaks(cfg, progress)
    instrument = [("INS", "SYNTH-SPECTRO"), ("SRN", "SYN-0001"), ("SRT", float(time_)), ("DUR", 12.5)]
    fourier = [("APF", "BQ"), ("PHZ", 1), ("PHR", 32.0), ("ZFF", "2")]
    optics = [("APT", "Open"), ("SRC", "Synthetic source"), ("BMS", "Synthetic beamsplitter"),
              ("DTC", "Synthetic detector"), ("VEL", cfg["velocity"])]
    blocks = [
        (0x20, param_block(instrument + [("RSN", 100 + seed), ("HUM", 40.0)])),
        (0x28, param_block(instrument)),
        (0x30, param_block([("AQM", "D"), ("RES", cfg["resolution"]), ("NSS", cfg["scans"])])),
        (0x38, param_block([("AQM", "D"), ("RES", cfg["resolution"]), ("NSR", cfg["scans"])])),
        (0x40, param_block(fourier)),
        (0x48, param_block(fourier)),
        (0x60, param_block(optics)),
        (0x68, param_block(optics)),
        (0xA0, param_block([("SNM", sample), ("CNM", "demo_user"), ("EXP", "synthetic demo"),
                            ("SFM", "Liquid"), ("CPY", "SYNTH LAB"), ("DPM", "Demo")])),
        (0xB0, param_block([("FA2", "Demo measuring point"), ("FA4", "DEMO-B01"),
                            ("PCN", "Demo channel"), ("PCB", "DEMO-P01")])),
    ]
    for name in GRID_ORDER:
        if name in drop:
            continue
        data_type, status_type, npt, fxv, lxv = cfg["grids"][name]
        x_values = linspace(fxv, lxv, npt)
        if name.startswith("a"):
            values = [0.0] * npt if flat else _absorbance(x_values, peaks, cfg["noise"], rng)
        else:
            gain = 1.0 if name == "sm" else 1.05
            values = _single_channel(x_values, cfg["sc_center"], cfg["sc_width"], gain,
                                     0.002 if name == "sm" else 0.0, rng)
        if nan_at is not None and name == "a":
            values[int(nan_at * (npt - 1))] = float("nan")
        stored = struct.unpack("<%df" % npt, struct.pack("<%df" % npt, *values))   # 先按 float32 存
        blocks.append((status_type, param_block([
            ("DPF", 1), ("NPT", npt), ("FXV", fxv), ("LXV", lxv), ("CSF", 1.0),
            ("MXY", max(stored)), ("MNY", min(stored)), ("DAT", date), ("TIM", time_), ("DXU", "WN")])))
        blocks.append((data_type, struct.pack("<%df" % (npt + 1), *(list(stored) + [stored[-1]]))))
    return build_file(blocks)


def write_file(path, data):
    """写出合成文件。只允许写 .0 文件，路径不能包含 ..。"""
    return write_bytes_file(path, data, (".0",))


def make_demo_dir(directory):
    """生成整套演示文件，返回写出的文件名列表。

    在 directory 下建一个 data 子目录放整批文件，另外在 directory 根下放两个单文件
    （中红外、近红外各一个），方便直接读取单个文件做演示。
    """
    data_dir = os.path.join(directory, "data")
    os.makedirs(data_dir, exist_ok=True)
    written = []
    for name, options in DEMO_SET:
        write_file(os.path.join(data_dir, name), make_file(**options))
        written.append(os.path.join("data", name))
    complete = make_file(preset="mir", seed=9, sample="demo_mir_09", time_=80480)
    write_file(os.path.join(data_dir, TRUNCATED_NAME), complete[:int(len(complete) * 0.45)])
    write_file(os.path.join(data_dir, NOT_OPUS_NAME), NOT_OPUS_TEXT.encode("ascii"))
    written += [os.path.join("data", TRUNCATED_NAME), os.path.join("data", NOT_OPUS_NAME)]
    for name, preset, seed, sample in (("synthetic_mir.0", "mir", 1, "demo_mir"),
                                       ("synthetic_nir.0", "nir", 11, "demo_nir")):
        write_file(os.path.join(directory, name), make_file(preset=preset, seed=seed, sample=sample))
        written.append(name)
    return written


def main(argv=None):
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass
    ap = argparse.ArgumentParser(description="生成合成的 OPUS 光谱文件（全部是程序合成的假数据）")
    ap.add_argument("output", nargs="?", help="输出文件路径（以 .0 结尾）")
    ap.add_argument("--preset", choices=sorted(PRESETS), default="mir", help="中红外 mir 或近红外 nir（默认 mir）")
    ap.add_argument("--seed", type=int, default=1, help="随机种子")
    ap.add_argument("--sample", default="demo_sample", help="写进文件的样品名")
    ap.add_argument("--date", type=int, default=DEMO_DATE, help="测量日期，格式 20260101")
    ap.add_argument("--time", type=int, default=80000, help="测量时间，格式 80000")
    ap.add_argument("--progress", type=float, default=0.0, help="反应进度 0~1，用来改变峰高")
    ap.add_argument("--demo-dir", metavar="DIR", help="生成整套演示文件到这个目录（忽略单个文件的参数）")
    args = ap.parse_args(argv)

    try:
        if args.demo_dir:
            names = make_demo_dir(args.demo_dir)
            print(f"已在 {args.demo_dir} 生成 {len(names)} 个合成文件:")
            for name in names:
                print("  ", name)
        elif args.output:
            data = make_file(args.preset, args.seed, args.sample, args.date, args.time, args.progress)
            path = write_file(args.output, data)
            print(f"已生成 {path}（{len(data)} 字节，预设 {args.preset}）")
        else:
            ap.error("请给出输出文件路径，或用 --demo-dir 生成整套演示文件")
    except OpusError as e:
        print(f"错误: {e}")
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
