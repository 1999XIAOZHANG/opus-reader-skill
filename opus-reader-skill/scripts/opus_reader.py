#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""OPUS 光谱文件读取工具（只依赖 Python 标准库）。

Bruker OPUS 软件保存的光谱文件（扩展名通常是 .0、.1、.2 …）里，数据块只存纵坐标。
横坐标要用与它配对的"数据状态"参数块里的三个数生成：起始值 FXV、结束值 LXV、点数 NPT。

命令行：
    python opus_reader.py 文件.0                        JSON 摘要（不含整条光谱）
    python opus_reader.py 文件.0 --block a_2            只看指定的数据块
    python opus_reader.py 文件.0 --spectrum             输出里附带 x、y 数组
    python opus_reader.py 文件.0 --csv out.csv          把 x、y 存成 CSV
    python opus_reader.py 文件.0 --xrange 4000 800 --npt 801    重采样到指定横轴

作为模块：
    from opus_reader import OpusFile, OpusError, fs_path, find_opus_files, linspace, resample
"""
import argparse
import array
import csv
import io
import json
import math
import os
import re
import struct
import sys
from pathlib import Path

__all__ = ["OpusError", "OpusFile", "Spectrum", "normalized_path", "fs_path", "is_file",
           "is_long_path", "find_opus_files", "linspace", "resample", "spectrum_stats", "write_text_file",
           "write_bytes_file", "open_text_output", "normalize_datetime", "detect_date_order",
           "batch_datetimes", "KEY_PARAMS", "PARAM_LABELS", "KIND_LABEL", "GROUP_NAMES"]

MAGIC = b"\x0a\x0a\xfe\xfe"
HEADER_SIZE = 24
DIR_ENTRY_SIZE = 12
LONG_PATH_PREFIX = "\\\\?\\"
MAX_PATH_LIMIT = 259            # Windows 普通路径上限（不含结尾的空字符）
DEFAULT_BLOCK_ORDER = ("a", "t", "r", "km", "ra", "atr", "e", "logr", "pas")

# 数据类别的缩写与名称（块类型第 3 个字段，取值 0–31）
KIND_ABBREV = {1: "", 2: "ig", 3: "ph", 4: "a", 5: "t", 6: "km", 7: "tr", 8: "gcig", 9: "gcsc",
               10: "ra", 11: "e", 12: "r", 14: "pw", 15: "logr", 16: "atr", 17: "pas",
               18: "arit", 19: "aria", 22: "match"}
KIND_LABEL = {1: "Spectrum", 2: "Interferogram", 3: "Phase", 4: "Absorbance", 5: "Transmittance",
              6: "Kubelka-Munk", 7: "Trace", 8: "gc File, Series of Interferograms",
              9: "gc File, Series of Spectra", 10: "Raman", 11: "Emission", 12: "Reflectance",
              13: "Directory", 14: "Power", 15: "log Reflectance", 16: "ATR",
              17: "Photoacoustic", 18: "Result of Arithmetics", 19: "Result of Arithmetics",
              22: "Match"}
CHANNEL_ABBREV = {1: "sm", 2: "rf"}          # 1 样品，2 背景，3 比值后（不加前缀）

# 参数组（块类型第 2 个字段）
GROUP_NAMES = {1: "data_status", 2: "instrument", 3: "acquisition", 4: "fourier_transform",
               5: "plot", 6: "optics", 7: "gc", 8: "library_search", 9: "communication",
               10: "sample_origin", 11: "lab_process"}

# 常见参数键的含义（三字母键，取自 OPUS 参数命名）
PARAM_LABELS = {
    "NPT": "点数", "FXV": "横轴起始值", "LXV": "横轴结束值", "CSF": "纵轴缩放系数",
    "DPF": "数据点格式（1 = float32，2 = int32）", "DXU": "横轴单位", "MNY": "纵轴最小值",
    "MXY": "纵轴最大值", "SNM": "样品名", "CNM": "操作员", "INR": "仪器", "SRN": "仪器序列号",
    "INS": "仪器类型", "DAT": "测量日期", "TIM": "测量时间", "NSS": "样品扫描次数",
    "NSR": "背景扫描次数", "RES": "分辨率", "VEL": "扫描速度", "MMQ": "测量模式",
    "EXP": "实验名", "SFM": "样品形态", "COM": "化合物名", "DPM": "部门", "CPY": "公司",
    "HNM": "主机名", "DAP": "数据文件路径", "FA4": "批号", "PCB": "过程批号",
    "PCN": "过程通道名", "APT": "孔径设置", "APF": "变迹函数", "SRC": "光源设置",
    "BMS": "分束器设置", "DTC": "探测器设置", "HFL": "高频折叠限", "LFL": "低频折叠限",
    "DUR": "扫描用时（秒）", "SRT": "开始时间（秒）", "ERT": "结束时间（秒）",
}
# 摘要里单独整理出来的关键参数：(文件里的键, 输出里的名字)
KEY_PARAMS = [("SNM", "sample_name"), ("CNM", "operator"), ("INR", "instrument"),
              ("SRN", "instrument_serial"), ("INS", "instrument_type"), ("DAT", "date"),
              ("TIM", "time"),
              ("NSS", "sample_scans"), ("NSR", "background_scans"), ("RES", "resolution"),
              ("VEL", "scanner_velocity"), ("MMQ", "measuring_mode"), ("EXP", "experiment"),
              ("SFM", "sample_form"), ("COM", "compound_name"), ("DPM", "department"),
              ("CPY", "company"), ("HNM", "host_name"), ("DAP", "data_file_path"),
              ("FA4", "batch_number"), ("PCB", "process_batch_number"),
              ("PCN", "process_channel_name")]

_KEY_RE = re.compile(rb"[A-Z0-9]{3}")
_INF = float("inf")


class OpusError(Exception):
    """文件无法读取、不是有效的 OPUS 文件，或路径/参数不合法。"""


# ---------------------------------------------------------------- 路径与数学工具

def normalized_path(path):
    """规范化路径：拒绝含 .. 的路径，返回解析后的绝对路径（Path 对象）。"""
    p = Path(os.fspath(path))
    if ".." in p.parts:
        raise OpusError("路径里不能包含 ..，请改用规范化后的路径: " + str(p))
    return p.resolve()


def _verbatim(path):
    """Windows 上始终带长路径前缀的绝对路径，其他平台原样返回。"""
    resolved = str(normalized_path(path))
    if os.name != "nt" or resolved.startswith(LONG_PATH_PREFIX):
        return resolved
    if resolved.startswith("\\\\"):               # UNC 路径
        return "\\\\?\\UNC\\" + resolved[2:]
    return LONG_PATH_PREFIX + resolved


def fs_path(path):
    """返回可以直接传给 open() 的路径。Windows 上超过 259 个字符的长路径会自动加上前缀。"""
    plain = str(normalized_path(path))
    if os.name != "nt" or len(plain) > MAX_PATH_LIMIT or plain.startswith("\\\\"):
        return _verbatim(path)
    return plain


def is_file(path):
    """路径是否是一个已存在的文件（支持长路径）。"""
    return os.path.isfile(fs_path(path))


def is_long_path(path):
    """路径长度是否超过 Windows 普通路径上限（非 Windows 恒为 False）。"""
    return os.name == "nt" and len(str(normalized_path(path))) > MAX_PATH_LIMIT


def write_bytes_file(path, data, suffixes=(".0",)):
    """把字节写到指定路径并返回写出的路径。只允许写给定扩展名的文件，路径不能包含 ..。

    Windows 上支持超过 259 个字符的长路径。
    """
    target = normalized_path(path)                 # 含 .. 的路径在这里被拒绝，并解析成绝对路径
    if target.suffix.lower() not in suffixes:
        raise OpusError("只能写出 {} 文件，收到的是: {}".format(" / ".join(suffixes), target.name))
    if os.name == "nt" and len(str(target)) > MAX_PATH_LIMIT:
        long_target = Path(LONG_PATH_PREFIX + str(target))     # 超长路径要带前缀
        long_target.parent.mkdir(parents=True, exist_ok=True)
        long_target.write_bytes(data)
    else:
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    return str(target)


def open_text_output(path, suffixes=(".csv",)):
    """打开一个用于写入的文本文件并返回文件对象（调用方负责关闭），适合边算边写。

    只允许写给定扩展名的文件，路径不能包含 ..。
    """
    target = normalized_path(path)
    if target.suffix.lower() not in suffixes:
        raise OpusError("只能写出 {} 文件，收到的是: {}".format(
            " / ".join(suffixes), target.name))
    target.parent.mkdir(parents=True, exist_ok=True)
    return target.open("w", newline="", encoding="utf-8-sig")


def write_text_file(path, text, suffixes=(".csv",)):
    """把文本写到指定路径。只允许写给定扩展名的文件，路径不能包含 ..。"""
    target = normalized_path(path)
    if target.suffix.lower() not in suffixes:
        raise OpusError("只能写出 {} 文件，收到的是: {}".format(
            " / ".join(suffixes), target.name))
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(text.encode("utf-8-sig"))
    return str(target)


def linspace(start, stop, num):
    """[start, stop] 上等间隔的 num 个点（含两端）。"""
    if num < 1:
        return []
    if num == 1:
        return [float(start)]
    step = (stop - start) / (num - 1)
    return [start + i * step for i in range(num - 1)] + [float(stop)]


def resample(x, y, fxv, lxv, npt):
    """把 (x, y) 线性插值到 [fxv, lxv] 上等间隔的 npt 个点。

    返回 (新横轴, 新纵轴)。落在原横轴范围之外的点为 None。x 必须单调。
    """
    new_x = linspace(fxv, lxv, npt)
    if len(x) != len(y) or len(x) < 2:
        raise OpusError("原始数据点数不足，无法重采样")
    if x[0] > x[-1]:
        x, y = x[::-1], y[::-1]
    out = []
    j, n = 0, len(x)
    for xv in new_x:
        if xv < x[0] or xv > x[-1]:
            out.append(None)
            continue
        while j + 1 < n and x[j + 1] < xv:
            j += 1
        while j > 0 and x[j] > xv:
            j -= 1
        x0, x1 = x[j], x[j + 1]
        out.append(y[j] if x1 == x0 else y[j] + (y[j + 1] - y[j]) * (xv - x0) / (x1 - x0))
    return new_x, out


_DATE_SPLIT = re.compile(r"(\d{1,4})[/.\-](\d{1,2})[/.\-](\d{1,4})")
_TIME_SPLIT = re.compile(r"(\d{1,2}):(\d{2}):(\d{2})")


def _date_parts(value):
    """把日期拆成 (第一段, 第二段, 年, 写法)。

    写法是 'ymd'（整数 20250926 或年写在最前，确定）、'dmy'（用点分隔，按日月年）
    或 'slash'（用斜杠分隔，可能是日月年也可能是月日年，取决于仪器电脑的系统区域）。
    """
    if isinstance(value, int):
        return value // 100 % 100, value % 100, value // 10000, "ymd"
    m = _DATE_SPLIT.search(str(value))
    if not m:
        return None
    a, b, c = (int(g) for g in m.groups())
    if len(m.group(1)) == 4:
        return b, c, a, "ymd"
    if m.group(0)[len(m.group(1))] == ".":
        return a, b, c, "dmy"
    return a, b, c, "slash"


def detect_date_order(dates, order=None):
    """判断一批斜杠分隔的日期是 日/月/年 还是 月/日/年。返回 (写法, 说明)。

    写法是 'dmy'、'mdy'，或 None（数据里没有能区分两者的日期）。OPUS 按仪器电脑的系统区域
    写日期，所以 09/03/2026 既可能是 9 月 3 日，也可能是 3 月 9 日。
    """
    if order in ("dmy", "mdy"):
        return order, "按 --date-format 的指定解读为" + ("日/月/年" if order == "dmy" else "月/日/年")
    first_max = second_max = slash_dates = 0
    for value in dates:
        parts = _date_parts(value)
        if parts and parts[3] == "slash":
            slash_dates += 1
            first_max = max(first_max, parts[0])
            second_max = max(second_max, parts[1])
    if not slash_dates:
        return "ymd", "数据里没有需要判断写法的斜杠日期"
    if first_max > 12 and second_max > 12:
        return None, "同一批数据里日/月/年和月/日/年两种写法都出现了，请分批处理或用 --date-format 指定"
    if first_max > 12:
        return "dmy", "日期第一段最大到 {}，是日/月/年写法".format(first_max)
    if second_max > 12:
        return "mdy", "日期第二段最大到 {}，是月/日/年写法".format(second_max)
    return None, "斜杠分隔的日期无法判断是日/月/年还是月/日/年，请用 --date-format 指定"


def normalize_datetime(date, time_, order=None):
    """把 OPUS 里的日期和时间转成 'YYYY-MM-DD HH:MM:SS'，判断不了时返回 None。

    日期和时间可能是整数（20250926、30043），也可能是字符串
    （09/03/2026、20:32:20.634 (GMT+8)）。毫秒和时区标注不保留。
    """
    if date is None or time_ is None:
        return None
    parts = _date_parts(date)
    if parts is None:
        return None
    first, second, year, kind = parts
    if kind == "ymd":
        month, day = first, second
    elif kind == "dmy":
        month, day = second, first
    else:
        chosen = order or ("dmy" if first > 12 else "mdy" if second > 12 else None)
        if not chosen:
            return None
        month, day = (second, first) if chosen == "dmy" else (first, second)
    if isinstance(time_, int):
        hour, minute, second_ = time_ // 10000, time_ // 100 % 100, time_ % 100
    else:
        m = _TIME_SPLIT.search(str(time_))
        if not m:
            return None
        hour, minute, second_ = (int(g) for g in m.groups())
    if not (1 <= month <= 12 and 1 <= day <= 31 and hour < 24 and minute < 60 and second_ < 60):
        return None
    return "{:04d}-{:02d}-{:02d} {:02d}:{:02d}:{:02d}".format(year, month, day, hour, minute, second_)


def batch_datetimes(pairs, order=None):
    """给一批 (日期, 时间) 统一解读日期写法。返回 (归一化时间列表, 写法, 说明)。"""
    chosen, note = detect_date_order([d for d, t in pairs if d is not None], order)
    return [normalize_datetime(d, t, chosen) for d, t in pairs], chosen, note


def find_opus_files(root, extensions=(".0",), recursive=True):
    """找出目录下指定扩展名的文件，返回 (按路径排序的文件列表, 无法访问的目录说明列表)。"""
    root = os.path.abspath(os.fspath(root))       # 先把 .. 之类的相对写法展开
    if is_file(root):
        return [root], []
    if not os.path.isdir(fs_path(root)):
        raise OpusError(f"目录不存在: {root}")
    exts = {e.lower() if e.startswith(".") else "." + e.lower() for e in extensions}
    found, errors = [], []

    def on_error(err):
        errors.append("{}: {}".format(getattr(err, "filename", ""), getattr(err, "strerror", err)))

    # 从带长路径前缀的根路径开始遍历，子目录的路径再长也能进去，不会悄悄漏掉文件
    walk_root = _verbatim(root)
    if recursive:
        for dirpath, dirnames, filenames in os.walk(walk_root, onerror=on_error):
            dirnames.sort()
            relative = os.path.relpath(dirpath, walk_root)
            base = root if relative == "." else os.path.join(root, relative)
            for name in filenames:
                if os.path.splitext(name)[1].lower() in exts:
                    found.append(os.path.join(base, name))
    else:
        for name in os.listdir(walk_root):
            if os.path.splitext(name)[1].lower() in exts:
                found.append(os.path.join(root, name))
    found.sort()
    return found, errors


# ---------------------------------------------------------------- 文件结构

def block_type(type_int):
    """把块类型整数拆成 6 个字段：
    (实部/虚部, 样品/背景, 参数组, 数据类别, 导数阶数, 系列/报告)。"""
    t = type_int & 0xFFFFFFFF
    return (t & 3, (t >> 2) & 3, (t >> 4) & 63, (t >> 10) & 127, (t >> 17) & 3, (t >> 19) & 7)


def data_key(c1, c3):
    """数据块的简短名字：a 吸光度、t 透过率、sm 样品单通道、rf 背景单通道、igsm 样品干涉图 …"""
    kind, channels = c3 % 32, c3 // 32 + 1
    key = KIND_ABBREV.get(kind, f"_{c3}") + CHANNEL_ABBREV.get(c1, "" if c1 <= 3 else f"_{c1}")
    if channels > 1:
        key += f"_{channels}ch"
    return key or "sc"


def _category(c0, c1, c2, c3, c4, c5):
    if c2 == 1:
        return "status"
    if (c0, c1, c2, c3, c4, c5) == (0, 0, 0, 13, 0, 0):
        return "directory"
    if (c0, c1, c2, c3, c4, c5) == (0, 0, 0, 0, 0, 5):
        return "history"
    if c5 == 5 and c2 == 0 and c3 not in (0, 13):
        return "report"
    if c5 in (2, 3, 4) and (c0, c1, c2, c3, c4) == (0, 0, 0, 0, 0):
        return "report"
    if c2 == 0 and c3 not in (0, 13):
        if c5 == 2:
            return "series"           # 三维数据（时间序列、成像映射等）
        if c5 in (0, 1, 4):
            return "data"             # 4 是带前置元数据的紧凑格式
        return "report" if c5 in (3, 5) else "unknown"
    if c2 > 0 or (c0, c1, c2, c3, c4, c5) == (0, 0, 0, 0, 0, 1):
        return "params"
    return "unknown"


def parse_params(raw):
    """解析参数块：若干条 [3 字符键][1 字节填充][int16 类型][int16 长度(字)][值] 记录，以 END 结束。

    返回 (参数字典, 是否完整解析到末尾)。类型 0 是 int32，1 是 float64，其余是字符串。
    """
    out, loc, n, clean = {}, 0, len(raw), True
    while loc + 8 <= n:
        key = raw[loc:loc + 3]
        dtype, size = struct.unpack_from("<2h", raw, loc + 4)
        nbytes = size * 2
        if key == b"END":
            break
        if not _KEY_RE.match(key) or not (0 <= dtype <= 64) or nbytes < 2 or loc + 8 + nbytes > n:
            clean = False
            break
        chunk = raw[loc + 8:loc + 8 + nbytes]
        if dtype == 0 and nbytes >= 4:
            value = struct.unpack_from("<i", chunk)[0]
        elif dtype == 1 and nbytes >= 8:
            value = struct.unpack_from("<d", chunk)[0]
        else:
            end = chunk.find(b"\x00")
            value = chunk[:end if end >= 0 else None].decode("cp1252", "replace")
        out[key.decode("ascii")] = value
        loc += 8 + nbytes
    return out, clean


class Block:
    """文件里的一个块（只有目录信息，内容按需读取）。"""
    __slots__ = ("index", "type_int", "offset", "size", "c0", "c1", "c2", "c3", "c4", "c5",
                 "flag", "category", "key", "params", "params_ok", "out_of_range")

    def __init__(self, index, type_int, size, offset, file_size):
        self.index, self.type_int, self.size, self.offset = index, type_int, size, offset
        self.c0, self.c1, self.c2, self.c3, self.c4, self.c5 = block_type(type_int)
        self.flag = bool(type_int & 0x40000000)
        self.category = _category(self.c0, self.c1, self.c2, self.c3, self.c4, self.c5)
        self.key = data_key(self.c1, self.c3) if self.category == "data" else None
        self.params, self.params_ok = None, None
        self.out_of_range = offset < HEADER_SIZE or size < 0 or offset + size > file_size

    @property
    def hex(self):
        return "0x{:08X}".format(self.type_int & 0xFFFFFFFF)

    def describe(self):
        d = {"index": self.index, "type": self.hex, "category": self.category,
             "offset": self.offset, "size_bytes": self.size}
        if self.category == "data":
            d["key"], d["kind"] = self.key, KIND_LABEL.get(self.c3 % 32, f"kind {self.c3}")
        elif self.category in ("status", "params"):
            d["group"] = GROUP_NAMES.get(self.c2, f"group {self.c2}")
            if self.c1 == 2:
                d["group"] += "_rf"
            if self.category == "status":
                d["kind"] = KIND_LABEL.get(self.c3, "")
        if self.params_ok is False:
            d["note"] = "按参数块解析失败，已跳过"
        if self.out_of_range:
            d["note"] = "块超出文件范围"
        return d


class Spectrum:
    """一个数据块及其横轴信息。调用 load() 之后才有 x、y。"""
    __slots__ = ("key", "label", "npt", "fxv", "lxv", "x_unit", "csf", "values_in_block",
                 "status_params", "data_block", "status_block", "x", "y")

    def __init__(self, key, data_block, status_block):
        self.key, self.data_block, self.status_block = key, data_block, status_block
        self.label = KIND_LABEL.get(data_block.c3 % 32, f"kind {data_block.c3}")
        if data_block.c1 == 1:
            self.label = "Sample " + self.label
        elif data_block.c1 == 2:
            self.label = "Reference " + self.label
        p = status_block.params
        self.status_params = p
        self.npt = p.get("NPT")
        self.fxv, self.lxv = p.get("FXV"), p.get("LXV")
        self.x_unit = p.get("DXU")
        self.csf = p.get("CSF", 1.0)
        self.values_in_block = data_block.size // 4
        self.x = self.y = None

    @property
    def x_step(self):
        if not isinstance(self.npt, int) or self.npt < 2 or self.fxv is None or self.lxv is None:
            return None
        return (self.lxv - self.fxv) / (self.npt - 1)

    def load(self, path):
        """读取数据块，生成横轴。数据块的值多于点数时取前 NPT 个（紧凑格式取末尾 NPT 个）。"""
        if not isinstance(self.npt, int) or self.npt <= 0:
            raise OpusError(f"数据块 {self.key} 的状态块里没有有效的点数 NPT，无法生成横轴")
        if self.fxv is None or self.lxv is None:
            raise OpusError(f"数据块 {self.key} 的状态块里没有横轴起止值 FXV / LXV，无法生成横轴")
        d = self.data_block
        dtype_code = self.status_params.get("DPF", 1)
        with open(fs_path(path), "rb") as fh:
            fh.seek(d.offset)
            raw = fh.read(d.size if d.c5 == 4 else self.npt * 4)
        if len(raw) < self.npt * 4:
            raise OpusError(f"数据块 {self.key} 只剩 {len(raw) // 4} 个值，少于点数 NPT={self.npt}")
        arr = array.array("f" if dtype_code == 1 else "i")
        if arr.itemsize != 4:
            raise OpusError("当前平台的 32 位数组类型不可用")
        arr.frombytes(raw[:len(raw) // 4 * 4])
        if sys.byteorder == "big":
            arr.byteswap()
        arr = arr[-self.npt:] if d.c5 == 4 else arr[:self.npt]
        csf = self.csf if isinstance(self.csf, (int, float)) else 1.0
        if csf == 1:
            self.y = array.array("d", arr)
        else:
            self.y = array.array("d", (v * csf for v in arr))
        self.x = linspace(self.fxv, self.lxv, self.npt)
        return self

    def summary(self, with_stats=True):
        d = {"key": self.key, "label": self.label, "npt": self.npt,
             "x_start": self.fxv, "x_end": self.lxv, "x_step": self.x_step,
             "x_unit": self.x_unit, "values_in_block": self.values_in_block,
             "status_params": self.status_params}
        if isinstance(self.npt, int):
            if self.values_in_block < self.npt:
                d["note"] = "数据块里的值少于点数"
            elif self.values_in_block > self.npt:
                d["note"] = "数据块里有 {} 个值，只取前 {} 个".format(self.values_in_block, self.npt)
        if with_stats and self.y is not None:
            d.update(spectrum_stats(self))
        return d


def spectrum_stats(spectrum):
    """数据块的统计量：最值、均值、NaN / Inf 个数、是否为平线、最值是否与状态块记录一致。"""
    y = spectrum.y
    n_nan = sum(1 for v in y if v != v)
    n_inf = sum(1 for v in y if v == _INF or v == -_INF)
    finite = [v for v in y if math.isfinite(v)] if (n_nan or n_inf) else y
    stats = {"n_nan": n_nan, "n_inf": n_inf}
    if not len(finite):
        stats.update(y_min=None, y_max=None, y_mean=None, flat=True, minmax_matches_status=None)
        return stats
    lo, hi = min(finite), max(finite)
    stats.update(y_min=lo, y_max=hi, y_mean=sum(finite) / len(finite),
                 flat=(hi - lo) <= 1e-9 * max(1.0, abs(hi), abs(lo)))
    mny, mxy = spectrum.status_params.get("MNY"), spectrum.status_params.get("MXY")
    if not n_nan and isinstance(mny, (int, float)) and isinstance(mxy, (int, float)):
        close = lambda a, b: abs(a - b) <= 1e-6 * max(1.0, abs(b))   # noqa: E731
        stats["minmax_matches_status"] = bool(close(lo, mny) and close(hi, mxy))
    else:
        stats["minmax_matches_status"] = None
    return stats


class OpusFile:
    """一个 OPUS 文件：文件头、块目录、参数，以及配对好的数据块（spectra）。

    path      : 文件路径
    version   : 文件头里记录的 OPUS 版本号
    blocks    : 全部块（Block 对象，按目录顺序）
    params    : {参数组名: {键: 值}}，例如 instrument、acquisition、optics
    spectra   : {数据块名: Spectrum}，例如 a、a_2、sm、rf
    warnings  : 解析过程中发现的问题（不影响其余内容）
    unparsed  : 无法按参数块解析、已跳过的块
    """
    def __init__(self, path, load_data=False):
        self.path = os.fspath(path)
        self.warnings, self.unparsed = [], []
        self.blocks, self.params, self.spectra = [], {}, {}
        try:
            fh = open(fs_path(path), "rb")
        except OSError as e:
            raise OpusError(f"无法打开文件: {getattr(e, 'strerror', e)}") from None
        with fh:
            try:
                header = fh.read(HEADER_SIZE)
                if len(header) < HEADER_SIZE or header[:4] != MAGIC:
                    raise OpusError("不是 OPUS 文件（文件头标识不符）")
                self.version, start, max_blocks, num_blocks = struct.unpack_from("<diii", header, 4)
                fh.seek(0, os.SEEK_END)
                self.size = fh.tell()
                if not HEADER_SIZE <= start < self.size:
                    raise OpusError(f"文件头里的目录位置异常（{start}）")
                if not 0 < max_blocks <= 4096:
                    raise OpusError(f"文件头里的最大块数异常（{max_blocks}）")
                fh.seek(start)
                raw = fh.read(DIR_ENTRY_SIZE * max_blocks)
                if len(raw) < DIR_ENTRY_SIZE * max_blocks:
                    raise OpusError("文件被截断：块目录不完整")
                for i in range(max_blocks):
                    type_int, size_words, offset = struct.unpack_from("<3i", raw, DIR_ENTRY_SIZE * i)
                    if offset <= 0:
                        break
                    self.blocks.append(Block(i, type_int, size_words * 4, offset, self.size))
                if num_blocks != len(self.blocks):
                    self.warnings.append(
                        f"文件头记录 {num_blocks} 个块，目录里实际有 {len(self.blocks)} 个")
                broken = [b.hex for b in self.blocks if b.out_of_range]
                if broken:
                    raise OpusError("文件被截断或不完整：有 {} 个块超出文件范围".format(len(broken)))
                self._read_params(fh)
                self._pair()
                if load_data:
                    for sp in self.spectra.values():
                        sp.load(self.path)
            except struct.error:
                raise OpusError("文件被截断，内容不完整") from None
            except OSError as e:
                raise OpusError(f"读取失败: {getattr(e, 'strerror', e)}") from None

    # -- 内部：读参数、配对
    def _read_params(self, fh):
        for b in self.blocks:
            if b.category not in ("status", "params"):
                continue
            fh.seek(b.offset)
            raw = fh.read(b.size)
            params, clean = parse_params(raw)
            if b.category == "params" and (not params or (not clean and b.size > 256)):
                b.params, b.params_ok = None, False
                self.unparsed.append(b.hex)
                continue
            b.params, b.params_ok = params, clean
            if b.category == "params":
                name = GROUP_NAMES.get(b.c2, f"group {b.c2}")
                if b.c1 == 2:
                    name += "_rf"
                target = self.params.setdefault(name, {})
                for k, v in params.items():
                    target.setdefault(k, v)

    def _status_fits(self, data_block, status_block):
        """用状态块记录的最小/最大值核对数据块和状态块是否配对。"""
        try:
            sp = Spectrum("check", data_block, status_block).load(self.path)
        except OpusError:
            return False
        return spectrum_stats(sp)["minmax_matches_status"] is True

    def _pair(self):
        data = [b for b in self.blocks if b.category == "data"]
        status = [b for b in self.blocks if b.category == "status" and b.params]
        pairs = []
        for d in data:
            cands = [s for s in status
                     if (s.c0, s.c1, s.c3, s.c4, s.c5) == (d.c0, d.c1, d.c3, d.c4, d.c5)]
            if len(cands) > 1:
                pool = [s for s in cands if s.flag == d.flag] or cands
                if len(pool) > 1:
                    fits = [s for s in pool if self._status_fits(d, s)]
                    if fits:
                        pool = fits
                if len(pool) > 1:
                    self.warnings.append(
                        f"数据块 {d.hex} 有 {len(pool)} 个可能的配对状态块，取了目录中靠后的一个")
                cands = pool
            if not cands:
                self.warnings.append(f"数据块 {d.hex}（{d.key}）找不到配对的数据状态块，无法生成横轴")
                continue
            pairs.append((d, cands[-1]))
        # 同名数据块有多个时，文件中位置靠后的用基础名（a），其余依次加 _2、_3 …
        by_key = {}
        for d, s in pairs:
            by_key.setdefault(d.key, []).append((d, s))
        for base, group in by_key.items():
            if len(group) == 1:
                self.spectra[base] = Spectrum(base, *group[0])
                continue
            order = sorted(range(len(group)), key=lambda i: -group[i][0].index)
            for rank, i in enumerate(order):
                name = base if rank == 0 else f"{base}_{rank + 1}"
                self.spectra[name] = Spectrum(name, *group[i])

    # -- 对外
    def keys(self):
        return list(self.spectra)

    def default_block(self):
        for k in DEFAULT_BLOCK_ORDER:
            if k in self.spectra:
                return k
        return next(iter(self.spectra), None)

    def spectrum(self, key=None):
        """取一个数据块（默认取吸光度），并读入数据。"""
        key = key or self.default_block()
        if key is None:
            raise OpusError("文件里没有可用的数据块")
        if key not in self.spectra:
            raise OpusError(f"没有名为 {key!r} 的数据块，可用的有: {', '.join(self.spectra)}")
        sp = self.spectra[key]
        if sp.y is None:
            sp.load(self.path)
        return sp

    def key_params(self, date_order=None):
        """从各参数块里整理出常用字段；同名键以样品测量一侧、目录靠前的块为准。

        日期和时间保留原值（date、time、datetime_raw）。date_order 是本文件的日期写法，
        单个文件判断不了时为 None，此时不输出 datetime。批量处理时用 opus_scan.py，
        它会根据整批数据判断写法。
        """
        out = {}
        ordered = sorted((b for b in self.blocks if b.params and b.params_ok is not False),
                         key=lambda b: (b.c1 == 2, b.index))
        for key, name in KEY_PARAMS:
            for b in ordered:
                if key in b.params:
                    out[name] = b.params[key]
                    break
        if "date" in out and "time" in out:
            out["datetime_raw"] = "{} {}".format(out["date"], out["time"])
            parts = _date_parts(out["date"])
            if parts:
                out["date_order"] = parts[3] if parts[3] != "slash" else (
                    date_order or ("dmy" if parts[0] > 12 else "mdy" if parts[1] > 12 else None))
            stamp = normalize_datetime(out["date"], out["time"], date_order)
            if stamp:
                out["datetime"] = stamp
        return out

    def summary(self, with_stats=True, include_params=True, date_order=None):
        d = {
            "file": os.path.basename(self.path),
            "path": self.path,
            "size_bytes": self.size,
            "opus_version": self.version,
            "block_count": len(self.blocks),
            "long_path": is_long_path(self.path),
            "spectra": {k: sp.summary(with_stats) for k, sp in self.spectra.items()},
            "key_params": self.key_params(date_order),
            "warnings": list(self.warnings),
        }
        if self.unparsed:
            d["warnings"].append("有 {} 个块按参数块解析失败，已跳过: {}".format(
                len(self.unparsed), ", ".join(self.unparsed)))
        if not self.spectra:
            d["warnings"].append("文件里没有带数据状态块的数据块")
        if include_params:
            d["params"] = self.params
        return d


# ---------------------------------------------------------------- 命令行

def _jsonable(value):
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, array.array)):
        return [_jsonable(v) for v in value]
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    return value


def _brief(result):
    """精简摘要：只保留最常用的字段，一屏能看完。"""
    out = {k: result[k] for k in ("file", "size_bytes", "opus_version", "block_count", "block")
           if k in result}
    keep = ("npt", "x_start", "x_end", "x_step", "values_in_block", "note", "y_min", "y_max",
            "n_nan")
    out["spectra"] = {k: {x: v[x] for x in keep if x in v}
                      for k, v in result["spectra"].items()}
    if "other_blocks" in result:
        out["other_blocks"] = ", ".join(result["other_blocks"])
    params = result.get("key_params", {})
    out["key_params"] = {k: params[k] for k in (
        "sample_name", "operator", "instrument", "instrument_type", "datetime",
        "datetime_raw", "date_order") if k in params}
    out["warnings"] = result.get("warnings", [])
    for k in ("resampled", "csv", "x", "y"):
        if k in result:
            out[k] = result[k]
    return out


def _csv_text(x, y):
    buf = io.StringIO()
    writer = csv.writer(buf)
    writer.writerow(["x", "y"])
    for xv, yv in zip(x, y):
        writer.writerow([repr(float(xv)), "" if yv is None or yv != yv else repr(float(yv))])
    return buf.getvalue()


def main(argv=None):
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass
    ap = argparse.ArgumentParser(
        description="读取 OPUS 光谱文件：输出 JSON 摘要，横轴由状态块里的起止值和点数生成")
    ap.add_argument("file", help="OPUS 文件路径")
    ap.add_argument("--block", help="数据块名，如 a、a_2、sm、rf（默认：吸光度 a，没有则取第一个可用的）")
    ap.add_argument("--spectrum", action="store_true", help="输出里附带所选数据块的 x、y 数组")
    ap.add_argument("--csv", metavar="PATH", help="把所选数据块的 x、y 写入 CSV")
    ap.add_argument("--xrange", nargs=2, type=float, metavar=("START", "END"),
                    help="重采样的横轴起止值")
    ap.add_argument("--npt", type=int, help="重采样后的点数（与 --xrange 一起使用）")
    ap.add_argument("--no-params", action="store_true", help="不输出完整参数，只保留关键参数")
    ap.add_argument("--brief", action="store_true",
                    help="精简输出：只保留最常用的字段，适合屏幕阅读和节省上下文（隐含 --no-params）")
    ap.add_argument("--blocks", action="store_true", help="列出文件里的全部块")
    ap.add_argument("--date-format", choices=("dmy", "mdy"),
                    help="斜杠分隔的日期按 日/月/年（dmy）还是 月/日/年（mdy）解读；"
                         "不给时只在本文件的日或月大于 12、能确定的情况下才输出 datetime")
    ap.add_argument("--indent", type=int, default=2, help="JSON 缩进（0 表示压缩成一行）")
    args = ap.parse_args(argv)

    try:
        op = OpusFile(args.file)
        result = op.summary(include_params=not (args.no_params or args.brief),
                            date_order=args.date_format)
        if args.blocks:
            result["blocks"] = [b.describe() for b in op.blocks]
        if args.block:
            if args.block not in op.spectra:
                raise OpusError(f"没有名为 {args.block!r} 的数据块，可用的有: {', '.join(op.spectra)}")
            others = [k for k in op.spectra if k != args.block]
            result["spectra"] = {args.block: result["spectra"][args.block]}
            if others:
                result["other_blocks"] = others
        if args.spectrum or args.csv or args.xrange or args.npt:
            result["block"] = args.block or op.default_block()
            sp = op.spectrum(args.block)
            x, y = sp.x, sp.y
            if args.xrange or args.npt:
                if not (args.xrange and args.npt):
                    ap.error("重采样需要同时给出 --xrange START END 和 --npt N")
                x, y = resample(sp.x, sp.y, args.xrange[0], args.xrange[1], args.npt)
                inside = sum(1 for v in y if v is not None)
                result["resampled"] = {"x_start": args.xrange[0], "x_end": args.xrange[1],
                                       "npt": args.npt, "points_in_range": inside,
                                       "points_out_of_range": args.npt - inside}
            if args.csv:
                write_text_file(args.csv, _csv_text(x, y))
                result["csv"] = args.csv
            if args.spectrum:
                result["x"], result["y"] = x, y
    except OpusError as e:
        print(json.dumps({"file": os.path.basename(os.fspath(args.file)), "error": str(e)},
                         ensure_ascii=False, indent=None if args.indent == 0 else args.indent))
        return 2

    order = ("file", "path", "size_bytes", "opus_version", "block_count", "long_path", "block",
             "spectra", "other_blocks", "resampled", "key_params", "warnings", "blocks",
             "params", "x", "y", "csv")
    if args.brief:
        result = _brief(result)
        order = ("file", "size_bytes", "opus_version", "block_count", "block", "spectra",
                 "other_blocks", "resampled", "key_params", "warnings", "csv", "x", "y")
    result = {k: result[k] for k in order if k in result}
    print(json.dumps(_jsonable(result), ensure_ascii=False,
                     indent=None if args.indent == 0 else args.indent))
    return 0


if __name__ == "__main__":
    sys.exit(main())
