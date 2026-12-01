# opus-reader

> 让 AI 直接读取 Bruker OPUS 光谱文件（`.0`），并对整批数据做质量体检。

[![Skill](https://img.shields.io/badge/Agent%20Skill-opus--reader-blue)](opus-reader-skill/SKILL.md)

OPUS 软件保存的光谱是二进制文件，大模型没法直接看。这个仓库提供两个东西：

- **[`opus-reader-skill/`](opus-reader-skill/)** —— 标准 Agent Skill。上传到 SkillHub，或直接让
  支持 Skill 的 Agent 加载这个文件夹，即可获得读取 OPUS 文件的能力。
- **脚本** —— 也可以当普通命令行工具用，不依赖任何 Agent 框架。

纯 Python 标准库实现，不需要安装商业软件和第三方包。

## 能做什么

| 能力 | 说明 |
|---|---|
| 读取单个文件 | 元数据、各数据块的点数和范围、统计量，输出 JSON |
| 自动生成横轴 | 由状态块里的起始值、结束值和点数等间隔生成，不用人工指定 |
| 批量体检 | 找出读不了的、没有吸光度块的、含 NaN 的、平线的、最值对不上、时间断档的文件 |
| 横轴一致性检查 | 把点数或范围不同的文件分组列出，避免拼矩阵时错位 |
| 导出光谱矩阵 | 每行一个文件，每列一个横坐标点，可统一重采样 |
| 长路径支持 | Windows 上超过 259 个字符的文件路径和目录路径都能读 |
| 日期写法判断 | 自动区分 日/月/年 与 月/日/年，并说明判断依据 |

## 快速开始

```bash
git clone https://github.com/1999XIAOZHANG/opus-reader-skill.git
cd opus-reader-skill

# 生成演示数据（全部是程序合成的，不需要联网）
python opus-reader-skill/scripts/opus_writer.py --demo-dir demo

# 批量体检
python opus-reader-skill/scripts/opus_scan.py demo/data --out demo/out_scan --brief

# 读取单个文件
python opus-reader-skill/scripts/opus_reader.py demo/synthetic_mir.0 --brief

# 导出光谱矩阵
python opus-reader-skill/scripts/opus_export.py demo/data --out demo/out_export --xrange 4000 800 --npt 801 --brief

# 自测
cd opus-reader-skill && python tests/test_opus.py
```

要求 Python 3.8 及以上。

## 仓库结构

```
opus-reader-skill/
├── README.md                 # 本文件
├── LICENSE
├── .gitignore
└── opus-reader-skill/        # ← 上传到 SkillHub 的就是这个文件夹
    ├── SKILL.md               # Skill 说明：何时用、怎么调、输出怎么读
    ├── README.md
    ├── requirements.txt
    ├── scripts/
    │   ├── opus_reader.py
    │   ├── opus_scan.py
    │   ├── opus_export.py
    │   └── opus_writer.py
    └── tests/
        └── test_opus.py
```

## 在 Agent 里使用

把 `opus-reader-skill/` 文件夹路径配置给 Agent 即可。`SKILL.md` 里说明了何时调用、
怎么调用、输出怎么读。典型用法：

```
用户：帮我检查这批光谱文件有没有问题
Agent：调用 opus_scan.py 扫描目录
       → 汇报：共 N 个文件，M 个读不了及原因，横轴有几组，哪些文件有坏点
       → 横轴不一致时，询问用户是分组导出还是统一重采样
```

## 文档

- 使用说明与踩坑清单：[opus-reader-skill/SKILL.md](opus-reader-skill/SKILL.md)
- 脚本参数：[opus-reader-skill/README.md](opus-reader-skill/README.md)

## 致谢

文件格式的解析规则参照了开源项目 [brukeropus](https://github.com/joshduran/brukeropus)（MIT 许可），
并用它做了逐点交叉验证。

## 许可

MIT
