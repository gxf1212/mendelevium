#!/usr/bin/env python3
"""公众号发文数据本地维护（每次重读全部导出文件，重建本地库与看板）。

用法（仓库根目录）：
    "F:/Anaconda/envs/download/python.exe" tools/statistics/oa_stats.py

输入：tools/statistics/from_content_analysis/*.xls（或 .xlsx），兼容两种导出：
  1) 新版（2025-11-01 起发表）：total_<起>_<止>[_YYYYMMDD].xls，
     文件名的两段时间戳是筛选的「发表日期」范围，不是数据快照时间。
     列：内容标题、发表时间、阅读人数、分享人数、阅读后关注人数、送达人数、
     送达完成率、阅读完成率、内容url；统计窗口为发表后30天。
  2) 旧版（2025-11-01 前发表，后台「查看历史数据」入口）：598751684_<导出时刻>_3_19.xls，
     文件名无发表日期区间，区间按表内文章日期推断；快照日取文件名里的导出时刻。
     列：内容标题、发表时间(YYYYMMDD)、总阅读人数、总阅读次数、总分享人数、
     总分享次数、阅读后关注人数、送达人数、送达阅读率、阅读完成率、内容url；
     旧版图文统计通常只统计发表后7天，与新版30天口径不同。

快照日：默认取文件修改日期，也可在文件名末尾加 _YYYYMMDD 显式指定，
  例如 total_1780249219_1785519619_20261225.xls。
  同区间日后重导：覆盖同名文件会刷新快照（旧值不再保留）；想留历史快照请另存带新日期的文件名。
  后台只给固定窗口（旧7天/新30天）的统计，文章后来的阅读量不会自动更新，
  必须重新导出覆盖该发表区间的表，再跑一次本脚本。

输出：tools/statistics/data/oa.sqlite3        原始快照库（url × 快照日）
      tools/statistics/data/articles.csv     每篇文章的最新快照（Excel 可直接打开）
      tools/statistics/reports/oa_dashboard.html  单文件看板（离线可开）

依赖：pandas、xlrd（读 .xls）；jieba + wordcloud（生成标题词云，缺失时自动跳过）。
"""
from __future__ import annotations

import argparse
import base64
import io
import json
import mimetypes
import re
import sqlite3
from collections import defaultdict
from datetime import date, datetime, timedelta
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
RAW_DIR = ROOT / "from_content_analysis"
DATA_DIR = ROOT / "data"
REPORT_DIR = ROOT / "reports"
DB_PATH = DATA_DIR / "oa.sqlite3"
CSV_PATH = DATA_DIR / "articles.csv"
TEMPLATE_PATH = ROOT / "dashboard_template.html"
HTML_OUT = REPORT_DIR / "oa_dashboard.html"
ASSETS_DIR = ROOT.parent.parent / "assets" / "img"


def image_data_uri(name: str) -> str:
    """把仓库 assets/img 里的图片内嵌成 data URI，保证看板离线单文件可看。"""
    path = ASSETS_DIR / name
    if not path.exists():
        return ""
    mime = mimetypes.guess_type(path.name)[0] or "image/jpeg"
    raw = path.read_bytes()
    # 内嵌时裁掉截图里的个人微信 UI 和二维码下方的说明文字，不动原图
    try:
        from PIL import Image

        if name == "dsygx.png":
            im = Image.open(io.BytesIO(raw))
            if im.height > 298:
                im = im.crop((0, 0, im.width, 298))
                buf = io.BytesIO()
                im.save(buf, format="PNG")
                raw = buf.getvalue()
        elif name == "东山月光下QR.jpg":
            im = Image.open(io.BytesIO(raw))
            if im.width > 600:
                # 只保留二维码本体和四周留白，去掉底部「微信扫描二维码…」两行字
                im = im.crop((270, 95, 815, 635)).resize((260, 242), Image.LANCZOS)
                buf = io.BytesIO()
                im.save(buf, format="JPEG", quality=92)
                raw = buf.getvalue()
    except ImportError:
        pass
    return f"data:{mime};base64," + base64.b64encode(raw).decode("ascii")

try:
    import jieba
except ImportError:  # pragma: no cover
    jieba = None
try:
    from wordcloud import WordCloud
except ImportError:  # pragma: no cover
    WordCloud = None

FONT_CANDIDATES = (
    "C:/Windows/Fonts/msyh.ttc",
    "C:/Windows/Fonts/msyhbd.ttc",
    "C:/Windows/Fonts/simhei.ttf",
    "C:/Windows/Fonts/simsun.ttc",
    "/System/Library/Fonts/PingFang.ttc",
    "/usr/share/fonts/truetype/noto/NotoSansCJK-Regular.ttc",
)

# 列名 → 内部字段。匹配时先找完全相等，再找包含。
COLUMN_CANDIDATES = {
    "title": ("内容标题", "文章标题", "标题"),
    "publish_at": ("发表时间", "发布时间"),
    "publish_date": ("发表日期",),
    "reads": ("阅读人数", "总阅读人数", "阅读量"),
    "shares": ("分享人数", "总分享人数", "分享数"),
    "new_follows": ("阅读后关注人数", "阅读后关注"),
    "delivered": ("送达人数",),
    "delivery_rate": ("送达完成率",),
    "finish_rate": ("阅读完成率",),
    "url": ("内容url", "内容URL", "内容链接", "原文链接", "链接"),
}
NUM_FIELDS = ("reads", "shares", "new_follows", "delivered")
RATE_FIELDS = ("delivery_rate", "finish_rate")

# 每次运行都从全部导出文件重建，保证与目录里的文件一致（文件删改/改名后不留脏行）。
SCHEMA = """
DROP TABLE IF EXISTS snapshots;
CREATE TABLE snapshots (
    url TEXT NOT NULL,
    snapshot_date TEXT NOT NULL,
    title TEXT,
    publish_at TEXT,
    month TEXT,
    reads REAL,
    shares REAL,
    new_follows REAL,
    delivered REAL,
    delivery_rate REAL,
    finish_rate REAL,
    export_start TEXT,
    export_end TEXT,
    raw_file TEXT,
    format TEXT,
    PRIMARY KEY (url, snapshot_date)
);
"""

# 标题分词用的领域词（避免 jieba 把专有名词切碎）与停用词。
DOMAIN_WORDS = (
    "分子动力学", "增强采样", "自由能", "结合自由能", "分子表征", "分子性质",
    "分子性质预测", "力场", "力场参数", "机器学习", "深度学习", "基础模型", "预训练",
    "大语言模型", "量子化学", "蛋白动力学", "别构调控", "变构调控", "多模态",
    "数据集", "基准测试", "工具包", "药物设计", "活性预测", "生成模型", "扩散模型",
    "图神经网络", "神经网络", "可解释性", "模拟", "预测", "蛋白", "激酶", "配体",
    "口袋", "隐藏口袋", "开源", "评测", "模型", "算法", "表征", "自由能计算", "透明质酸",
    "对映选择性", "过渡态", "时标", "电荷模型", "结合口袋", "分子模拟", "自由能面",
)
ASCII_CANON = {
    "ai": "AI", "md": "MD", "ml": "ML", "dft": "DFT", "qsar": "QSAR", "qspr": "QSPR",
    "qm": "QM", "mm": "MM", "gb": "GB", "gromacs": "GROMACS", "plumed": "PLUMED",
    "rna": "RNA", "dna": "DNA", "pymol": "PyMOL", "chimerax": "ChimeraX",
    "cuda": "CUDA", "mpi": "MPI", "api": "API", "json": "JSON",
}
STOP_WORDS = set(
    """
    如何 怎么 什么 为什么 哪些 哪个 是否 可以 能否 需要 应该 我们 你们 他们 自己 这个 那个 这些 那些
    以及 或者 还是 但是 因为 所以 如果 就是 不是 没有 一个 一种 一篇 一些 很多 更多 到底 还能
    多久 多少 怎样 这样 那样 真的 已经 正在 可能 其实 非常 更加 比较 那么 这里 那里 时候 之后 之前
    上篇 下篇 中篇 附录 补充 分析 细节 完整 解读 系列 读懂 一文 指南 教程 方法 问题
    揭示 发现 实现 研究 应用 影响 关键 时代 能力 突破 对比 难题 精准 物理 从头 经典 规则 表示 详解
    技术细节 补充分析 进一步 能够 包括 不同 多种 两类 三大 三个 十条 进行 基于 通过 针对 关于 对于
    面向 用于 使用 利用 采用 提出 构建 建立 带来 导致 促进 帮助 提升 降低 改善 获得 得到 完成 解决
    遇到 具备 具有 存在 成为 作为 属于 需要 值得 一起来看看 一起 看看 其中 同时 而且 并且
    直接 自动 全面 定量 定性 简单 复杂 高效 快速 准确 全新 新型 最新 重要 主要 核心 基本 常见
    数据 平台 工作 过程 系统 功能 位点 手段 方式 路径 框架
    """.split()
)


def match_column(columns: list[str], candidates: tuple[str, ...]) -> str | None:
    normalized = [c.strip() for c in columns]
    for cand in candidates:
        for c in normalized:
            if c == cand:
                return c
    for cand in candidates:
        for c in normalized:
            if cand in c:
                return c
    return None


def to_number(value) -> float | None:
    if value is None or (isinstance(value, float) and pd.isna(value)) or pd.isna(value):
        return None
    if isinstance(value, str):
        s = value.strip().replace(",", "")
        if s in ("", "-", "--", "—"):
            return None
        try:
            return float(s.rstrip("%"))
        except ValueError:
            return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def to_rate(value) -> float | None:
    """百分比或小数都归一成 0-1 的小数。"""
    if value is None or pd.isna(value):
        return None
    if isinstance(value, str):
        s = value.strip()
        if s.endswith("%"):
            num = to_number(s)
            return None if num is None else num / 100
        return to_number(s)
    return to_number(value)


def parse_export_meta(path: Path) -> dict:
    """识别一个导出文件的批次信息。

    新版导出（2025-11-01 起）：total_<起>_<止>[_YYYYMMDD].xls，文件名带发表日期区间；
    旧版导出（2025-11 以前）：如 598751684_<导出时刻>_3_19.xls，没有区间，
    快照时间取文件名里的导出时刻，发表日期范围只能由表内文章推断（declared=False）。
    """
    stem = path.stem
    m = re.match(r"total_(\d{10})_(\d{10})", stem)
    if m:
        start = datetime.fromtimestamp(int(m.group(1)))
        end = datetime.fromtimestamp(int(m.group(2)))
        snap = None
        m2 = re.search(r"_(20\d{6})$", stem)
        if m2:
            try:
                snap = datetime.strptime(m2.group(1), "%Y%m%d").date()
            except ValueError:
                snap = None
        declared = True
        snap_from = "文件名后缀" if m2 else "文件修改时间"
    else:
        start = end = None
        snap = None
        for g in re.findall(r"(?:^|_)(\d{10})(?=_|$)", stem):
            ts = int(g)
            if 1577836800 <= ts <= 2240611200:  # 2020-01-01 ~ 2040-12-31 之间的时间戳
                snap = datetime.fromtimestamp(ts).date()
                break
        declared = False
        snap_from = "文件名导出时刻"
    if snap is None:
        snap = datetime.fromtimestamp(path.stat().st_mtime).date()
        snap_from = "文件修改时间"
    return {"start": start, "end": end, "snapshot": snap, "declared": declared, "snapFrom": snap_from}


def parse_publish_dt(value):
    """发表时间：新版是 '2025-11-01 11:31'，旧版是 20251031 这样的整数或字符串。"""
    if value is None or pd.isna(value):
        return pd.NaT
    if isinstance(value, (int, float)):
        s = str(int(value))
        if re.fullmatch(r"(19|20)\d{6}", s):
            try:
                return pd.Timestamp(datetime.strptime(s, "%Y%m%d"))
            except ValueError:
                return pd.NaT
        return pd.to_datetime(value, errors="coerce", unit="D", origin="1899-12-30")
    s = str(value).strip()
    if re.fullmatch(r"(19|20)\d{6}", s):
        try:
            return pd.Timestamp(datetime.strptime(s, "%Y%m%d"))
        except ValueError:
            return pd.NaT
    return pd.to_datetime(s, errors="coerce")


def read_export(path: Path) -> tuple[list[dict], str]:
    """读一个导出文件，返回（标准化后的行, 导出格式 old/new）。表头位置不固定，自动找。"""
    xl = pd.ExcelFile(path)
    records: list[dict] = []
    version = "new"
    for sheet in xl.sheet_names:
        raw = xl.parse(sheet, header=None)
        header_idx = None
        for i in range(min(len(raw), 20)):
            row_cells = [str(v) for v in raw.iloc[i].tolist() if pd.notna(v)]
            if any("内容标题" in c for c in row_cells):
                header_idx = i
                break
        if header_idx is None:
            continue
        columns = [str(v).strip() if pd.notna(v) else f"col{j}" for j, v in enumerate(raw.iloc[header_idx])]
        colmap = {field: match_column(columns, cands) for field, cands in COLUMN_CANDIDATES.items()}
        if not colmap["title"] or not colmap["url"]:
            continue
        # 旧版导出的列名带「总」（总阅读人数、总分享人数、总阅读次数…）
        if any(c in ("总阅读人数", "总阅读次数", "总分享次数") for c in columns):
            version = "old"
        body = raw.iloc[header_idx + 1 :].copy()
        body.columns = columns
        for _, row in body.iterrows():
            title = row.get(colmap["title"])
            url = row.get(colmap["url"])
            if pd.isna(title) or str(title).strip() == "" or pd.isna(url) or str(url).strip() == "":
                continue
            rec = {
                "title": str(title).strip(),
                "url": str(url).strip(),
                "publish_at": None,
                "month": None,
            }
            if colmap["publish_at"]:
                dt = parse_publish_dt(row.get(colmap["publish_at"]))
                if pd.notna(dt):
                    rec["publish_at"] = dt.strftime("%Y-%m-%d %H:%M")
                    rec["month"] = dt.strftime("%Y-%m")
            if rec["publish_at"] is None and colmap["publish_date"]:
                dt = parse_publish_dt(row.get(colmap["publish_date"]))
                if pd.notna(dt):
                    rec["publish_at"] = dt.strftime("%Y-%m-%d 00:00")
                    rec["month"] = dt.strftime("%Y-%m")
            for field in NUM_FIELDS:
                col = colmap[field]
                rec[field] = to_number(row.get(col)) if col else None
            for field in RATE_FIELDS:
                col = colmap[field]
                rec[field] = to_rate(row.get(col)) if col else None
            records.append(rec)
    return records, version


def fmt_duration(seconds: float) -> str:
    seconds = abs(seconds)
    if seconds < 60:
        return f"{seconds:.0f}秒"
    if seconds < 3600:
        return f"{seconds / 60:.0f}分钟"
    if seconds < 86400:
        return f"{seconds / 3600:.1f}小时"
    return f"{seconds / 86400:.1f}天"


def ingest(raw_dir: Path, conn: sqlite3.Connection) -> list[dict]:
    """重建 snapshots 表，返回每个导出文件的元信息。"""
    files = sorted(raw_dir.glob("*.xls")) + sorted(raw_dir.glob("*.xlsx"))
    if not files:
        raise SystemExit(f"没有在 {raw_dir} 找到导出文件")
    stats: list[dict] = []
    for path in files:
        meta = parse_export_meta(path)
        start, end, snapshot_date, declared = meta["start"], meta["end"], meta["snapshot"], meta["declared"]
        snap_from = meta["snapFrom"]
        records, version = read_export(path)
        # 同一文件内同一 url 只留最后一条（正常导出不会重复）
        by_url = {}
        for rec in records:
            by_url[rec["url"]] = rec
        # 旧版文件没有声明区间：按表内文章的发表日期推断（只用于覆盖检查与展示）
        inferred = False
        if start is None and by_url:
            pubs = [pd.to_datetime(r["publish_at"]) for r in by_url.values() if r["publish_at"]]
            if pubs:
                start, end = min(pubs).to_pydatetime(), max(pubs).to_pydatetime()
                inferred = not declared
        for rec in by_url.values():
            conn.execute(
                """INSERT OR REPLACE INTO snapshots
                   (url, snapshot_date, title, publish_at, month, reads, shares, new_follows,
                    delivered, delivery_rate, finish_rate, export_start, export_end, raw_file, format)
                   VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
                (
                    rec["url"],
                    snapshot_date.isoformat(),
                    rec["title"],
                    rec["publish_at"],
                    rec["month"],
                    rec["reads"],
                    rec["shares"],
                    rec["new_follows"],
                    rec["delivered"],
                    rec["delivery_rate"],
                    rec["finish_rate"],
                    start.strftime("%Y-%m-%d %H:%M:%S") if start else None,
                    end.strftime("%Y-%m-%d %H:%M:%S") if end else None,
                    path.name,
                    version,
                ),
            )
        stats.append(
            {
                "file": path.name,
                "start": start,
                "end": end,
                "snapshot": snapshot_date,
                "rows": len(records),
                "articles": len(by_url),
                "declared": declared,
                "inferred": inferred,
                "format": version,
                "snapFrom": snap_from,
            }
        )
        span = f"{start:%Y-%m-%d} ~ {end:%Y-%m-%d}" if start and end else "区间未知"
        note = "（区间由文章日期推断）" if inferred else ""
        print(
            f"  读取 {path.name}: {len(by_url)} 篇（{span}{note}，快照日 {snapshot_date}/{snap_from}，"
            f"{'旧版' if version == 'old' else '新版'}导出）"
        )
    conn.commit()
    return stats


def build_coverage(file_stats: list[dict], conn: sqlite3.Connection, today: date) -> dict:
    """核对导出区间是否首尾衔接、是否覆盖全部文章、数据是否过期。"""
    checks: list[dict] = []

    def add(level: str, text: str) -> None:
        checks.append({"level": level, "text": text})

    dated = [r for r in file_stats if r["start"] and r["end"]]
    for r in file_stats:
        if not (r["start"] and r["end"]):
            if r["articles"] == 0:
                add("info", f"{r['file']} 是旧版空表（0篇），文件名里没有日期区间，没法核对它对应哪一阵子；如果那段时间确实没发文，就没事。")
            else:
                add("warn", f"{r['file']} 认不出发表日期区间，没法核对覆盖范围。")
    dated.sort(key=lambda r: (r["start"], r["end"]))
    first_start = dated[0]["start"] if dated else None
    last_end = dated[-1]["end"] if dated else None

    old_cnt = sum(1 for r in file_stats if r["format"] == "old")
    new_cnt = sum(1 for r in file_stats if r["format"] == "new")
    if old_cnt and new_cnt:
        add(
            "info",
            f"这批文件里旧版导出 {old_cnt} 份（2025-11-01 前发表，一般只统计发表后7天），"
            f"新版导出 {new_cnt} 份（2025-11-01 起，统计发表后30天）。两边的窗口不一样，"
            "跨 2025-11-01 主要看走势，别把数字直接放一起比大小。",
        )

    # 相邻区间衔接检查（后台按「发表日期」筛选，按天比较；边界同一天允许重叠，按 url 去重）
    issues = 0
    for prev, cur in zip(dated, dated[1:]):
        prev_end = prev["end"].date()
        cur_start = cur["start"].date()
        missing_days = (cur_start - prev_end).days - 1
        tag = "（旧版文件的时间范围是按表内文章日期推出来的；如果那几天确实没发文，或空表正好补上了这段，就没事）" if not (prev["declared"] and cur["declared"]) else ""
        if missing_days > 0:
            issues += 1
            add(
                "warn",
                f"两份导出之间少了 {missing_days} 天：{prev_end:%Y-%m-%d} 到 {cur_start:%Y-%m-%d}"
                f"（{prev['file']} → {cur['file']}），这几天发的文章可能没导进来{tag}。",
            )
        elif cur_start < prev_end:
            issues += 1
            add(
                "warn",
                f"两份导出有 {(prev_end - cur_start).days} 天重叠：{cur['file']} 从 {cur_start:%Y-%m-%d} 开始，"
                f"比上一份的结束日 {prev_end:%Y-%m-%d} 早。重叠的文章已按链接去重。",
            )
    if dated and issues == 0:
        add("ok", f"导出区间是连续的：{len(dated)} 份文件把日子接上了，没有漏掉哪一天（边界日重叠已按链接去重）。")
    if dated:
        days = (last_end.date() - first_start.date()).days + 1
        add("info", f"覆盖到的发表时间：{first_start:%Y-%m-%d} 至 {last_end:%Y-%m-%d}，共 {days} 天。")

    # 0 行文件提示（可能是该时段确实没发文）
    zero = [r for r in file_stats if r["articles"] == 0 and r["format"] == "new"]
    if zero:
        names = "、".join(f"{r['file']}（{r['start']:%Y-%m-%d} ~ {r['end']:%Y-%m-%d}）" if r["start"] else r["file"] for r in zero)
        add("info", f"有 {len(zero)} 份导出里面一篇文章都没有：{names}。那段时间没发文的话就没事。")

    # 文章是否落在区间内（按发表日期比较；后台导出的区间边界含当天全天）
    if dated:
        out = conn.execute(
            "SELECT COUNT(*) FROM snapshots WHERE publish_at IS NOT NULL AND ("
            " substr(publish_at,1,10) < ? OR substr(publish_at,1,10) > ?)",
            (first_start.date().isoformat(), last_end.date().isoformat()),
        ).fetchone()[0]
        if out:
            add("warn", f"有 {out} 篇文章的发表时间不在任何导出区间里，检查一下是不是漏选了日期范围。")
        else:
            add("ok", "导进来的文章，发表日期都在导出区间内。")

    # 同一快照日有多份新格式文件 → 提醒重导覆盖会丢旧快照
    by_snap: dict[date, list[dict]] = defaultdict(list)
    for r in file_stats:
        by_snap[r["snapshot"]].append(r)
    multi = {d: rs for d, rs in by_snap.items() if len(rs) > 1}
    if multi:
        recent = sorted(multi)[-1]
        add(
            "info",
            f"{recent:%Y-%m-%d} 这天导出了 {len(multi[recent])} 份文件，各自覆盖不同日期段，不会互相覆盖。"
            "不过以后重导时如果直接覆盖同名文件，旧快照会被换掉；想留下不同日期的快照，就在文件名末尾加 _YYYYMMDD。",
        )

    # 导出时间相关提醒
    snapshots = sorted({r["snapshot"] for r in file_stats})
    latest_snapshot = snapshots[-1] if snapshots else today
    since_snap = (today - latest_snapshot).days
    if since_snap > 7:
        add("warn", f"最近一次导出是 {latest_snapshot}，距今 {since_snap} 天，这期间的新文章和数据变化都还没进来。")
    else:
        add("ok", f"最近一次导出：{latest_snapshot}（距今 {since_snap} 天）。")
    if last_end:
        after_end = (today - last_end.date()).days
        if after_end > 2:
            add(
                "warn",
                f"导出覆盖到 {last_end:%Y-%m-%d} 为止，距今 {after_end} 天，之后发的文章还没算进来；"
                "下次从这天接着往后导就行。",
            )
        else:
            add("info", f"导出覆盖到 {last_end:%Y-%m-%d}，此后新发的文章等下次补导（距今 {after_end} 天）。")

    # 固定窗口提醒：导出后增长不会自动进入本地库
    immature = conn.execute(
        "SELECT COUNT(*) FROM snapshots WHERE publish_at IS NOT NULL AND "
        "date(publish_at) > date(?)",
        ((latest_snapshot - timedelta(days=30)).isoformat(),),
    ).fetchone()[0]
    if immature:
        add(
            "info",
            f"有 {immature} 篇文章发表还不满30天（未定型）。后台只给固定窗口的统计，"
            "这些文章和老文章后来涨的阅读量，都得重新导出对应日期段的表才会更新。",
        )

    files_meta = []
    for r in sorted(file_stats, key=lambda r: (r["start"] or datetime.min, r["file"])):
        files_meta.append(
            {
                "file": r["file"],
                "start": r["start"].strftime("%Y-%m-%d %H:%M") if r["start"] else None,
                "end": r["end"].strftime("%Y-%m-%d %H:%M") if r["end"] else None,
                "snapshot": r["snapshot"].isoformat(),
                "snapFrom": r["snapFrom"],
                "articles": r["articles"],
                "rows": r["rows"],
                "format": r["format"],
                "declared": r["declared"],
                "inferred": r["inferred"],
            }
        )

    return {
        "firstStart": first_start.strftime("%Y-%m-%d %H:%M") if first_start else None,
        "lastEnd": last_end.strftime("%Y-%m-%d %H:%M") if last_end else None,
        "latestSnapshot": latest_snapshot.isoformat(),
        "snapshotDates": [s.isoformat() for s in snapshots],
        "files": files_meta,
        "checks": checks,
    }


def build_current(conn: sqlite3.Connection) -> pd.DataFrame:
    query = """
        SELECT s.*
        FROM snapshots s
        JOIN (SELECT url, MAX(snapshot_date) AS md FROM snapshots GROUP BY url) m
          ON s.url = m.url AND s.snapshot_date = m.md
    """
    df = pd.read_sql_query(query, conn)
    df = df[df["publish_at"].notna() & df["month"].notna()].copy()
    df["publish_dt"] = pd.to_datetime(df["publish_at"], errors="coerce")
    df["snapshot_dt"] = pd.to_datetime(df["snapshot_date"], errors="coerce")
    df = df[df["publish_dt"].notna()].copy()
    # 每篇指标只统计发表后 30 天内：满 30 天的文章已定型，未满 30 天的是导出日快照
    finish_dt = df["publish_dt"] + pd.Timedelta(days=30)
    df["mature"] = finish_dt <= (df["snapshot_dt"] + pd.Timedelta(days=1))
    df["stats_until"] = finish_dt.dt.strftime("%Y-%m-%d").where(df["mature"], df["snapshot_date"])
    df["share_rate"] = df.apply(
        lambda r: r["shares"] / r["reads"] if r["reads"] and r["reads"] > 0 and pd.notna(r["shares"]) else None,
        axis=1,
    )
    df["follow_rate"] = df.apply(
        lambda r: r["new_follows"] / r["reads"] if r["reads"] and r["reads"] > 0 and pd.notna(r["new_follows"]) else None,
        axis=1,
    )
    return df.sort_values(["publish_dt", "title"], ascending=[False, True]).reset_index(drop=True)


def write_csv(df: pd.DataFrame) -> None:
    out = pd.DataFrame(
        {
            "月份": df["month"],
            "标题": df["title"],
            "发表时间": df["publish_at"],
            "阅读人数": df["reads"].astype("Int64"),
            "分享人数": df["shares"].astype("Int64"),
            "阅读后关注人数": df["new_follows"].astype("Int64"),
            "送达人数": df["delivered"].astype("Int64"),
            "送达完成率": df["delivery_rate"],
            "阅读完成率": df["finish_rate"],
            "分享率": df["share_rate"].round(4),
            "涨粉率": df["follow_rate"].round(4),
            "统计截至": df["stats_until"],
            "导出日期": df["snapshot_date"],
            "导出格式": df["format"].map({"old": "旧版（7天窗口）", "new": "新版（30天窗口）"}),
            "是否定型": df["mature"].map({True: "是", False: "否（发表未满30天）"}),
            "原文链接": df["url"],
        }
    )
    out.to_csv(CSV_PATH, index=False, encoding="utf-8-sig")
    print(f"  CSV → {CSV_PATH}（{len(out)} 行）")


def clean_title_for_tokens(title: str) -> str:
    t = re.sub(r"【[^】]*】", " ", title)
    t = re.sub(r"[（(][上下中]篇[)）]", " ", t)
    t = re.sub(r"[（(][^)）]{0,6}附录[)）]", " ", t)
    return t


def normalize_token(token: str) -> str | None:
    t = token.strip()
    if len(t) < 2:
        return None
    if re.fullmatch(r"[\d\.\-—%％/]+", t):
        return None
    if t.isascii():
        t = t.strip(".-_")
        if len(t) < 2 or not re.search(r"[A-Za-z]", t):
            return None
        low = t.lower()
        if low in STOP_WORDS:
            return None
        return ASCII_CANON.get(low, t)
    if t in STOP_WORDS:
        return None
    if re.search(r"[^\w\u4e00-\u9fff\-]", t):
        return None
    if re.fullmatch(r"[\u4e00-\u9fff]", t):
        return None
    return t


def extract_keywords(df: pd.DataFrame) -> tuple[list[dict], list[dict], dict]:
    """按标题分词统计高频词与【】标签，并计算含该词文章的篇均阅读（仅取定型文章作比较）。"""
    if jieba is None:
        return [], [], {"width": 760, "height": 380, "words": []}
    for w in DOMAIN_WORDS:
        jieba.add_word(w, freq=2000, tag="nz")

    mature_mask = df["mature"].to_numpy()
    mature_reads = df.loc[mature_mask, "reads"].dropna()
    overall_avg = float(mature_reads.mean()) if len(mature_reads) else float(df["reads"].dropna().mean() or 0)

    buckets: dict[str, dict] = defaultdict(lambda: {"idx": set(), "mreads": []})
    tags: dict[str, dict] = defaultdict(lambda: {"idx": set(), "mreads": []})

    for idx, row in df.iterrows():
        title = str(row["title"])
        for raw_tag in re.findall(r"【([^】]+)】", title):
            tag = re.sub(r"#\d+$", "", raw_tag).strip() or raw_tag
            tags[tag]["idx"].add(int(idx))
            if row["mature"] and pd.notna(row["reads"]):
                tags[tag]["mreads"].append(float(row["reads"]))
        clean = clean_title_for_tokens(title)
        seen: set[str] = set()
        for raw in jieba.lcut(clean):
            tok = normalize_token(raw)
            if not tok or tok in seen:
                continue
            seen.add(tok)
            buckets[tok]["idx"].add(int(idx))
            if row["mature"] and pd.notna(row["reads"]):
                buckets[tok]["mreads"].append(float(row["reads"]))

    def pack(bucket_map: dict[str, dict], min_count: int) -> list[dict]:
        out = []
        for word, b in bucket_map.items():
            count = len(b["idx"])
            if count < min_count:
                continue
            avg = round(sum(b["mreads"]) / len(b["mreads"])) if b["mreads"] else None
            out.append(
                {
                    "word": word,
                    "count": count,
                    "matureCount": len(b["mreads"]),
                    "avgReads": avg,
                    "ratio": round(avg / overall_avg, 2) if avg is not None and overall_avg else None,
                    "articles": sorted(b["idx"]),
                }
            )
        out.sort(key=lambda k: (-k["count"], -(k["avgReads"] or 0), k["word"]))
        return out

    keywords = pack(buckets, min_count=2)
    tag_list = pack(tags, min_count=1)
    cloud = build_wordcloud(keywords)
    return keywords, tag_list, cloud


def find_font() -> str | None:
    for p in FONT_CANDIDATES:
        if Path(p).exists():
            return p
    return None


def build_wordcloud(keywords: list[dict]) -> dict:
    meta = {"width": 760, "height": 380, "words": []}
    font = find_font()
    if not keywords or WordCloud is None or not font:
        return meta
    freqs = {k["word"]: k["count"] for k in keywords[:70]}
    try:
        wc = WordCloud(
            width=meta["width"],
            height=meta["height"],
            font_path=font,
            background_color=None,
            mode="RGBA",
            prefer_horizontal=1.0,
            max_words=len(freqs),
            max_font_size=46,
            min_font_size=12,
            margin=3,
            relative_scaling=0.5,
            random_state=42,
            collocations=False,
        )
        wc.generate_from_frequencies(freqs)
    except Exception as exc:  # 词云只是附属展示，失败不影响主流程
        print(f"  词云生成失败（已跳过）：{exc}")
        return meta
    # 用 to_svg 的精确基线坐标，避免 SVG 字体度量与 PIL 不一致造成文字重叠
    svg = wc.to_svg()
    placed = []
    for m in re.finditer(
        r'<text transform="translate\((-?\d+),(-?\d+)\)" font-size="(\d+)"[^>]*>(.*?)</text>', svg, re.S
    ):
        x, y, size, word = int(m.group(1)), int(m.group(2)), int(m.group(3)), m.group(4).strip()
        placed.append({"word": word, "x": x, "y": y, "size": size})
    placed.sort(key=lambda w: -w["size"])
    meta["words"] = placed
    return meta


def build_payload(df: pd.DataFrame, coverage: dict, keywords: list[dict], tags: list[dict], cloud: dict) -> dict:
    articles = []
    for _, r in df.iterrows():
        articles.append(
            {
                "title": r["title"],
                "month": r["month"],
                "publishAt": r["publish_at"],
                "reads": int(r["reads"]) if pd.notna(r["reads"]) else 0,
                "shares": int(r["shares"]) if pd.notna(r["shares"]) else 0,
                "newFollows": int(r["new_follows"]) if pd.notna(r["new_follows"]) else 0,
                "delivered": int(r["delivered"]) if pd.notna(r["delivered"]) else None,
                "deliveryRate": None if pd.isna(r["delivery_rate"]) else round(float(r["delivery_rate"]), 4),
                "finishRate": None if pd.isna(r["finish_rate"]) else round(float(r["finish_rate"]), 4),
                "mature": bool(r["mature"]),
                "statsUntil": r["stats_until"],
                "format": r["format"],
                "url": r["url"],
            }
        )
    mature = df[df["mature"]]
    overall_avg = round(float(mature["reads"].mean())) if len(mature) else None
    # 关键词里的文章下标对应 df 当前顺序（即 articles 数组顺序）
    return {
        "generatedAt": datetime.now().strftime("%Y-%m-%d %H:%M"),
        "snapshotDates": coverage["snapshotDates"],
        "latestSnapshot": coverage["latestSnapshot"],
        "coverage": coverage,
        "overallAvgReads": overall_avg,
        "articles": articles,
        "keywords": keywords[:90],
        "tags": tags,
        "wordcloud": cloud,
    }


def write_html(payload: dict) -> None:
    template = TEMPLATE_PATH.read_text(encoding="utf-8")
    payload_json = json.dumps(payload, ensure_ascii=False).replace("</", "<\\/")
    html = template.replace("__DATA_JSON__", payload_json)
    html = html.replace("__QR_IMG__", image_data_uri("东山月光下QR.jpg"))
    html = html.replace("__PROFILE_IMG__", image_data_uri("dsygx.png"))
    HTML_OUT.write_text(html, encoding="utf-8")
    print(f"  看板 → {HTML_OUT}")


def main() -> None:
    parser = argparse.ArgumentParser(description="公众号发文数据本地维护")
    parser.add_argument("--raw-dir", type=Path, default=RAW_DIR)
    parser.add_argument("--no-html", action="store_true")
    args = parser.parse_args()

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    REPORT_DIR.mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(DB_PATH)
    conn.executescript(SCHEMA)
    print(f"导入导出文件（{args.raw_dir}）:")
    file_stats = ingest(args.raw_dir, conn)
    total = conn.execute("SELECT COUNT(*) FROM snapshots").fetchone()[0]
    print(f"  当前快照库 {total} 行（按 url × 快照日去重）")

    today = date.today()
    coverage = build_coverage(file_stats, conn, today)
    print("覆盖检查:")
    marks = {"ok": "  [OK]", "warn": "  [注意]", "info": "  [信息]"}
    for c in coverage["checks"]:
        print(f"{marks[c['level']]} {c['text']}")

    df = build_current(conn)
    conn.close()
    write_csv(df)
    print(
        f"当前文章 {len(df)} 篇；已定型 {int(df['mature'].sum())} 篇，未定型 {int((~df['mature']).sum())} 篇"
    )

    if args.no_html:
        return
    if not TEMPLATE_PATH.exists():
        print("  未找到 dashboard_template.html，跳过看板生成")
        return
    keywords, tags, cloud = extract_keywords(df)
    if jieba is None:
        print("  未安装 jieba，已跳过标题词云（pip install jieba）")
    else:
        print(f"  标题高频词 {len(keywords)} 个；词云排布 {len(cloud['words'])} 个词")
    write_html(build_payload(df, coverage, keywords, tags, cloud))


if __name__ == "__main__":
    main()
