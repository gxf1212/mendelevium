#!/usr/bin/env python3
"""把 .claude/rules/ 下的 Markdown 规则合并成一个文本文件并输出。

默认只合并“规则正文”：
  - 编号目录 01-project ~ 08-maintenance-and-interaction 下的全部 .md
  - fix-ai-writing/ 顶层的去 AI 味规则正文（00-overview ~ 06-avoid-over-correction、fanzai-writing）

默认排除 skill 包元数据与测试噪音：SKILL.md / README.md / CHANGELOG.md，
以及 tests/、fixtures/、humanizer-zh/、anti-defensive-writing/、.git/ 子目录。

用法：
    python tools/merge_rules.py
    python tools/merge_rules.py --output tools/rules_merged.txt
    python tools/merge_rules.py --all          # 连 skill 元数据/测试文件一起合并
"""

from __future__ import annotations

import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_RULES_DIR = ROOT / ".claude" / "rules"
DEFAULT_OUTPUT = ROOT / "tools" / "rules_merged.txt"

# 默认排除的路径片段（命中任一即跳过）
EXCLUDE_DIRS = {".git", "tests", "fixtures", "humanizer-zh", "anti-defensive-writing"}
EXCLUDE_FILES = {"SKILL.md", "README.md", "CHANGELOG.md"}

SEPARATOR = "=" * 78


def collect(rules_dir: Path, include_all: bool) -> list[Path]:
    """收集待合并的 md，按相对路径排序。"""
    files = []
    for p in rules_dir.rglob("*.md"):
        parts = p.relative_to(rules_dir).parts
        if not include_all and any(part in EXCLUDE_DIRS for part in parts[:-1]):
            continue
        if not include_all and p.name in EXCLUDE_FILES:
            continue
        files.append(p)
    return sorted(files, key=lambda p: p.relative_to(rules_dir).as_posix())


def main() -> None:
    ap = argparse.ArgumentParser(description="合并 .claude/rules/ 下的 Markdown 规则到一个文本文件")
    ap.add_argument("--rules-dir", type=Path, default=DEFAULT_RULES_DIR,
                    help="规则目录（默认 .claude/rules）")
    ap.add_argument("--output", type=Path, default=DEFAULT_OUTPUT,
                    help="输出文本文件（默认 tools/rules_merged.txt）")
    ap.add_argument("--all", action="store_true",
                    help="包含 skill 包元数据/测试文件（默认排除）")
    args = ap.parse_args()

    rules_dir = args.rules_dir.resolve()
    if not rules_dir.is_dir():
        ap.error(f"规则目录不存在: {rules_dir}")

    files = collect(rules_dir, args.all)
    if not files:
        ap.error(f"规则目录下没有可合并的 .md: {rules_dir}")

    chunks = []
    for p in files:
        rel = p.relative_to(rules_dir).as_posix()
        text = p.read_text(encoding="utf-8").rstrip()
        chunks.append(f"{SEPARATOR}\n文件: {rel}\n{SEPARATOR}\n{text}\n")
    merged = "\n".join(chunks) + "\n"

    out = args.output.resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(merged, encoding="utf-8")

    print(f"已合并 {len(files)} 个 Markdown 文件 -> {out}")
    print(f"输出大小: {len(merged.encode('utf-8')) / 1024:.1f} KB")
    for p in files:
        print(f"  {p.relative_to(rules_dir).as_posix()}")


if __name__ == "__main__":
    main()
