#!/usr/bin/env python3
"""
博客文章质量自动检查脚本
根据 .claude/skills/blog/skill.md 的质量检查清单进行自动化验证
"""

import re
import sys
from pathlib import Path
from typing import List, Tuple


class BlogQualityChecker:
    def __init__(self, file_path: str):
        self.file_path = Path(file_path)
        self.errors: List[str] = []
        self.warnings: List[str] = []
        self.content = ""
        self.frontmatter = ""
        self.body = ""

    def load_file(self):
        """读取文件并分离frontmatter和正文"""
        with open(self.file_path, 'r', encoding='utf-8') as f:
            self.content = f.read()

        parts = self.content.split('---', 2)
        if len(parts) >= 3:
            self.frontmatter = parts[1]
            self.body = parts[2]
        else:
            self.errors.append("❌ 缺少frontmatter")
            self.body = self.content

    def check_frontmatter(self):
        """检查frontmatter完整性"""
        required_fields = ['title', 'date', 'tags', 'description', 'image', 'thumbnail', 'author', 'lang']

        for field in required_fields:
            if f'{field}:' not in self.frontmatter:
                self.errors.append(f"❌ Frontmatter缺少字段: {field}")

        # 检查image和thumbnail是否一致
        image_match = re.search(r'image:\s*"([^"]+)"', self.frontmatter)
        thumbnail_match = re.search(r'thumbnail:\s*"([^"]+)"', self.frontmatter)

        if image_match and thumbnail_match:
            if image_match.group(1) != thumbnail_match.group(1):
                self.errors.append(f"❌ image和thumbnail不一致: {image_match.group(1)} vs {thumbnail_match.group(1)}")

        # 检查是否使用了empty.jpg
        if 'empty.jpg' in self.frontmatter:
            self.errors.append("❌ 使用了empty.jpg作为缩略图，应该使用随机缩略图")

        # 检查date格式
        date_match = re.search(r'date:\s*"(\d{4}-\d{2}-\d{2})"', self.frontmatter)
        if not date_match:
            self.errors.append("❌ date格式不正确，应为YYYY-MM-DD")

    def check_structure(self):
        """检查文章结构"""
        required_sections = [
            '## 本文信息',
            '## 摘要',
            '### 核心结论',
            '## 背景',
            '### 关键科学问题',
            '### 创新点',
            '## 研究内容',
            '## 关键结论与批判性总结'
        ]

        # 「核心结论」与「创新点」允许合并为「核心结论与创新点」一节，
        # 合并标题可同时满足这两项，仍兼容分开书写的文章。
        merged_conclusion = '### 核心结论与创新点' in self.body
        for section in required_sections:
            if section in self.body:
                continue
            if merged_conclusion and section in ('### 核心结论', '### 创新点'):
                continue
            self.warnings.append(f"⚠️ 可能缺少章节: {section}")

        # 检查本文信息的完整性
        if '## 本文信息' in self.body:
            info_section = self.body.split('## 本文信息', 1)[1].split('##', 1)[0]
            required_info = ['标题', '发表时间', '单位', '引用格式']
            for info in required_info:
                if info not in info_section:
                    self.warnings.append(f"⚠️ 本文信息可能缺少: {info}")

    def check_formulas(self):
        """检查公式格式"""
        # 检查双backslash（高危错误）
        # 行间公式 $$...$$ 里的 aligned/cases 环境用 \\ 换行，是规范要求，不算错误。
        # 先把 $$ 块整体剔除，只在剩下的行内 $...$ 里查误写的 \\。
        _no_display = re.sub(r'\$\$.*?\$\$', '', self.body, flags=re.S)
        if re.search(r'\$[^\$]*\\\\[^\$]*\$', _no_display):
            self.errors.append("❌ 🚨 发现双backslash公式（高危错误）: $\\\\xxx$")

        # 检查是否有未转义的微分符号。
        # 必须先按「$...$」成对切出公式片段再判断：直接用 \$[^\$]*\bd[A-Za-z] 会从
        # 公式的结束 $ 一路扫到下一个公式的开始 $，把中间的正文误当成公式内容。
        _inline = re.findall(r'\$[^\$\n]*\$', self.body)
        # (?<!\\) 排除 \dfrac、\delta、\ddagger 等 LaTeX 命令名的误报
        if any(re.search(r'(?<!\\mathrm\{)(?<!\\)\bd[A-Za-z]', f) for f in _inline):
            self.warnings.append("⚠️ 可能存在未使用\\mathrm的微分符号，应为 $\\mathrm{d}\\xi$")

    def check_bold_format(self):
        """检查加粗格式"""
        # 更精确的检测：逐行检查，避免跨越多个加粗标记

        # 检查加粗包含标点 - 逐行检查，避免跨行匹配
        punct_in_bold_errors = []
        for line in self.body.split('\n'):
            # 在单行内查找所有**...**模式
            # 排除列表项（以-或>开头，后面有**xxx**：格式）
            if line.strip().startswith(('- **', '> **')):
                # 这是列表标题，检查是否有：紧跟在**之后
                if re.search(r'\*\*[^*]*[。，；：！?][^*]*\*:', line):
                    # 冒号在**外，这是正确的
                    continue

            # 查找行内所有**...**模式
            bold_matches = re.finditer(r'\*\*([^*]+?)\*\*', line)
            for match in bold_matches:
                content = match.group(1)
                # 检查内容结尾是否有标点（不是数字或字母的标点）
                if content and content[-1] in '。，；：！？.':
                    # 排除特殊情况：如果内容是纯数字或单个字符，标点可以在内
                    if not (content[:-1].isdigit() or len(content) <= 2):
                        punct_in_bold_errors.append(f"❌ 发现加粗包含标点: **{content[:30]}...**")
                        break  # 每行只报告一次

        self.errors.extend(punct_in_bold_errors[:5])  # 最多显示5个错误

        # 检查加粗包含百分号
        pct_bold = re.findall(r'\*\*(\d+%)\*\*', self.body)
        if pct_bold:
            for match in pct_bold[:3]:
                clean_num = match[:-1]  # 去掉百分号
                self.errors.append(f"❌ 发现加粗包含百分号: **{match}**，应为 **{clean_num}**%")

        # 检查加粗包含引号
        quote_bold = re.findall(r'\*\*("[^"]+")\*\*', self.body)
        if quote_bold:
            for match in quote_bold[:3]:
                clean_text = match.replace('"', '')
                self.errors.append(f"❌ 发现加粗包含引号: **{match}**，应为 \"{clean_text}\"")

        # 检查加粗包含括号（括号必须在**外面）
        # 逐行检查 **xxx（yyy）** 这种模式
        paren_bold_errors = []
        for line in self.body.split('\n'):
            # 查找行内所有**xxx（yyy）**模式
            bold_matches = re.finditer(r'\*\*([^*]+?（[^）]*？）)\*\*', line)
            for match in bold_matches:
                content = match.group(1)
                # 检查是否是 **xxx（yyy）** 格式
                if '（' in content and content.endswith('）'):
                    parts = content.split('（', 1)
                    if len(parts) == 2:
                        before_paren = parts[0]
                        after_paren = parts[1][:-1]  # 去掉最后的）
                        paren_bold_errors.append(f"❌ 发现加粗包含括号: **{content[:30]}...**，应为 **{before_paren}**（{after_paren}）")
                        break  # 每行只报告一次

        self.errors.extend(paren_bold_errors[:3])  # 最多显示3个错误

        # 检查加粗包含LaTeX公式：先取出真正的加粗片段，再判断片段内是否含 $。
        # 注意：不能用 \*\*...\$...\*\* 直接匹配，会把「两个加粗之间的公式」误判为「加粗内的公式」。
        formula_bold = [m.group(1) for m in re.finditer(r'\*\*([^*\n]+?)\*\*', self.body) if '$' in m.group(1)]
        if formula_bold:
            self.errors.append(f"❌ 发现加粗包含LaTeX公式，禁止在加粗内使用公式")

        # 检查加粗包含代码（限制在同一行，避免跨列表项误匹配）
        for line in self.body.split("\n"):
            if any('`' in m.group(1) for m in re.finditer(r'\*\*([^*\n]+?)\*\*', line)):
                self.errors.append(f"❌ 发现加粗包含代码，禁止在加粗内使用代码")
                break

        # 检查过短的加粗（1-2个字符）
        # 排除本文信息模板字段：标题、作者、发表期刊、发表时间、DOI、单位、引用格式、代码与数据
        _template_fields = {"标题", "作者", "发表期刊", "发表时间", "DOI", "单位", "引用格式", "代码与数据"}
        short_bold = re.findall(r'\*\*([一-鿿]{1,2})\*\*', self.body)
        short_bold = [m for m in short_bold if m not in _template_fields]
        if short_bold:
            for match in short_bold[:3]:
                self.warnings.append(f"⚠️ 发现过短的加粗: **{match}**，建议扩展加粗内容或删除加粗")

        # 检查过于碎片化的加粗：真正的碎片化是「两个加粗紧挨着、中间只隔极短的连接词」，
        # 如 **A**、**B** 和 **C**。列表项里「开头加粗 + 若干 punchline 加粗」是规则鼓励的写法，不算碎片化。
        _sep_pat = re.compile(r'^[\s、，,和或与及/：:]*$')
        for line in self.body.split('\n'):
            spans = [m.span() for m in re.finditer(r'\*\*[^*\n]+?\*\*', line)]
            for (_s1, _e1), (_s2, _e2) in zip(spans, spans[1:]):
                between = line[_e1:_s2]
                if len(between) <= 6 and _sep_pat.match(between):
                    self.warnings.append(f"⚠️ 可能存在过于碎片化的加粗，建议合并或删除部分加粗: {line[:60]}...")
                    break
            else:
                continue
            break  # 只报告一次

    def check_punctuation(self):
        """检查中文标点"""
        # 保护代码块和公式
        protected_body = re.sub(r'```[\s\S]*?```', '', self.body)
        protected_body = re.sub(r'`[^`]+`', '', protected_body)
        protected_body = re.sub(r'\$[^\$]+\$', '', protected_body)

        # 检查中文后的英文逗号
        if re.search(r'[\u4e00-\u9fff],', protected_body):
            self.errors.append("❌ 发现中文后的英文逗号，应使用中文逗号，")

        # 🆕 检查数字+单位+英文逗号（如 15 ps, 或 3.5 Å,）
        if re.search(r'\d+\.?\d*\s*(Å|ps|ns|kcal|mol),', protected_body):
            self.errors.append("❌ 发现数字单位后的英文逗号，如 15 ps, 应为 15 ps，")

        # 🆕 检查**xxx**,的情况
        if re.search(r'\*\*[^\*]+\*\*,', protected_body):
            self.errors.append("❌ 发现加粗后紧跟英文逗号，如 **xxx**,应为 **xxx**，")

        # 检查中文后的英文分号
        if re.search(r'[\u4e00-\u9fff];', protected_body):
            self.errors.append("❌ 发现中文后的英文分号，应使用中文分号；")

        # 检查英文引号（除了代码）
        if re.search(r'[\u4e00-\u9fff]"[^"]*"', protected_body):
            self.warnings.append("⚠️ 可能存在英文引号，应使用中文引号""")

        # 检查中文内容中的英文括号
        # 匹配：中文文字 + ( + 内容 + ) 或 中文后紧跟(
        if re.search(r'[\u4e00-\u9fff]\([^)]*\)', protected_body):
            self.errors.append("❌ 发现中文内容中的英文括号，如(PET)，应使用中文括号（）")

        # 额外检查：纯中文在括号内
        if re.search(r'\([\u4e00-\u9fff]+[，、。；：！？]*[\u4e00-\u9fff]*\)', protected_body):
            self.errors.append("❌ 发现括号内纯中文内容使用英文括号，应使用中文括号（）")

    def check_escape_characters(self):
        """检查多余的转义符"""
        if r'\&' in self.body:
            self.errors.append(r"❌ 发现 \& 转义符，应为 &")

        # 先从正文中剔除行间与行内公式，避免把 $8\times32$ 里的 \times 当成 8\.
        _no_math = re.sub(r'\$\$.*?\$\$', '', self.body, flags=re.S)
        _no_math = re.sub(r'\$[^$\n]*\$', '', _no_math)
        if re.search(r'\d+\\.', _no_math):
            self.warnings.append(r"⚠️ 可能存在 1\. 这样的转义符，应为 1.")

    def check_links(self):
        """链接写法：裸链接与尖括号自动链接均可，只检查破损的空链接"""
        if re.search(r'\]\(\s*\)', self.body):
            self.errors.append("❌ 发现空的Markdown链接目标 `[]()`")

    def check_irregular_symbols(self):
        """检查不规范符号"""
        # 先剔除 LaTeX 公式（$...$ 与 $$...$$），避免把化学式/数学里的 2+、~5 等误判为不规范符号
        body_no_math = re.sub(r'\$\$[\s\S]*?\$\$', '', self.body)
        body_no_math = re.sub(r'\$[^$\n]*\$', '', body_no_math)
        irregular_patterns = [
            (r'~\d+', '~700应改为约700个'),
            (r'\d+\+(?!\d)', '52000+应改为52000余个'),
            (r'\+\d+(?!\d)', '+30应改为30'),
        ]

        for pattern, msg in irregular_patterns:
            if re.search(pattern, body_no_math):
                self.warnings.append(f"⚠️ 发现不规范符号: {msg}")

    def check_mermaid(self):
        """检查Mermaid图语法"""
        mermaid_blocks = re.findall(r'```mermaid([\s\S]*?)```', self.body)

        for i, block in enumerate(mermaid_blocks):
            # 检查是否使用graph TB
            if 'graph TB' not in block and 'mindmap' not in block:
                self.warnings.append(f"⚠️ Mermaid图{i+1}可能未使用graph TB布局")

            # 检查是否有---分隔符
            if '---' in block:
                self.errors.append(f"❌ Mermaid图{i+1}包含---分隔符，会被误认为frontmatter分隔符")

            # 检查列表格式（不应有空格）
            if re.search(r'\d+\.\s+[^\s]', block):
                self.warnings.append(f"⚠️ Mermaid图{i+1}列表格式可能有误，应为2.xx而非2. xx")

    def check_figures(self):
        """检查图片和图注（Markdown 图片与 HTML <img> 标签一并统计）"""
        # 查找所有图片：Markdown 语法 ![]() + HTML 标签 <img ...>
        # 先剔除围栏代码块与行内代码，避免把代码里的示例标签算成图片
        body_no_code = re.sub(r'```[\s\S]*?```', '', self.body)
        body_no_code = re.sub(r'`[^`\n]*`', '', body_no_code)
        md_figures = re.findall(r'!\[([^\]]*)\]\(([^)]+)\)', body_no_code)
        html_figures = re.findall(r'<img\b[^>]*>', body_no_code, re.IGNORECASE)
        figures = md_figures + [('<img>', '') for _ in html_figures]

        if len(figures) < 4:
            self.warnings.append(f"⚠️ 正文图片数量较少（{len(figures)}张），建议至少4张")
        elif len(figures) > 8:
            self.warnings.append(f"⚠️ 正文图片数量较多（{len(figures)}张），建议最多8张")

        # 检查图注完整性
        # 装饰性横版插图按规则不写 caption（见 08-maintenance-and-interaction/02-translation.md），
        # 图注数为 0 时属合法情况，不报；只有「部分图有图注、部分没有」才提醒，避免误报。
        figure_captions = re.findall(r'\*\*图S?\d+[：:][^*]+\*\*', body_no_code)
        if figure_captions and len(figure_captions) != len(figures):
            self.warnings.append(
                f"⚠️ 图片数量（{len(figures)}）与图注数量（{len(figure_captions)}）不匹配"
                f"（Markdown {len(md_figures)} 张 + HTML <img> {len(html_figures)} 张）"
            )

    def check_list_blank_line(self):
        """检查列表前是否缺空行：普通文本行后紧跟列表首项会导致列表不渲染。

        Markdown 规定段落与列表之间必须有空行，否则列表被当作段落文字。
        典型症状：图注 `**图N：标题**` 后直接跟 `- 子图说明`，公众号 HTML 里
        列表项被塞进同一个 <p> 而不渲染成列表。
        """
        lines = self.body.split('\n')
        in_fence = False
        for i, line in enumerate(lines):
            if re.match(r'^\s*```', line):
                in_fence = not in_fence
                continue
            if in_fence:
                continue
            if not re.match(r'^\s*([-*+]\s|\d+\.\s)', line):
                continue
            if i == 0:
                continue
            prev = lines[i - 1]
            # 上一行为空、或本身是列表/表格/引用/标题/代码围栏，均视为合法
            if not prev.strip():
                continue
            if re.match(r'^\s*([-*+]\s|\d+\.\s|>|#|\||```)', prev):
                continue
            self.errors.append(
                f"❌ 第{i + 1}行列表前缺空行：上一行「{prev.strip()[:30]}」是普通文本，"
                f"列表不会被渲染，请在两者之间加一个空行"
            )

    def check_length(self):
        """检查文章长度"""
        lines = self.content.split('\n')
        total_lines = len(lines)

        # 主文档应该250-300行
        if 'appendix' not in str(self.file_path):
            if total_lines < 250:
                self.warnings.append(f"⚠️ 主文档行数偏少（{total_lines}行），建议250-300行")
            elif total_lines > 300:
                self.warnings.append(f"⚠️ 主文档行数偏多（{total_lines}行），建议拆分附录")

    def check_title_words(self):
        """检查标题党词汇"""
        title_spam_words = ['重塑', '颠覆', '革命', '突破', '新范式']

        for word in title_spam_words:
            if word in self.content:
                self.warnings.append(f"⚠️ 发现标题党词汇: {word}")

    def check_qa_format(self):
        """检查Q&A格式"""
        # 检查是否错误地使用了 Q\&A 而非 Q&A
        if r'Q\&A' in self.content:
            self.errors.append(r"❌ 发现错误格式 Q\&A，应为 Q&A")

        # 检查是否错误地使用了 1\. 而非 1.
        if r'1\.' in self.content or r'2\.' in self.content:
            self.errors.append(r"❌ 发现多余转义符，如 1\. 应为 1.")

        # 检查是否错误地使用了 \~ 而非 ~
        if r'\~' in self.content:
            self.errors.append(r"❌ 发现多余转义符 \~，应直接使用 ~")

        # 检查是否错误地使用了 \* 而非 *
        if '\\*' in self.content and not self.content.count('\\*') > 100:  # 排除大量加粗的情况
            # 精确查找 \* 不在 **...** 中的情况
            lines = self.body.split('\n')
            for line in lines[:20]:  # 只检查前20行
                if re.search(r'(?<!\*)\\\*(?!\*)', line):
                    self.errors.append(r"❌ 发现多余转义符 \*，应直接使用 *")
                    break

    def check_numeric_citations(self):
        """检查正文里的数字引用编号 [24]、[25,26]、[3–5]、[8-13]。

        翻译稿按 .claude/rules/08-maintenance-and-interaction/02-translation.md
        不照搬 References，正文里的数字编号就成了悬空引用，读者无从查证，必须删除。
        不误伤：脚注 [^6]、普通 Markdown 链接 [文字](url)、代码块、行内代码、公式。
        """
        # 只查正文，先剔除代码块、行内代码、公式与脚注
        body_no_code = re.sub(r'```[\s\S]*?```', '', self.body)
        body_no_code = re.sub(r'`[^`\n]*`', '', body_no_code)
        body_no_code = re.sub(r'\$\$[\s\S]*?\$\$', '', body_no_code)
        body_no_code = re.sub(r'\$[^$\n]*\$', '', body_no_code)
        body_no_code = re.sub(r'\[\^[^\]]+\]', '', body_no_code)  # 脚注 [^6]

        # 纯数字引用：方括号内只有数字、逗号、连字符、短横、空格
        citation_re = re.compile(r'\[\d[\d,\-–\s]*\]')
        hits = citation_re.findall(body_no_code)
        # 排除 Markdown 链接文字 [1](url) 里的编号
        hits = [h for h in hits if not re.search(re.escape(h) + r'\s*\(', body_no_code)]
        if hits:
            uniq = list(dict.fromkeys(hits))
            self.errors.append(
                f"❌ 正文残留数字引用编号 {uniq[:8]}{'…' if len(uniq) > 8 else ''}"
                f"（共{len(hits)}处）：无参考文献列表时应删除，或改为作者姓名等可见文字"
            )

    def check_word_compression(self):
        """检查生硬压缩词（见 .claude/rules/fix-ai-writing/03-word-completeness.md）"""
        # 只匹配规则明确点名的压缩写法，避免误报领域术语（检出率、待定、筛除等）
        # 值为建议的展开写法
        compressions = {
            '选模': '选取分类器',
            '复算': '重新计算',
            '判为高活性': '预测为高活性',
            '判为低活性': '预测为低活性',
        }
        # 只查正文，跳过frontmatter
        body_no_fm = self.body
        for bad, good in compressions.items():
            if bad in body_no_fm:
                self.warnings.append(f"⚠️ 发现压缩词「{bad}」，建议写成「{good}」")

    def run_all_checks(self) -> Tuple[List[str], List[str]]:
        """运行所有检查"""
        self.load_file()

        print(f"\n🔍 正在检查: {self.file_path.name}")
        print("=" * 60)

        self.check_frontmatter()
        self.check_structure()
        self.check_formulas()
        self.check_bold_format()
        self.check_punctuation()
        self.check_escape_characters()
        self.check_links()
        self.check_irregular_symbols()
        self.check_mermaid()
        self.check_figures()
        self.check_list_blank_line()
        self.check_length()
        self.check_title_words()
        self.check_qa_format()
        self.check_numeric_citations()
        self.check_word_compression()

        return self.errors, self.warnings

    def print_results(self):
        """打印检查结果"""
        if self.errors:
            print("\n❌ 错误（必须修复）:")
            for error in self.errors:
                print(f"  {error}")

        if self.warnings:
            print("\n⚠️ 警告（建议修复）:")
            for warning in self.warnings:
                print(f"  {warning}")

        if not self.errors and not self.warnings:
            print("\n✅ 所有检查通过！")

        print("\n" + "=" * 60)
        print(f"总计: {len(self.errors)}个错误, {len(self.warnings)}个警告")


def main():
    if len(sys.argv) < 2:
        print("用法: python3 check_blog_quality.py <markdown文件路径>")
        print("示例: python3 check_blog_quality.py '_pages/xxx/2025-11-22-xxx.md'")
        sys.exit(1)

    file_path = sys.argv[1]

    if not Path(file_path).exists():
        print(f"❌ 文件不存在: {file_path}")
        sys.exit(1)

    checker = BlogQualityChecker(file_path)
    errors, warnings = checker.run_all_checks()
    checker.print_results()

    # 返回错误码：有错误返回1，仅有警告返回0
    sys.exit(1 if errors else 0)


if __name__ == '__main__':
    main()
