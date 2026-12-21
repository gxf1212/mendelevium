# posts注意事项和frontmatter

## posts注意事项

- **markdown文件名不规范时重命名**（2026-12-21 用户明确）：发现 `_pages/` 下的 md 文件名带随机串、工具名前缀（如 `deepseek_markdown_20261221_be5fca.md`）或其他不规则成分时，按 `YYYY-MM-DD-英文概括.md` 重命名（英文小写连字符、不用中文、不带随机哈希），日期取 frontmatter 的 `date`。已有规范日期前缀的不用动。
- 图片路径使用相对路径，确保在不同环境下都能正常显示
- 正常写推文**不需要主动压缩图片**：`tools/compress.py`（旧称 compress_images.py，把图片压到≤500kB）是按需工具，仅在图片体积过大、影响页面加载时才运行；新文章配图直接放进相对路径文件夹即可
- 保持中英文混用的写作风格，适合中文科研环境
- 定期整理和归档过时的内容
- should add frontmatter for each post (identify .md files without ---), e.g.
  ```
  ---
  title: "Random Forest and Enhanced Sampling Unite: Revealing and Correcting Ghost Errors in Alchemical Free Energy Calculations"
  date: "2025-08-22"
  last_modified_at: 2025-08-22
  tags: [random-forest, enhanced-sampling, alchemical-free-energy, gamd, error-analysis, machine-learning, molecular-dynamics]
  description: "深入分析 Boltz-2 AI 模型在配体亲和力预测中的表现，与 FEP 方法的对比，以及两者如何协同工作"
  image: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/4K_1080P_compressed/0811543rNDz.jpg"
  thumbnail: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/4K_1080P_compressed/0811543rNDz.jpg"
  author: Xufan Gao
  lang: zh-CN
  ---
  ```
- frontmatter的date: "2025-08-22"不是文章发表的时间，而是初次写blog的时间，last_modified_at是最后一次修改的日期
- **必须同时添加last_modified_at字段**：由于jekyll-sitemap插件对html_pages只识别`last_modified_at`，所有博客文章必须同时包含`date`和`last_modified_at`字段，否则sitemap会显示错误的1900-01-01日期。新文章创建时必须同时添加这两个字段。
  ```
  ---
  date: "2026-06-20"
  last_modified_at: 2026-06-20
  ---
  ```
- **随机缩略图选择**：已创建工具脚本 `tools/random_thumbnail.py` 自动随机选择缩略图，避免过度使用 bricks.webp。创建新文件时运行 `python3 tools/random_thumbnail.py --frontmatter`，把输出的 `image` 和 `thumbnail` 两个字段**原样**写入 frontmatter（均为 GitHub raw CDN URL，如 `https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/.../xxx.jpg`）。注意：输出的是 GitHub raw URL，**不是本地路径**；`image` 和 `thumbnail` 必须完全一致（用同一个 URL）。脚本输出偶尔带 Windows 反斜杠，需手动改为正斜杠再写入。

# 常见要求

## 常见要求

- 根据@CLAUDE.md，为@_pages\Free Energy\fep-the-end-of-parameter-tuning.pdf写一篇推送Markdown文章
- 根据文件_pages中.md的最后修改时间，给文件名添加YYYY-MM-DD才能在博客上显示（rename就行），还要仿照已有的添加frontmatter，tag尽量用和其他类似的，如果有的话。已经有YYYY-MM-DD的就不用了，这种一般frontmatter也都有了。archive里面的，还有about.md，index这种不要改；Diary里面的不要搞太复杂的文件名，就YYYY-MM-DD-diary1.md这种就行，其他文件名可能还是对title的一个概括。直接扫描所有的_pages中的文件，看哪些没有YYYY-MM-DD，然后修复其frontmatter和文件名，不要搞太复杂的流程。
- 不对，不一定需要添加YYYY-MM-DD，所以给没添加frontmatter的加上frontmatter，tag尽量用和其他类似的，如果有的话。Diary里面的，archive里面的，还有about.md，index这种不要改
- 去掉所有参考标记，如[cite\_start]、[cite: 3749]，根据CLAUDE.md修复所有格式
- 注意title要用中文标点，不要用英文标点，尤其是英文引号，请修复。类似于title: "皮肤屏障的“水之道”：分子模拟揭示脂质相共存如何稳定间质水"，内部是中文标点。【OpenFE】这种是可以的。。但文件名不要出现乱七八糟的东西，标点符号等。
- 把_pages\xxx.docx改写成Markdown，内容完全不变，保证参考文献链接仍然正确，即文内的引用标记要能对得上文末的list，得用这种吧：[^6]。
- 写一篇【科研简讯】栏目的，200行左右，框架类似，内容精简，每一行内容可以多点。挑重点、关键方法和结果来写，太不符合逻辑主线可以不放了
- 写一篇【科研快讯】栏目的，125行以内，超级精简版本，只保留最核心的内容
