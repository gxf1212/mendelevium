# Mendelevium Blog - Claude Development Guide

本文件只做索引，不重复规则正文。执行任务时先按用户要求定位到对应 rule，再读取具体文件。

## Rule目录总览

### 01-project：项目结构和博客组织
处理项目理念、技术栈、栏目、frontmatter、文件命名、新文章元数据时，必须读这些：
- @.claude/rules/01-project/01-project-basics.md
- @.claude/rules/01-project/02-posts-and-common-requests.md

### 02-tools：工具、PDF和技术记录
用工具、查PDF、整理技术记录、处理PMC/PubMed下载时，必须读这些：
- @.claude/rules/02-tools/01-tools-pdf-and-technical-notes.md
- @.claude/rules/02-tools/02-compress-thumbnail.md

### 03-article-workflow：推文角色、工作流和核心指令
“根据PDF写推文”、“写微信公众号文章”、“读论文写文章”时，必须读这些：
- @.claude/rules/03-article-workflow/01-role-workflow-and-core-instructions.md

### 04-article-formatting：文章格式细则
“修格式”、“中文标点”、“加粗”、“列表”、“去AI味”、“检查全文格式”时，必须读这些：
- @.claude/rules/04-article-formatting/01-bold.md
- @.claude/rules/04-article-formatting/02-punctuation-headings-abbreviations.md
- @.claude/rules/04-article-formatting/03-markdown-lists.md
- @.claude/rules/04-article-formatting/04-ai-writing-and-quote-blocks.md
- @.claude/rules/fix-ai-writing/00-overview.md（去AI味规则总览，子文件见该目录）

### 05-visual-elements：可视化元素
处理Mermaid、图、表、图片提取、图注、图文融合时，必须读这些：
- @.claude/rules/05-visual-elements/01-mermaid.md
- @.claude/rules/05-visual-elements/02-figures-tables.md

### 06-math-chemistry：数学和化学规范
处理公式、单位、化学式、SMILES、数学比较符号时，必须读这些：
- @.claude/rules/06-math-chemistry/01-formulas.md

### 07-article-structure：推文结构模板
写单篇研究论文解读、检查推文结构、补齐章节时，必须读这些：
- @.claude/rules/07-article-structure/01-title-and-paper-info.md
- @.claude/rules/07-article-structure/02-abstract-background.md
- @.claude/rules/07-article-structure/03-research-content-and-final-check.md

### 08-maintenance-and-interaction：维护、符号规范和交互风格
“格式修复”、“符号规范化”、“回答简洁点”、“按项目交互风格反馈”时，必须读这些：
- @.claude/rules/08-maintenance-and-interaction/01-format-symbols-and-interaction.md
- @.claude/rules/08-maintenance-and-interaction/02-translation.md（翻译他人英文博客/文章专用，与原创精读工作流区分）

## 常见任务索引

### “根据PDF写推文/写一篇论文解读”，必须读
1. @.claude/rules/03-article-workflow/01-role-workflow-and-core-instructions.md
2. @.claude/rules/02-tools/01-tools-pdf-and-technical-notes.md
3. @.claude/rules/07-article-structure/01-title-and-paper-info.md
4. @.claude/rules/07-article-structure/02-abstract-background.md
5. @.claude/rules/07-article-structure/03-research-content-and-final-check.md
6. @.claude/rules/05-visual-elements/02-figures-tables.md
7. @.claude/rules/06-math-chemistry/01-formulas.md

### “检查/修复文章格式、中文标点、加粗、列表”，必须读
1. @.claude/rules/04-article-formatting/01-bold.md
2. @.claude/rules/04-article-formatting/02-punctuation-headings-abbreviations.md
3. @.claude/rules/04-article-formatting/03-markdown-lists.md
4. @.claude/rules/04-article-formatting/04-ai-writing-and-quote-blocks.md
5. @.claude/rules/fix-ai-writing/00-overview.md（去AI味规则总览，含第20条「把绕弯说法改成人话」）
6. @.claude/rules/08-maintenance-and-interaction/01-format-symbols-and-interaction.md

### “创建新文章/补frontmatter/改文件名/选缩略图”，必须读
1. @.claude/rules/01-project/02-posts-and-common-requests.md
2. @.claude/rules/01-project/01-project-basics.md

### “整理技术记录/QQ记录/笔记整理”，必须读
1. @.claude/rules/02-tools/01-tools-pdf-and-technical-notes.md
2. @.claude/rules/01-project/02-posts-and-common-requests.md
3. @.claude/rules/04-article-formatting/03-markdown-lists.md

### “对照PDF校正事实、深度阅读论文、批判性阅读”，必须读
1. .claude/skills/literature-deepread
2. .claude/skills/adversarial-paper-reading
3. @.claude/rules/03-article-workflow/01-role-workflow-and-core-instructions.md（修改范围、文献核对、证据强度、数据分歧与精读结论的归宿）

### “出公众号版/微信版/转成能粘进草稿的 HTML”，必须读
1. @.workbuddy/skills/wechat-html

### “处理图表/重新提取fig/scheme/检查图片编号”，必须读
1. @.claude/rules/05-visual-elements/02-figures-tables.md
2. @.claude/rules/02-tools/01-tools-pdf-and-technical-notes.md

### “修公式/单位/化学式/SMILES”，必须读
1. @.claude/rules/06-math-chemistry/01-formulas.md
2. @.claude/rules/04-article-formatting/01-bold.md

## Skills可用性
本项目配置了多个skills用于特定任务，当用户调用相关skill时会自动加载对应规则：
- `blog` - 根据PDF论文生成科研博客文章，会自动引用格式规则
- `format` - 检查和修复推送文章格式问题，会自动引用格式规范  
- `literature-deepread` - 文献精读流程，判断直接改进入已有推文与附录，不产独立报告
- `fix-ai-writing` - 修复AI写作特征，去AI味规则现位于 @.claude/rules/fix-ai-writing/ 目录下，由 00-overview.md 索引
- `adversarial-paper-reading` - 对抗式论文阅读，审稿意见落进正文的局限与未来方向，不写成文件
- `wechat-html` - 将博客 Markdown 转成「公众号粘贴版」HTML（多主题 + 样式变体），出微信版/公众号版时自动加载
- 其他skills按需引用相关规则文件

Skills会根据任务类型自动加载对应的rules文件，确保格式规范的一致性。

## 每次必做
- 新建或修改 `_pages` 文章时，必须确认 frontmatter **九字段完整**（title/date/last_modified_at/tags/description/image/thumbnail/author/lang，见 @.claude/skills/blog/modules/structure/frontmatter.md）：`image` 与 `thumbnail` 必须一致且非 empty.jpg，新建时两个日期均填当天，修改时保留初写日期`date`，只更新`last_modified_at`。已配置 pre-commit 钩子（`tools/check_frontmatter.py`）在 commit 前自动拦截不完整的 frontmatter，**切勿只写 title**。
- 深度对照PDF检查内容准确性
- 最后，每次弄完以后，都检查一遍加粗、中文标点，检查图片提取是否正确、图文融合是否做到，是否该用公式的都用了，检查有哪些太短的列表其实可以表格化或合并，检查太短的单行是否能弄成小heading或者合并，检查哪些并列结构其实可以弄成列表（item长一点），检查专业名词是否正确，检查关键结论与批判性总结是否准确，检查和PDF是否一致，没有事实错误。检查是否逻辑清晰，通俗易懂地讲解了。检查抽象概念和判据的解释是否说人话（在比什么、差在哪、结论是什么，见 @.claude/rules/fix-ai-writing/05-deep-language-fixes.md 第20条）。修复所有AI味。
