# 标题和本文信息

**输出格式 (Markdown)**:

# [引人入胜但专业的中文标题]
标题：引人入胜但专业，信息丰富，结合全文考虑，包括所有关键点，但别太长，不要带奇怪的引号名词，少用冒号、空格、破折号，尽量别用，就正常人说的一两句话。
- 一般研究文章可以考虑：“科学问题？本文的回答”这种模板。
- 综述的模板：【综述】涵盖的具体领域、主要结论等
- 如果是软件工具类的，统一用“软件名——具体干什么的工具”这个模板

## 本文信息
- **标题**：[论文标题中文翻译，推文标题可以和这个不一样，但这里应该是严格翻译]
- **发表期刊**：[英文期刊全称]
- **发表时间**：[论文实际发表时间，注意Received/Accepted日期与最终发表年份可能不同，只写published时间，格式为**发表时间**：2025年9月25日，别的啥都不写]
- **单位**：[如果可知，作者的主要单位，国家肯定是要标注的]
  - 如果有Institute of Quantitative Biology, School of Physics, and College of Life Sciences, Zhejiang University，IQB应该翻译成”浙江大学定量生物中心”，就是我们课题组
- **引用格式**：[这里是完整的本文引用信息，须包含全部作者，请使用标准的学术引用格式，例如：Author, A. A., & Author, B. B. (Year). Title of work. *Journal Title*, *Volume*(Issue), pages. https://doi.org/...]
- **代码与数据**：[有就列出来，没有就删除此栏。GitHub、Zenodo、Dryad、web server等都可以，**写裸链接，不要加尖括号**。格式不强求，一条裸行或缩进子列表都行，信息清楚即可]
  - Supporting Information / SI不算独立数据源，一般不放这一栏；确实要提就放到正文对应位置。
  - 链接写入前简单确认可达，优先用论文Data availability段登记的正式仓库。

> **重要提示**：
> - **链接一律写裸链接**（`https://github.com/xxx`），**禁止**写成 Markdown 自动链接 `<https://github.com/xxx>`。
>   全站 1800 余处链接都是裸链接，尖括号是异类。若确实需要超链接文字，用 `[文字](url)` 形式，也不要用尖括号。
> - 发表年份必须根据DOI或PDF页面信息确定，不能仅根据Received日期推测
> - 例如：Received November 2025，Accepted April 2026 → 发表年份是2026而非2025
> - frontmatter的date: “2025-08-22”不是文章发表的时间，而是写blog的时间，最后一次修改的日期
