---
title: "大语言模型时代，研究结果还复现得了吗"
date: "2026-12-22"
last_modified_at: 2026-12-22
tags: [可重复性, 大语言模型, 机器学习, 科研规范, 开放科学]
description: "Nature Computational Science社论：LLM的概率性输出、闭源模型和提示敏感性正在给可重复性带来新挑战，报告标准需要跟上"
image: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/4K_1080P_compressed/073624GvWVZ.jpg"
thumbnail: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/4K_1080P_compressed/073624GvWVZ.jpg"
author: Xufan Gao
lang: zh-CN
---

# 大语言模型时代，研究结果还复现得了吗

> 本文翻译自Nature Computational Science的Editorial [Reproducibility in the era of large language models](https://www.nature.com/articles/s43588-026-01061-2)，原文发表于Nature Computational Science，2026年9月22日。以下为直译，版权归原作者所有。

## 本文信息

- **标题**：大语言模型时代的可重复性
- **发表期刊**：Nature Computational Science
- **发表时间**：2026年9月22日
- **单位**：Nature Computational Science编辑部
- **引用格式**：Reproducibility in the era of large language models. *Nat. Comput. Sci.* *6*, 907 (2026). <https://doi.org/10.1038/s43588-026-01061-2>

可重复性，即他人独立复现和重复一项研究发现的能力，长期以来一直是各科学学科关注的问题，机器学习也不例外。诸多因素中，从数据收集到模型选择和训练，数据驱动模型的开发过程缺乏透明度、报告也不够详细，这阻碍了对已发表结果的验证。有鉴于此，2021年我们曾写过一篇社论，就机器学习结果应如何报告给出指导和建议，以帮助提高该领域的透明度和可重复性。

可以说，如今大语言模型（LLM）让可重复性更具挑战。

自OpenAI于2022年11月发布ChatGPT、让LLM进入全球主流视野以来，许多（如果不是全部）研究领域都在使用和测试LLM，部分原因在于它们能够理解和生成自然语言，也能执行看起来涉及推理的任务。现在可供选择的LLM家族多得多，从专有模型到开源和开放权重模型都有；这些模型还带来了从代码生成到多模态整合的一系列新技术能力，极大拓展了LLM在研发中的用法。

然而，LLM被迅速采用，也给透明度和可重复性制造了障碍。**它们的输出在设计上就是概率性的**：为了选出下一个词，模型会为可能的词生成一个概率分布并从中采样（每个词按概率加权），这意味着**同一个提示每次可能产出不同的文本**。在不同的硬件或软件配置上运行同样的模型，也可能因非确定性过程和浮点运算近似而出现细微的执行差别，不同配置之间的微小数值差异可能累积成选词上的差异。此外，**LLM输出高度依赖提示工程**：改动一个词或一条指令，就可能大幅改变模型的回答。

![reproducibility banner](reproducibility_llms_figs/reproducibility_banner.jpg)

另一个问题是，当前许多LLM应用用的都是专有模型。这些模型的核心组件（如模型权重、训练数据和架构细节）不公开，外部服务商可以随时更新和重新训练模型，使之前的版本突然不可用。最终，**这会让基于旧版专有模型的研究难以精确复现，有些情况下根本复现不了**。

不过，我们认为研究者可以做几件事来提高透明度和可重复性。第一，**报告所用的确切模型和版本**很重要。涉及专有模型时，强烈建议说明为何选择它而非开源系统；理想情况下，在确定采用专有模型之前，应先考虑并测试开放权重和开源模型，因为它们更易获取。此外，**完整的提示文本应被记录并提供**。最后，任何系统（硬件和软件）规格、解析脚本和LLM配置（如超参数），连同实验结果，都应记录并报告。

这些建议并不求全，许多相关问题，包括各领域特有的问题，仍不在本社论讨论范围内。我们不想给出定论式指南，而是**推动计算科学界展开更广泛的讨论**。令人鼓舞的是，行为科学等学科已经开始制定在研究中使用LLM的指南，我们希望这股势头能蔓延到其他科学共同体。