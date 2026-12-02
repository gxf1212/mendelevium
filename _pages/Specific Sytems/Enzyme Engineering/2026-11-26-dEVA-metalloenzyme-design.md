---
title: "dEVA如何从头设计金属酶？催化中心设计与源码实现（下篇）"
date: "2026-11-26"
last_modified_at: "2026-12-03"
tags: [protein-design, metalloenzyme, metal3d, ligandmpnn, genetic-algorithm, multi-objective-optimization, deep-learning]
description: "承接上篇的算法框架，拆解Metal3D-Cat如何用催化锌标签重训、两阶段设计流程、dEVA源码结构，以及desB双锌金属酶的实验验证。"
image: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/4K_1080P_compressed/0811543rNDz.jpg"
thumbnail: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/4K_1080P_compressed/0811543rNDz.jpg"
author: Xufan Gao
lang: zh-CN
---

# dEVA如何从头设计金属酶？催化中心设计与源码实现（下篇）

用[上篇的多目标搜索](2026-11-26-dEVA-metalloenzyme-methods.md)，dEVA先设计出能够结合锌的蛋白质。要获得有催化活性的金属酶，还需要让模型识别催化位点的配位环境。

## 本文信息

- **标题**：金属酶的零样本从头设计
- **发表期刊**：Science
- **发表时间**：2026年11月19日
- **DOI**：https://doi.org/10.1126/science.aej3009
- **单位**：美国斯坦福大学、瑞士洛桑联邦理工大学（EPFL）、瑞士HES-SO Valais-Wallis、美国SLAC国家加速器实验室等
- **引用格式**：El Nesr, G., Dürr, S. L., Mathews, I. I., Wen, Q., Zhao, K., Sarangi, R., Rothlisberger, U., Sunden, F., & Huang, P.-S. (2026). Zero-shot de novo design of a metalloenzyme. *Science*, eaej3009. https://doi.org/10.1126/science.aej3009
- **代码与数据**：
  - 作者维护的dEVA仓库：https://github.com/gelnesr/dEVA
  - 课题组仓库：https://github.com/ProteinDesignLab/dEVA
  - Zenodo v1.0.0及模型权重：https://doi.org/10.5281/zenodo.23514060
  - 晶体结构PDB编号：12WM、12WN、12WO、36BS

## 研究内容

### 先验证从头设计的锌结合位点

第一阶段从Protpardelle的stepscale 0.8结构集合出发，用DSSP排除不含β链或α螺旋比例超过75%的骨架，为其余骨架各生成一条ProteinMPNN序列，再用Foldseek按TM-score 0.7聚类去冗余。dEVA在代表性骨架上搜索序列和金属位置，并从不同拓扑中挑选候选。

图2和图3用结合实验、晶体结构与X射线吸收光谱验证了部分设计。desH2C2的竞争滴定给出纳摩尔级解离常数，光谱支持其预期的配位环境。这一阶段验证了**不预先指定配位基序也能获得锌结合蛋白**。

![fig2](deva-methods-figs/fig2.png)

**图2：从头设计金属结合蛋白desH2C2**。

- （A）设计结构及其与最近邻锌指配位基序的比较，灰色球为模型中的锌。（B）黄色星号代表最终选择的Pareto前沿设计。
- （C）MagFura-2竞争滴定得到37 ± 4 nM的解离常数。（D）圆二色谱及热变性实验显示锌可提高蛋白热稳定性。
- （E–G）X射线吸收光谱与配位距离比较，支持由两个组氨酸和两个半胱氨酸构成的配位环境。

![fig3](deva-methods-figs/fig3.png)

**图3：从头设计金属蛋白的结构验证**。（A、B）desHE2和desE2D的晶体结构（品红色）与设计结构（白色）叠合。（C）desE2D的锌K边X射线吸收光谱支持其锌结合。

### 为什么要重新训练Metal3D？

第一阶段也有一个负对照desD1。AlphaFold-3对其锌位点给出较高置信度，但竞争滴定和金属定量均未检出明确的锌结合（图4A–C）。这促使研究者检查训练结构里**哪些锌位点被用作正例**。以3.0 Å为统计半径，约10%的锌位点没有配位残基，超过54%的锌位点至多只有两个配位残基。

其中不少位点只与一个羧酸基团接触。由于统计时排除了水分子，这里的数量指按距离筛选得到的配位残基数，并不等于锌的完整配位数。不过，一些由结晶添加剂或浸泡过程引入的锌确实会给模型提供与生理金属结合无关的训练信号。补充图S11和S12分别展示两个模型训练数据的配位统计；补充图S13给出了晶体学伪影实例。

![figS11](deva-methods-figs/figS11.png)

**图S11：LigandMPNN训练数据中的锌配位环境**。（a）每个锌位点的配位残基数；（b）最常见的25种配位原子组合，N、O、S代表原子元素，星号表示开放配位位置；（c）不同残基类型的配位贡献。

![figS12](deva-methods-figs/figS12.png)

**图S12：Metal3D训练数据中的锌配位环境**。（a）配位残基数分布；（b）最常见的25种配位原子组合；（c）不同残基类型的配位贡献。单个羧酸残基参与配位的模式占比较高。

![figS13](deva-methods-figs/figS13.png)

**图S13：训练数据中晶体学金属伪影的例子**。（A）PDB 2EJC；（B）PDB 3IVB。蓝色球为锌，邻近残基以棒状表示。

两个重训模型分别处理**配位残基过少**和**缺少催化功能标注**的问题。

| 模型 | 训练标签如何处理 | 优化目标的含义 |
| --- | --- | --- |
| Metal3D | 利用原始结构数据中的锌位置 | 一般金属位点预测 |
| Metal3D-Clean | 将3.0 Å内少于三个配位残基的锌从训练目标中屏蔽 | 偏向配位较充分的锌环境 |
| Metal3D-Cat | 使用MAHOMES-II标注的催化锌作为正类，屏蔽非催化锌的训练目标 | 偏向天然催化锌的局部环境 |

Metal3D-Clean沿用原始Metal3D训练框架，在预处理时不再通过晶体对称操作额外扩展结构，并将配位不足的锌屏蔽。论文报告训练10个epoch，使用NVIDIA A100，并说明采用filter size 4。Metal3D-Cat采用类似训练过程，但使用MAHOMES-II的训练与测试划分及其催化位点标签。

MAHOMES-II是区分催化与非催化金属位点的结构分类方法。Metal3D-Cat用它的**位点功能标注**作为训练标签。MAHOMES-II论文：https://doi.org/10.1002/pro.4626。

图4F展示了Metal3D-Cat的数据筛选：从3,801个结构/链条目筛选出2,177个含锌条目，再依据催化功能标注分为两个类别。该统计单位不能直接理解为互不重复的独立锌原子数。图4G显示其中超过一半的催化锌位点属于水解酶，磷酸氧键水解在数据中占有较高比例。

Metal3D-Cat仍然输出金属位置的预测置信度。换成催化锌训练标签后，dEVA可以按**候选结构与训练集中催化锌环境的相容程度**筛选序列。

![fig4](deva-methods-figs/fig4.png)

**图4：训练数据影响dEVA的设计目标**。

- （A–C）desD1的AlphaFold-3预测具有较高置信度，但MagFura-2竞争滴定及ICP-MS均未检出明确的锌结合。
- （D）锌配位残基数和原子组成统计；（E）原始Metal3D（蓝色）与Metal3D-Clean（橙色）在不同配位残基数下的位点召回与预测置信度。
- （F）催化锌训练数据的筛选；（G）酶类别及水解反应中被切断的化学键类型。

### 用催化锌评分筛选候选

第二阶段使用Protpardelle-1c无条件生成10,000个长度为200–300个残基的骨架，经过同样的二级结构筛选、ProteinMPNN赋序列和Foldseek聚类后，人工选择20个具有明确内部口袋的TIM barrel样骨架。TIM barrel由交替排列的β链与α螺旋形成桶状折叠，是天然酶中常见的结构类型。

与第一阶段全序列搜索不同，第二阶段人工确定桶腔内的可变残基位置，固定其余序列。这意味着结构骨架与搜索范围带有设计者提供的先验，催化基序的具体组成、配位关系和金属位置则没有作为预先固定的模板输入。

#### Caliby提供初始序列

初始序列同样决定搜索的起点。论文报告，先用ProteinMPNN提供初始序列，再进行dEVA优化的初次尝试没有得到满足其前沿筛选条件的候选；随后换用ensemble Caliby为每个骨架生成16条序列，选择统计能量最低的序列作为dEVA的初始输入，最终获得符合筛选要求的设计。这说明初始序列会影响后续遗传算法探索的区域，即使骨架保持不变。

Caliby根据一个结构或一组结构构建Potts模型，用单个位点的氨基酸偏好及不同位点之间的耦合描述序列。简化的模型能量可写为：

$$
E(S)=-\sum_i h_i(s_i)-\sum_{i<j}J_{ij}(s_i,s_j).
$$

其中$h_i$描述位置$i$的残基偏好，$J_{ij}$描述位置$i$与$j$的残基组合倾向。这里的能量是统计模型能量，与经典分子力场能量或量子化学电子能不同。

ensemble Caliby使用由骨架生成的多个相关构象，提取这些构象共同支持的序列约束，降低单个结构中某些不必要的序列偏好。它在本文中负责提供起点，后续dEVA仍以LigandMPNN和Metal3D-Cat作为主要优化模块。详见[Caliby论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12621727/)及[代码](https://github.com/ProteinDesignLab/caliby)：https://github.com/ProteinDesignLab/caliby。

作者也尝试通过调整氨基酸采样偏好缓解原始模型对羧酸残基的偏好。论文以Pareto前沿上至少有四条序列的催化金属预测分数超过0.85作为成功设计的筛选条件，再从合格的前沿选择催化金属预测分数最高的序列。最终得到desA、desB和desC三个候选进行实验表征。这里的zero-shot指设计时无需天然同源酶模板、预定义催化基序或目标酶的实验进化数据；模型本身仍然使用天然蛋白结构训练，且整个研究经历了第一阶段的实验反馈和方法调整。

### desB的催化活性与双锌结构

三个候选中，desB在4-MUP初筛中的活性最高。图5D的活性位点突变和图5E、F的锌配位光谱从不同角度检验设计的金属环境。图5G直接检测到无机磷酸盐，产物随酶浓度增加，热变性后不再检出磷酸盐生成。

![fig5](deva-methods-figs/fig5.png)

**图5：从头设计的双锌金属酶desB及其催化性质**。

- （A）双锌水解反应示意。（B）三个候选的初筛，绿色desB活性最高。（C）desB设计模型，蓝色球为锌。
- （D）活性中心残基的突变实验。（E、F）EXAFS实验谱（黑色）、拟合谱（绿色）及配位距离与模型的比较。
- （G）无机磷酸盐检测。（H、I）两种磷酸单酯底物的Michaelis–Menten动力学。（J）与天然磷酸单酯酶催化效率的比较。（K、L）两种磷酸二酯底物的动力学。

desB水解磷酸单酯4-MUP的催化效率$k_{\mathrm{cat}}/K_M$为$1300\pm400\,\mathrm{M^{-1}\,s^{-1}}$，落在图5J所列天然磷酸单酯酶的催化效率范围内。相对非催化反应的增强约为$3\times10^{13}$倍，计算时用催化效率除以该底物在水中自发水解的二级速率常数$k_w$。以周转数衡量，$k_{\mathrm{cat}}$约为$4\times10^{-4}\,\mathrm{s^{-1}}$，相当于底物饱和时平均约42分钟完成一次周转。**自发水解极慢，因此周转缓慢也能对应很大的增强倍数**。

图6与补充图S24比较了设计模型和实验结构。**晶体中两个独立分子的第二个锌位点配位构型不同**，溶液X射线吸收光谱则给出了锌间距离和局部配位的补充证据。

![fig6](deva-methods-figs/fig6.png)

**图6：desB晶体结构与设计模型的比较**。

- （A）晶体结构（灰色）与设计结构（绿色）的叠合，Cα RMSD为2.37 Å。（B）双锌位点及其电子密度，蓝球代表锌，红色小球代表水分子。
- （C）锌K边EXAFS实验谱（黑色）与拟合谱（绿色）。

![figS24](deva-methods-figs/figS24.jpeg)

**图S24：desB的双锌位点与天然金属酶的比较**。两个晶体学独立分子（A、B）中，一个锌都由三个组氨酸配位，另一个锌的配位构型存在差异。其余子图对照天然金属酶的双锌中心。

### 源码如何更新和筛选候选

论文Materials and methods指向`gelnesr/dEVA`，数据与代码可用性声明指向`ProteinDesignLab/dEVA`。截至2026年11月26日，两个仓库的`main`分支提交SHA均为`16665c59aa749ce982a41db60f38e2cf645d5a3d`，所检查的代码一致。因此它们不是两套不同的算法。README说明后续版本主要在作者个人仓库维护。

| 源码文件 | 在计算流程中的作用 |
| --- | --- |
| [`run.py`](https://github.com/gelnesr/dEVA/blob/main/run.py) | 解析配置，加载注册的模型，启动设计 |
| [`core/engine.py`](https://github.com/gelnesr/dEVA/blob/main/core/engine.py) | 管理模型初始化、种群搜索与结果输出 |
| [`sampler.py`](https://github.com/gelnesr/dEVA/blob/main/sampler.py) | 先调用序列模型，再按顺序执行其余评分模型 |
| [`models/mpnn_model.py`](https://github.com/gelnesr/dEVA/blob/main/models/mpnn_model.py) | 产生序列，执行突变及侧链重建，记录`pmpnn` |
| [`models/metal3d_model.py`](https://github.com/gelnesr/dEVA/blob/main/models/metal3d_model.py) | 加载Metal3D权重，预测金属位置并记录`pmetal` |
| [`evolve/utils.py`](https://github.com/gelnesr/dEVA/blob/main/evolve/utils.py) | 实现亲本选择、交叉、非支配排序及拥挤距离 |
| [`evolve/evolution.py`](https://github.com/gelnesr/dEVA/blob/main/evolve/evolution.py) | 管理迭代、父子代合并、种群更新及checkpoint |
| [`evolve/individual.py`](https://github.com/gelnesr/dEVA/blob/main/evolve/individual.py) | 保存候选序列、结构路径、各目标分数和支配关系 |

整个程序中，一个`Individual`包含序列、对应PDB路径及`fitnesses`字典。序列模型更新序列和结构文件，Metal3D继续读取更新后的PDB，完成评分并生成下一步使用的结构。遗传算法本身不需要知道每个分数是由神经网络、几何计算还是物理模型产生的。

#### 论文参数与公开示例

论文的通用算法描述与公开仓库示例存在参数差异。论文给出了通用的世代更新和金属位点参数，`configs/desB.yml`则是针对一个现成输入的公开示例。不能直接将示例参数当作论文全部候选的历史运行配置。补充图S2的50代搜索同样不能自动推广到所有体系。

| 参数 | 论文通用算法描述 | 当前`configs/desB.yml`示例 |
| --- | --- | --- |
| 种群规模及代数 | 用户指定；补充图S2展示50代 | 20个个体，35代 |
| 每个子代的突变数 | 4 | 1 |
| 序列初始化采样温度 | 0.5 | 0.5 |
| Metal3D概率阈值 | 0.1 | 0.2 |
| Metal3D聚类距离阈值 | 7 Å | 5 Å |

论文Methods还描述了每次锦标赛选择从四个个体中抽样，并以0.9的选择概率引入随机性。表中的概率阈值用于金属预测的空间后处理，与0.85的最终候选筛选条件是不同概念。

公开代码还有一个值得关注的细节：`models/metal3d/metal3d.py`可以在概率图中识别多个候选簇，但当前回填PDB的代码明确设置`topX`只保留最高分的一个候选锌，`pmetal`也据此计算。在存在多个位点时，Metal3D预测地图可以有多个局部高概率区域，但公开实现默认的反馈目标并不是对两个锌位点的联合置信度或完整双金属反应中心评分。

论文中的desB最终通过晶体结构和光谱等实验证实双锌位点。因此，优化一个金属位点的预测分数与最终实验观察到双锌中心并不矛盾；第二个锌在历史设计流程中的具体处理方式仍需结合归档运行记录确认。

#### 仓库提供的其他评分与结构模块

论文展示的主要设计目标只有序列与金属位置两个评分。当前公开仓库还给出了其他模块的示例，这些拓展与本文已经完成的双锌酶设计需要区分。

| 拓展方向 | 基本思想 |
| --- | --- |
| 电场、去溶剂化 | 将局部静电及环境变化等物理化学性质纳入评分 |
| 底物几何 | 评价已有配体构型与蛋白质口袋的几何关系 |
| pKa预测 | 将特定残基的预测酸碱性质作为设计目标 |
| Theozyme placement | 在给定骨架中放置预先构建的理论催化基序 |
| Backbone relaxation | 允许骨架在设计过程中发生局部调整 |

这些模块的共同特点是能够与遗传算法共享候选结构或序列。只要评价模型可以提供有意义的数值，原则上就可以将其纳入多目标搜索；如果某个模块只用于改变结构而不提供分数，例如可选的relax过程，则可以在后续评分前更新候选结构。参见[仓库示例说明](https://github.com/gelnesr/dEVA/tree/main/examples)：https://github.com/gelnesr/dEVA/tree/main/examples。

## 关键结论与批判性总结

**重训金属位点模型就能改变同一套搜索所保留的配位环境**。desB的实验结果表明，优化与天然催化锌相似的局部环境，有时足以获得可测的水解活性。

本次搜索用序列相容性和催化锌置信度筛选候选，**底物特异性与反应速率靠后续实验测定**。训练集中水解酶的占比和实验筛选选用的磷酸酯底物，都影响了这一结果能推广到哪些反应。

## 软件使用

- **dEVA**：核心设计框架，依赖LigandMPNN生成序列与侧链、Metal3D预测金属位置，并由NSGA-II驱动多目标搜索。源码见https://github.com/gelnesr/dEVA与https://github.com/ProteinDesignLab/dEVA。
- **LigandMPNN**：负责序列采样、突变和侧链重建，为金属位点设计提供序列分数与三维环境。
- **Metal3D与Metal3D-Cat**：从局部三维化学环境预测金属位置，后者使用催化锌标注重训，用于第二阶段设计。
- **Caliby**：基于Potts模型从骨架生成初始序列，ensemble版本从多个相关构象中提取共同支持的序列约束。
