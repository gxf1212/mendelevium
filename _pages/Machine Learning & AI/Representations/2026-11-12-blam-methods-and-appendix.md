---
title: "BLAM方法详解：从BBT方差膨胀到潜在能力建模，附原始数据表与软件使用"
date: "2026-11-12"
last_modified_at: "2026-11-24"
tags: [molecular-representation, ADMET, machine-learning, benchmarking, Bayesian-inference, QSAR]
description: "BLAM统计方法详解：推导Bayesian Bradley–Terry模型的方差膨胀因子，给出潜在能力模型的似然、先验、误差协方差与NUTS采样设置，附原始数据表与软件使用说明。"
image: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/thumbnail_mine/wh-6oqzgq.jpg"
thumbnail: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/thumbnail_mine/wh-6oqzgq.jpg"
author: Xufan Gao
lang: zh-CN
---

# BLAM方法详解：从BBT方差膨胀到潜在能力建模

本篇聚焦**BLAM的统计原理与实现**，包括BBT方差膨胀的推导、潜在能力建模、误差协方差、结果指标的公式推导和软件使用，并附原文数据表。[上篇：分子表征该如何公平比较？新统计模型重评48种方法的ADMET预测能力](2026-11-12-blam-molecular-representations.md)给出评测数据、模型清单与划分协议，主体是48种设置的结果与通俗解读。

## 本文信息

- **标题**：用于分子表征基准评测的潜在能力模型
- **发表平台**：ChemRxiv（预印本，尚未同行评审；已投稿至NeurIPS 2026 AI for Drug Discovery Workshop）
- **发表时间**：2026年11月4日
- **DOI**：https://doi.org/10.26434/chemrxiv.15011649/v1
- **单位**：Inductive Bio（美国）；麻省理工学院计算机科学与人工智能实验室（MIT CSAIL，美国）
- **引用格式**：Dassanayake, N.; McNutt, A. T.; Rich, A. *A Latent Ability Model for Benchmarking Molecular Representations*. ChemRxiv, 2026, preprint. https://doi.org/10.26434/chemrxiv.15011649/v1
- **代码与数据**：
  - 完整Benchmark代码与模型配置：https://github.com/inductive-bio/ml-embedding-benchmark
  - 独立的BLAM统计分析工具：https://github.com/nedassan/blam-analysis
  - OpenADMET–ExpansionRx数据集：https://huggingface.co/datasets/openadmet/openadmet-expansionrx-challenge-data
  - OpenADMET PXR数据集：https://huggingface.co/datasets/openadmet/pxr-challenge-train-test
  - 数据获取、预处理与排除规则：https://github.com/inductive-bio/ml-embedding-benchmark/blob/main/docs/datasets.md

### 创新点

- 从复合似然的统计性质出发，推导BBT在可交换零假设下的方差膨胀因子，并使用Plackett–Luce模型进行数值验证。
- 借鉴双参数项目反应理论（Item Response Theory，IRT），建立连续误差版本的**Bayesian Latent Ability Model**（BLAM），直接拟合每个模型在每项任务上的MAE。
- 利用共享测试分子估计模型误差的协方差，进一步估计潜在能力、任务区分度以及在未见端点上的胜率。

## 研究内容

### 传统BBT为什么会过于自信？

Bradley–Terry模型用一个潜在强度描述每个模型。假设模型$i$和$j$的潜在能力分别是$\beta_i$、$\beta_j$，则$i$战胜$j$的概率为：

$$
P(i\succ j)=\dfrac{e^{\beta_i}}{e^{\beta_i}+e^{\beta_j}}=\sigma(\beta_i-\beta_j)
$$

BBT将每个ADMET端点上的模型排序拆成成对胜负，再统计各模型赢了多少次。例如比较48个模型，一项任务就能产生1128组成对结果，但实际上这些结果来自**同一个端点上的48个模型分数**。如果A优于B、B优于C，那么A优于C并不是一条独立的新证据。

从数学上看，BBT采用的是复合伪似然（Composite Pseudo-Likelihood）。各比较共享模型和端点，伪似然的曲率与实际估计量的采样方差之间存在差异。真实渐近协方差需要使用所谓的sandwich形式：

$$
\operatorname{Var}(\hat{\boldsymbol\beta})\approx H^{+}JH^{+},\qquad
H=-\mathbb E\left[\nabla^2\ell\right],\quad J=\operatorname{Var}(\nabla\ell)
$$

其中，$H$描述目标函数的曲率，$J$描述得分函数在重复数据下的实际波动，$H^{+}$表示广义逆。将相关的成对比较视作独立信息，相当于忽略了两者之间的差异。

本文证明：在每项任务产生一个完全随机、均匀分布的模型排序时，真实估计方差相对于朴素伪似然给出的方差为：

$$
\dfrac{\operatorname{Var}_{\mathrm{actual}}(\hat\beta)}{\operatorname{Var}_{\mathrm{naive}}(\hat\beta)}=\dfrac{M+1}{3}
$$

例如比较48个模型，方差之比为$49/3\approx 16.33$，对应的标准差之比约为4.04。这里说的是估计方差的比值，**不能将16.33直接当作置信区间宽度的倍数**。这一精确关系针对可交换零假设；真实模型能力存在差异时，膨胀程度取决于具体分布。

作者进一步以10个模型、200项假想任务开展模拟：零假设下观测到的方差膨胀因子为3.662，接近理论值$11/3$；模型能力从−1.5连续变化至1.5时，模拟得到3.073，说明这一效应也出现在非可交换情形。

> BBT的关键统计问题是：**一项任务产生了大量成对比较，但这些比较共享同一份排序信息**。模型差距越接近实验误差，保留MAE差值和正确估计不确定性就越重要。

### BLAM如何同时学习模型能力和任务难度？

BLAM直接以模型$i$在端点$e$上的平均绝对误差作为观测对象，而每项任务只向似然函数贡献一个联合观测。这里的端点$e$就是一项具体的ADMET性质预测任务（例如溶解度、LogD），各自带有在统一测定协议下预先留出的测试集。它的基本形式为：

$$
y_{ie}=\mu_e-a_e\theta_i+u_{ie},\qquad u_{ie}\sim\mathcal N(0,\omega_e^2)
$$

| 变量 | 含义 | 如何理解 |
| --- | --- | --- |
| $y_{ie}$ | 模型$i$在任务$e$上的总体MAE | 模型在该性质上的真实平均误差 |
| $\mu_e$ | 任务难度 | 某项任务普遍容易或难以预测 |
| $\theta_i$ | 模型的潜在能力 | 数值越高，整体预测误差倾向越低 |
| $a_e\ge0$ | 任务区分度 | 该任务能多大程度区分强弱模型 |
| $u_{ie}$ | 模型对具体任务的特异性 | 某模型在某任务上超出或低于整体水平的表现 |
| $\omega_e$ | 任务特异性差异的尺度 | 不同模型的专长在该任务上有多分散 |

这个参数借用了项目反应理论（Item Response Theory，IRT）的思路。IRT用一个人的潜在特质解释他在多道题目上的作答，题目越难、答对越能说明能力高；BLAM把模型换成考生，把端点换成题目，用一组MAE反推每个模型贯穿全部任务的整体水平。$\theta_i$因此不是一个能从单次实验直接读出的测量值，而是**从整张误差矩阵中反推出来的隐变量**。

在$y_{ie}=\mu_e-a_e\theta_i+u_{ie}$中，$a_e\ge 0$使$\theta_i$越大对应MAE越低，它度量的是剥离任务难度与区分度之后、一个模型在全部端点上共享的系统性优势。原文对$\theta$的先验设为近似单位方差，把能力值的尺度固定下来，使模型之间的能力差可以按统一单位比较。

观测只有每个设置在每个端点上的MAE，也就是一张48行17列的误差矩阵，以及同一批测试化合物给出的模型间误差协方差；**每个设置只对应一个能力参数，与端点无关**，记作$\theta_i$。

把端点$e$上全部模型的MAE写成一个多元正态联合观测，**每个端点只贡献一个似然因子，因此不存在成对伪似然的方差膨胀**；NUTS采样得到$\theta_i$与其他参数的联合后验，排名用后验均值，每次采样内排序还能给出名次的后验分布。

**能力参数的零点与尺度无法仅凭观测确定**。平移会被$\mu_e$吸收，缩放与符号翻转会被$a_e$吸收，因此模型给$\theta$加先验约束：

$$
\theta\sim\mathcal N(0,P),\qquad P=I_M-\dfrac{1}{M}\boldsymbol1\boldsymbol1^\top
$$

这等价于$\sum_i\theta_i=0$，**潜在能力是以全体模型平均为0的相对量，本身不带MAE量纲**。只有乘上$a_e$换算成$\Delta_{ije}=a_e(\theta_i-\theta_j)$，才回到可与实验噪声比较的误差差值。这里的$\Delta_{ije}$是总体能力差异带来的预期MAE差距，尚未计入具体任务上的特异性项$u_{ie}$；判断某个端点上的实际胜负还要把这一项加回来。表2里排名第一的1.57和末位的−2.69都是相对值，只能在这48个设置之间比较，换一批模型或端点就要重新估计。

除$\theta$外，**其余参数的先验也由数据尺度决定**。端点难度$\mu_e$以该端点观测MAE的均值$\bar y_e$为中心；区分度与特异性尺度写成$a_e=\sigma_a\tilde a_e$、$\omega_e=\sigma_\omega\tilde\omega_e$，其中$\tilde a_e$、$\tilde\omega_e$服从半正态先验。两个全局尺度$\sigma_a$、$\sigma_\omega$各自服从对数正态先验，先验中位数均为$\hat s/\sqrt2$。

$\hat s$是噪声校正后的端点间标准差中位数：先从端点样本方差里扣除测量噪声的贡献（$\bar v_e-\bar c_e$），得到散布的无偏估计，再取跨端点中位数。推导这个中位数时令$\sigma_a=\sigma_\omega$，使先验对能力与特异化不设偏好；**采样时两者是独立参数**。

例如某个溶解度端点的$\mu_e$较大，意味着大部分模型误差较高；$a_e$较大，则能力更强的模型通常能获得更明显的误差改善。即使两个模型的$\theta_i$不同，具体端点上的$u_{ie}$仍可能改变它们的胜负关系。

论文将每个性质变换到近似正态的尺度，通常是以10为底的对数尺度，随后计算MAE。**这里的MAE是对转换后的性质计算的绝对误差，不是对MAE再次取对数**。

### 同一批测试化合物如何帮助估计误差？

这一点是BLAM能够利用的另一项信息。假设两个模型都对同一批化合物进行预测，除了平均MAE，还可以获得每个化合物的绝对误差：

$$
A_{cie}=\left|\hat y_{cie}-y_{ce}^{\mathrm{exp}}\right|
$$

其中$c$为化合物索引。依据同一个测试集上的逐化合物误差，计算不同模型的MAE采样协方差矩阵$V_e$，并写成联合观测模型：

$$
\hat{\boldsymbol y}_e\sim\mathcal N_M\!\left(
\mu_e\boldsymbol1-a_e\boldsymbol\theta,\;
\omega_e^2I_M+V_e
\right)
$$

若两个模型在同一批困难分子上都会犯较大的错误，它们的MAE估计具有正相关性，比较误差差值时共同波动会部分抵消。论文附录B.4给出差值估计量的方差$\tau^2_{ije}=2\omega_e^2+v_{ie}+v_{je}-2c_{ije}$，其中$v_{ie}$、$v_{je}$是$V_e$的对角元，$c_{ije}$是两模型的采样协方差；正相关的$c_{ije}$使$-2c_{ije}$为负，差值方差随之减小。因此，**使用共享测试分子的逐样本预测结果，比只汇总MAE及标准差更有信息量**。

$V_e$从同一批测试化合物的逐样本误差估计得到：先算各模型绝对误差的样本协方差矩阵$S_e$，再除以端点化合物数$n_e$，即$V_e=S_e/n_e$。模型把这一估计值当作已知的观测噪声代入似然，未再传播它自身的不确定性，这是BLAM的一处近似处理。

另一处是端点之间的独立性。主模型的似然按端点分解，每个端点只贡献一个因子，暗含不同端点的误差互不相关；但同一批分子可能同时出现在多个端点的测试集里，作者在附录C.6为此计算了跨端点的化合物重叠与协方差。**正文结果未把跨端点相关显式纳入模型**，读者解读端点间排名时应对此保持谨慎。

BLAM的拆分使**综合排名与单任务比较可以放进同一个概率模型**：模型总体有多强、每项实验任务有多容易区分模型、某模型在特定任务上有多擅长。

### 从原始预测到排名的完整流程

```mermaid
graph TB
  subgraph S1["1.准备Benchmark数据"]
    direction LR
    A["17个ADMET端点<br/>统一测定与留出测试集"] --> B["35种冻结表征<br/>13种端到端模型"]
    B --> C["训练回归器与微调<br/>训练集内进行CV选择"]
  end
  subgraph S2["2.建立误差观测"]
    direction LR
    D["同一端点上逐化合物预测"] --> E["计算MAE与模型间协方差"]
    E --> F["BLAM贝叶斯层次模型<br/>NUTS后验采样"]
  end
  subgraph S3["3.解释与比较"]
    direction LR
    G["模型潜在能力与可信区间"] --> H["各任务专长与区分度"]
    H --> I["对ECFP的优势概率<br/>新任务胜出概率"]
  end
  S1 --> S2 --> S3
```

模型后验通过NumPyro实现的NUTS（No-U-Turn Sampler）采样：16条链，每条2000步预热、4000步正式采样，合计64000个预热后的样本。**预热步用于让采样器自动调整步长与质量矩阵，因此前2000步的样本带初始偏差、须全部丢弃**；并行16条链则是为了借助Gelman-Rubin的$\hat R$收敛诊断，**只有当链间与链内方差一致时后验才足够可靠**。

全部参数的$\hat R\le1.0012$，有效样本数至少6700（64000个预热后样本），原文据此判断采样成功。**这两个指标说明链已混合、样本量够用**，但并不等于后验已穷尽所有可能性。

## 结果指标的公式推导

### 新端点胜率是怎么算出来的？

上篇区分了两种概率：潜在能力更强的概率$P(\theta_i>\theta_{\mathrm{ECFP}})$比较已有任务下的总体能力，未来新端点的胜出概率$P(i\succ\mathrm{ECFP}\mid\mathrm{new\ endpoint})$还额外纳入新任务的区分度与特异性。后者对未知端点，先从后验分布采样该任务的区分度$a_{\mathrm{new}}$和特异性尺度$\omega_{\mathrm{new}}$，再计算：

$$
P(i\succ j\mid\mathrm{new})=
\Phi\!\left(\dfrac{a_{\mathrm{new}}(\theta_i-\theta_j)}{\sqrt2\,\omega_{\mathrm{new}}}\right)
$$

其中$\Phi$是标准正态累积分布函数。分母$\sqrt2\,\omega_{\mathrm{new}}$来自两模型特异性之差的波动：两个独立的$u_{ie}$、$u_{je}$相减，方差相加得$2\omega_e^2$，标准差即$\sqrt2\,\omega_e$。新端点改用采样得到的$a_{\mathrm{new}}$与$\omega_{\mathrm{new}}$。即便总体能力差异较为确定，新任务上的特异性偏差仍可能改变两个模型的实际排名。

### 端点区分度如何换算成MAE差距？

模型对各端点估计的区分度$a_e$越大，总体能力差异越容易体现为MAE差值。把模型间的潜在能力差异换算成特定端点上的预期MAE差距：

$$
\Delta_{ije}=a_e\delta_{ij},\qquad \delta_{ij}=\theta_i-\theta_{\mathrm{ECFP}}
$$

$\Delta_{ije}$与MAE同量纲，可直接与该端点实验测定的噪声标准差$\sigma_e$比较。论文另设实际等效阈值$\delta_e$，建议取$\delta_e>\sigma_e$；当$\left|\Delta_{ije}\right|<\delta_e$时，两个表征在该端点上的差别**落在实际等效区间内**。这里取绝对值，因为能力差有正负，比较的是误差差距的大小而非方向；原文写作$\Delta_{ije}<\delta_e$，按差距的绝对值理解才符合“等效”的含义。相比只看后验区间宽度，这个判据有明确的物理量纲，是判断一项改善是否具有实际意义的关键。

## 附录：原文其余数据表

原文没有单独编号的Figure，以下保留附录中的主要原始表格；正文已经展示Table 1、Table 2和Table 7，Table 6各端点胜率及其解读放在[上篇：分子表征该如何公平比较？](2026-11-12-blam-molecular-representations.md)。图片均从对应PDF页面裁切，保持论文原编号。

![table3](blam_tables/table3.png)

**表3**：RDKit三维描述符的912个特征组成。包括形状、PBF、WHIM、GETAWAY、三维自相关、径向分布函数和MORSE描述符。

![table4](blam_tables/table4.png)

**表4**：17个端点的拟合参数。依次列出任务难度$\mu_e$、区分度$a_e$、特异性尺度$\omega_e$和测试分子数；括号中为各参数后验样本的标准差，反映该端点参数估计的不确定性，$\mu_e$与$\omega_e$以$\log_{10}$MAE为单位，$a_e$无量纲。

![table5](blam_tables/table5.png)

**表5**：MCMC收敛诊断。展示不同参数组的$\hat R$及有效样本数，用于检查后验采样的稳定性。

## 软件使用：输入什么，得到什么？

BLAM与本次Benchmark的代码均已公开，分两个仓库维护：

- **完整Benchmark流程**：`ml-embedding-benchmark`负责准备OpenADMET的ExpansionRx、Polaris、PXR数据，训练冻结embedding上的回归器（RF、kNN、Ridge、TabICL、TabPFN）并跑端到端微调，最终输出每个模型在每个化合物上的预测值与测试集MAE。
- **独立的BLAM统计分析工具**：`blam-analysis`基于NumPyro实现NUTS后验采样，从各模型的MAE与逐化合物误差协方差出发，估计潜在能力$\theta_i$、任务难度$\mu_e$、区分度$a_e$、特异性尺度$\omega_e$，并给出对ECFP的优势概率与新端点胜率。

跑通BLAM本身只需准备一份每个模型×每个化合物的预测表，以及统一的共享测试集划分；关键在于**保留每个模型在每个化合物上的预测结果**，才能据此计算模型间的误差协方差。BLAM的排名与胜率依赖所选的任务集合与测试集，换用不同的端点或实验方案时需重新运行，不能直接套用本文的具体数值。
