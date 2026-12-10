---
title: "小分子性质预测，换表征还是换模型？附录：完整分数与稳健性检验"
date: "2026-12-01"
last_modified_at: 2026-12-10
tags: [molecular-machine-learning, molecular-representation, benchmark, tabular-foundation-model, cheminformatics]
description: "主文的补充材料：分析问题与工具的对照、完整的模型与表征分数表、与图模型基线的逐项比较、描述符消融、划分方差分解和低相似度分析。"
image: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/4K_1080P_compressed/082056DnchH.jpg"
thumbnail: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/4K_1080P_compressed/082056DnchH.jpg"
author: Xufan Gao
lang: zh-CN
---

# 小分子性质预测，换表征还是换模型？附录：完整分数与稳健性检验

## 本文信息

- **标题**：小分子基准测试中分子表征与模型的贡献：受控比较和外部评估
- **发表会议**：2026 7th International Conference on Computing and Informatics (ICCI)，已接收，当前版本为arXiv预印本
- **发表时间**：2026年11月24日
- **单位**：埃及开罗大学计算与人工智能学院；埃及未来大学计算机与信息技术学院；埃及班哈大学计算与人工智能学院
- **引用格式**：Talkhan, N. A. M. A., Abdelbaky, I., & Omara, F. A. (2026). Representation and Model Contributions on Small Molecular Benchmarks: Controlled Comparisons and External Evaluation. *2026 7th International Conference on Computing and Informatics (ICCI)*, Cairo, Egypt. To appear. https://arxiv.org/abs/2611.32568
- **代码与数据**：https://github.com/NoraRo/representation-vs-model

本附录补充[主文](2026-12-01-representation-model-benchmark.md)的完整分数、基线比较和稳健性检验。

## 各项统计检验的用途

**表I：各项分析回答的问题**。

| 分析问题 | 对应指标或检验 | 主文位置 |
| --- | --- | --- |
| 改变模型或表征分别改善多少？ | 表征效应$R$、模型效应$M$ | 研究设计 |
| 哪一项贡献更大？ | $R-M$ | 表II、外部数据 |
| 换模型的收益会随表征改变吗？ | 交互作用$I$ | 研究设计、任务依赖性与模型差异 |
| 两种更换顺序下，是否都是换表征的收益更大？ | $R-M>\left\lvert I\right\rvert$ | 研究设计 |
| 重采样测试骨架后，效应估计会波动多少？ | 配对骨架自助法与95%置信区间 | 统计检验 |
| 同时检验7个数据集后，差异是否仍显著？ | Holm校正 | 统计检验、表II |
| 更换骨架划分后，效应方向是否稳定？ | 10组有随机种子的骨架划分 | 数据集与划分、统计检验 |
| 更换数据来源后，结果是否还能保持？ | 外部测试 | 外部数据 |

以ClinTox上TabPFN从ECFP4出发的设计为例，$R-M=0.162$，95%置信区间为$\left[0.006, 0.364\right]$。区间已排除0，Holm校正后的$p$值没有低于0.05，因此表II将这组效应差记为不显著。

## 完整分数表

**表III：各模型与表征组合的公开划分结果**。回归任务报告均方根误差（RMSE，越低越好），分类任务报告受试者工作特征曲线下面积（AUC，越高越好）。粗体标出每列最优值。DGT已发表分数是4次运行的均值。

| 表征 | 模型 | ESOL | FreeSolv | Lipophilicity | BBBP | BACE | ClinTox | SIDER |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| RDKit 2D | RF | 0.766 | 2.256 | 0.747 | 0.750 | 0.818 | 0.890 | 0.689 |
| RDKit 2D | CatBoost | 0.739 | 2.032 | 0.698 | 0.730 | 0.818 | 0.914 | 0.685 |
| RDKit 2D | TabPFN | 0.733 | 1.767 | 0.646 | **0.766** | 0.848 | 0.937 | 0.689 |
| RDKit 2D | TabFM | 0.715 | **1.739** | 0.647 | 0.757 | 0.847 | 0.947 | 0.695 |
| RDKit 2D | TabFM+ | **0.711** | 1.816 | **0.641** | 0.752 | 0.852 | **0.948** | **0.699** |
| ECFP4 | RF | 1.450 | 3.587 | 0.851 | 0.705 | **0.885** | 0.798 | 0.668 |
| ECFP4 | CatBoost | 1.408 | 3.175 | 0.826 | 0.692 | 0.819 | 0.788 | 0.635 |
| ECFP4 | TabPFN | 1.373 | 3.060 | 0.903 | 0.711 | 0.874 | 0.728 | 0.650 |
| MACCS | RF | 1.185 | 2.146 | 0.857 | 0.733 | 0.862 | 0.902 | 0.680 |
| MACCS | CatBoost | 1.178 | 1.951 | 0.856 | 0.717 | 0.866 | 0.926 | 0.669 |
| MACCS | TabPFN | 1.143 | 2.009 | 0.831 | 0.736 | 0.854 | 0.902 | 0.661 |
| MACCS | TabFM | 1.131 | 1.935 | 0.847 | 0.755 | 0.865 | 0.914 | 0.681 |
| Molecular graph | Chemprop | 0.851 | 2.450 | 0.676 | 0.729 | 0.763 | 0.875 | 0.615 |
| Molecular graph | Chemprop refit | 0.839 | 2.587 | 0.659 | 0.723 | 0.806 | 0.894 | 0.639 |
| Graph + RDKit | Chemprop + RDKit | 0.828 | 2.534 | 0.727 | 0.746 | 0.822 | 0.904 | 0.641 |
| Molecular graph | DGT seed 0 | 0.931 | 2.666 | 0.669 | 0.704 | 0.847 | 0.832 | 0.627 |
| Molecular graph | DGT已发表 | 0.925 | 1.968 | 0.668 | 0.737 | 0.849 | 0.896 | 0.650 |

- 三个回归任务的最低RMSE均来自RDKit描述符。只比较FreeSolv上的同一个模型时，**RF和CatBoost配MACCS的RMSE更低**。在FreeSolv上固定RF、CatBoost或TabPFN，把ECFP4换成MACCS就能让RMSE降低约1.05至1.44。
- **BACE是唯一由指纹组合取得最优分数的任务**。固定RF时，ECFP4的AUC也高于MACCS和RDKit描述符。

## 与图模型基线的比较

主文表IV给出了RF基线更换输入前后的三项回归分数。

分类任务里，**RF换表征让BBBP上的排名反转**，用ECFP4时低于DGT的已发表AUC，换成RDKit描述符后则更高。SIDER上，RF用两种表征都得分更高。BACE和ClinTox上，RF改用RDKit描述符后的分数仍然低于DGT。

### 复现的分数与逐分子检验

复现的DGT在ESOL、Lipophilicity和BACE上接近已发表分数，在FreeSolv、BBBP、ClinTox和SIDER上，**4个随机种子的表现都低于已发表结果**。以FreeSolv为例，种子0的RMSE为2.666，已发表的均值为1.968。接下来的配对检验以复现的逐分子预测为对象，表III中的已发表分数供数值对照。

在ESOL、FreeSolv、ClinTox和SIDER上，配RDKit描述符的TabFM与DGT的4次运行分别比较，**每次都是TabFM的分数显著更好**。BBBP上只有种子0和3符合这一结果。Lipophilicity和BACE的差异均未达到显著水平。

按已发表的DGT分数比较，TabFM配RDKit描述符在7个数据集中的6个得分更好。使用指纹时，表格基础模型在9项回归比较中的7项落后于本文复现的DGT（表S10，种子0）。

在Lipophilicity上，Chemprop相对RF配RDKit描述符的RMSE差值为−0.071，95%置信区间为$\left[-0.140, -0.002\right]$。Chemprop在10组附加划分中的RMSE均更低。表S9未将公开划分上的差异标为显著。

### 三种模型变体

表III列出了三种变体在公开划分上的分数。补充材料S6还比较了这些改动在不同划分上的表现。

- TabFM+使用TabFM的完整预设。与主实验中的TabFM相比，**各数据集上的差异均未达到显著水平**。
- Chemprop用训练集和验证集合并后的数据重新拟合。在7个数据集各10组附加划分的70次比较中，有50次得分改善。公开划分上，各数据集的差异均未达到显著水平。
- Chemprop也可以在图消息传递后将217个RDKit描述符拼接到图表示上。这项改动**提高了4个分类任务的AUC**。回归任务中，FreeSolv的RMSE从2.450升到2.534，Lipophilicity从0.676升到0.727。

## 描述符消融

消融实验从217个RDKit二维描述符中去掉MolLogP、MolMR和TPSA，剩下214个特征。MolLogP估计辛醇与水之间的分配系数对数。MolMR是摩尔折射率，与分子体积和可极化性有关。TPSA是拓扑极性表面积，反映分子的极性表面积。

去掉这三个描述符后，**溶解度和脂溶性仍能靠换表征获得更大的平均收益**。两项任务的5种主要设计仍都检出了显著差异，ESOL的$R-M$为0.270至0.547，Lipophilicity为0.082至0.159，均以RMSE下降衡量。逐条比较两种更换顺序时（$R-M>\left|I\right|$），ESOL和外部溶解度仍各有5/5项都由换表征获益更多，Lipophilicity只有3/5项，外部脂溶性只有1/5项。这三个描述符的选择对脂溶性结论的影响，主要体现在**两种更换顺序能否都保持表征占优**。

**去掉MolLogP不等于删掉了脂溶性相关信息**。作者用剩下的214个描述符重建MolLogP，在ESOL和Lipophilicity上的$R^2$都超过0.997，FreeSolv上也有0.912。

| 数据集 | MolLogP与实验标签的相关性平方 | 用剩余214个描述符重建MolLogP的$R^2$ |
| --- | ---: | ---: |
| ESOL | 0.685 | 0.998 |
| Lipophilicity | 0.173 | 0.997 |
| FreeSolv | 0.119 | 0.912 |

三个描述符与其他描述符之间**存在明显的信息冗余**，删掉少数与目标性质接近的特征，信息仍可能从别处补回。实验还把与ECFP4同为半径2的Morgan指纹折叠至512位。以该指纹为起点时，RDKit描述符在ESOL和Lipophilicity上仍比更换模型带来更大的改善。

## 更换起始模型与表征

表S4在5种主要设计之外补充了7种，起始模型也可以是CatBoost或TabPFN，表征还能从ECFP4换成MACCS。表S2与表S4合计12种设计，在同一组7个数据集上的结果如下。

| 任务类型 | 比较项数 | 表征效应显著更大 | 模型效应显著更大 |
| --- | ---: | ---: | ---: |
| 回归 | 36 | 23 | 0 |
| 分类 | 48 | 2 | 0 |

> 这84项比较复用了模型预测，覆盖同一组7个数据集。**表征效应显著更大的情况主要出现在回归任务中**。

新检出的分类结果出现在ClinTox，起点为CatBoost配ECFP4，终点为TabPFN配RDKit描述符。**仅把起始模型换回RF**，效应差便达不到显著水平。

5种主要设计中，分类任务唯一达到显著的结果是SIDER。以RF配ECFP4为起点、CatBoost配RDKit描述符为终点，表征效应比模型效应大0.054 AUC，95%置信区间为$\left[0.016, 0.092\right]$（表S2）。

## 模型排名与起始指纹的补充比较

在Lipophilicity公开划分上，从RF配MACCS到TabFM配RDKit描述符的设计也检出了交互作用。换模型在RDKit描述符上的收益比在MACCS上多0.090 RMSE，95%置信区间为$\left[0.038, 0.141\right]$。外部脂溶性数据上，把RF换成TabFM、TabPFN或CatBoost，交互作用的点估计也为正。

从RF配ECFP4到TabPFN配RDKit描述符的设计中，表征效应与模型效应之差为0.157，交互作用为0.153。先换表征的路径上，**换表征只比换模型多降低0.004的RMSE**。这个例子补充了正文的排名比较，平均收益和某一条路径上的收益差可以相去甚远。

FreeSolv从ECFP4出发时，两组设计的表征效应估计值都比模型效应大。以TabPFN为比较模型的一组达到显著水平，$R-M=0.804$，95%置信区间为$\left[0.295, 1.309\right]$。从MACCS出发的3组设计均未检出显著差异。以TabFM为比较模型时，公开测试集仅有65个分子，$R-M=-0.321$的95%置信区间为$\left[-0.815, 0.108\right]$，涵盖两种效应各自占优的情况（表S2）。

## 方差分解的细节：FreeSolv为什么反常

以BBBP为例，**表II中的5组因子设计都没有检出显著的效应差**。表II逐组比较公开测试集上的$R-M$。图S1则用多个模型和表征在10组划分上的分数，估计各因素能解释多少变异。仅纳入MACCS和RDKit描述符时，表征解释的份额显著大于模型。

方差分析把每组骨架划分当作一个区组。RF、CatBoost和TabPFN在每种表征及每组划分上各有一个测试分数。以$m$表示模型，$r$表示表征，$s$表示划分，分数可以写为

$$
Y_{mrs}=\mu+A_r+B_m+C_{mr}+D_s+\varepsilon_{mrs}
$$

其中$A_r$与$B_m$是表征和模型的主效应，$C_{mr}$是两者的交互，$D_s$是划分的整体效应。每组划分给每个组合只提供一个分数，划分对具体组合的额外影响留在残差里。

$$
\varepsilon_{mrs}=Y_{mrs}-\overline{Y}_{mr\cdot}-\overline{Y}_{\cdot\cdot s}+\mu
$$

从实际分数中减去按组合均值和划分整体效应得到的预期分数，剩下的就是**这个组合在该划分上的额外波动**。

各项平方和由对应的组均值算出，图里的占比是

$$
\mathrm{share}_{\mathrm{within}}=\dfrac{SS_{\mathrm{term}}}{SS_{\mathrm{total}}-SS_{\mathrm{split}}}
$$

分母从总平方和中扣除了划分项。图右侧的百分比用$SS_{\mathrm{split}}/SS_{\mathrm{total}}$计算。研究以整组划分为单位做2000次重采样，用同一批抽样结果估计各项占比及表征与模型占比之差的95%置信区间。

**FreeSolv在10组骨架划分上的平均RMSE**。数值越低越好。[各组合的均值](https://github.com/NoraRo/representation-vs-model/blob/main/results/stats/variance_marginals.csv)

| 模型 | ECFP4 | MACCS | RDKit 2D |
| --- | ---: | ---: | ---: |
| RF | 3.600 | 2.029 | 2.338 |
| CatBoost | 2.985 | 1.929 | 1.908 |
| TabPFN | 3.638 | 1.765 | 1.585 |
| 平均 | 3.408 | 1.907 | 1.943 |

固定模型看表的每一行，从MACCS换到RDKit描述符，RF的RMSE升高，TabPFN的RMSE降低。把三个模型平均之后，**两种表征的平均RMSE只差0.036**，所以图S1右侧分给表征主效应的变异很少。对单个模型而言，输入依旧可能改变误差。公开划分也出现了这种方向相反的变化，RF、CatBoost和TabPFN的RMSE分别升高0.110、升高0.081和降低0.243，表外的TabFM降低0.196。

加入ECFP4后，三个模型的RMSE都比它们用另外两种表征时高，于是**跨模型平均后依然保留了分数差**。FreeSolv划分内变异的68.6%由表征解释，模型解释4.0%，残差占22.2%。若第三种表征改用Morgan512，表征解释的份额也会超过模型。BACE同一面板上的残差占80.3%，说明扣掉划分的整体影响后，分数波动仍主要出现在特定组合与特定划分的搭配中。

## 低相似度分子

对公开划分中的每个测试分子，研究用ECFP4 Tanimoto相似度在训练集和验证集中找最相似的分子，再按最高相似度将测试集分成两半。下表汇总表S7中满足$R-M>\left|I\right|$的设计数。

| 回归任务 | 高相似度组 | 低相似度组 |
| --- | ---: | ---: |
| ESOL | 5/5 | 5/5 |
| FreeSolv | 2/5 | 2/5 |
| Lipophilicity | 1/5 | 5/5 |
| 合计 | 8/15 | 12/15 |

低相似度组增加的4项全部来自Lipophilicity。以先换表征再换模型的TabFM设计为例，高相似度组换表征比换模型少降0.082的RMSE，低相似度组则多降0.079。表S7中，**这条路径上的排序反转主要来自换模型的收益变小**，换表征的收益只增加了0.035。直接检验两组的$R-M$差异时只有2/15项显著，尚难判断表征优势是否普遍随相似度下降而增大。

## 复现说明

表S11统计拟合和预测耗时。在Lipophilicity上，固定使用RDKit描述符，TabFM在A100 GPU上的拟合和预测合计约31.8秒，GPU峰值显存为17.1 GB。RF在CPU上的拟合和预测合计约17.0秒。比较从分子结构到预测结果的总耗时，还需计入描述符生成时间。

仓库提供数据准备、模型训练和统计分析脚本。**保存的逐分子预测和数据划分可直接用于复核统计结果**。

- 数据准备使用Python 3.13及`requirements.txt`指定的依赖。运行`src/download_data.py`下载7个数据集并校验SHA256，再运行`src/prepare.py`生成分子表征和11组划分。`manifest.json`记录了数据哈希、RDKit版本和划分规模，可用来核对数据版本。
- `src/train_tabular.py`运行RF、CatBoost、TabPFN和TabFM，其中RF用scikit-learn实现。TabFM和TabPFN在各自默认设置的基础上使用8个集成成员，**模型权重需按README单独下载**。`src/train_chemprop.py`运行Chemprop及其描述符扩展版本。
- `src/stats.py`计算主要效应及其显著性，`src/extra_squares.py`计算额外设计的效应，`src/variance_decomp.py`计算方差分解。
- `src/similarity_check.py`比较高、低相似度的分子，`src/dgt_seed_tests.py`检验不同DGT随机种子下的结果。`src/external_test.py`处理AqSolDBc和T-data的筛选、预测与统计。
