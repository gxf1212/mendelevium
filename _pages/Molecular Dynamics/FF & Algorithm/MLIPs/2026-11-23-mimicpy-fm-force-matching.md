---
title: "MiMiCPy-FM——利用QM/MM轨迹自动拟合适用于长时间MD的分子力场"
date: "2026-11-23"
last_modified_at: "2026-11-30"
tags: [qm-mm, force-matching, force-field, molecular-dynamics, d-resp, gromacs]
description: "介绍MiMiCPy-FM如何结合D-RESP电荷拟合与力匹配，将MiMiC QM/MM参考轨迹转化为体系专用经典力场，并分析丙酮和IDH1的验证结果。"
image: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/Wallpaper_compressed/dog-188273_1920.jpg"
thumbnail: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/Wallpaper_compressed/dog-188273_1920.jpg"
author: Xufan Gao
lang: zh-CN
---

# MiMiCPy-FM——利用QM/MM轨迹自动拟合适用于长时间MD的分子力场

## 本文信息

- **标题**：MiMiCPy-FM：一种用于延长MiMiC QM/MM分子动力学模拟时间尺度的易用力匹配工具
- **发表期刊**：Journal of Chemical Information and Modeling
- **发表时间**：2026年2月20日
- **DOI**：https://doi.org/10.1021/acs.jcim.5c03185
- **单位**：德国于利希研究中心、亚琛工业大学，意大利博洛尼亚大学与CINECA，瑞典皇家理工学院，美国橡树岭国家实验室
- **引用格式**：Shivakumar, S., Frumenzio, G., Musiani, F., Affinito, F., Ippoliti, E., Raghavan, B., Rossetti, G., Mandelli, D., & Carloni, P. (2026). MiMiCPy-FM: A User-Friendly Force Matching Tool for Extending the Time Scale of QM/MM MD MiMiC Simulations. *Journal of Chemical Information and Modeling*, *66*(5), 2458–2465. https://doi.org/10.1021/acs.jcim.5c03185
- **代码与数据**：
  - MiMiCPy源代码：https://gitlab.com/mimic-project/mimicpy
  - MiMiCPy安装指南：https://mimic-project.org/en/latest/installation/mimicpy.html
  - MiMiCPy-FM使用手册：https://mimic-project.org/en/latest/mimicpy/force_matching.html
  - MiMiC项目主页及教程：https://mimic-project.org/en/latest/
  - 论文示例数据和脚本（Zenodo）：https://doi.org/10.5281/zenodo.17975944

![MiMiCPy-FM图形摘要](mimicpy_fm_figs/abs.png)

## 摘要

> 力匹配（Force Matching，FM）算法能够从量子力学/分子力学（QM/MM）分子动力学参考数据中建立力场，将模拟扩展至更长的时间尺度。本文介绍**MiMiCPy-FM**：一个面向生物分子力场自动参数化的广义QM/MM力匹配工具。它利用可扩展的MiMiC QM/MM模拟产生参考数据，拟合原子电荷及成键相互作用参数，并集成于MiMiCPy框架，支持命令行和Python接口。工具能够处理**有或没有跨QM/MM共价边界**的体系，输出可直接用于GROMACS的拓扑文件。作者通过一个含$\ce{Mg^{2+}}$的复杂酶体系展示了从QM/MM采样到长时间经典MD的衔接。

### 核心结论

1. **用QM/MM轨迹生成体系专用力场**：通过D-RESP拟合静电参数、匹配剩余成键力，**把量子参考信息转移到经典力场**。
2. **从参数拟合直接衔接GROMACS**：MiMiCPy-FM自动管理参考数据、力场拓扑、非键力重算及优化结果，**兼容命令行与Python工作流**。
3. **验证显示收益与局限并存**：丙酮的内部构型分布得到改善，**水合结构却未必更准确**；IDH1的三条1 μs经典MD保持了总体结构与金属配位框架。
4. **可靠性依赖参考构象覆盖**：拟合结果适合延长已有化学状态附近的经典采样，**有限的QM/MM构象与较大的力残差决定其适用范围**。

## 背景

QM/MM方法同时描述反应中心的电子结构和周围蛋白、溶剂的分子力学环境，适合研究金属酶、质子转移及化学反应。但与经典MD相比，**QM/MM MD的单步开销大得多**，往往难以充分采样蛋白构象变化和较慢的溶剂重排。

另一边，传统固定电荷力场虽然适合微秒级甚至更长的模拟，参数却通常来自一般性的量子化学计算与经验拟合。局部的极化环境、特殊配位结构以及某些非标准残基，**可能与通用参数的训练条件存在差异**。

力匹配把势能函数的构建转成一个统计回归问题：以QM/MM轨迹算出的原子受力为参考，调整经典力场参数，使经典力场在相同构型上给出接近的受力。拟合目标只有受力，没有能量项。分子轨迹由受力推进，只要相关构象区域内的受力与QM/MM一致，**经典MD就能重现相应动力学**。

2007年的广义QM/MM力匹配工作和2014年Doemer等人的实现，已将这一方法用于生物分子。MiMiCPy-FM的重点是**把现有方法落实为可重复、自动化的软件工作流**，并利用MiMiC的高并行度获取参考数据。

## 研究内容

### 1. 工作流：从QM/MM数据到经典力场

MiMiCPy-FM针对已有GROMACS拓扑的体系工作。先用**MiMiC**（CPMD+GROMACS）运行QM/MM MD，在CPMD输入中启用`FORCE_MATCHING`，记录QM原子受力及其电荷密度在邻近MM原子处产生的静电势和电场；再交给MiMiCPy拟合电荷、重算非键力、优化成键参数，写出新拓扑。这里的“FM”指参数拟合过程，**产物依旧是经典力场**。

![MiMiCPy-FM工作流程](mimicpy_fm_figs/fig1.png)

**图1：MiMiCPy-FM流程图**。参考QM/MM模拟输出`FMTRAJECTORY.json`，经`mimicpy fm`拟合后生成优化拓扑和诊断文件，再由GROMACS运行经典MD。整个流程包含以下主要环节：

- **参考构型采样**：收集一批带有QM/MM力、电势、电场和坐标的参考构型，**这些量共同定义拟合目标**。
- **静电拟合**：确定与这些构型相容的一组固定原子电荷，**电荷直接决定近邻原子的静电环境**。
- **非键力重算**：利用新电荷及原有范德华参数，在相同轨迹上计算经典非键力，**供后续从总力中扣除**。
- **成键力匹配**：以QM/MM总力扣除经典非键力后的剩余部分为目标，**拟合键、角和二面角参数**。
- **参数导出**：更新拓扑，**新参数可直接用于GROMACS**。

这种顺序的关键是**先解决静电，再拟合成键项**，避免让键长或力常数被迫补偿电荷模型带来的系统误差。

### 2. D-RESP：怎样将环境中的静电响应写入固定电荷

D-RESP（Dynamically Generated Restrained Electrostatic Potential）利用**多帧QM/MM轨迹中的静电势与电场**，在一组共享的固定电荷参数下寻找最佳近似。设待拟合QM原子电荷为$\mathbf q$，一个简化的目标函数可写为：

$$
\chi^2(\mathbf q)=\sum_{l,\beta}\left[w_V\left(V_{\beta l}^{\mathrm{QM}}-V_{\beta l}^{\mathrm{MM}}(\mathbf q)\right)^2+w_E\left\|\mathbf E_{\beta l}^{\mathrm{QM}}-\mathbf E_{\beta l}^{\mathrm{MM}}(\mathbf q)\right\|^2\right]+w_H\sum_\alpha\left(q_\alpha-q_\alpha^{\mathrm{ref}}\right)^2+w_Q\left(\sum_\alpha q_\alpha-Q_{\mathrm{QM}}\right)^2
$$

其中，$l$遍历参考帧，$\beta$遍历第$l$帧中QM区附近的短程MM原子位置。前两项把QM电荷密度在这些位置产生的静电势$V_{\beta l}^{\mathrm{QM}}$和电场$\mathbf E_{\beta l}^{\mathrm{QM}}$，与待拟合点电荷给出的$V_{\beta l}^{\mathrm{MM}}(\mathbf q)$、$\mathbf E_{\beta l}^{\mathrm{MM}}(\mathbf q)$比较。静电势约束QM区在周围留下的电势分布；电场是势的梯度，决定邻近MM原子受到的静电力。**两项一起让经典力场在QM区附近感受到的静电环境接近QM/MM**。

第三项把各原子电荷限制在参考电荷附近，**避免为压低势场残差而得到物理上不合理的电荷分配**；第四项约束QM区总电荷不变。$w_V$、$w_E$、$w_H$、$w_Q$给出四项的相对权重。实际实现还对化学等价原子施加一致性约束，并在总电荷不守恒时报错。

参考电荷可使用QM/MM计算提供的Hirshfeld电荷或原力场电荷，具体由输入设置决定。**得到的是对所采样环境有效的一组固定电荷**，经典MD运行时不会自动产生电子极化。

> 多帧拟合的价值在于吸收QM区与周围环境相互作用的平均效应，也决定了参数的使用范围。训练时没有覆盖的配位状态、质子化状态或化学变化，都需要重新评估。

如果QM/MM分区跨越共价键，边界附近还存在截断电荷的问题。工具先完成拟合，再**恢复指定边界邻近原子的原力场电荷，并将差额分配到QM区其他原子**，确保总电荷一致。

### 3. 成键力匹配：为什么要先减去非键力

QM/MM计算得到的QM原子总力包含局部键合、静电、范德华以及环境相互作用。经典力场通常将其拆成成键项与非键项，作者采用：

$$
\mathbf F_{\alpha l}^{\mathrm{target,bond}}=\mathbf F_{\alpha l}^{\mathrm{QM/MM}}-\mathbf F_{\alpha l}^{\mathrm{MM,nb}}(\mathbf q)
$$

然后以传统力场的键、角及二面角力$\mathbf F^{\mathrm{MM,bond}}(\boldsymbol\tau)$近似这一剩余受力：

$$
\mathcal L(\boldsymbol\tau)=\sum_{l,\alpha}\left\|\mathbf F_{\alpha l}^{\mathrm{target,bond}}-\mathbf F_{\alpha l}^{\mathrm{MM,bond}}(\boldsymbol\tau)\right\|^2
$$

这里$\boldsymbol\tau$代表待优化参数，包括平衡键长、键力常数、平衡键角、角力常数和二面角势参数。非键力由GROMACS在**相同参考构型上重新计算**：软件暂时将相关成键力常数设为零，保留拟合电荷及原有范德华参数，得到适用于扣除的非键受力。

作者提供两种优化策略：

- **分层优化**（Hierarchical）：先拟合键，再拟合角，最后拟合二面角。默认使用这一方式，**符合不同成键项的能量尺度差异**。
- **同时优化**（Simultaneous）：所有选定参数一起拟合，**适合有充分参考数据且各参数耦合较强的情况**。

程序采用SciPy最小二乘优化，并可使用L2正则化控制过拟合。对于短QM/MM轨迹，**二面角通常最缺乏充分采样**，作者建议必要时保留原始二面角参数，以免在参考轨迹未覆盖的构象上产生不稳定势能。

> 力场能够拟合训练轨迹中的受力，并不保证远离训练构象后的势能面仍然正确。参数拟合后还需要用独立的长时间MD检查构象稳定性与统计分布。

### 4. 软件实现：输入、约束和计算效率

工具在MiMiC侧新增参考数据记录模块，在MiMiCPy侧实现数据管理、参数优化和拓扑写回。参考数据支持JSON和HDF5两种格式：JSON便于检查内容，**HDF5读取大量构型更快**，反复测试权重时可省去解析大JSON文件的时间。可分别设置拟合哪些键长、键角与二面角力常数，排除某些含氢键合项，固定指定原子电荷，并按分子局部/全局索引声明化学等价原子。

程序支持对$w_V$、$w_E$和$w_H$做网格搜索，并可将电荷拟合结果输出为CSV。QM原子的成键力通过解析式实现，并与GROMACS直接给出的力进行对照验证。**这一实现适合对已有经典力场做有控制的局部改造**，不要求从零构造全部相互作用项。

### 5. 验证一：水溶液中的丙酮

第一个体系是一分子丙酮（QM区）与显式水（MM区）。先进行24 ps、300 K的QM/MM生产模拟，共提取2000帧，其中后1000帧用于参数拟合。随后用新力场与原GAFF参数分别进行经典MD，**与QM/MM参考构型分布比较**。

D-RESP拟合的归一化残差为$\sigma_V=0.11$、$\sigma_E=0.34$，总受力残差$\sigma_F=0.65$。SI Table S1显示，主要变化发生在电荷参数上，丙酮羰基氧的电荷由GAFF的$-0.5864\,e$变为$-0.7797\,e$，**表现出环境极化对有效静电参数的影响**。

<img src="mimicpy_fm_figs/fig_s2.png" alt="丙酮的键长分布对比" style="zoom:67%;" />

**图S2：丙酮键长分布**。蓝色为QM/MM，绿色为力匹配力场MD，红色为原GAFF MD；竖线表示对应平均值。尤其在羰基C=O键上，力匹配参数更接近QM/MM参考分布，其他键的改进程度则有所不同。

<img src="mimicpy_fm_figs/fig_s3.png" alt="丙酮的键角分布对比" style="zoom:67%;" />

**图S3：丙酮键角分布**。蓝色为QM/MM，红色为原GAFF MD，绿色为力匹配力场MD，虚线标出各自平均值。三种方法整体给出了相近的主要构型，但部分角度分布的宽度与峰位依然存在差异。力匹配可以优化平均受力，却未必让所有涨落同时变得更准确。

<img src="mimicpy_fm_figs/fig_s5.png" alt="丙酮的溶剂化径向分布函数" style="zoom:50%;" />

**图S5：丙酮羰基氧与水分子的径向分布函数**。（A）为丙酮氧—水氢，（B）为丙酮氧—水氧；蓝色为QM/MM，红色为原GAFF MD，绿色为FM力场MD。FM力场MD的第一水合峰与QM/MM存在可见差异，尤其是羰基氧—水氧的峰形与峰后区域。

**内部结构拟合更好，溶剂化结构则未必同步改善**。更负的羰基氧电荷改变了它与周围水分子的相互作用，固定TIP3P水模型及未重新拟合的范德华参数也限制了描述的自由度。

### 6. 应用二：含金属中心的R132H IDH1

人异柠檬酸脱氢酶1（IDH1）的R132H突变体能够将$\alpha$-酮戊二酸（$\alpha$KG）转化为2-羟基戊二酸，是与胶质瘤相关的重要研究对象。作者沿用此前的QM/MM模拟数据，**针对活性位点建立局部专用力场**。

<img src="mimicpy_fm_figs/fig2.png" alt="IDH1活性位点与金属配位环境" style="zoom:50%;" />

**图2：R132H IDH1活性中心**。绿色球为$\ce{Mg^{2+}}$，红色小球W1至W4为配位水，其余原子按元素着色（碳灰、氧红、氮蓝），紫色虚线标出金属配位。图中显示$\ce{Mg^{2+}}$、$\alpha$KG、NADPH及其周围残基，配位几何由金属与多个羧酸氧、溶剂分子的相互作用共同决定。

此前工作中的参考QM/MM模拟为20 ps，本研究从轨迹中提取1053个构型进行拟合。QM区包含$\alpha$KG、金属配位环境、部分NADPH和邻近残基；但**拟合阶段保留水分子的TIP3P参数，以维持全体系溶剂模型的一致性**。优化采用分层策略，并保持原有二面角参数。

拟合残差整体高于丙酮，受力一项尤其突出（数值见第7节汇总），现有经典项**难以逐帧重现QM/MM受力**。

之后以QM/MM末帧为起点，用FM力场在GROMACS中进行了三条不同初速度的1 μs经典MD，共3 μs采样。

![R132H IDH1微秒级模拟及金属配位变化](mimicpy_fm_figs/fig3.png)

**图3：R132H IDH1的三条微秒级经典MD**。（A）为三条重复的RMSD与逐残基T-PAD，红色是Chain A、青色是Chain B；（B）为三条轨迹末帧叠合，橙色与蓝色分别代表两个亚基；（C）为三个重复的活性位点配位。主要结果如下：

- 图3a：蛋白RMSD与逐残基PAD显示，**大部分残基围绕主要构象涨落**，未检出明显的局部主链构象转变；这一局部结果与整体RMSD、金属配位分析互为补充，T-PAD本身不描述结构域间的相对运动，也不能代替完整的Ramachandran图分析。
- 图3b：三条重复末帧的蛋白整体结构相近，**支持力场用于该体系的长时间结构采样**。
- 图3c：$\ce{Mg^{2+}}$**总体维持八面体式配位框架**，但各重复的配位水数目及$\alpha$KG配位方式有所变化。

> T-PAD用方向统计刻画残基柔性与主链构象变化，适用于NMR结构集合或MD轨迹。$\Phi$、$\psi$是周期量，$-180^\circ$与$+180^\circ$其实相邻，直接求均值和方差会在交界处出错；方向统计把角度当单位向量处理。方法跟踪$\omega=\Phi+\psi$的角度散布（PAD$\omega$），把$\omega$约束在$0^\circ$到$180^\circ$的窄区间，便于跨残基和跨蛋白比较。PAD$\omega$只反映总体散布，不保留时间顺序；同一组角度换一种排列就能得到相同散布、却是不同的运动过程，因此还要结合角度转变指数ATI$\omega$（比较不同时间窗口的散布）合成PAI$\omega$。分布沿单一方向记为涨落（F），**分布在两个分离方向则记为构象转变**，按PAI$\omega$分成长转变（30°–60°）与短转变（60°–90°）；这些角度是统计分类区间，不是残基实际转过的角度。图3a按残基编号给出三条重复的PAD$\omega$值，**图上只有散布值，不直接标出F/T/t分类**。

具体而言，$\ce{Mg^{2+}}$始终与Asp252和Asp275′的羧酸氧保持配位。三条重复分别出现1、2、3个配位水；$\alpha$KG在前两条重复中呈双齿配位，在第三条中呈单齿配位。**长时间经典MD由此给出QM/MM短轨迹之外的局部构象调整**。

<img src="mimicpy_fm_figs/fig_s6.png" alt="IDH1活性位点构象与参考QM/MM结构叠合" style="zoom:50%;" />

**图S6：三条重复末帧活性位点与参考QM/MM结构叠合**。红色表示先前QM/MM的参考构型，蓝色系表示三次FM力场经典MD的末帧；整体局部框架保留，配位附近原子发生一定调整。

> 从QM/MM短轨迹导出的参数能够驱动微秒级经典MD，并在该体系内维持蛋白整体结构和主要金属配位框架。

### 7. 如何评价力匹配的准确性与适用范围

三类归一化残差$\sigma_V$、$\sigma_E$、$\sigma_F$分别评价静电势、电场和受力的拟合质量，描述的都是**参考构型上的拟合效果**。

| 比较对象 | 丙酮 | R132H IDH1 | 阅读重点 |
| --- | ---: | ---: | --- |
| QM/MM参考模拟 | 24 ps | 20 ps（既有工作） | 参考轨迹远短于后续MD |
| 用于拟合的构型 | 后1000帧 | 1053帧 | 拟合依赖有限构象样本 |
| $\sigma_V$ | 0.11 | 0.98 | 电势残差在复杂体系中变大 |
| $\sigma_E$ | 0.34 | 0.99 | 电场残差同步上升 |
| $\sigma_F$ | 0.65 | 33.0 | IDH1逐帧受力偏差大 |
| 后续经典MD | 3条500 ns（SI） | 3条1 μs | 测试长期稳定性和结构分布 |

长轨迹稳定与逐帧受力匹配回答不同问题：前者看参数能否支撑长时间采样，后者看参考构型上的拟合精度。这些检验只覆盖典型构象与局部结构；FM力场的参数和相互作用形式固定，**适用范围限于给定化学状态附近的经典采样**，键断裂、成键、质子转移及电子态变化仍需采用QM/MM或其他适用模型。

## 关键结论与批判性总结

### 潜在影响

- **把高成本QM/MM参考数据用于更长时间的MD**：对于非标准配体、特殊催化环境和金属酶，**局部体系专用参数有望比通用力场描述得更准确**。
- **提高复杂参数化流程的可复现性**：参考数据、拟合电荷、非键力分离和拓扑导出由统一程序管理，**便于逐阶段检查**。
- **适合与增强采样协作**：作者提出可先在低成本势能面生成更广泛的构象，再对这些构型进行QM/MM单点评估，以**改善拟合数据的覆盖**。

### 局限性

- **有限参考轨迹限制迁移范围**：短QM/MM轨迹对慢二面角跃迁、稀有配位状态及溶剂重排的覆盖有限，**专用参数依赖具体训练环境**。
- **固定电荷与传统函数形式仍有表达能力上限**：复杂金属配位中的极化及化学状态变化**无法由一次性电荷拟合完整表达**。
- **缺乏独立留出与热力学检验**：残差来自参与拟合的参考构型，**文中未报告留出QM/MM构型上的受力预测误差**，也未给出反应动力学或自由能验证；微秒级结构稳定不能替代这些证据。

### 未来方向

- **丰富参考数据**：结合多构象QM/MM单点计算、增强采样与留出构型验证，**观察参数能否迁移到未参与拟合的配位状态**。
- **检验金属配位热力学**：对于金属相关应用，可进一步比较不同配位模式的自由能与实验结构数据，**而不只检查几何保持**。
- **控制参数自由度**：优先拟合有充分参考信息支持的静电及局部成键参数，按需要保留二面角和水模型，**减少过拟合**。

> MiMiCPy-FM的主要贡献在于一条可实际运行的“QM/MM采样→参数拟合→经典MD”流程。其实不算改进模拟，也就是一种做力场的方法，总比用单帧构象去拟合好点。但实际上要和QM对上还是差得远，主要是还在经典力场的框架下。所以这样效果不好也值得发表，也是科学研究的初心，也是给我信心的。

## 软件使用

### 安装与依赖

MiMiCPy可直接通过PyPI安装，FM模块还要求GROMACS、`h5py`和`MDAnalysis`。根据目前PyPI包信息，发布版本的Python约束为`>=3.5,<3.12`，**建议在独立环境中安装**，并使用官方教程核对MiMiC、CPMD与GROMACS的编译和运行要求。

```bash
# 安装MiMiCPy并确认命令可用
python -m pip install mimicpy
mimicpy --help
```

如果已经有包含必要输出信息的MiMiC QM/MM轨迹，可按照手册准备`FMTRAJECTORY.json`、GROMACS轨迹和拓扑等文件。原始QM/MM模拟需要在CPMD输入中启用`FORCE_MATCHING`以记录拟合所需的参考量。

### 拟合参数与运行命令

SI给出了如下形式的最小参数输入（这里采用其参考权重与分层优化方案，并以中性丙酮示例填写总电荷0；**实际使用时需要根据体系修改轨迹范围、总电荷及QM区定义**）：

```text
stride: [50, 1103, 1]
wv: 1
we: 0.1
wh: 100
wq: 100000
eq_atoms: use_atomtypes
qm_total_charge: 0
reference_charges: ff_charges
optimize_dihedral_force: False
optimization_method: hierarchical
```

运行时通过一条命令传入参考数据和GROMACS文件：

```bash
# 依据实际文件名及GROMACS可执行程序调整参数
mimicpy fm -top system.top -fmdata FMTRAJECTORY.h5 \
  -fi fm_input.dat -trr trajectory.trr -ndx index.ndx \
  -coords system.gro -sele qm_selection.dat -mdp mimic.mdp \
  -gmx gmx_mpi -n_processes 12
```

其中`-fmdata`接收JSON或HDF5数据；`-fi`指定拟合选项；`-sele`标记QM原子；`-trr`与`-mdp`用于GROMACS非键力rerun；`-n_processes`控制参数拟合的并行进程数。**手册还提供仅运行D-RESP、仅运行成键参数优化及D-RESP权重网格搜索的选项**。

### 输出与复用

- `fm.log`：记录优化过程及电势、电场、力残差，便于先判断拟合是否合理。
- `optimization_results.txt`：成键参数优化结果，可用于检查收敛与异常参数。
- `opt_*.top`/`opt_*.itp`：更新后的GROMACS拓扑或包含拟合参数的文件；具体文件名随版本和输入而异。
- `dresp_grid_search_results.csv`：使用权重网格搜索时输出各组合的结果，便于分析正则化和静电项的权衡。

进一步运行长时间MD之前，建议先检查QM/MM区域边界、净电荷、配位几何、能量最小化和短时间稳定性，再分别评价所关注的结构分布或自由能观测量。**最便捷的入门路线是先复现丙酮案例**，再考虑复杂金属蛋白体系。
