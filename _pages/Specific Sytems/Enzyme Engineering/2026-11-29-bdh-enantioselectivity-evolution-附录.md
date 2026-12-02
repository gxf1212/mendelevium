---
title: "酶如何演化出对映选择性？补充结构与静态几何证据（附录）"
date: "2026-11-29"
last_modified_at: "2026-12-01"
tags: [enzyme-engineering, ancestral-sequence-reconstruction, enantioselectivity, molecular-dynamics, machine-learning-potential, metadynamics]
description: "附录：晶体结构与αFG构象、N6第一壳层变体的速率数据、Chai-1预测模型中的催化距离"
image: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/Wallpaper_compressed/deer-3275594_1920.jpg"
thumbnail: "https://raw.githubusercontent.com/gxf1212/mendelevium/main/assets/img/Wallpaper_compressed/deer-3275594_1920.jpg"
author: Xufan Gao
lang: zh-CN
---

# 附录：酶如何演化出对映选择性？补充结构与静态几何证据

## 本文信息

- **标题**：解析植物短链脱氢酶对1-龙脑的对映选择性的演化起源
- **发表期刊**：Nature Communications
- **发表时间**：2026年8月14日
- **DOI**：https://doi.org/10.1038/s41467-026-76435-1
- **单位**：格拉茨工业大学（奥地利）、柏林自由大学（德国）、佐治亚理工学院（美国）、乌普萨拉大学（瑞典）等
- **引用格式**：Zuson, J., Helmer, C. P. O., Di Geronimo, B., Chánique, A. M., Kavčiaková, K., Teijeiro-Juiz, R., Brickel, S., Ramirez Molina, N., Drienovská, I., Kracher, D., Gaucher, E. A., Kamerlin, S. C. L., Loll, B., & Kourist, R. (2026). Deciphering the evolutionary origin of the enantioselectivity of short-chain dehydrogenases from plants toward 1-borneol. *Nature Communications*, *17*, 9858. https://doi.org/10.1038/s41467-026-76435-1

## 结构总览与αFG构象

![fig3](bdh_evolution_figs/fig3.png)

**图3：不同BDH的整体结构比较**

- **图3A**：SrBDH1（6ZYZ）的四聚体组成，四个亚基分别以青色、灰色、浅紫蓝和深蓝色表示。
- **图3B**：SrBDH1活性位点的放大视图，$\mathrm{NAD^{+}}$以棒状模型表示，红色网格标出活性口袋的范围。
- **图3C**：6ZYZ四条链的叠合，突出αFG螺旋及其前导环区在各链之间的构象差异。

**四条链的构象并不一致**，这也是后续模拟要保留完整四聚体的直接原因：只有把同一个底物姿势铺到四条链上，四个活性位点才处在相同的构象背景里。图3C中αFG螺旋和它前面的环区在四条链之间位置有别，口袋边缘存在一定可动性。无底物晶体结构只反映单一静态状态；底物进入时这一区域向口袋靠拢，形成正文所说的较封闭构象。

> 从这个角度看，“**口袋是否关闭**”更像一个构象系综的问题，而不是单一结构里的开或关。图4里各酶口袋组成相近，但αFG区域的可动程度是否相同，静态结构无法直接回答。

## 第一壳层单突变对速率的影响

![fig5](bdh_evolution_figs/fig5.png)

**图5：N6第一壳层变体的龙脑氧化速率**

- 反应条件：2 μM酶、20% DMSO、25 °C、300 rpm、1或9 mM $\mathrm{NAD^{+}}$、0.2或9 mM (+)-1-龙脑、0.1 M Tris-HCl pH 9.0。
- 绿色柱为0.2 mM底物，橙色柱为9 mM底物；灰色圆点为各次技术重复的实测值，误差棒为标准差。
- N6在0.2 mM下报告5次技术重复，其余条件为3次；N30在0.2 mM下未检出转化，只显示单个数据点。

三个单突变都降低了0.2 mM底物下的速率，其中V167A与A211G降幅最大，A213V保留的活性较多。把三者合并后速率明显回升，但在9 mM底物下仍然低于0.2 mM下的水平，说明**底物抑制没有被这三个第一壳层替换完全消除**。N6与N30之间只差三个第一壳层位点，动力学行为却由更多外围残基共同决定。

## 静态预测的催化距离

![fig7](bdh_evolution_figs/fig7.png)

**图7：Chai-1预测的SrBDH1–龙脑复合物**

- **图7A**：Chai-1预测的SrBDH1（绿色）与1-龙脑复合物，叠合6ZYZ的四条链（蓝色），可见底物结合引起的诱导契合。
- **图7B**：SrBDH1与(+)-1-龙脑（青绿色）的模型，A、B链分别以绿色和蓝色卡通表示，与底物相互作用的残基以棒状表示；红色虚线为$d_1$，蓝色虚线为$d_2$。
- **图7C**：SrBDH1与(−)-1-龙脑（砖红色）的对应模型。

**补充表7：Chai-1模型中的催化距离（单位：Å）**

| 体系 | (+)-$d_1$ | (+)-$d_2$ | (−)-$d_1$ | (−)-$d_2$ |
| --- | ---: | ---: | ---: | ---: |
| 野生型 | 2.1 | 3.3 | 2.8 | 3.2 |
| N32_I111L | 2.8 | 4.3 | 3.0 | 5.3 |
| N30_L111I | 5.4 | 4.1 | 2.6 | 4.3 |
| N30_L111I/G169A/V136L/V183I | 4.5 | 4.2 | 3.1 | 4.5 |
| N6 | 2.8 | 3.4 | 2.7 | 3.2 |
| N32 | 2.6 | 4.5 | 3.5 | 2.7 |

六种体系共24项距离中，只有N30_L111I对(+)-龙脑的$d_1$（5.4 Å）和N32_I111L对(−)-龙脑的$d_2$（5.3 Å）略微超过5 Å，其余都在阈值以内。**静态模型几乎对所有体系都给出了可反应的几何**。

按这些距离排序，野生型中(+)-龙脑的$d_1$比(−)-龙脑短，与实验偏好一致；但N30_L111I中(−)-龙脑的$d_1$只有2.6 Å，(+)-龙脑反而是5.4 Å，而实验中该变体偏好氧化(+)-龙脑。**静态距离给出的排序与实验对不上**，单靠预测结构难以解释选择性差异，这也是正文转向经典MD与ML/MM采样结合构象的原因。
