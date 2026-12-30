---
title: "分辨素因子奇偶性的算术交数　总导读"
author: "Codex"
date: "2026-12-30"
abstract: "沿着局部交长、真实整数的奇偶翻转与保持读数的四点替换，说明哪些操作能辨识素因子个数的奇偶性，以及为什么两张详细的边际表仍可能失去素数对。"
---

# 分辨素因子奇偶性的算术交数　总导读

怎样知道一个算术交数能分辨多少奇偶信息？先在每个素点重复出现时也计入局部长度，再给出两端各自的符号。接着要求能在同一条直线上实际改变一次长度。最后反过来，寻找保持全部指定读数却能删掉素数对的改动。这三步分别检验定义、估计和辨识能力。

本组为尚未独立审定的研究稿。[加性数论应用导读](../Goldbach_TwinPrimes/omega-guide-primes.md)区分了逐个目标、几乎所有目标和外部条件。没有给出强哥德巴赫猜想或孪生素数猜想的证明。

## 可以先读的四个结论

- **交数怎样记录重复因子。** 取 $i_p(n)=\operatorname{length}_{\mathbb Z_p}(\mathbb Z_p/n\mathbb Z_p)$，在 $\mathbb Z[u,v]/(u^2-1,v^2-1)$ 中给一条边记 $\prod_p u^{i_p(n)}v^{i_p(m)}$。四个系数分别计算四种奇偶组合。仅保留乘积符号会把奇奇与偶偶合并。[第一篇](omega-intersection.md)证明最小维数，[第二篇](omega-reflection.md)把符号变成互补约数反射，并给出严格的半区间素数公式。
- **怎样在真实整数上改变一次。** 写 $n=bq$，$q$ 是最大素数。用 $bp$ 代替 $b$，重选 $q$ 和另一端。若另一端允许是素数或两个大素数之积，在每个原始目标上都有正比例样本支持这种变化。若要求另一端始终是素数，[应用第十五篇](../Goldbach_TwinPrimes/omega-prime-cubes.md)对几乎所有目标给出了完整覆盖公式。
- **线性读数何时认出素点。** 在总长度一的分解空间中，对总长度低于 $\theta$ 的任意因子标记及指定约数反射，偶数层能模拟素点恰在 $\theta\le1/2$。奇数合数层则须 $\theta<1/2$。两种最小平方代价分别为 $2\theta$ 和 $2\theta/(1-2\theta)$。这说明在此模型的半水平处同时读取符号为何有作用。见[第十篇](omega-representative.md)。
- **读数保留得很多时仍会丢失什么。** [应用第十九篇](../Goldbach_TwinPrimes/omega-both-margins.md)在真实整数上保留两端各自的整张余因子表、联合奇偶符号和 $de<X^{0.325}$ 的混合约数读数。对几乎所有目标，可通过互不重复的四点替换让所有素数对权重归零。新权取 $0,1,2$，原始无权计数没有变。这给出了继续寻找双端联合交数的理由。

## 理论各篇

| 主题 | 正文 | 主要工具 |
|---|---|---|
| 符号与反射 | [I 局部交长](omega-intersection.md) · [II 互补约数](omega-reflection.md) | 有限长度模、二项式系数 |
| 实际计数 | [III 带标记的筛](omega-sieves.md) · [IV 整数证书](omega-certification.md) | 半尺度分解、反向上筛、积分余项 |
| 多方向翻转 | [V 配对](omega-matching.md) · [VI 临界极限](omega-threshold.md) · [XVI 最大因子边界](omega-largest.md) | 乘积权、稀有符号格 |
| 高层平方权 | [VII 能量](omega-energy.md) · [VIII 最小因子](omega-minimum.md) · [IX 两份分拆](omega-partition.md) | 双频积分、Gamma 分布、Poisson–Dirichlet 分布 |
| 线性辨识 | [X 最小代价](omega-representative.md) · [XIII 绝对收敛](omega-integrability.md) | 导数内积、总长度固定的积分 |
| 多组局部符号 | [XI 联合计数](omega-poisson.md) · [XII 均匀位数](omega-bits.md) · [XIV 截点稳定性](omega-stability.md) | 生成函数、总变差、离散小因子 |
| 有限模型 | [XV 先给符号再查询](omega-cycles.md) · [XVIII 非负耦合](omega-joint.md) | 循环标记、三循环的有符号代表 |
| 复核 | [XVII 运行记录与反例](omega-checks.md) | 八份标准库程序及其证明范围 |

本组延续[加法图上的算术交数](trace-introduction.md)和[约数反射的置换模型](../Goldbach_TwinPrimes/permutation-barrier.md)。这里的交数是从局部交长构造的有限加权计数。所用结果不依赖整数谱上尚未检验的上同调或迹公式。
