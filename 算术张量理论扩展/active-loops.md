---
title: "闭环正则相交的活动支撑判据"
author: "Codex"
date: "2027-01-01"
abstract: "在一般图的合成 Riemann–Roch 公式下，给出每个分量至多有一个环的切割图对全部子切割正则的充要条件。支撑边界允许相碰。若存在厚度全正的单位返回，直接构造负一次上同调非零的小切割，并使负贡献相对于两项质量任意大。"
---

# 闭环正则相交的活动支撑判据

两条正厚度接缝可以在同一时间区间上有非零值，却在群标签上完全分开。即使只有时间参数，闭支撑也可能在一个点相接，而该点上两边的厚度都为零。下面给出一个同时处理这两种现象的判据。

与[闭支撑分离定理](regular-loops.md)不同，本篇增加两个假设。取 [SAC I 的长度范畴](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L606-L618)及[实宽度和宽裕截面的假设](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L8090-L8126)，长度零的对象为零，单位矩形的归一化长度 $\lambda>0$。此外使用本仓库先前的[一般图 Riemann–Roch 研究稿，定理 1](https://github.com/lixiang90/vibemath-NumberTheory/blob/450ce1e07b799b6ca5a5ec35c565ac871a3d135b/算术张量几何与合成算术上同调/cycle-rr.md)，以下记为环公式。该研究稿的长环项超出了 SAC I 自身的森林定理。本文的结论以这一额外输入为条件。

## 一、判据

取有限个轴上的紧支撑光滑有效接缝和一元标记，图中每个分量或者为至多一个标记的树，或者为无标记的单环图，允许两条重边。一个子切割指保留任意子列表，且其中每个剖面可换成任意逐点不超过原剖面的非负光滑剖面，一元切割可减小。允许保持原样。记
$$
                          U(a)=\{z:a(z)>0\}.
$$

**定理 1。** 以下三个条件等价。

1. 沿每条环顺向读取 $a_1,\ldots,a_m$，有 $1\notin U(a_1)\cdots U(a_m)$。
2. 对所有子切割，列表在图表层上正则。
3. 对所有子切割 $L$、所有扭转 $D$，上同调只在 $[0,n-|L|]$。

若条件 1 失败，仅取出发生问题的那个环，在其上作适当小的子切割，就能在一个所有角都宽裕的扭转处得到 $H^{-1}\ne0$。

“所有子切割”在此不可省略。最后的反例由原剖面内部的几块小剖面构成，结论没有断言整个原列表在同一扭转上必有负次。

## 二、有限余锥的长度连续性

**引理 2。** 固定扭转 $D$、标号和有限 Galois 层。列表 $L$ 中若干接缝 $a$ 换成 $0\le a_j\le a$，在固定紧集上逐阶光滑趋于 $a$，其余切割保持不变。由各角的增加诱导
$$
                 K_L R(D)\longrightarrow K_{L_j}R(D).
 \tag{1}
$$
此映射的余锥的所有上同调长度之和趋于零。若对同时变化的有限个扭转有同一收敛条件，可以在每个扭转上同时使用。

**证明。** 每个角上的接缝连同固定的基底数据，在平衡函数的一个指数衰减范数及任意固定的有限阶导数上统一有界。由 [SAC I 的正插值估计](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2274-L2307)，在四个彼此分开的支撑上分别实现同一谱和相反谱，可以统一控制[两对切换接缝的质量](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L5650-L5677)。具体地，取插值输入衰减率小于 $1/2$，输出衰减率大于 $1/2$，中心固定为零，积分两项质量的指数权都可吸收。因此所有角所需的宽裕余量有共同上界。

据 [SAC I 的有限 Čech 比较](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L5832-L5866)，在每轴取两个不交的足够深的一致极点增加，一次选择就能使全部 Čech 项的每个角宽裕。各角由零次截面计算。任一角从原列表到较小列表的映射为有效增加的复合，在截面上单射，因为每个单切割余锥无负次。两端长度之差是两个欧拉特征之差，它趋于零。确实，环公式是有限个质量、能量和环迹的多项式。质量随紧支撑光滑收敛连续，谱算子在 Hilbert–Schmidt 范数中收敛，可用时间分部积分及[单位窗口计数](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2743-L2751)逐型验证。环至少有两个因子，故迹也连续。

于是 (1) 的余锥可由一个固定大小、各项为上述截面余商的有限复形计算。各上同调长度之和不超过所有项的长度之和，得到断言。$\square$

这里没有假设框架对单个接缝的微小改变自带某种拓扑连续性。证明只比较有限图表中的长度。

## 三、边界接触

令 $I_i$ 为 $\operatorname{supp}a_i$ 的内部。若 $1\notin\prod_i U(a_i)$，则
$$
                             1\notin\prod_i I_i .
 \tag{2}
$$
确实，若右侧有解，在解空间 $z_1\cdots z_m=1$ 与 $\prod I_i$ 的交内，到每个坐标的投影都是开映射，因为可自由改变该坐标，再用另一个坐标补偿。这里用 $m\ge2$。$U(a_i)$ 在 $I_i$ 中开且稠密，故其各自逆像是开稠密集。有限个取交非空，矛盾。

每个 $a_i$ 可用支撑紧含在 $I_i$ 的非负光滑函数从下侧逼近，并使所有阶导数收敛。分有限多个群标签来做。在时间轴上取离 $I_i^c$ 距离大于 $2\varepsilon$ 的部分的指示函数，以半径 $\varepsilon$ 的非负光滑核卷积，乘到 $a_i$ 上。所得截断在距补集大于 $3\varepsilon$ 时等于一，$j$ 阶导数为 $O_j(\varepsilon^{-j})$。支撑边界上 $a_i$ 的所有阶导数都为零，因为边界点是从支撑外趋近的。Taylor 估计使被截掉的薄层中每阶导数均为任意固定高次的 $O(\varepsilon^N)$，故有指定收敛。

条件 1 对任意子切割保持。对一份这样的列表作上述逼近，由 (2) 各逼近列表满足[闭支撑分离定理](regular-loops.md)。引理 2 与上同调长正合列使原列表在区间外的上同调长度为零。长度忠实即得条件 3。条件 3 推出 2 是[正则性判据](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L6075-L6103)。

## 四、从正厚度返回构造负一次类

先记一个环公式的推论。设只切一条长度 $m\ge2$ 的环，扭转在其他轴上只有正宽度的矩形，在环与其余轴之间没有基底接缝。令 $P=a_1*\cdots*a_m$，按环向读取。则
$$
            \chi(K_L R(D))
               =\lambda\left(\prod_{j\ \text{环外}} w_j\right)
                     \left(\mu(P)+\nu(P)-\operatorname{Tr} A(P)\right).
 \tag{3}
$$
在混合差分中，每条环边必须出现。单点项只有两种沿环分配能覆盖各轴一次。长度至少三时，若只从长环项取原环的真子路径，已占用的顶点多于取出的差分数，无法填满余下边，故只剩整个环的负迹。长度二时从同一对上的二次能量项取极化，给同一负迹。实厚度包含两侧共轭型，总迹为实。这个推导也解释了为什么两条重边没有额外的 $1/2$。

若条件 1 失败，取 $a_i(x_i,g_i)>0$，$\sum x_i=0$ 且 $\prod g_i=1$。令 $\phi=\psi*\check\psi$，其中 $\psi$ 为非负非零的实光滑紧支撑时间函数，$\check\psi(t)=\psi(-t)$。归一化为 $\int\phi=1$，则 $\widehat\phi\ge0$。临时用下列单位规模的测试
$$
        b_{i,\varepsilon}(t,g)=
           |G|\,\mathbf1_{g_i}(g)\, e^{-t/2}
                  \varepsilon^{-1}\phi((t-x_i)/\varepsilon).
 \tag{4}
$$
$G$ 是所选有限层的群。支撑在充分小的 $\varepsilon$ 下完全落在原活动集。设 $P_\varepsilon$ 是这些测试的有序卷积。它的两质量有界，而在每个 $(\rho,\gamma)$ 上，
$$
               A(P_\varepsilon)_{\rho,\gamma}
                      =\widehat\phi(\varepsilon\gamma)^m I_\rho .
$$
中心时间之和为零，逆序矩阵乘积也是单位。所有谱块的贡献均非负，在每个固定块上趋向恒等。只取平凡群型的任意多块就知迹趋于无穷。于是 (3) 严格为负，而且负迹与两项正质量之和的比可任意大。

将 (4) 分别乘充分小的正常数，使每一项受原 $a_i$ 控制。三项同乘这些常数的乘积，符号与比值都不变。取宽度使所有角都宽裕，总上同调没有正次。去掉任一条环边留下森林，故由[森林界](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L6433-L6451)加回最后一条后次数至少为 $-1$。负欧拉特征只可能来自非零的 $H^{-1}$，与正则性矛盾。于是 2 推出 1，定理得证。$\square$

这个判据检查的是普通运动的单位返回。满足条件时，仍可能有许多在特定地方固定标记点的非单位返回。它们给出的是真正的零次长度，见[地方分解](local-slots.md)。

[闭环正则性](regular-loops.md) · [循环与动机导读](motives.md)
