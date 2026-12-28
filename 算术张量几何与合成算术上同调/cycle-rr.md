---
title: "合成算术 Riemann–Roch 公式中的环项"
author: "Codex"
date: "2026-12-28"
abstract: "在合成算术上同调第一篇的框架和插值定理下，求出任意有限图的欧拉示性数。每个长环贡献同一 Artin 零点上有序矩阵乘积的负实迹。证明用三角形传播把闭环差分压到带标记的路径，再用远支撑正插值消去误差。"
---

# 合成算术 Riemann–Roch 公式中的环项

三个算术轴两两相连时，三份两轴数据能否决定欧拉示性数？若每条边只记录一个非负能量，答案是否定的。缺失的信息是沿环走一周的相位。非交换 Galois 群还要求按顺序乘矩阵。

以下给出研究证明稿。采用 OpenAI 的 [Synthetic arithmetic cohomology I](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex)（下称 SAC I）的框架公理、森林定理及解析输入。原文[在主定理后](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L859-L866)和[删点公式后](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L9460-L9487)明确留下简单环的常数。本文的推导从这些结果出发，未作独立同行评审或 Lean 形式化。证明不调用 BSD 首项公式。

## 一、三角形与一般公式

固定有限 Galois 层 $F/\mathbb Q$，群 $G$ 取概率测度。置 $Z=\mathbb R\times G$，$R(t,g)=e^t$，$dz=dt\,dg$。从轴 $i$ 到轴 $j$ 的接缝（seam）写作实厚度 $p_{ij}(z)$，自变量是两个绝对标签的商 $z_i z_j^{-1}$。要求 $\sqrt R\,p$ 光滑，连同各阶时间导数以某个大于 $1/2$ 的指数衰减。允许有符号的厚度，非负时称为有效。沿反方向读同一接缝时

$$
 p_{ji}(z^{-1})=R(z)p_{ij}(z).
$$

在起点、终点分别加上质量 $\mu(p)=\int p\,dz$ 和 $\nu(p)=\int R p\,dz$。各轴上的一元极点宽度加上所有入射质量，得到调整宽度 $w_i$。下文删点时**保留其余顶点原来的调整宽度**。

在不可约酉表示 $\pi$ 的完备 Artin 函数的零点 $1/2+i\gamma$ 处记

$$
 A_{ij}(\pi,\gamma)=
 \int_Z e^{(1/2+i\gamma)t}p_{ij}(t,g)\pi(g)^{-1}\,dz,
 \qquad A_{ji}=A_{ij}^{*}.
$$

这一族矩阵称为谱数据，记作 $\alpha(p)$。所有谱和都按零点重数求和，包含共轭坐标，不另乘表示维数。沿用 [SAC I 的能量归一化](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L1893-L1951)

$$
 E_{ij}=\frac12\sum_{\pi,\gamma}\|A_{ij}(\pi,\gamma)\|_{\rm HS}^2 .
$$

零谱接缝仍可改变宽度。图中只保留 $E_{ij}>0$ 的边。对长度 $m\ge3$ 的无向简单环 $C=(i_1,\dots,i_m,i_1)$，定义

$$
 T_C=\sum_{\pi,\gamma}\operatorname{Re}\operatorname{tr}
 \big(A_{i_m i_1}A_{i_{m-1}i_m}\cdots A_{i_1 i_2}\big).
 \tag{1}
$$

起点改变只循环移位，反向给出共轭迹。逆序来自 $\pi(gh)^{-1}=\pi(h)^{-1}\pi(g)^{-1}$。绝对收敛由迹的 Hilbert–Schmidt 界和序列 Hölder 不等式得到，具体地 $|T_C|\le\prod_{e\in C}\sqrt{2E_e}$。提升公共 Galois 层时，新出现的表示矩阵为零。

**定理 1。** 设 $\mathcal R$ 满足 SAC I 的[框架公理](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L5742-L5816)和[星形公式的长度假设](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L8077-L8126)，使用该文实宽度的单个除子及其正插值、局部代价和显式公式。记单位宽度矩形的截面长度为 $\lambda$。对任意有限轴集 $V$，有

$$
 \chi(D)=\sum_j(-1)^j\ell H^j(D)=\lambda P_V(w,A),
 \qquad
 P_V=\sum_{\mathcal B}\prod_{B\in\mathcal B} b(B).
 \tag{2}
$$

这里 $\mathcal B$ 把全部顶点划分为以下三类互不相交的部分。同一组顶点上不同的环要分开计数。

| 部分 | 权重 $b(B)$ |
| --- | --- |
| 单点 $i$ | $w_i$ |
| 一条无向边 $ij$ | $-E_{ij}$ |
| 长度至少三的无向简单环 $C$，每环只计一次 | $-T_C$ |

规定 $P_\varnothing=1$。等价地，可以在完全图上求和，令含零谱边的部分权重为零。这一约定使下文的差分允许接缝经过零谱。[SAC I 的算术实现](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L35903-L35925)取 $\lambda=1$。对三角形，公式为

$$
 P_{123}=w_1w_2w_3-w_1 E_{23}-w_2 E_{13}-w_3 E_{12}
 -\sum_{\pi,\gamma}\operatorname{Re}\operatorname{tr}(A_{31}A_{23}A_{12}).
 \tag{3}
$$

例如在一对非中心共轭的标量坐标上，每个坐标重数为 $h$，取有向三边的数值为 $1,1,e^{i\theta}$，共轭处取共轭，其余为零。三边能量都为 $h$，零宽度下 $P_{123}=-2h\cos\theta$。可用 [SAC I 的单零点插值](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L8887-L8956)选一个正虚部的 $\zeta$ 零点，再平移平衡函数取得该相位。取 $0,\pi/2,\pi$ 即得相同能量和三种不同答案。这里无须假定零点简单。

## 二、删点归纳和小谱估计

[合成算术交理论](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex#L443-L480)通过两个求值条件的共同像度量交数。这里还要用一列限制的交。记 $\Delta_b f(D)=f(D+b)-f(D)$。对有效切割列表 $L$，用 $K_L\mathcal R(B)$ 表示以 $B$ 为顶角的交错立方体，第 $-j$ 列取减去 $j$ 个切割的各项。于是

$$
 \chi(K_L\mathcal R(B))=
 \left(\prod_{b\in L}\Delta_b\right)\chi\left(B-\sum_{b\in L}b\right).
 \tag{4}
$$

这是[余锥的可加性](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L8240-L8259)。我们将用同一公式处理一元切割和接缝切割。各处将调整宽度取得足够大，使指定的有限多个角都满足 SAC I 的宽裕条件（wide），此时每个角只有零次上同调。这一操作只用于计算已经证明与有关宽度无关的量，或比较指定宽度下的长度。

**归纳对象。** 固定一些不再变动的轴 $S$，每轴放一个有效一元切割 $U_s$，固定它们的一元数据以及所有碰到 $S$ 的接缝。余下的活动轴记为 $V$。取

$$
 Y=K_{(U_s)_{s\in S}}\mathcal R,\qquad
 \lambda_Y=\lambda\prod_{s\in S}\operatorname{mass}(U_s).
$$

目标是 $\chi_Y=\lambda_Y P_V$。当活动图为森林时，这正是 SAC I [森林证明中保留切割的归纳](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L9254-L9274)及其[归一化](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L9460-L9479)，也可直接对原图取 $S$ 上的混合差分。允许一元切割的质量为零。空轴、单轴和两轴均已包括。

先对活动轴数作归纳，同一轴数内再对允许有非零谱的边数作归纳。对活动轴 $i$ 增加质量 $t$ 的一元切割，把它加入 $S$，由少一轴的结论及 (4)，

$$
 \Delta_{U_i}\chi_Y=t\lambda_Y P_{V\setminus\{i\}}.
$$

右边也等于 $\Delta_{U_i}(\lambda_Y P_V)$，因为只有单点项用到 $w_i$。任意两份一元数据可经共同上界比较，因而

$$
 D_Y=\chi_Y-\lambda_Y P_V
 \tag{5}
$$

与全部活动轴的一元数据无关。在 $S$ 上加与原切割不交的一元量也不改变 $Y$，因为其余锥含有同轴不交的两个切割，按中国剩余规则无上同调。特别地，可以在新的素数处调高这些轴，使原框架的全部角都宽裕。

**引理 2（一条边的谱趋于零）。** 固定本步允许的边集和 Galois 层。设各活动接缝的谱都能用平衡函数 $f$ 表示，在某个固定 $0<\eta<1/2$ 和足够大的固定 $k$ 下，

$$
 \|f\|_{\eta,k}=\max_{j\le k}\sup_{t,g}e^{\eta|t|}|\partial_t^j f(t,g)|
$$

一致有界。若其中一条允许边有范数至多 $\varepsilon\le1$ 的代表，则 $|D_Y|=O(\varepsilon)$，常数不依赖接缝本身的质量或支撑位置。这里使用同轴数、少一条允许边的归纳假设。

**证明。** 设该边为 $e$。由[正插值](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2266-L2356)在中心零分别实现它的谱和相反谱，得到有效接缝 $b_-,b_+$，使 $p_e-b_-$ 与 $p_e+b_+$ 都是零谱，且 $b_\pm$ 的两项质量都是 $O(\varepsilon)$。插值输出可取衰减率一。由 [SAC I 的余量估计](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L8669-L8716)，原接缝和比较所需的谱都有一致有界的宽裕余量。取所有活动调整宽度为同一个足够大的常数 $W$，用一元极点抵消原有质量。两端的宽度只偏移 $O(\varepsilon)$。碰到 $S$ 的接缝已固定，再调高 $S$ 上的宽度。

在这些宽度下有

$$
 \chi_Y(D-b_-)\le\chi_Y(D)\le\chi_Y(D+b_+).
 \tag{6}
$$

说明这一点时要注意 $Y$ 中已有切割。$S$ 上各切割加一条活动边仍组成带标记的森林，所以增加该边的余锥无负次上同调，零次映射单射。对非紧支撑的有效接缝，先用光滑分割把它拆为 $t\le1$ 和 $t\ge0$ 两部分，后一部分反向读。每部分由[单侧传播](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L6268-L6283)和[森林界的有向版本](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L6552-L6567)得到同样的单射，复合即得。这个无负次结论在任意扭转成立，故中间角无需统一的宽度界。三个端点的 $Y$ 均由[森林界](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L6424-L6453)和宽裕性集中在零次，得到 (6)。

两端都能用少一边的公式。谱范数界经两次分部积分和 SAC I 的零点计数给出 $\sqrt{E_e}=O(\varepsilon)$，其他能量一致有界。由 (1) 和有限项展开，两端的 $P_V$ 与中间的 $P_V$ 相差 $O(\varepsilon)$。代入 (6)，再用 (5) 去掉宽度选择，即得结论。$\square$

此处只控制接近零谱的误差，没有预设 $\chi$ 只依赖谱。

## 三、沿一条路径压缩条件

在允许图中选一个简单环，依次记顶点为 $1,\ldots,m$，$m\ge3$，其余活动顶点记为 $J$。路径 $1\to2\to\cdots\to m$ 上依次增加光滑有效紧支撑接缝 $a_1,\ldots,a_{m-1}$，闭合边**按 $1\to m$ 方向**增加 $c$。置

$$
 a=a_1*\cdots*a_{m-1},\qquad
 (b*d)(z)=\int_Z b(x)d(x^{-1}z)\,dx .
$$

这是厚度的卷积。质量 $\mu,\nu$ 都乘法分解，且

$$
 \alpha(a)=\alpha(a_{m-1})\cdots\alpha(a_1).
$$

记 $\Delta_C=\Delta_{a_1}\cdots\Delta_{a_{m-1}}\Delta_c$，$\mathcal Q(a,c)=\frac12\sum_{\pi,\gamma}\operatorname{Re}\operatorname{tr}(\alpha(c)^*\alpha(a))$。先作纯代数计算。在任意底点，

$$
 \Delta_C P_V=P_J\{\mu(a)\nu(c)+\nu(a)\mu(c)-2\mathcal Q(a,c)\}.
 \tag{7}
$$

事实上，环上 $m$ 个差分各须落在依赖该边的因子上。一个单点至多承受一次，边项至多承受一次却占用两个顶点。另一个长环能承受的次数最多为与所选环共有的边数。一个真子集的环边形成路径的并，涉及的顶点数严格大于边数。故要恰好用完 $m$ 个环顶点，只能取所选整环，或全取单点。全取单点时有两种分配，给出两个质量乘积。整环给出第三项，星号来自反向闭合。这个计数允许任意弦和跨出该环的接缝。

若 $P$ 是轴 $m$ 上质量 $s$ 的有效一元切割，类似地

$$
 \Delta_{a_1}\cdots\Delta_{a_{m-1}}\Delta_P\chi_Y
     =\lambda_Y s\,\mu(a) P_J .
 \tag{8}
$$

先删 $m$，最后一条路径边只能取 $w_{m-1}$ 中的起点质量，依次倒推即可。式 (8) 仅用少一轴的归纳结果。

**引理 3（路径与闭合边）。** 假设路径各时间支撑的 Minkowski 和与 $c$ 的时间支撑距离为正。对任意底点，

$$
                    \Delta_C D_Y\le0 .
 \tag{9}
$$

**第一步，切割的比较。** 暂时将路径上的每个 $a_i$ 换成其中一个小块 $b_i$。每块只有一种群标签，时间直径至多 $\delta$，高度至多 $\delta$。以 $L$ 表示这些路径切割。沿路径依次构造从 $1$ 到 $j$ 的保护接缝 $d_j$，取 $d_2=b_1$。若 $x,y$ 分别是 $d_j,b_j$ 的相对标签，则新标签是 $xy$。在两者都正的地方要求

$$
 d_{j+1}(xy)\ \ge\ d_j(x)+e^{-t_x} b_j(y).
 \tag{10}
$$

这是把两份厚度都换算到轴 $1$ 的单位。原支撑固定且紧，故可在乘积标签上取高 $O(\delta)$ 的光滑平台，覆盖时间区间之和，两侧仅放宽 $\delta$。有限次后 $d_m$ 仍只有一种群标签，直径、高度均为 $O(\delta)$，时间与 $c$ 保持正距离。若任一块为零，相应差分已经为零。

取轴 $m$ 上的一元标记 $P$，使其达到 $d_m,c$ 的局部传播代价。用 $B$ 表示共同顶角，$\Gamma(B)=H^0\mathcal R(B)$，在 $\Gamma(B)$ 内以 $I_r$ 记 $\Gamma(B-r)$ 的像。先使下文有限个比较涉及的角全部宽裕。若 $g$ 是 $r,s$ 的保护条件（guard），则

$$
 I_g\subset I_r+I_s .
 \tag{11}
$$

因为 $K_{r,s}\mathcal R(B-g)\to K_{r,s}\mathcal R(B)$ 在零次上同调上为零，而目标零次是 $\Gamma(B)/(I_r+I_s)$，源零次由 $\Gamma(B-g)$ 满射得到。按[框架规则 4 和 3](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L5797-L5816)，先对 (10) 递推，再对 $d_m,c$ 使用 (11)，得到

$$
 I_P\subset I_{d_m}+I_c\subset \sum_{b\in L} I_b+I_c .
 \tag{12}
$$

这里所有像都在同一个顶角比较。只用两切割的保护条件，未把沿路径的多个映射擅自视作独立。

令 $F=K_L Y$。$F(B),F(B-c),F(B-P)$ 的切割图均为森林，已有标记都在孤立点上。故由森林界和宽裕性，三者均集中于零次。把 $P$ 也放进切割列表，路径只多一个标记，仍集中于零次。另一方面，闭合 $c$ 后余锥可能有负一次上同调，故只能写

$$
 \begin{aligned}
 \chi(K_c F(B))
 &\le\ell\operatorname{coker}\big(H^0 F(B-c)\to H^0 F(B)\big)\\
 &\le\ell\operatorname{coker}\big(H^0 F(B-P)\to H^0 F(B)\big)\\
 &=\chi(K_P F(B)).
 \end{aligned}
 \tag{13}
$$

第二行来自 (12)，只要在两边同时模掉 $I_b$ 和原有的 $I_{U_s}$ 即可。最后一行使用带标记路径的负一次上同调消失。由 (4)、(8)，右端是 $\lambda_Y P_J\operatorname{mass}(P)\prod_i\mu(b_i)$。左端的差分底点为 $B-c-\sum b_i$，右端为 $B-P-\sum b_i$，两者在 $J$ 上的宽度相同。由 (5)、(7)，左端与环上各一元极点无关。

**第二步，局部代价的极限。** 取共同的全虚 Galois 层。对 $z=(t,g)$ 在路径乘积支撑附近，令 $V_v(z)$ 为 [SAC I 极化显式公式](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L8476-L8537)中以 $c$ 为第二个接缝的核，$\beta_v=[F_v:\mathbb Q_u]/[F:\mathbb Q]$，$v\mid u$。具体地，若 $v\mid\infty$，令 $h_+=1$、$h_-$ 为该处复共轭，则

$$
 V_v(t,g)=\frac12\sum_{\sigma=\pm1}
     \int\frac{c(y,gh_\sigma)}{|e^{-t}-\sigma e^{-y}|}\,dy.
$$

若 $v\mid q$，$l=\log q$，$I_v$ 为惯性群，$\phi_v$ 为算术 Frobenius 的提升，则

$$
 V_v(t,g)=l\sum_{r\ne0}e^{\min(t,t+rl)}
       \frac{1}{|I_v|}\sum_{h\in I_v\phi_v^r}c(t+rl,gh).
$$

由正距离，只有固定有限多个地方会贡献，且各核在此紧邻域连续。对每组小块可取 (12) 的 $P$ 满足，在 $z_i\in\operatorname{supp} b_i$ 上一致地有

$$
 \operatorname{mass}(P)
 \le \sum_v\beta_v V_v(z_1\cdots z_{m-1})+o(1).
 \tag{14}
$$

为核对这个上界，应用 [SAC I 的小块代价估计](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L8600-L8645)于 $d_m$ 与 $c$。无穷处在第一块对应点向另一点移动 $\sqrt\delta$，第一块质量 $O(\delta^2)$，贡献 $O(\delta^{3/2})$，第二块的核只变 $O(\sqrt\delta)$。有限处同一轨道中第一块只有一个点，与第二块没有等时接触，第一块自身的截断贡献为 $O(\delta)$，第二块贡献至多为上式的 $V_v$。取上确界并用一致连续性即可。估计使用保护接缝的高度和直径，式 (13) 中乘的始终是**原路径小块的质量之积**。

**第三步，求和。** 用单位分解按标签和短区间切开各 $a_i$，再等分高度。各方向按固定次序累加，混合差分恰好分解为各组小块在相应平移底点的差分。令 $J$ 上的宽度固定且足够大，使 $P_J>0$（全取单点项为最高次项）。所有变动的接缝和辅助保护条件都在环内，故 $J$ 上涉及的宽裕余量可固定，环内宽度和 $S$ 上的辅助极点可按每一个有限分割另取。由 (5)、(7) 这不改变要估计的差分。将 (14) 对各 $b_i(z_i)\,dz_i$ 积分，代入 (13) 并求和。误差至多为 $o(1)$ 乘固定的 $\prod_i\mu(a_i)$，没有小块数的损失。于是

$$
 \begin{aligned}
 \Delta_C\chi_Y
 &\le \lambda_Y P_J\int_Z a(z)\sum_v\beta_v V_v(z)\,dz\\
 &=\lambda_Y P_J\{\mu(a)\nu(c)+\nu(a)\mu(c)-2\mathcal Q(a,c)\}.
 \end{aligned}
$$

最后一步使用时间分离的两接缝显式公式。与 (7) 相减得 (9)，再由 (5) 恢复任意一元数据。$\square$

## 四、怎样把不等式变成等式

现在把闭合边反向，使所有增量沿环定向。对时间支撑 $K_1,\ldots,K_m$，引理 3 的分离条件成为 $0\notin K_1+\cdots+K_m$。以下两次使用正插值。第一次把一个分离的差分放进更大的差分，第二次把任意底点做成分离差分的一个角。

**引理 4。** 只要有效紧支撑增量 $r_1,\ldots,r_m$ 满足这个分离条件，就有 $\Delta_{r_1}\cdots\Delta_{r_m}D_Y=0$，底点任意。

**证明。** 底点在这些边上为 $p_i$。选 $M$ 使所有 $K_i\subset[-M,M]$，取 $T>mM+1$。在半直线 $[T,\infty)$ 上插值得到有效接缝 $u_i,v_i$，使

$$
 \alpha(u_i)=\alpha(p_i),\qquad
 \alpha(v_i)=-\alpha(p_i+r_i).
$$

用一个在 $[-L,L]$ 为一、在 $[-L-1,L+1]$ 外为零、各固定阶导数一致有界的光滑截断，得到 $u_i^L,v_i^L$。每个方向按下列次序走三步

$$
 p_i-u_i^L\ \longrightarrow\ p_i
 \longrightarrow\ p_i+r_i\ \longrightarrow\ p_i+r_i+v_i^L .
$$

将外框的全混合差分展开为 $3^m$ 个小差分之和。中间那一格由假设分离，其余各格至少有一步来自远处，时间和严格为正。故每一项都非正。外框的每个角在这些边上的谱都可用截去的尾部（带适当正负号）表示。因插值输出衰减率可取一，这些尾部的平衡范数 $\|\cdot\|_{\eta,k}$ 皆趋于零。引理 2 说明外框差分趋于零。中间一格与 $L$ 无关，位于外框差分与零之间，因而等于零。$\square$

**完成归纳。** 若允许图有环，固定其中一个。给定任意底点 $p$ 和 $0<\varepsilon<1$。对第 $2,\ldots,m$ 条边先各取一个有效插值，谱为 $-\alpha(p_i)$。将其截成紧支撑增量 $r_i$，使 $\alpha(p_i+r_i)$ 有范数小于 $\varepsilon$ 的代表。选 $M$ 包住这 $m-1$ 个支撑。然后才对第一条边在 $[mM+1,\infty)$ 作相同的插值和截断。尽管新的插值范数可以很大，总能再把截断半径取得足够大，使残留谱也有范数小于 $\varepsilon$ 的代表。所得增量满足分离条件。

按引理 4，整个差分为零。在 $2^m$ 个角中，除原底点外每个角至少有一条小谱边。其他边要么保持原样，要么也有小谱代表。因此引理 2 的常数可以取成与 $\varepsilon$ 无关。展开差分得

$$
 |D_Y(p)|\le (2^m-1)\,O(\varepsilon).
$$

令 $\varepsilon\to0$ 即得 $D_Y(p)=0$。这完成同轴数的边数归纳，继而完成轴数归纳。取 $S=\varnothing$ 得定理 1。整个论证没有在可能很大的接缝上直接交换上同调与极限。$\square$

## 五、可检验的后果和适用范围

**四个轴。** 只保留四边形 $1,2,3,4,1$，置宽度全零。对边两组乘积记为 $U=E_{12}E_{34}$、$V'=E_{23}E_{41}$。因二分图两侧各有两个独立顶点，[惯性界](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L5743-L5772)把上同调集中到二次，故

$$
 \ell H^2=\lambda\big(U+V'-T_{12341}\big).
$$

在单个简单的非中心标量共轭对上，取左侧 $1,3$、右侧 $2,4$，令 $B$ 为从右向左的四个标量组成的 $2\times2$ 矩阵。这一长度正是 $\lambda|\det B|^2$。四条边都为 $1$ 时它为零，仅把右下角改为 $-1$ 时它为 $4\lambda$。完美匹配的数目和各边能量都不变。[续篇](spectral-rank.md)给出任意多轴和多谱坐标的消失判据。

**与相位张量的关系。** 每个环上的乘法是同一坐标处的矩阵收缩。在顶点 $i$ 作酉换基 $U_i$，令 $A_{ij}\mapsto U_j A_{ij}U_i^*$，中间因子逐一消去。这解释了为什么沿树可以只用范数，而绕环后还能读出有序乘积。若同一环上的边没有共同的非零谱坐标，环项必为零。特别地，该式不会自动给出不同 Dirichlet 特征之间的零点相关估计。

**证明依赖与复算。** 所有上游定位均固定到 [OpenAI/math 的同一版本](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/README.md)。[复算程序](verify_cycles.py)用有限矩阵核对组合恒等式、非交换次序、闭环和带标记路径的差分、[秩判据](spectral-rank.md)及[积和式估计](compact-permanent.md)中的有限部分。测试环境为 Python 3.12 和 SymPy 1.14。在程序所在目录运行

~~~sh
python verify_cycles.py
~~~

程序用主子式展开独立核对环枚举，另测 792 个二分图，其中 400 个长度为正。程序不验证上游框架的存在性、正插值或局部传播定理，也不能代替上面的解析论证。
