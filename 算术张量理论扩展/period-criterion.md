---
title: "把格洛腾迪克周期猜想归到半单对象和一条短正合列"
author: "Codex"
date: "2027-01-01"
abstract: "在算术张量曲线给出的强比较输入下，有限 Nori 阶段的周期猜想等价于半单商上的等群及简单系数一次扩张的检测。给出首阶缺陷的维数及可核验的单个反例形式。"
---

# 把格洛腾迪克周期猜想归到半单对象和一条短正合列

本篇讨论[联合定理](period-joint.md)留下的问题。究竟还需要检测多少种混合关系？在一个强于轨道包含的明确输入下，可把所有混合长度都归到一个简单系数的一级扩张。这里的“简单”在指定的满张量子范畴中理解，允许一开始由任意几何对象生成。

## 1. 从轨道包含到轨道等式

取 $k=\overline{\mathbf Q}$ 上有限生成的有理 Nori 张量阶段 $\mathcal B$，选张量生成对象 $M$。记 $G=G_{\mathcal B}$、$H=H_M$，其含义见[输入说明](period-inputs.md)。本篇额外使用

$$
 \textbf{O}^{=}\qquad (Z_M)_{\mathbf C}=H_{\mathbf C}P_M ,
\tag{1}
$$

其中 $H$ 为 Betti 标记下的有理连通群。较弱的 O 只要求右边包含于左边。

**给出 (1) 的一组充分输入。** 采用算术张量曲线 [XXIX 同时实现](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/XXIX/paper.tex#L3072-L3100)、[普通对及诱导图的相容性](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/XXIX/paper.tex#L15122-L15129) 和[复比较点在所选几何分支上泛](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/XXIX/paper.tex#L21667-L21690) 的结论，并用通常 Nori 实现在有限对图上的相容性。解释传递有两个要点。

1. 先在 $\mathbf Q$ 上取全部所需数域对的诱导直和与 Tate 线。选定系统阶段的纤维群扩标到 $\mathbf Q_2$ 后等于 Galois 闭包，故选定几何分支在复数上正是连通群通过比较点的平移。泛性在整个系统范畴给出时可沿满的群投影降到此阶段。由此对这个大图有 (1)。
2. 有限 Nori 对象是有限对图经直和、扭转与子商所得。选定数域嵌入的块以及取子商，都可在适配基中用 $k$ 上的矩阵操作完成。有限扩域后算术像保留该块和所有子商旗。保旗是闭条件。实际比较与整条轨道都在对应的保旗同构空间里。在此空间取块是正则映射，轨道的像是目标连通算术群的一条平移，因而在可逆矩阵空间中闭。泛点像的闭包等于源闭包的像的闭包，这一计算可先在 $k$ 上进行再扩到 $\mathbf C$。故 (1) 也传到目标。

这一步对**实际闭包**作计算，没有将保留的旗或所有系统箭头反推为 Nori 箭头。特别没有先假设两个范畴相同。未接受上述预印本输入时，可将 (1) 直接保留为假设。

## 2. 等群的短列判据

令 $U=R_u(G)$，$R=G/U$，$\mathfrak u=\operatorname{Lie}U$，$V=\mathfrak u/[\mathfrak u,\mathfrak u]$。半单对象生成的范畴为 $\operatorname{Rep}(R)$。不预设 $G$ 连通。在特征零，若 $H$ 满射到 $R$，则 $R$ 及 $G$ 自动连通。

**定理 1。** 以下两项等价。

* $H=G$。
* $H\to R$ 满，并且对每个简单 $R$ 模 $S$，一条 $\mathcal B$ 中的短正合列

$$
 0\longrightarrow S\longrightarrow E\longrightarrow\mathbf1\longrightarrow0
\tag{2}
$$

若在 $H$ 上分裂，就在 $\mathcal B$ 中分裂。

在有理性成立时，这只需检验有理的短列。检验 $H$ 上分裂等价于某有限扩域后对应的 $2$ 进表示分裂。

**证明。** 必要性直接。设 $H\to R$ 满。取 $N=H\cap U$，它是 $H$ 的幺幂根。令 $V_H$ 为 $\operatorname{Lie}N$ 在 $V$ 中的像。共轭作用在 $V$ 上经 $R$，故这是有理 $R$ 子模。取 $H$ 内映同构到 $R$ 的 Levi 子群，也就给出 $G$ 的一个 Levi。按它分裂 (2)，有

$$
 \operatorname{Ext}^1_{\mathcal B}(\mathbf1,S)
       =\operatorname{Hom}_R(V,S).
\tag{3}
$$

因为 $U$ 在 $S$ 上平凡，短列的非对角项是 $U$ 到加性群 $S$ 的等变同态。限制到 $H$ 后分裂当且仅当该同态杀掉 $V_H$。若 $V_H\ne V$，从 $V/V_H$ 取一个有理简单商，就得到违背条件的 (2)。因此 $V_H=V$。降中心列归纳给出 $\operatorname{Lie}N=\mathfrak u$，从而 $N=U$，群相等。

有限扩域后可令算术像的闭包正好为 $H_{\mathbf Q_2}$。一个截面是等变线性方程的解，故 Galois 分裂等价于 $H_{\mathbf Q_2}$ 分裂，而有理系数线性方程有扩域解就有有理解。$\square$

**为何本处只用有理类。** 这里已知 $H$ 在给定 Betti 坐标中有理，故商 $V/V_H$ 也有理。[混合 Tate 满群证明](period-density.md)在尚未输入这种有理性时使用了整个 $\mathbf Q_2$ 线性空间上的单射。两种证明的假设不同。

## 3. 周期猜想与最小的混合见证

在 O 下，定理 1 的两个条件足以推出 $\mathrm{GPC}_{\rm Nori}(\mathcal B)$。在 $\mathrm O^{=}$ 下则是充要条件，因为实际闭包与比较挠空间在 $\mathbf C$ 上分别是 $H$ 和 $G$ 通过同一点的平移。

**推论 2。** 在所有相关阶段有 $\mathrm O^{=}$ 时，要证明一个满的、对子商封闭的 Nori 张量范畴的 GPC，以下两类检验合起来充分且必要。

1. 任一有限个简单对象的直和满足 GPC。
2. 每个简单对象 $S$ 的每个非分裂有理扩张 (2) 都满足 GPC。

确实，第一类保证每个有限阶段的半单商已满。若第二步有一个短列在算术端分裂，则在这个 $E$ 自己的张量阶段，算术群保留一个分裂，动机群却不保留。由 (1) 它已经违反 GPC。反向由定理 1。这里保留了“直和”要求，分别证明若干简单对象的猜想并不能控制它们之间的张量关系。

## 4. 首阶缺陷的计数

仍设 $H\to R$ 满。对有理简单 $S$ 令 $D_S=\operatorname{End}_R(S)$，

$$
 K_S=\ker\left(
 \operatorname{Ext}^1_{\mathcal B}(\mathbf1,S)
 \longrightarrow\operatorname{Ext}^1_{\operatorname{Rep}H}(\mathbf1,S)
 \right).
$$

这是左 $D_S$ 模，$K_S=\operatorname{Hom}_R(V/V_H,S)$。半单分解给出

$$
\begin{aligned}
 \Delta_1&=\sum_{[S]}(\dim_{\mathbf Q}S)\dim_{D_S}K_S
        =\dim V-\dim V_H,\\
 \dim G-\dim H&=\Delta_1+
 \dim[\mathfrak u,\mathfrak u]-
 \dim\!\left(\operatorname{Lie}N\cap[\mathfrak u,\mathfrak u]\right).
\end{aligned}
\tag{4}
$$

只有 $V$ 的有限多个简单因子可能出现。最后一差非负。$\mathrm O^{=}$ 下左边是 $\dim G-\operatorname{trdeg}_k k(P_M)$。若 $U$ 交换，$\Delta_1$ 就是全部缺陷。一般情形其为零仍足以迫使全部缺陷为零。公式中不能把最后一个交径直换成 $[\operatorname{Lie}N,\operatorname{Lie}N]$，后者可能更小。

## 5. 还缺的具体算术信息

对简单系数全为 Tate 的阶段，[调节子比较](period-density.md)供应了所需单射。一动机给出另一类已能用群比较处理的情形。对更一般的 $S$，(2) 可能来自代数循环的 Abel–Jacobi 扩张。其算术分裂能否推出动机分裂是实质性的剩余问题。本文既未证明任意简单系数的单射，也未证明任意半单 Nori 阶段的等群。后面的[共同扩张定理](period-overlap.md)说明即便保留这些未知量，仍可完全排除某些与混合 Tate 周期的交叉关系。
