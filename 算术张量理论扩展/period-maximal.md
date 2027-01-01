---
title: "从单个算术群提取最大 Tate 商"
author: "Codex"
date: "2027-01-01"
abstract: "证明有限分歧与 Tate 一级扩张的满性足以使最大 Tate 商在一个有限自由截断中实现。得到共同周期域的有限计算，并在一动机上分离中心与交换子。"
---

# 从单个算术群提取最大 Tate 商

[公共商定理](period-overlap.md)要对每个混合 Tate 阶段 $T$ 形成联合图。本篇证明，在给定的算术条件下，共同部分可由辅助群本身算出。重点在于不仅恢复所有一级扩张，也要恢复它们之间哪些高次括号确实存在。

## 1. 内在定义

取固定的有限辅助对象 $A$，加入 Tate 线。$H_A$ 是它的有理连通算术群，$\chi:H_A\to\mathbf G_m$ 为 $\mathbf Q(1)$ 上的字符。称一个群商为 Tate 型，若它保留 $\chi$，到 $\mathbf G_m$ 的核幺幂，并且按 $\chi$ 计的幺幂 Lie 指标全为正整数。记最大的这种商为 $D_A$。

**构造。** 取 Levi 分解 $H_A=R\ltimes U$。在 $\operatorname{Lie}U$ 中先商掉由

$$
 (\operatorname{Ad}(g)-1)x,\qquad
         g\in\ker(\chi|_R),\quad x\in\operatorname{Lie}U
$$

生成的理想。这里取群方案的作用，等价地在代数闭域取所有点再下降，须计入核的有限分支。得到的 Lie 代数有 $\mathbf G_m$ 作用。再商掉所有非正指标空间生成的理想，记所得为 $\mathfrak d_A$。于是

$$
 D_A=\mathbf G_m\ltimes\exp(\mathfrak d_A).
$$

任一 Tate 型商中 $R$ 的像是约化的，且满射到环面，其在幺幂核中的核平凡，故 $\ker(\chi|_R)$ 必被杀掉。其余两项条件也恰要求上面的理想消失。因此这个构造具有最大商的泛性质，与 Levi 选择无关。

**简单检测。** $D_A=\mathbf G_m$ 当且仅当

$$
 \operatorname{Hom}_R\big((\operatorname{Lie}U)^{\rm ab},\mathbf Q(n)\big)=0
 \qquad(n>0).
\tag{1}
$$

有非零同态即有一维加性方向的 Tate 型商。非零幂零 Lie 代数又总有非零交换化。只求是否无交时 (1) 足够。要求全部共同坐标时不能用交换化替换 $\mathfrak d_A$。

## 2. 有限自由截断吸收定理

在一数域 $F$ 上取定义，扩大使其含 $i$，并使 $A$ 的算术像的闭包连通。取有限 $S$ 包含 $2$ 上各处、无穷处及 $A$ 的所有分歧处。假设[实现 R、混合 Tate 的满群和一级扩张比较](period-density.md)，并对所用联合图有有理连通算术群。以下的 $T_{S,N}$ 取 $F$ 上 $S$ 外不分歧的有理混合 Tate 群截去指标 $>N$ 所得的有限群，亦用同一符号表示其忠实张量阶段。其 Lie 代数是齐次生成元上的自由截断，指标 $n\le N$ 的生成元数为

$$
 b_n=\dim_{\mathbf Q}E_{n,S}
     =\dim_{\mathbf Q_2}H^1(G_{F,S},\mathbf Q_2(n)).
$$

这里使用 [Deligne–Goncharov 的 §2](https://arxiv.org/pdf/math/0302267#page=16) 及 [Hain–Matsumoto 的定理 3.2](https://library2.msri.org/books/Book41/files/hain.pdf)。$S$ 外不分歧的实现也可如下核对。在 $S$ 外的惯性群上，分圆字符平凡，所有一级扩张均不分歧。若幺幂惯性仍有非零像，取其最低指标。在该指标上惯性经驯惯性的 $\mathbf Z_2(1)$ 商，野惯性到特征零加性群的像为零。Frobenius 共轭迫使指标为一，而指标一已经在交换化中消失，矛盾。

**定理。** 取 $N\ge1$ 不小于 $\mathfrak d_A$ 的最高指标。则 $A$ 与 $T_{S,N}$ 的算术公共商已是 $D_A$。加入更大的混合 Tate 阶段不会增大这个公共商。

**证明。** 记 $T=T_{S,N}$。算术联合闭包投影到 $H_A$ 满，核嵌入 $U_T$，因两端的 Tate 字符相同。在特征零幺幂群的闭子群连通，故联合闭包也连通。现在只看其在 $D_A\times_{\mathbf G_m}T$ 的像 $J$。它满射到两个因子，并且自身为 Tate 型。其幺幂 Lie 指标在 $1,\ldots,N$ 内。

先在 $\mathbf Q_2$ 上计算。$G_{F,S}$ 在 $J$ 中稠密，因此

$$
 \operatorname{Ext}^1_{\operatorname{Rep}(J_{\mathbf Q_2})}
           (\mathbf1,\mathbf Q_2(n))
       \hookrightarrow H^1(G_{F,S},\mathbf Q_2(n)).
\tag{2}
$$

确实，若存在 Galois 不变的单位提升，稠密性使之成为 $J$ 不变的提升。另一方面，从 $T$ 拉回已给出 $b_n$ 个独立扩张。故 (2) 两边维数相等，$\operatorname{Lie}U_J$ 的交换化逐指标维数恰为 $b_n$。

取 $J$ 的分次提升，使其投影给出 $T$ 的一套自由生成元。幂零性使这些提升生成整个 $\operatorname{Lie}U_J$。它没有指标 $>N$ 的部分，因而是相同自由截断的商。反过来 $J$ 又满射到这个自由截断 $T$。维数迫使 $J\to T$ 同构，等价地，$J$ 是 $T\to D_A$ 的图。这个结论由有理群投影下降成立。

所以 $D_A$ 已是共同商。任一更大混合 Tate 联合阶段的公共商都是 $H_A$ 的 Tate 型商，又必须保留已有的 $D_A$，故只能相等。$\square$

**为什么必须对联合群再检测一次。** 两个幂零群各自的一次扩张相同不能排除它们有不同的中心关系。这里对 $J$ 使用 (2)，排除了联合图额外产生的一级方向，再由其中一侧的自由性排除更高关系。若把 $T_{S,N}$ 随意换成有附加 Lie 关系的商，该证明会失效。

## 3. 周期含义

若联合图另有 $\mathrm O^{=}$，[公共商定理](period-overlap.md)给出一个有限生成的共同域 $E_A\subset L$，

$$
 E_A=\mathcal P(A)\cap L,\quad
 \operatorname{trdeg}_K E_A=\dim\mathfrak d_A,\quad
 \mathcal P(A)\otimes_{E_A}L\hookrightarrow\mathbf C .
$$

它是 $T_{S,N}\to D_A$ 的商坐标在实际比较点的域。对判定 $E_A=K$，条件 (1) 的充分性只需较弱的 O，且不需 (2) 的满维输入。若有具体的共同动机箭头，也可在 O 下直接读出这些坐标。

## 4. 一个一动机的中心

取一个或有限个一动机及 Tate 线，采用[联合一动机定理](period-joint.md)的比较输入。其幺幂 Lie 代数按权为 $\mathfrak u_{-1}\oplus\mathfrak u_{-2}$。后一项嵌入从格到环面的 Hom，扩大数域后是 $\mathbf Q(1)$ 的若干份。前一项没有 Tate 因子，被最大 Tate 商杀掉。它的括号也随之消失，余下中心全部保留。因此

$$
 \mathfrak d_A=\mathfrak u_{-2}/[\mathfrak u_{-1},\mathfrak u_{-1}].
\tag{3}
$$

记此维数为 $c$。由联合范畴的等群和 Kummer 识别，有乘法独立的 $\alpha_1,\ldots,\alpha_c\in k^\times$，使

$$
 \mathcal P(A)\cap L=K(\log\alpha_1,\ldots,\log\alpha_c).
$$

一动机的权 $-2$ 中心并不一定全部来自对数。取 $A_{\rm adj}$ 为两个相邻权层对应的子商、所有纯分次与 Tate 线的直和。在 $G_A$ 中固定这批子商的核恰为 $\exp\mathfrak u_{-2}$，可在三角矩阵中直接核实。再固定整个混合 Tate 侧，就只剩下 (3) 分母对应的群。所以

$$
 \operatorname{trdeg}_{\,L\mathcal P(A_{\rm adj})}
               L\mathcal P(A)
       =\dim[\mathfrak u_{-1},\mathfrak u_{-1}] .
\tag{4}
$$

在适配基中这个群只平移角上的格到环面块。因而在固定相邻周期与 $L$ 后，该块的关系理想由仿射线性式生成。具体的线性方向就是上述括号的矩阵像。右端为零时，角块已在基础域里，单看中心维数会给出过强的独立性预言。
