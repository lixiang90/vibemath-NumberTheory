---
title: "联合周期猜想的等价归约与一动机情形"
author: "Codex"
date: "2027-01-01"
abstract: "给出联合 Nori 比较挠空间及实际周期闭包的基变换定理。条件性地得到一动机与全部混合 Tate 动机共同生成范畴的周期猜想。"
---

# 联合周期猜想的等价归约与一动机情形

两个范畴分别满足格洛腾迪克周期猜想，并不直接推出它们合在一起也满足。两组复数各自泛，仍可能有额外的交叉关系。本篇给出一项足够的几何条件，并计算合并时保留下来的全部关系。记号及比较假设见[三个比较群](period-inputs.md)。

## 1. 精确的归约

在 $k=\overline{\mathbf Q}$ 上的有理 Nori 范畴中，设 $\mathcal A$ 由一族对象 $A_i$ 与 Tate 线生成。记 $\mathcal T$ 为经 RN 给出的混合 Tate 子范畴。[一级扩张检测](period-density.md)保证这里可将它视为满的、对子商封闭的子范畴。假设

1. 每个 $A_i$ 的权幅至多 $2r+1$，有限联合图有相应的 O、W，且 $H_T=G_T$ 对所有混合 Tate 阶段成立。
2. $\mathcal A$ 包含 $\mathcal T_{\le r}$，即由指标跨度至多 $r$ 的混合 Tate 对象生成的范畴。

用 $G,X,Z$ 分别表示 Betti 群、比较挠空间和实际比较点的 $k$ 闭包。无限族均按有限图取逆极限。

**定理 1。** 记 $\mathcal J=\langle\mathcal A,\mathcal T\rangle$，$\mathcal C=\mathcal T_{\le r}$。则

$$
\begin{aligned}
 \mathcal A\cap\mathcal T&=\mathcal C,\\
 G_{\mathcal J}&=G_{\mathcal A}\times_{G_{\mathcal C}}G_{\mathcal T},\\
 X_{\mathcal J}&=X_{\mathcal A}\times_{X_{\mathcal C}}X_{\mathcal T},\\
 Z_{\mathcal J}&=Z_{\mathcal A}\times_{X_{\mathcal C}}X_{\mathcal T}.
\end{aligned}
\tag{1}
$$

特别地，

$$
\mathrm{GPC}_{\rm Nori}(\mathcal J)
\quad\Longleftrightarrow\quad
\mathrm{GPC}_{\rm Nori}(\mathcal A).
\tag{2}
$$

不要求先知道 $G_{\mathcal A}$ 等于连通单值群。式 (1) 最后一行是关于**实际关系理想**的结论。

## 2. 有限阶段证明

取有限个混合 Tate 对象及 Tate 线生成的阶段 $T$。令 $T_0$ 对应群商 $G_T/U_{>r}(T)$。它属于 $\mathcal C$。这里需要核对商确由小跨度表示检测。取商的幺幂 Lie 代数 $\mathfrak v$。在包络代数 $U(\mathfrak v)$ 中商掉指标 $>r$ 的部分。剩下的有限维分次空间上 $\mathfrak v$ 左乘是忠实的，因为作用到单位元即可由 PBW 读回 $x\in\mathfrak v$。积分到幺幂群再加分次环面及 Tate 线即得所需忠实表示。反向包含由指标差立刻得到。这个论证也适用于有 Lie 关系的有限商。

扩大 $A$ 的有限生成族，使 $T_0$ 的一个忠实表示已在其生成的范畴内。虽然该表示本身可能通过多次张量运算得到，下面计算权差时仍只用原有的 $A_i$。记这两个有限阶段为 $A,T$，联合阶段为 $J$。

由共同对象 $T_0$，有闭嵌入

$$
 G_J\ \subseteq\ G_A\times_{G_{T_0}} G_T.
$$

它到 $G_A$ 的投影满。核在 $G_T$ 中至多是 $U_{>r}(T)$。另一方面，算术联合群包含在 $G_J$ 中。[高权提升引理](period-window.md)使算术群在固定 $A$ 后的核已包含整个 $U_{>r}(T)$。因此两个核相同，得到群等式。一个 $T$ 中对象若也属于 $A$，其表示必杀掉这个核，遂得到范畴交。比较挠空间的等式可在选取一个公共比较点平凡化后检验，再忠实平坦下降。

最后，$Z_J$ 包含通过实际点的整条 $U_{>r}$ 轨道，这是 O。对每个 $u\in U_{>r}(k)$ 和每个在实际点消失的 $k$ 正则函数 $f$，$f(u\,\cdot)$ 也在实际点消失，故在整个 $Z_J$ 消失。由 $k$ 点稠密得 $Z_J$ 对该群稳定。挠空间映射 $X_J\to X_A$ 的纤维是该群的陪集。可在 $X_T$ 的对数坐标中线性分裂商投影，从而

$$
 X_J\simeq X_A\times\mathbf A^{m},\qquad
 m=\sum_{n>r}\dim\mathfrak u_n(T).
$$

在这种平凡化下，稳定闭集是它在零截面上交集与整个仿射空间的乘积。它投影到 $X_A$ 为闭集，既含实际点，也包含于 $Z_A$，因而就是 $Z_A$。特征零下这里取的闭包均约化，得到关系理想的等式。特别有

$$
 \dim X_J-\dim Z_J=\dim X_A-\dim Z_A .
\tag{3}
$$

每一个有限图均可这样扩大，故得到 (1) 和 (2)。$\square$

**变式。** 若每个生成对象有规定的权集合形状，且 $\mathcal A$ 已包含[相应的 Tate 路径测试对象](period-gaps.md)，则可将 $U_{>r}$ 换成对应的理想子群，证明逐字使用同一个核与纤维论证。有限阶段先取自由截断再投影即可。

## 3. 联合一动机与混合 Tate 动机

记 $\mathcal A_1$ 为 $k$ 上所有 Deligne 一动机生成的有理 Nori 张量范畴。一动机的权为 $0,-1,-2$ 的子集。指标跨度一的 Tate 对象由 Kummer 扩张、Tate 线和直和子商生成。具体地，将两个分次分别取基，扩张由 $\operatorname{Ext}^1(\mathbf1,\mathbf Q(1))$ 中的一个矩阵给出，各项是代数数的乘法类。逐项推拉及 Baer 和恢复原矩阵。Kummer 对象 $[\mathbf Z\to\mathbf G_m]$ 本身就是一动机。

**推论 2。** 假设 O、R、RN，Kummer 识别在 RN 下相容，并使用下述一动机比较定理。则格洛腾迪克周期猜想对 $\langle\mathcal A_1,\mathcal T\rangle$ 的每个对象成立。两类对象的共同张量子范畴正是 $\mathcal T_{\le1}$，周期域在线性无交意义下恰好共享

$$
 K(\log\alpha:\alpha\in k^\times).
$$

**证明。** [André 的一动机定理](https://arxiv.org/abs/1807.09121)把有限个一动机之和的 Nori 群识别为其 Mumford–Tate 群。[OpenAI 一动机比较定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-Mumford-Tate-conjecture-for-abelian-varieties-December-11-2026/build/main.tex#L158-L169)在数域上把该群的 $2$ 进扩标识别为连通单值群。每个有限图可降到数域，故由 O 得 $\mathrm{GPC}(\mathcal A_1)$。W 由三个纯分次的 Frobenius 权得到。取 $r=1$ 应用定理 1，再用[交域定理](period-window.md)。对子范畴和单个对象，泛性沿比较挠空间的满射下降。$\square$

此处一动机的绝对结论另见 [Long–Le Blanc 的研究](https://hexagonmath.org/2612.01652v1)，纯阿贝尔与混合 Tate 的情形可比较 [Goel 的研究](https://hexagonmath.org/2612.01638v1)。本推论保留了两侧共同的 Kummer 层，无需使用高指标路径生成。对一个指定的一动机，实际重合可以更小，见[共同扩张判据](period-overlap.md)。

## 4. 对几何周期猜想的意义

取 $\mathcal A=\mathcal B(D,j;c_0,c_\infty)$。[双边界定理](period-level.md)的 Nori 版本在 RN 和路径输入 P 下给出定理 1 的第二条件，第一条件由同一权计算得出。于是此几何族与全部混合 Tate 合并，**缺少的关系数及关系理想只来自原几何族**。若只掌握数值上的 $L_r\subset B$，则可以使用域交公式，但这一步本身不能提供 Nori 范畴共同的对象。

例如维数 $D=2$ 的所有光滑对仍可能有尚未检测的非 Tate 动机关系。式 (2) 保留了这一问题，不能据此宣布任意曲面或一般 Nori 动机的格洛腾迪克周期猜想成立。另一种针对剩余问题的精确判据见[单纯对象与一次扩张](period-criterion.md)。
