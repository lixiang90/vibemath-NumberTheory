---
title: "单环的有限群标签与同时分离有限个素数的换层"
author: "Codex"
date: "2027-01-01"
abstract: "用同步平移不变的光滑函数和有限个返回权描述单环输出。给定有限多个素数，对次数为 n 的底域构造相对次数不超过 2ⁿ 的 Galois 加细，使每个指定素数上的全部同步不变光滑密度都提升到最大根幂。"
---

# 单环的有限群标签与同时分离有限个素数的换层

单环可以在一个有限 Galois 层上识别哪些圆分量？[三价闭环合成](loop-synthesis.md)解决了时间变量的限制，剩余限制只在有限群标签上。下面还将给出解除这种限制的一次有限换层，次数界与所选素数的个数、外端数目和光滑函数都无关。

## 一、固定层上的描述

取有限 Galois 扩张 $F/\mathbb Q$，$G=\operatorname{Gal}(F/\mathbb Q)$。以下只讨论有限素数 $p$。$X_{p,F}$ 是若干个周期同为 $l=f_p\log p$ 的时间圆，带整体不变概率 $u_p$。令
$$
              \mathcal I_{p,d}(F)=
       C^\infty(X_{p,F}^d)^{\mathbb R}\,u_p^{\otimes d},
$$
其中 $\mathbb R$ 同时平移所有坐标。对于 [点接触公式](marked-cycles.md)中的每一返回 $a=(T,g)$，以 $w_a(x)$ 记该位置上 $L_x$ 的系数，包括零时间减去的单位项。它是圆分量的函数。在有限多个分量上，所有这些函数张成有限维空间。

固定 $\boldsymbol\gamma\in G^d$，给一个同步不变的 $l$ 周期光滑函数 $f(y_1,\ldots,y_d)$，令
$$
  C(a,\boldsymbol\gamma,f)=
    \big((x,\mathbf y)\mapsto((y_i,\gamma_i)x)_i\big)_*
        \left(w_a(x)\,du_p(x)\ f(\mathbf y)\prod_i dy_i/l\right).
 \tag{1}
$$
令 $\mathcal L_{p,d}(F)$ 为这些测度的线性张成，包含于 $\mathcal I_{p,d}(F)$。

**命题 1。** 一个无标记单环的输出在 $X_{p,F}^d$ 上属于 $\mathcal L_{p,d}(F)$。反过来，对 (1) 的任意有限和，延零再逐位置中心化后，均属于 $U_d$。当 $p$ 完全分裂且 $G$ 非平凡时，给 $X_{p,F}$ 选原点写成 $(\mathbb R/l\mathbb Z)\times G$，则 $\mathcal L_{p,d}(F)$ 恰为还对**同时右乘** $G$ 不变的同步不变光滑密度。

**证明。** 前两句分别是[单环化约及合成引理](loop-synthesis.md)的两个方向。完全分裂时，各圆的惯性和 Frobenius 标签均平凡，零时间没有贡献，非零返回权为常数。这里也可直接用[第 I 篇的第一次返回分布](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26343-L26357)及[接触的地方描述](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26277-L26287)。于是群分布只是在 $(\gamma_i g)_i$ 上均匀取 $g$。这些轨道的不变概率张成同时右乘不变的全部群标签，选 $T=\log p$ 的非零系数即可。时间变量用任意同步不变 $f$，与群标签独立，得末句。$\square$

此处的右乘是由选定原点产生的、与左群作用交换的置换。变更群原点只会同时共轭这族置换。它在 $G$ 非交换时与外端对应中的左乘有区别。

## 二、用一个二次扩张同时作局部选择

用 $p$ 上的 $F$ 地方 $v$ 来指定一支圆。将 $E/F$ 记为加细，其中 $E/\mathbb Q$ 仍为有限 Galois 扩张。写 $q:X_{p,E}\to X_{p,F}$ 为投影。称一个非零时间返回在 $F$ 上选中 $v$，若在大层它有非零接触质量，且所有有质量的圆都投到 $X_{v,F}$ 上。

**引理 2。** 给定非空有限素数集 $S$ 及每个 $p\in S$ 上的一个 $v(p)$，存在同一个 $E$ 满足
$$
                          [E:F]\le 2^{[F:\mathbb Q]} .
 \tag{2}
$$
对每个 $p\in S$，有一个在 $F$ 上选中 $v(p)$ 的返回，时间可取 $f_{v(p)}\log p$。不要求 $p$ 在 $F$ 上未分歧。

**证明。** 在每个指定的 $v(p)$ 的剩余域选一个首一不可约二次多项式。在同一个 $p$ 上的其余地方选 $X(X-1)$。这些多项式都是可分的，包括特征二。不可约二次多项式的存在也可由二次剩余域扩张中不在原域的一个元素得到。对两个系数分别作中国剩余，得到 $\mathcal O_F[X]$ 中的首一二次多项式。它由任一个不可约约化即知不可约。添一根得到二次 Galois 扩张 $K/F$。由 Hensel 提升，在每个指定地方为未分歧二次，在其余上述地方分裂。

取 $K$ 的所有 $\mathbb Q$ 共轭的合成域 $E$。它在 $\mathbb Q$ 上 Galois，至多是 $[F:\mathbb Q]$ 个二次扩张在 $F$ 上的合成，得 (2)。各共轭扩张在所涉各个 $F$ 地方均未分歧或分裂。取 $w\mid v(p)$，令 $g\in D_w(E/F)$ 为其相对算术 Frobenius。它在 $K$ 上非平凡，且作为 $E/\mathbb Q$ 的局部元素，在剩余域上作用为 $p^{f_{v(p)}}$ 次幂。因此
$$
                        (f_{v(p)}\log p,g)
$$
是 $w$ 上的正时间返回并有正质量。这里用[有限层返回的支撑](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26343-L26357)及[正时间切片的证明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26368-L26385)。若 $w'$ 在同一 $p$ 上却不在 $v(p)$ 上方，那么 $K$ 在其下方的 $F$ 地方分裂。$g$ 固定 $F$ 且在 $K$ 上非平凡，不可能稳定 $w'$。于是接触支撑只投到指定圆。$\square$

这个构造只要求选择一个低层圆，不要求选择大层的一支单独圆。它与[第 I 篇区分两个延拓的论证](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26300-L26327)有相近的局部目的。

## 三、最大根幂上的有限实现

用 $t$ 表示逐位置推前，$j$ 表示[逐位置均匀提升](marked-motives.md)。它们都与外部一次投影交换。$\Pi_F,\Pi_E$ 分别表示相应的中心化。

**定理 3。** 对引理 2 的同一个加细，任意 $p\in S$、任意 $d\ge1$ 都有
$$
           t\,\mathcal L_{p,d}(E)=\mathcal I_{p,d}(F),\qquad
           j\Pi_F\mathcal I_{p,d}(F)\subseteq U_d(E).
 \tag{3}
$$
后一式先延零再中心化。

**证明。** 推前保持同步不变性，有限圆覆盖上的光滑密度仍光滑。反向固定一组输出圆 $v_1,\ldots,v_d$。用引理 2 的返回，测度 $w_a(x)\,du_p(x)$ 推到低层是指定圆上的非零常数乘不变概率。因为接触权为非负且正质量，并且在每个圆上恒定。

在低层选 $\gamma_i$ 将指定圆送到 $v_i$，再任意提升到大层。各 $\gamma_i$ 与时间平移交换，用它们传递原点，或把原点差吸收到时间函数中。低层各圆有相同周期，小层同步不变光滑密度在这组圆上由一个同步不变函数表示。将其按自然时间覆盖拉回大周期，再除以先前的非零常数，作为 (1) 的 $f$。推前 (1) 得到的时间平均不改变这个函数，群标签恰好在所选输出圆上。这就得到任意指定分量，再将有限个分量相加。

取大层原像 $\nu$。由命题 1，$\Pi_E\nu\in U_d(E)$。设 $N=\operatorname{Gal}(E/F)$，则
$$
       j\Pi_F t\nu=jt\Pi_E\nu
          =\frac{1}{|N|^d}\sum_{\mathbf g\in N^d}
                                  \mathbf g\,\Pi_E\nu.
$$
各端上的群作用保权，所以右侧仍在 $U_d(E)$。这证明了第二式。注意此处用各位置**独立**的平均。$\square$

定理 3 没有说每个大层密度都能在该大层由单环产生。它的对象是小层上给定的密度及其提升。由此可[计算允许换层后的根过滤](mixed-descent.md)，还可构造[固定层与换层后过滤不一致的实例](mixed-jump.md)。

[闭环合成](loop-synthesis.md) · [混合动机导读](mixed.md)
