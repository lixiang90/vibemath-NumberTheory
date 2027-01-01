---
title: "素数对的带符号检验 II　反射和短区间中的例外偶数"
author: "Codex"
date: "2027-01-01"
abstract: "利用平移向量的近似正交和对数余项的二次矩，估计每个短区间中带符号检验与哥德巴赫偏差不符的偶数个数。区分指定偶数、短区间和全部偶数的结论。"
---

# 素数对的带符号检验 II　反射和短区间中的例外偶数

固定 $\sqrt X\le x\le X$，研究
$$
     n\in(x,2x],\qquad m=N-n,\qquad
                 5x/2\le N\le7x/2,\quad 2\mid N .
$$
用[差二篇](signed-pairs.md)的 $E_{st}$，取 $h=N,\sigma=-1$。两端的指定类都是 $N$，区间可以不同。记 $P_N=[\Theta,\Theta]/(x\mathfrak S(N))$。本篇允许例外偶数，结论没有给出逐偶数素数表示。

## 1　短区间中的检验误差

令 $L_X=\log X$，$\delta>0$ 取自[短约数平移定理](../算术张量几何与合成算术上同调/signed-shift.md)，$S_*=\delta\log L_X$。取 $4\le s,t\le S_*$，可随 $x$ 改变，在同一短区间内固定。令 $H=L_X^{10\delta}$。

**定理 1。** 除去一组对数测度比例 $O(L_X^{-\delta})$ 的尺度，其余每个 $x$ 和每个长度 $H$ 的区间中，满足中央范围且
$$
        \left|\frac{E_{st}+E_{ts}}2-(1-P_N)\right|>\epsilon         \tag{1}
$$
的偶数，至多有
$$
                    O_\epsilon((1+s)(1+t))
                         =O_\epsilon((\log\log X)^2)                \tag{2}
$$
个。这里 $\epsilon>0$ 固定。取 $s=t$ 即为对单权、单切口的检验。若沿预先选定的有限闭路作平均，可逐边删去例外，常数允许依赖边数。不能先让每个 $N$ 独立挑选任意切口，再沿用同一个例外数上界。

**证明。** [差二篇式 (3)](signed-pairs.md)在估计双余项之前也适用于反射。对换切口后，(1) 中的差恰为
$$
                 \frac{[H_s,H_t]}{x\mathfrak S(N)}+o(1) .
$$
余项对整个范围一致。对其中一个方向，取短区间中任一合适偶数 $N_0$，写 $N=N_0+j$。设
$$
       f(u)=\mathbf1_{N_0-u\in(x,2x]}\,H_t(N_0-u),\qquad
       b_j(u)=H_s(u+j),\qquad u\in [x/3,3x].
$$
区间外的 $f$ 置零。内积就是 $\sum_{n\in I}H_t(n)H_s(N-n)$。由[同点内积](../算术张量几何与合成算术上同调/signed-gram.md)及平移定理，
$$
 \|f\|^2\ll x(1+t),\qquad \|b_j\|^2\ll x(1+s),\qquad
    |\langle b_j,b_k\rangle|\ll xL_X^{-\delta}\quad(j\ne k).
$$
所有允许的小位移共用同一组好尺度，$N_0$ 只出现在 $f$ 中。若有 $r$ 个 $j$ 的内积绝对值超过 $c\epsilon x$，取正负系数使它们同号，应用 Cauchy 得
$$
   r^2\epsilon^2 x^2\ll x(1+t)
             \{rx(1+s)+r^2 x L_X^{-\delta}\}.
$$
因 $(1+t)L_X^{-\delta}=o(1)$，可吸收最后一项，得到 (2)。对另一方向交换 $s,t$。偶数的 $\mathfrak S(N)$ 有统一的正下界，故两个方向的例外取并即可。证毕。

## 2　一个固定模数段只剩有界多个例外偶数

对数权造成的 $(1+s)(1+t)$ 不是所有读数都需要。考虑[分段矩阵](../Elliott–Halberstam/signed-matrix.md)的任意一对预定指标 $j,k$，$4\le j,k$ 且 $j+1,k+1\le S_*$。固定任一方向，使用 $J_k^{\rm band}=f_k+g_k$。在定理 1 的好尺度上，任一长度 $H$ 的区间中满足
$$
    \left|\sum_{q\in\mathcal Q_j}\mu(q)
                    \Delta_{J,q}(J_k^{\rm band};N)\right|>\epsilon x
$$
的合适偶数至多 $O_\epsilon(1)$ 个。由[剩余类第一篇 (6)](../Elliott–Halberstam/signed-local.md)，只需估计 $g_j,g_k$ 的反射相关。上述证明中这两个函数的范数平方均为 $O(x)$，所以结论成立。

这与逐目标的矩阵界可以交叉使用。对某个指定 $N$，矩阵界允许每一列上有界多个坏段。对指定的一段与一列，本节允许每个短区间有界多个坏 $N$。二者都允许一个事先给定的三元组 $(N,j,k)$ 例外。

## 3　全部中央区间中的例外

这里给出不需例外尺度的较长区间版本。对任意 $0<\alpha<1/3$，可取 $S_*=\alpha\log x$，$s,t\in[4,S_*]$ 固定于该尺度。任给 $A>0$，每个充分大的 $x$ 上，整个中央范围内满足 (1) 的偶数，至多 $O_{\epsilon,A}(xL^{-A})$ 个。

事实上对任一端点区间 $J\subset[x/2,5x/2]$，
$$
      \sup_\theta\left|\sum_{u\in J} H_s(u)e(\theta u)\right|
                                 \ll_B xL^{-B}
$$
对任意 $B$ 成立。先固定 $v\le e^s$，对 $u=vd$ 用 [Davenport 的 Möbius 指数和界](https://www.numdam.org/item/10.5802/aif.2401.pdf#page=4)。此时 $x/v\gg x^{1-\alpha}$，对数权分部求和和 $\sum 1/v$ 至多损失固定对数幂。取一端区间为 $I$，另一端为整个 $[x/2,5x/2]$，对卷积用 Parseval，平方和至多为第一个指数和的上确界平方乘另一个权的二次矩 $O(xL)$。最后按阈值 $c\epsilon x$ 计数即可。这一全区间结论允许例外集中在极短区间内。

## 4　何时能推出素数表示

若一组目标上 $(E_{st}+E_{ts})/2\le1-2\epsilon$，则在 (1) 未发生的目标上 $P_N\ge\epsilon$，从而有至少常数乘 $\epsilon x\mathfrak S(N)/L^2$ 个中央有序素数对。这个前提仍未证明。即便得到该前提，定理 1 仍保留每段内可能存在的例外。[上组的反射方法](bridge-goldbach.md)处理的权需要先筛去小素因子，本篇直接用短约数的平方因子展开和二次矩，例外数因此有不同的量级。
