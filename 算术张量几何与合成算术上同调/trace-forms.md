---
title: "素数图的条件配对 XI　短区间 Fourier 下界怎样控制整张二分图"
author: "Codex"
date: "2026-12-30"
abstract: "用 Grimmelt 的局部 Fourier 估计，给长变量与短变量之间的真素数条件一个非负下界模型。对任意固定简单二分图，长边一侧和短边一侧都可分别施加任意联合选择，允许对数幂的稀疏性。逐边证明不乘两个有符号下界权。"
---

# 素数图的条件配对 XI　短区间 Fourier 下界怎样控制整张二分图

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

考虑两组变量 $u_1,\ldots,u_r$ 和 $t_1,\ldots,t_s$。每条边 $ij$ 要求
$$
                   a_{ij}u_i+b_{ij}t_j+c_{ij}
$$
是素数。我们希望同时保留两类任意限制。例如先指定哪些**整组**短偏移可以使用，另指定哪些**整组**大素数允许进入表示。允许每一侧内部有任意相关，是下面算子估计的一个用处。

## 1　输入的准确范围

用 $\lambda(n)=(\log n)\mathbf1_{\mathbb P}(n)$，在非正处取零。$Y\to\infty$，$L=\log Y$，$e(x)=\exp(2\pi i x)$，$\widehat f(\alpha)=\sum_n f(n)e(n\alpha)$。取固定小量 $\eta>0$，令
$$
        H_0=Y^{1/9+2\eta},\qquad R=L^B,\qquad
        W_R(n)=\sum_{d\le R}\frac{\mu(d)}{\varphi(d)}c_d(n),
$$
其中 $c_d$ 是 Ramanujan 和。以下用到的解析结果是 [Grimmelt，Goldbach Numbers in Short Intervals，引理 5.1](https://arxiv.org/pdf/1910.05187#page=13) 与[引理 3.3](https://arxiv.org/pdf/1910.05187#page=8)。将原文大参数取为 $Y^{1/(21/40+\eta)}$，只用其中支撑在 $(Y,2Y]$ 的权。对任意充分大的固定 $B$，存在实权 $\nu\le\lambda$ 和常数 $c_\nu>0.05$，使
$$
 \sup_\alpha\int_{-1/H_0}^{1/H_0}
       |\widehat{\nu-c_\nu\mathbf1_{(Y,2Y]}W_R}(\alpha+\beta)|^2d\beta
                          \ll_{\eta,B} Y L^{-B}.                    \tag{1}
$$
这里 $\nu$ 在 $(Y,2Y]$ 外取零。$\nu$ 可以有负值。式 (1) 当作文献定理使用，未独立重证原文采用的 Harman 筛分解和特征和估计。不需要其另一条支撑在远端的下界权。

## 2　用小素数条件给出正模型

设
$$
          C_R(n)=\prod_{p\le R}\frac{\mathbf1_{p\nmid n}}{1-1/p}.
$$
为保持模型对多条线性式的可乘性，我们使用这个非负函数。将 (1) 的 $W_R$ 换成 $C_R$ 仍成立。

**证明。** 取任意长度不超过 $H_0$ 的区间 $I$，位置不限。由[理论 IV 引理 2 中对有限筛的计算](trace-transfer.md)，一致有
$$
   \sup_\alpha\left|\sum_{n\in I}(C_R(n)-W_R(n))e(\alpha n)\right|
                   \ll H_0 L^{-B/2}.                               \tag{2}
$$
详言之，对 $C_R$ 的容斥在 $\lceil C_B\log L\rceil$ 个素因子截断。Bonferroni 余项的区间总量至多是
$$
 \ll(\log(2R))\left(H_0
       \frac{(\sum_{p\le R}1/p)^{k+1}}{(k+1)!}+R^{k+1}\right),
 \qquad k=\lceil C_B\log L\rceil .
$$
可使此量 $\ll H_0 L^{-2B}$。展开整除条件为有理频率，分母至多 $R^k=Y^{o(1)}$，系数绝对和 $Y^{o(1)}$。每一条合并后的系数和完整展开的差为 $O(L^{-2B})$，由同一阶乘尾估计得到。完整系数在分母 $d\mid\prod_{p\le R}p$ 时是 $\mu(d)/\varphi(d)$，否则为零。将 $W_R$ 的频率并入，距 $-\alpha$ 在 $H_0^{-1/2}$ 内的约分频率至多一个，其他项总计为 $H_0^{1/2}Y^{o(1)}$。近频率若 $d\le R$ 则相消，若 $d>R$ 则用 $1/\varphi(d)\ll d^{-1/2}$，即得 (2)。

用 [Gallagher 不等式，见同文引理 3.2](https://arxiv.org/pdf/1910.05187#page=8)，把长度 $2/H_0$ 内的 Fourier 积分压到长度 $H_0/2$ 的滑动和平方总和乘 $O(H_0^{-2})$。将 (2) 施于滑动区间和 $(Y,2Y]$ 的交，至多 $O(Y)$ 个非空区间。于是得到所说的替换。这里 $c_\nu$ 一致有界也可由 (1) 得到。对 (1) 原来的 $W_R$ 版本直接用下节 (3) 的证明，以卷积在支撑上等于常数的两个区间作测试，即可得到 $\sum\nu=c_\nu\sum_{Y<n\le2Y}W_R(n)+O(YL^{-B/2})$。该 $W_R$ 总和为 $Y+O(1+R^3)$，而 $\nu\le\lambda$。

## 3　单边算子

记 $E=\nu-c_\nu\mathbf1_{(Y,2Y]}C_R$。令 $a,b$ 是非零整数，$c$ 任意。设 $G$ 支撑于长度至多 $H$ 的一个整数区间，$H\ge H_0$，$F$ 有限支撑。则
$$
 \left|\sum_{u,t}F(u)G(t) E(au+bt+c)\right|
     \ll (Y|b|H)^{1/2} L^{-B/2}\|F\|_2\|G\|_2 .                  \tag{3}
$$
二范数均为计数范数。这个估计不限制 $F$ 的位置或频谱。

**证明。** 反演后先对 $\widehat F(-a\alpha)$ 用 Cauchy，其二范数仍为 $\|F\|_2$。将圆周等分成 $M=\lceil 2|b|(H+1)\rceil$ 段 $I$。对 $G$ 平移使支撑在 $[0,H+1]$，绝对值不变。由每段均值加总变差，得到
$$
 \sum_I\sup_{\alpha\in I}|\widehat G(-b\alpha)|^2
 \le M\|G\|_2^2+
    2\|\widehat G(-b\cdot)\|_2\|(\widehat G(-b\cdot))'\|_2
 \ll M\|G\|_2^2.                                                   \tag{4}
$$
最后用 Parseval，每段上对 $|\widehat E|^2$ 用 (1) 的正模型版本，即得 (3)。上节检验总和时对 (1) 原来的误差用同一证明，取 $a=b=1,c=0,H=Y+1$，$F=\mathbf1_{[0,2Y]}$，$G=\mathbf1_{[1,Y]}$。每个 $Y<n\le2Y$ 的卷积重数恰为 $\lfloor Y\rfloor$，把 (3) 除以它即得。证毕。

## 4　同一侧可任意联合选取

**定理 1。** 设 $\mathcal G\subseteq[1,r]\times[1,s]$ 为固定简单二分图，边数为 $m$。每个 $u_i$ 在长度至多 $Y$ 的区间内，每个 $t_j$ 在长度至多 $H$ 的区间内，$H_0\le H\le Y$。在所用盒中，每条边的整数式
$$
         n_{ij}=a_{ij}u_i+b_{ij}t_j+c_{ij}\in(Y,2Y]
$$
有 $a_{ij}b_{ij}\ne0$ 及 $|b_{ij}|\le L^K$。令 $A(\mathbf u),D(\mathbf t)$ 分别为两侧的任意非负函数，各至多 $L^K$。给定 $J>0$，取充分大的固定 $B=B(J,K,r,s,\eta)$，有
$$
 \begin{aligned}
 &\sum_{\mathbf u,\mathbf t} A(\mathbf u)D(\mathbf t)
                     \prod_{ij\in\mathcal G}\lambda(n_{ij})\\
 &\qquad\ge 0.05^m
       \sum_{\mathbf u,\mathbf t} A(\mathbf u)D(\mathbf t)
                     \prod_{ij\in\mathcal G}C_R(n_{ij})
                         -O(Y^r H^s L^{-J}).                         \tag{5}
 \end{aligned}
$$
截距 $c_{ij}$ 可随尺度改变。各侧本身的变量也可以要求是素数，只须在 $A,D$ 中放入相应真素数权并调大 $K$。若各边使用不同的 $(Y_{ij},2Y_{ij}]$ 且 $Y_{ij}\asymp Y$，允许分别应用 (3)，只要 $H\ge\max H_{0,ij}$。此时每边使用自己的 $R_{ij}$。

**证明。** 任定一条边，固定其余 $r+s-2$ 个变量。剩下的各因素，包括已替换过的模型，分成只依赖 $u_i$ 和只依赖 $t_j$ 的两组。因为同一对指标只承载一条边，分离是精确的。这两个函数均非负，故在当前边可先用 $\lambda\ge\nu$，再用 (3) 换成 $c_\nu C_R$。其余因子至多是固定对数幂，$C_R\ll\log(2R)$。所以代价是 $O(YH L^{-J})$，精度预先留足。每次替换结束时所有因子重新非负。逐边重复，再用 $c_\nu\ge0.05$ 即得 (5)。

**更一般的限制。** 若额外非负权可写成固定多个因子之积，每个因子依赖的变量集合均不同时含有任何一条待换边的两个端点，则对这些因素同样可以使用上述证明。可以在没有待换边的那对变量上放入一个完整的算术条件。这个自由在[后面的应用](../Goldbach_TwinPrimes/trace-grids.md)里会保留。

## 5　无法由这一步消除的相关

若要求同一 $(u,t)$ 还同时满足 $u+2+2t$ 和 $X-u-2t$ 为素数，另一条边在固定其他变量后仍同时依赖 $u,t$。(3) 无法直接处理这一权。事实上这里两素数之和恒为 $X+2$。若把这种重边也一概允许，便会在进入证明前带入指定偶数和的二素数问题。

[下一篇](trace-tables.md)给出 (5) 的模型在任意稠密选择下的下界。[加性应用](../Goldbach_TwinPrimes/trace-minorant.md)计算共同偏移的例外数。
