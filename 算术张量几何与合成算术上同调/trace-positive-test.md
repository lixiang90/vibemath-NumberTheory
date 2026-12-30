---
title: "素数图的条件配对 XLIII　例外零点存在时的正测试函数"
author: "Codex"
date: "2026-12-30"
abstract: "把 Green 对移位素数的零点选择用于非负周期多项式。证明在例外导子的倍数上，对真素数加权的总量与有限同余模型的期望比较时，可以在上界中保留例外实零点的衰减因子。条件只涉及各项的周期和展开系数，与整体周期无关。"
---

# 素数图的条件配对 XLIII　例外零点存在时的正测试函数

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

[前一组工作](trace-midpoint-jets.md)从高处的 ζ 零点恢复单个位置。本组反过来问，低处一族特征零点能否选出很少的移位，使它们对任意整数集都有效？我们的目标是[第四十六篇](trace-shifted-primes.md)的短差表。先解决一个定量问题。若对带符号的核按绝对值抽样，代价受总变差控制。在例外实零点存在时，上、下界都必须记下同一个小因子。

以下用 [Ben Green 的论文](https://arxiv.org/pdf/2206.08001)（下称 G）的编号。用到的输入包括 G 的引理 5.10、命题 7.7 和引理 7.8。无需假设黎曼猜想或排除例外零点。

## 1　公共参数

令 $N$ 为充分大的整数，$L=\log N$。取 G 命题 7.7 中 $\sigma_0=1/48$ 的尺度
$$
             N^{c_*}\le T\le N^{1/120},\qquad c_*>0
$$
及常数 $M$。设 $\rho_j=1-\sigma_j+i\gamma_j$ 是本原导子 $q_j\le T$、$|\gamma_j|\le T$、$\sigma_j\le1/48$ 的 Dirichlet 零点，按重数列入。极点 $1$ 单独处理。令 $c_i=100^{-i}$。使用以下两个选项中成立的一个。

在通常情形，$\sum_j N^{-\sigma_j/16}\le 1/(2M)$。令 $q_*=1,\ G_*=1$。

在例外情形，第一个零点是实特征的单实零点，$q_*=q_1\le T^{c_3}$，且
$$
 N^{-\sigma_1/16}+2M\sum_{j\ge2}N^{-\sigma_j/16}\le1 .
$$
在此情形取 $G_*=1-N^{-\sigma_1/16}$。由 G 引理 7.8 的有效界，
$$
                G_*\gg\min(1,\sigma_1 L)\gg T^{-c_3}.
$$
记 $w(n)=(n/Y)^{-1/2}e^{-n/Y}$，$Y=N/(2L)$，$S=\sum_{n\le N}w(n)\asymp Y$。设 $\lambda(p)=\log p$，在非素数处为零。

## 2　测试函数和有限平均

设 $F(n)\ge0$ 对所有整数成立，且有展开
$$
 F(n)=\sum_{\nu} a_\nu\mathbf1_{n\equiv b_\nu\bmod m_\nu},
 \quad m_\nu\le T^{1/3},\qquad
                    \sum_\nu |a_\nu|\le T^{1/3}.                   \tag{1}
$$
系数允许有符号。再要求 $F$ 支撑在 $q_*\mid n$ 上。记
$$
       \mathcal E(F)=\operatorname{Av}_n
              F(n)\prod_{p\le T}\frac{\mathbf1_{p\nmid n+1}}{1-1/p}.
$$
$\operatorname{Av}$ 是在任一公周期上的均匀平均。等价地，各素数幂处独立取均匀剩余类，条件为 $n+1$ 可逆。故单个同余指标的均值为 $\mathbf1_{(b_\nu+1,m_\nu)=1}/\varphi(m_\nu)$。

**定理 1。** 在上述条件下
$$
 \boxed{\displaystyle
    \sum_{n\le N}w(n)\lambda(n+1)F(n)
       \ll S G_*\,\mathcal E(F)+N T^{-1/2}.}                       \tag{2}
$$
不需要公周期小于 $N$。幂次 $1/3$ 和 $1/2$ 均留有余量。

## 3　各零点的系数

先取 $N^{1/2}\le x\le N+1$，计算 $2\le m\le x$ 上 $\Lambda(m)F(m-1)$ 的和。在每项同余上用特征正交和 [G 式 (5.17)](https://arxiv.org/pdf/2206.08001#page=22)，取参数 $Q=T$。若类不可逆，非零项只能来自模数素因子的幂，其总和为 $O(L^2)$。可逆类上，每个本原特征在每个被其导子整除的模数上恰诱导一个特征。得到
$$
  x\mathcal E(F)-\sum_j \frac{x^{\rho_j}}{\rho_j}\,C_j
                + O\big(x N^{o(1)}T^{-2/3}\big),                  \tag{3}
$$
其中
$$
 C_j=\sum_{\nu:q_j\mid m_\nu} a_\nu
 \frac{\overline{\chi_j(b_\nu+1)}\mathbf1_{(b_\nu+1,m_\nu)=1}}
      {\varphi(m_\nu)}
       =\mathcal E\big(F(n)\overline{\chi_j(n+1)}\big).
$$
第二个等号由本原性成立。在单位群上按模 $m_\nu$ 条件化，若特征在投影核上平凡，其导子必须整除 $m_\nu$。这里可先把公周期扩大到所有导子和各项周期的公倍数。误差用 $x^{-1/48}\le N^{-1/96}\le T^{-1}$ 及 (1) 即得。

关键点是先在同一个 $j$ 上合并所有项，再用非负性，
$$
          |C_j|\le\mathcal E(F),\qquad
             C_1=\mathcal E(F)\quad\text{（例外情形）}.
$$
后一等式来自 $q_*\mid n$。因此 (3) 中极点和例外零点之和至多为 $O(xG_*\mathcal E(F))$，因为 $1-x^{-\sigma_1}\ll G_*$。其余零点用 $|\rho_j|^{-1}\le48/47$ 和 $x^{-\sigma_j}\le N^{-\sigma_j/16}$，总贡献也在此界内。没有用一个有正负号的筛展开的绝对系数和去放大这部分。

## 4　加权及边界

$w$ 递减，$\lambda\le\Lambda$，对 $m=n+1$ 用上段的前缀上界作分部求和，所得系数总尺度为 $O(S)$。$n\le 2\sqrt N$ 也可直接估计，用 $\|F\|_\infty\le T^{1/3}$，损失至多 $O(T^{1/3}L N^{3/4})$。这和 (3) 中的误差都被 $NT^{-1/2}$ 吸收，证明 (2)。

若 (1) 的系数范数为 $T^{a+o(1)}$、$a<1/3$，仍用同一结论。接下来在[平滑筛估计](trace-smooth-sieve.md)中，测试函数将同时容纳 $n$ 的正因子权和 $n-1$ 的筛除条件。在[阻尼核](trace-damped.md)中，$G_*$ 也会出现在总质量的下界里。
