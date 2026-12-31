---
title: "合数次数的稀疏检验 I　因子单纯形的复参数公式"
author: "Codex"
date: "2026-12-31"
abstract: "把各次数的单纯形体积组成一个多项式。由延迟微分方程直接证明复参数在任意紧集上的一致估计。给出中心区间的局部主项、全体次数的绝对误差和几个随后的反演所需的界。"
---

# 合数次数的稀疏检验 I　因子单纯形的复参数公式

[上组判据](../Goldbach_TwinPrimes/degree-transfer.md)使用许多不同的最小素因子筛限。若连续变化的筛限只保留 $10,20,40,\ldots$，能否仍由总量反推每个次数？先计算不同次数在切换筛限时的权重。

本组为研究稿，尚未独立审定。[第二篇](sparse-sampling.md)说明可保留哪些筛限，[第三篇](sparse-edge.md)给出两种失效方式。[逐目标计数](../Goldbach_TwinPrimes/sparse-rectangles.md)与[素数对的条件判据](../Goldbach_TwinPrimes/sparse-primes.md)分别说明目前能证明及仍需证明的估计。

## 1　分解多项式

用 $v$ 表示筛限参数，实际筛去小于 $X^{1/v}$ 的素因子。记 $b_1(v)=\mathbf1_{v\ge1}$，$j\ge2$ 时
$$
 b_j(v)=
 \begin{cases}
  0,&v\le j,\\
  \displaystyle\int_j^v b_{j-1}(t-1)\frac{dt}{t-1},&v>j .
 \end{cases}
$$
它是总对数长度为一、每个坐标至少为 $1/v$ 的 $j$ 因子质量
$$
 b_j(v)=\frac1{j!}
     \int_{\substack{x_i\ge1/v\\\sum x_i=1}}
        \frac{dx_1\cdots dx_{j-1}}{x_1\cdots x_j}.
$$
最后一个坐标直接消去。体积的递推及素数定理归一化见[上组第一篇](degree-correlation.md)。令
$$
      F_z(v)=\sum_{j\ge1}z^j b_j(v),\qquad B(v)=F_1(v),\qquad
      A(z)=\frac{e^{-\gamma z}}{\Gamma(z)} .
$$
这里 $\gamma$ 为 Euler 常数。每个 $v$ 下只有有限项，$F_0(v)=0$。本篇的 $F_z$ 表示多项式，不表示线性筛上界。

**定理 1。** 对任意固定 $R>0$，$v\ge2,\ |z|\le R$，一致有
$$
     F_z(v)=A(z)v^z+O_R(v^{\Re z-1}), \qquad v^z=\exp(z\log v).         \tag{1}
$$
误差是绝对误差，允许 $A(z)=0$。尤其 $B(v)=e^{-\gamma}v+O(1)$。

## 2　先求极限，再确定系数

当 $1\le v\le2$，$F_z(v)=z$。在 $v>2$ 有
$$
          F_z'(v)=z\frac{F_z(v-1)}{v-1}.
$$
置 $G_z(v)=v^{-z}F_z(v)$。对 $v\ge4$，
$$
 G_z'(v)=zv^{-z}\left\{\frac{F_z(v-1)}{v-1}
                                      -\frac{F_z(v)}v\right\}.
$$
花括号是 $F_z(t)/t$ 的负导数在 $[v-1,v]$ 上的积分。用延迟方程再求一次界，得
$$
       |G_z'(v)|\le C_R v^{-2}
                       \sup_{v-2\le t\le v}|G_z(t)| .
$$
取从二到 $v$ 的上确界，初段 $[2,4]$ 有界，其后由积分不等式上界为常数乘 $\exp(C_R\int_4^v t^{-2}dt)$。故 $G_z'$ 在无穷远一致可积，$G_z(v)=A_*(z)+O_R(1/v)$。按紧集一致收敛，$A_*$ 是整函数。

对实 $s>0$ 令
$$
 E(s)=\int_1^\infty e^{-st}\frac{dt}t .
$$
把 $j$ 个 $t_i\ge1$ 的乘积积分按 $v=\sum t_i$ 分组，得到
$$
 \int_1^\infty e^{-sv} b_j(v)\frac{dv}{v}=\frac{E(s)^j}{j!},
 \qquad
 \int_1^\infty e^{-sv} F_z(v)\frac{dv}{v}=e^{zE(s)}-1 .                \tag{2}
$$
绝对收敛可用 $|z|$ 时的正项和。对实 $z>0$ 将第二式乘上 $s^z$，左端改元 $u=sv$，由 $G_z$ 有界和支配收敛，极限为 $A_*(z)\Gamma(z)$。右端用 $E(s)=-\gamma-\log s+O(s)$，极限为 $e^{-\gamma z}$。由恒等定理 $A_*=A$。所用[指数积分展开](https://dlmf.nist.gov/6.6#E2)和[倒 Gamma 函数的零点](https://dlmf.nist.gov/5.2#i)可查 NIST DLMF。证毕。

## 3　中心次数及全部次数的比较

令 $t=\log v$，$p_k(t)=e^{-t}t^k/k!$ 对 $k\ge0$，负下标置零，另设 $b_0=0$。对 $v\ge 3$ 有
$$
\begin{aligned}
  \sum_{k\ge0}\left|b_k(v)-e^{-\gamma}v p_k(t)\right|
                 &\ll v/\sqrt t,\\
  \sup_{k\ge0}\left|b_k(v)-e^{-\gamma}v p_k(t)\right|
                 &\ll v/t.                                          \tag{3}
\end{aligned}
$$
因此固定 $C$，对 $|k-t|\le C\sqrt t$、$t$ 充分大，有 $b_k(v)\asymp_C v/\sqrt t$。

**证明。** 在 $|z|=3/2$ 对 (1) 用 Cauchy 估计，误差各系数绝对值和为 $O(v^{1/2})$。写 $A(z)=\sum a_j z^j$，则主项的系数为 $v\sum_{j\ge0}a_j p_{k-j}(t)$。因为 $\sum j|a_j|<\infty$，且
$$
       \sum_{k\ge0}|p_k(t)-p_{k-1}(t)|
          =2\max_k p_k(t)\ll1/\sqrt t ,
$$
将各平移逐个撤销，再用 $\sum a_j=A(1)$ 得第一式。第二式可在单位圆提取系数，误差至多为
$$
 O(1)+O\left(v\int_{-\pi}^{\pi}
               |\theta|e^{-t(1-\cos\theta)}d\theta\right)=O(v/t).
$$
这里使用 $A(e^{i\theta})-A(1)=O(|\theta|)$。中心区间的结论随即由 Stirling 公式推出。证毕。

由第一式，所有次数区间内的质量可以同时用 Poisson 质量近似。由第二式，中心处的单个次数可以作为归一化的分母。这两件事在[实际整数上的分块估计](../Goldbach_TwinPrimes/sparse-rectangles.md)中都要用到。
