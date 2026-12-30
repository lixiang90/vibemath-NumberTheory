---
title: "素数图的条件配对 XXX　多元配对的孤立点与容量阈值"
author: "Codex"
date: "2026-12-30"
abstract: "在一个素数标号同时决定多个伙伴时，证明各部各小素数类型中的度数服从带局部随机强度的 Poisson 极限。给出可求积的全部矩、达到最大局部容量的必要条件及产生正比例配对的充要尺度。"
---

# 素数图的条件配对 XXX　多元配对的孤立点与容量阈值

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

继续使用[第二十九篇](trace-hypermatching.md)的 $k$ 部超图、局部规划值 $\rho$ 及 $\lambda_k=s/B^{k-1}$。每个根顶点的度数是它所在的真实配对数，不使用任何删边或配平权。

## 1　从一个端点看到的局部强度

固定第 $i$ 部及其模 $M$ 的一个单位类型 $b$。在 $p\nmid q$ 各处取真实素数值 $U_p$。在 $p\mid M$ 的地方固定为 $b$ 的相应坐标，其他地方独立地均匀取非零值。定义 $x_p=\sigma_i(U_p-h_i)$，令
$$
 \begin{aligned}
 R_{i,p}(U_p)
     &=(1-1/p)^{1-k}\,\frac1{p-1}
        \#\{z\in\mathbb F_p^\times:
             l_t(x_p+(c_t-c_i)z)\ne0\ \text{对每个 }t\ne i\},\\
 R_i&=\prod_{p\nmid q}R_{i,p}(U_p).
 \end{aligned}                                                       \tag{1}
$$
若某处为零，取整个乘积为零。

**定理 1。** 当 $\lambda_k$ 有界，在第 $i$ 部类型 $b$ 的顶点里均匀选根，其度数分布与先抽 $R_i$ 再抽 $\operatorname{Pois}(\lambda_k R_i)$ 的分布的总变差距离趋于零。所有例外规模沿用第二十九篇。各处的参数可随 $X$ 改变。

## 2　为什么可以使用全部固定阶矩

对 $p$ 大于[第二十七篇](trace-profiles.md)中的固定界，各 $c_t$ 模 $p$ 互异。给定根坐标 $x_p$，每个其他部禁掉一个 $z$。禁去零或两个禁值相同，各自至多对应一个根坐标，后一断言因为斜率差 $c_t-c_i$ 两两不同。除 $O_k(1)$ 个根值外，恰禁去 $k-1$ 个不同非零值。因此
$$
           |R_{i,p}-1|\ll_k 1/p,\qquad
             \mathbb E|R_{i,p}-1|\ll_k 1/p^2.
$$
第一式在一般根值上可加强为 $O_k(p^{-2})$。这证明 (1) 的乘积几乎处处收敛。对正整数 $j$，用逐点上界处理 $p\le\max(j,\max\mathcal B)$ 的因子，对更大的素数用
$\mathbb E|R_{i,p}^j-1|\ll_k j/p^2$，得
$$
                   \mathbb E R_i^j
                    \le \left(C_k(\log(j+2))^{k-1}\right)^j.        \tag{2}
$$
固定斜率也允许进入常数。因此 $R_i$ 的指数矩对每个固定正参数有一致上界。随机强度为有界倍 $R_i$ 的 Poisson 变量也有此性质。

## 3　度数的阶乘矩

以 $(D)_j=D(D-1)\cdots(D-j+1)$ 表示下降阶乘。对每个固定 $j\ge1$，有
$$
                  \mathbb E(D)_j
                =\lambda_k^j\left(\mathbb E R_i^j+o(1)\right).      \tag{3}
$$
事实上，按[第二十九篇第 4 节](trace-hypermatching.md)固定 $j$ 个互异标号。因为所有标号都是大素数，$1+j(k-1)$ 个方向仍两两不同。同一计算适用于任意固定 $j$。这次不加配平权，不指定每条边的类型，只固定根的类型。先截到固定 $y$，尾的平均误差为 $O_{j,k}((\log(2y))^{O_{j,k}(1)}/y)$。给定根在这些素数处的值后，各标号在每处独立取单位。每加一条边便乘 (1) 的截断积。根的 $1/T$ 与类型顶点数中的同一因子相消。对根的类型以外的剩余类平均，再用第 2 节的矩估计令 $y\to\infty$，得到 (3)。

严格处理随 $X$ 改变的分布时，可任取子列，再令 $\lambda_k$ 收敛，$S_q,b$ 固定，$q,h_i$ 在每个固定素数处的剩余类最终稳定。(1) 的各固定矩沿此子列收敛，由 (2) 确定唯一的混合 Poisson 极限。实际度数由 (3) 一阶紧，较高一阶矩保证对应低阶矩一致可积。故其任一极限都有上述全部矩，必为同一分布。两边均在非负整数上，逐点收敛到总质量一的分布即给总变差收敛。由子列准则和[第二十一篇第 7 节](trace-branches.md)的对角选择，定理得证。

## 4　两个不同的阈值

**定理 2。** 在 $\rho>0$ 的参数列上，
$$
 \begin{aligned}
 \liminf \nu_k/V>0
              &\ \Longleftrightarrow\quad \liminf\lambda_k>0,\\
             \rho-\nu_k/V\longrightarrow0
              &\ \Longleftrightarrow\quad \lambda_k\to\infty .
 \end{aligned}                                                       \tag{4}
$$
这里 $\rho$ 可变，但其正值只有有限种。若 $\rho=0$，已经没有可用的类型边。

**证明。** 当 $\lambda_k\le C$ 时，每个类型上的孤立点比例由定理 1 与 Jensen 至少为
$$
             \mathbb E e^{-\lambda_k R_i}+o(1)
                       \ge \exp(-C\mathbb E R_i)+o(1)\ge c(C)>0 .
$$
按[第二十九篇第 2 节](trace-hypermatching.md)的上界证明，所有容量可同时乘 $1-c(C)$，所以 $\nu_k/V\le(1-c(C))\rho+o(1)$。结合该篇主定理，得第二个等价式。若 $\lambda_k\to0$，由 (3) 的一阶矩，边数 $o(V)$。

余下只需考虑 $0<c\le\lambda_k\le C$。选择一条允许的类型边，它在所给根类型条件下的标号剩余类概率为 $1/T$。大素数处的局部平均至少为 $1-O_k(1/p^2)$，且逐处严格正。故某个类型的 $\mathbb E R_i$ 有一致正下界，由 (3) 知边数 $m\gg V$，且 $\sum_v D_v^2\ll V$。随机排列所有边，保留比一切相交边都早出现的边。对每条边 $e$，其入选概率至少为 $1/\sum_{v\in e}D_v$。Cauchy 给出可选的边数至少为
$$
              \sum_e\frac1{\sum_{v\in e}D_v}
                         \ge \frac{m^2}{\sum_vD_v^2}\gg V .
$$
沿子列再用 $\lambda_k\to\infty$ 的结论，得第一个等价式。证毕。

由素数定理，(4) 对应于 $H$ 与 $B^{k-1}\log H$ 的比值。它给出何时有正比例、何时达到全部局部容量。在有限正比值下，本篇没有求出一般 $k\ge3$ 的精确最大匹配曲线。[共用偏移素数的和与差](../Goldbach_TwinPrimes/trace-triples.md)将 $k=3$ 的局部容量完全算出。
