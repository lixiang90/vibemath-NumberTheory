---
title: "加法图上的算术交数 VIII　用稀疏大素数层恢复总质量平方"
author: "Codex"
date: "2026-12-30"
abstract: "在任意有限复数列上，用非零位移同余边恢复总和模方。辅助素数接近列长，因而每条边的差含有一个大素因子，余因子只有对数幂大小。用非负三角核抽样和同时逼近，证明通用素数表的最小长度在常数因子内确定。"
---

# 加法图上的算术交数 VIII　用稀疏大素数层恢复总质量平方

设一列有 $N$ 个位置。只允许读取两个不同位置上的乘积，能否估计全列总质量的平方？这里再加一个限制，两个位置的差必须被一张很短的表中的某个大素数整除。这是对[第一篇的非水平相交](graph-intersection.md)提出的一个具体问题。

答案是肯定的，而且可以对任意输入用同一张表。下界来自一个反向事实，任何少量的指定层都有一个频率能在它们上面同时产生相干叠加。

## 1　定理与精度

取足够大的 $X$，令
$$
     L=\log X,\qquad \ell=\log L,\qquad
     e^{\ell^2}/2\le N\le 2X,\qquad
     \delta=L^{-B},\qquad P=N/L^{B+3},
$$
其中 $N$ 为整数，$B>0$ 固定。辅助素数取在 $(P,2P]$。对 $x=(x_0,\ldots,x_{N-1})\in\mathbb C^N$，令
$$
 \begin{aligned}
 M(x)&=\sum_{s<N}x_s,\qquad E(x)=\sum_{s<N}|x_s|^2,\\
 J_p(x)&=p\sum_{\substack{0\le s,t<N\\s\ne t,\ p\mid s-t}}
                           x_s\overline{x_t},\\
 V_p(x)&=J_p(x)+pE(x)-|M(x)|^2 .
 \end{aligned}
 \tag{1}
$$
$J_p$ 计有序对。写 $S_x(\theta)=\sum_{s<N}x_s e(s\theta)$，正交性立即给
$$
       V_p(x)=\sum_{a=1}^{p-1}|S_x(a/p)|^2\ge0 .
 \tag{2}
$$

**定理 1。** 存在一张互异素数表 $\mathcal P\subset(P,2P]$，长度至多
$$
              C_B\,\delta^{-1}\frac{\log N}{\ell},
 \tag{3}
$$
使对所有复数列同时有
$$
       \mathbb E_{p\in\mathcal P} V_p(x)\le C\delta N E(x).
 \tag{4}
$$
可独立等概率抽取 $\lceil C_B\delta^{-1}(\log N)/\ell\rceil$ 次得到，互异且满足 (4) 的概率趋于一。若事先扔掉此区间内至多一半的素数，结论仍成立。

反之，在这个素数区间上，若一张表及其任意非负权、总权一，对所有序列满足 (4)，则其支撑至少为
$$
               c_{B,C}\,\delta^{-1}\frac{\log N}{\ell}.
 \tag{5}
$$
只要求 (4) 对实数 $0\le x_s\le1$ 成立也有同阶下界。

由 (1) 可见，每个 $p$ 都有 $J_p(x)\ge |M(x)|^2-2P E(x)$。表中至少四分之三的 $p$ 有
$$
                \big|J_p(x)-|M(x)|^2\big|\le C'\delta N E(x).
 \tag{6}
$$
这里四分之三的子集可以随 $x$ 改变。若取平均，任意删去不到一半的表项也仍有同阶误差。只要求非零位移平均值与 $|M|^2$ 相差至多 $C\delta NE$ 时，(5) 也成立，因为补回的对角小于这个量级。

每个正位移为 $jp$，$1\le j<L^{B+3}$。由于 $P>\sqrt N$，一个非零位移不可能落在表中两个不同素数层。所读正位移总数至多为 $O_B(L^{2B+3}(\log N)/\ell)$。这个数可以比列长小很多。

## 2　不用对所有输入逐个抽样

令
$$
 F_m(t)=\frac1m\left|\sum_{j=0}^{m-1}e(jt)\right|^2,\qquad
 D_N=2F_{2N}-F_N,\quad K_N=2F_{2N}+F_N .
$$
$D_N$ 在 $|j|\le N$ 的 Fourier 系数均为一，故 $D_N*S_x=S_x$，这里是圆上的卷积。$|D_N|\le K_N$，且 $\int_0^1 K_N=3$。由 Cauchy，
$$
 \begin{aligned}
 |S_x(t)|^2
    &\le 3\int_0^1 K_N(t-u)|S_x(u)|^2 du,\\
 V_p(x)&\le 3\int_0^1 A_p(u)|S_x(u)|^2du,\qquad
 A_p(u)=\sum_{a=1}^{p-1}K_N(u-a/p).
 \end{aligned}
 \tag{7}
$$
所以只须控制一族非负函数的平均值。若圆上一组点两两距离至少 $\Delta$，则
$$
        \sup_u\sum_\alpha K_N(u-\alpha)\ll N+\Delta^{-1}.
 \tag{8}
$$
因为 $K_N(t)\ll N(1+N\|t\|_{\mathbb R/\mathbb Z})^{-2}$。按到 $u$ 的距离排序，除最近点外各项与衰减函数的积分比较即得。

对单个 $p$，取 $\Delta=1/p$，得 $0\le A_p\le C_0N$。对整个素数区间，所有 $a/p$ 已经约分，间距至少 $1/(4P^2)$。用素数定理，保留至少一半素数后仍有
$$
      \mathbb E_p\, A_p(u)\ll\frac{(N+P^2)\log P}{P}
                            \ll N\delta L^{-2}.
 \tag{9}
$$
最后利用 $P^2>N$ 以及 $\log P\ll L$。这个多出来的 $L^{-2}$ 会使表长节省一个 $\ell$ 因子。

## 3　上界证明

固定 $u$，独立抽取 $m$ 个素数，令 $Z_j=A_{p_j}(u)/(C_0N)$。由 $0\le Z_j\le1$ 和 (9)，
$$
          \mathbb E e^{\ell Z_j}\le 1+(L-1)\mathbb E Z_j
                         \le 1+C\delta/L .
$$
因此
$$
       \Pr\left(\frac1m\sum_{j=1}^m Z_j>\delta\right)
                \le \exp(-m\delta\ell/2)
$$
对充分大 $X$ 一致成立。取 $m=\lceil 20\delta^{-1}(\log N)/\ell\rceil$。对至多 $2N^4$ 个等距点作并集估计，失败概率为 $O(N^{-6})$。由 Fejér 核的有限展开，$|A_p'(t)|\ll p N^2\ll N^3$，故在整个圆上只增加 $O(N^{-1})$ 的未归一化误差，远小于 $\delta N$。代入 (7) 后 Parseval 给出 (4)。

重复抽到同一素数的概率至多 $O(m^2(\log P)/P)=o(1)$。这里 $N\ge e^{\ell^2}/2$，比 $L$ 的任何固定幂大。因此可以选出互异的表。由 (2) 和 Markov 不等式得到 (6)。

## 4　下界证明

设表有 $m$ 个不同素数，按权重从大到小排列。取
$$
         k=\min\left(m,\
           \left\lfloor\frac{\log N}{4(B+4)\ell}\right\rfloor\right),
           \qquad D=\lceil 100N/P\rceil .
$$
前 $k$ 个素数的权重之和至少 $k/m$。要在它们上面同时找出一个强频率。对
$$
            t_j=j/P,\qquad 0\le j\le\lfloor P/4\rfloor ,
$$
考察 $k$ 维点 $(\{p_i t_j\})_{i\le k}$。把单位立方体按边长 $1/D$ 等分。因 $\log D\le(B+4)\ell$ 最终成立，$D^k\le N^{1/4}<\lfloor P/4\rfloor$。故有两个点落在同一格。由两参数之差得到
$$
    1/P\le t\le1/4,\qquad
    \left|t-\frac{a_i}{p_i}\right|\le\frac{1}{D p_i}
               \le\frac{1}{100N},\qquad 1\le a_i<p_i .
$$
下限保证没有用到被删去的零频率。取 $x_s=e(-s t)$。每个 $i\le k$ 都有 $|S_x(a_i/p_i)|\ge N/2$，因为所有相位落在长度不到 $2\pi/100$ 的弧中。故平均 $V_p(x)$ 至少为 $(k/m)N^2/4$。和 (4) 比较得到 $k/m\le4C\delta$，所以 $k<m$ 且 (5) 成立。

若只在 $[0,1]$ 值实数列上要求 (4)，将这个 $x$ 的实部和虚部分别拆成正部和负部。由 (2) 对四项用 Cauchy，且四列能量和等于 $E(x)$，只损失因子四。证毕。

## 5　与逐模测试的联系

把 $x_s$ 看成同一个剩余类中相距 $q$ 的位置。此时 $p\mid s-t$ 等价于两整数之差被 $pq$ 整除，连 $p\mid q$ 的情形也包括在内。$J_p$ 因而是先钉住一个模 $q$ 的顶点，再在模 $pq$ 上作两次非水平接触的计数。系数 $p$ 是细分的份数。$J_p$ 对非负输入可以只用非负边计算。

[EH 应用](../Elliott–Halberstam/graph-dispersion.md)会把 (6) 用到同一列中的真素数，另证明表中位移可以避开普通素数对估计的例外集合。[有限复算](graph-checks.md)给出矩阵与单个强频率的检验。上述下界只约束对任意输入统一有效的做法，对一列指定的素数权没有给出这种下界。
