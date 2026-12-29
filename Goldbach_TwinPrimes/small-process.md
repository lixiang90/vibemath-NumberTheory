---
title: "加法约束下的约数反射 LXXIII　高层配对中小素因子的 Poisson 分布"
author: "Codex"
date: "2026-12-29"
abstract: "在真实配对的短目标平均中，刻画最大素因子超过平方根之后各小素因子的联合分布。证明最小素因子的极限尾函数，保留移动目标自身素因子的修正，给出与最大素因子的渐近独立性。"
---

# 加法约束下的约数反射 LXXIII　高层配对中小素因子的 Poisson 分布

把层数集中在 $\log r$ 附近，且含大素因子的配对按其正权归一化。若再问最小素因子有多大，预测会依赖抽样次数。一个小素因子 $p$ 原来约有 $1/p$ 的整除概率，还须在 $r$ 抽中被看见，概率约为 $1-\exp(-r\log p/\log X)$。以下将这一启发落实成联合极限，并标出哪些条件下平移 $h$ 自身的素因子不能漏掉。

## 1　尺度与结论

用[第七十篇](short-growing.md)的条件和记号，特别地 $s=r/L$，$L=\log X$，$\ell=\log L$，$r_0\log Y/L\to\infty$。本篇再要求 $r=o(L)$，即 $s\to0$。令
$$
    \mathcal W_r(n)=\lambda(h+\sigma n)
            \sum_{\substack{k\ge3,\ k\ {\rm odd}\\
                           |k-\log r|\le\epsilon\log r}}W_{r,k}(n),
       \qquad M(n)=\frac{\log P^+(n)}{\log n}.
$$
取固定有限个互不相交的有界区间 $I_j=(a_j,b_j]\subset (0,\infty)$，允许 $a_j=0$。写
$$
   N_j(n)=\#\{p\mid n:s\log p\in I_j\},\qquad
   \lambda_j=\int_{a_j}^{b_j}\frac{1-e^{-t}}t\,dt.
$$
这里只数不同的素因子。

**定理 1。** 若 $s\log\ell\to0$，则在每个给定的第七十篇目标区间内，除 $O_A(YL^{-A})$ 个非零偶数外，有
$$
 \boxed{\displaystyle
  \frac{\sum_{n\in I,\ M(n)>\alpha}\mathcal W_r(n)\prod_j v_j^{N_j(n)}}
       {H C_h(s)}
   =\log(1/\alpha)\exp\!\left(\sum_j (v_j-1)\lambda_j\right)+o(1).}
 \tag{1}
$$
这里 $0\le v_j\le1$，$0^0=1$，$1/2\le\alpha\le1-\delta$，$\delta>0$ 固定。对固定个数的区间，可在给定紧范围内同时取端点。对 $r$ 的一致性理解为给定下界 $r_0$ 及上界 $r_1$，$r_1\log\ell=o(L)$。允许只保留平方自由的 $n$。

按 $\mathcal W_r$ 在 $M>1/2$ 上归一化，$N_j$ 趋向相互独立的 Poisson 变量，均值为 $\lambda_j$。它们还与极限密度 $dx/(x\log 2)$、$1/2<x<1$ 的最大因子坐标独立。特别地
$$
   \Pr(s\log P^-(n)>b\mid M(n)>\alpha)
            \longrightarrow \Psi(b):=
               \exp\left(-\int_0^b\frac{1-e^{-t}}t\,dt\right)
 \tag{2}
$$
对每个固定 $b\ge0$ 成立。取 $v_j=0$ 即可看见一个区间中没有点的概率。

**另外两种适用情形。** 固定非零偶差时，若改用[第七十一篇](parity-profile.md)的筛权 $\rho_w(m)$ 代替 $\lambda(m)$，则无需目标平均，只需 $r\to\infty,\ s\to0$。对真实的固定非零偶差，若另假定第六十六篇式 (M)，则在 $L^{1/2+\delta'}\le r=o(L)$，$\delta'>0$ 固定时也有结论。后一句是条件性结论。

## 2　带小素因子标记的调和和

设 $b=\max b_j$，$g(n)=\prod_jv_j^{N_j(n)}$，则 $g$ 乘性，在 $p^a$ 处 $a\ge1$ 的值只依赖 $p$，记为 $g_p$。若 $s\log p>b$ 则 $g_p=1$。仍用[第六十五篇](harmonic-filter.md)的
$G_\tau,F_\tau,A_h,B(\tau),K_h(\tau)$，取 $\tau=(1\pm r^{-1/4})s$。写
$$
       D_p=A_h(p)\frac{1-p^{-\tau}}{p-1},\qquad
       R_h=\prod_{p\le e^{b/s}}\frac{1+g_pD_p}{1+D_p},
             \qquad M_0=1+s\ell .
$$
在第六十五篇式 (2) 中加入 $g$，得到
$$
 \begin{aligned}
 \sum_{d\le D}\frac{A_h(d)G_\tau(d)g(d)}d
         &= B(\tau)K_h(\tau)R_h\log D+O_b(M_0^2),\\
 \left|\sum_{d\le D}\frac{A_h(d)F_\tau(d)g(d)}d\right|&\ll_b M_0 .
 \end{aligned}\tag{3}
$$

**证明。** 分别把带 $g$ 的 Dirichlet 级数除以未带 $g$ 的。对每个 $p\le e^{b/s}$，设未带标记的局部因子写成 $1+E_p$，比值为
$1+(g_p-1)E_p/(1+E_p)$。在实部一处 $E_p$ 的系数绝对值加权和均至多 $D_p$。由 $2\mid h$、$A_h(p)\le2$ 以及 $1-p^{-\tau}\le\tau\log p$，有
$$
     \max_p D_p\ll s,\qquad
     \sum_{p\le e^{b/s}}D_p\ll_b1,\qquad
     \sum_{p\le e^{b/s}}D_p\log p\ll_b 1/s.
$$
因各局部幂次按公比至多 $1/p$ 衰减，展开几何级数并相乘后，所得卷积系数 $c(d)$ 满足
$$
      \sum_d |c(d)|/d\ll_b1,\qquad
             \sum_d |c(d)|\log d/d\ll_b1/s .
$$
第一种比值在一处的值正是 $R_h$。与第六十五篇式 (2) 卷积，延长主项的尾部时用 $\log D\le\log d$ 对 $d>D$ 成立。第二个绝对矩只乘上 $B(\tau)K_h(\tau)\ll s$，误差为 $O_b(1)$。故有 (3)。还可见 $R_h\gg_b1$。

## 3　实际配对和乘积修正

按第六十五篇第 4 节取 $Q=(CX)^\alpha$。大素数 $q>Q$ 一定满足 $g_q=1$，因为 $b/s=bL/r=o(L)$。写 $n=dq$，乘性差恰变为
$$
     g(n)(G_\tau(n)-F_\tau(n))
             =(1-q^{-\tau})g(d)(G_\tau(d)+F_\tau(d)).
$$
用 (3) 分部求和，相对于原来的连续主项只多出 $R_h$，相对误差仍是 $O_b(M_0^3/(\tau L))+o(1)=o(1)$。

从连续模型回到实际配对，有三种途径。第七十篇式 (4) 中把 $f$ 换成 $fg$，抽出的素数 $p$ 上多一个分段常数 $g_p$，总变差至多区间数的两倍。因此第六十八篇的二次矩界仍可作分部求和，未抽出素因子的误差按 $0\le g\le1$ 控制。在单个固定差的筛权上，直接沿用第七十一篇第 4 节的大素数容斥计算。在固定差的条件性结论中，$fg$ 仍是模至多一的乘性函数，可用式 (M)。这三种情形的 Poisson 次数夹逼、去掉第一层、端部和集中层数的误差都能沿用[第六十六篇](growing-degree.md)的上界，因为多乘了同一个非负且至多一的数。

于是，即使暂时只要求 $s\to0$，在式 (1) 中用下式代替指数因子已成立，
$$
       \exp\!\left(\sum_{\substack{p\le e^{b/s}\\p\nmid h}}
                     (g_p-1)\frac{1-p^{-s}}p\right).
 \tag{4}
$$
理由是对 $R_h$ 取对数的二次误差 $\ll_b\max D_p=o(1)$。当 $p\nmid h$，$A_h(p)=1+O(1/p)$，将局部系数换成 $1/p$ 所付至多 $O(s\sum_p\log p/p^2)=O(s)$。将 $\tau$ 换成 $s$ 的代价为 $O_b(r^{-1/4})$。两侧夹逼因而给出相同的 (4)。

## 4　哪些平移会改变小素因子的分布

若不排除 $p\mid h$，则
$$
           \sum_{a<s\log p\le b}\frac{1-p^{-s}}p
                \longrightarrow\int_a^b(1-e^{-t})\,\frac{dt}t .
$$
在远离零处这是 Mertens 公式的分部求和。零附近用
$\sum_{p\le e^{\eta/s}}s\log p/p\ll\eta$。排除 $p\mid h$ 的代价至多是 $s\sum_{p\mid h}\log p/p$。对固定 $h$ 它为 $o(1)$。

对移动 $h$，除 $O_A(YL^{-A})$ 个目标外，有
$$
                  \sum_{p\mid h}\frac{\log p}p\ll_A1+\log\ell.
 \tag{5}
$$
$p\le\ell^2$ 的贡献 $\ll1+\log\ell$。$p>L^2$ 的贡献 $\ll1/L$。对中间部分 $S(h)$，在 $\mathcal H$ 上平均 $e^{\ell S(h)}$。置 $u_p=\exp(\ell\log p/p)-1\ll \ell\log p/p$。由展开后数各个模数的倍数，平均至多
$$
         \prod_{\ell^2<p\le L^2}(1+u_p/p)
                +Y^{-1}\prod_{\ell^2<p\le L^2}(1+u_p)
                      \ll 1+Y^{-1}e^{O(\ell^2)}\ll1 .
$$
对 $S(h)>A+1$ 取指数尾界就得 (5)。这解释了式 (1) 的条件 $s\log\ell\to0$。保留 (4) 可以不要求该条件。

在各区间端点、$v_j$ 和 $\alpha$ 上用网距 $O(1/L)$ 的网格，预先提高所需精度。因为区间个数固定，网格总数为 $L^{O(1)}$。扩张或收缩每个区间和改变 $v_j$ 时，逐项乘积均可作单调夹逼，区间端部的极限强度无原子。若两个扩张后的区间重叠，把该处的标记取成两者之积即可，仍只有有界多个跳点。这样得到所述一致性。对概率生成函数用连续性定理给出联合分布，(2) 则已直接由 (1) 得出。

这个分布有一个应用。[下一篇](parity-transition.md)计算只改变粗数上奇偶性时，有多大比例的高层主项会随之改变。
