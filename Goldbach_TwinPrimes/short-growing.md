---
title: "加法约束下的约数反射 LXX　任意短幂区间内高层大素因子的分布"
author: "Codex"
date: "2026-12-29"
abstract: "证明在每段长度为 X 的固定正次幂的目标中，几乎全部偶数在任意缓慢增长的次数上都有大因子主项。区间还能缩短，只要求其对数同时大于两个给定尺度。"
---

# 加法约束下的约数反射 LXX　任意短幂区间内高层大素因子的分布

[第六十六篇](growing-degree.md)用整段目标平均计算了最大素因子的分布。[第六十八篇](short-frequency.md)只需找到一个对数长度适中的素因子。能否把两者结合，保持与整段平均相同的常数？这里给出肯定答案。为避免在一个带符号的 Ramanujan 近似中删项，先换用非负的小素数筛权。

## 1　目标平均可以取多短

沿用[第六十九篇](fixed-layers.md)的 $X,L,\ell,I,H,h,\sigma,m,c,C$。给定固定 $2/3<\theta<1$，在任意一个长度 $Y$ 的目标区间 $\mathcal H$ 内研究非零偶数 $h$。设
$$
    \exp(L^\theta)\le Y\le X,\qquad V=\log Y,\qquad
            r_0\le r\le L,\qquad \frac{r_0 V}{L}\longrightarrow\infty.
 \tag{1}
$$
$r$ 为整数。特别地 $r_0\to\infty$。固定 $\epsilon,\delta>0$，$1/2\le\alpha\le1-\delta$。记 $s=r/L,\ u=1/s$。用[第六十五篇](harmonic-filter.md)的 $C_h(s)$ 及[第六十一篇](cycle-cover.md)的 $W_{r,k}$。

**定理 1。** 给定 $A>0$，除 $O_A(YL^{-A})$ 个目标，余下 $h$ 一致于上述 $I,r,\alpha,\sigma$ 有
$$
 \boxed{\displaystyle
   \sum_{\substack{n\in I\\P^+(n)>n^\alpha}}\lambda(m)
       \sum_{\substack{k\ge3,\ k\ {\rm odd}\\|k-\log r|\le\epsilon\log r}}
               W_{r,k}(n)
         =(1+o(1))H C_h(s)\log(1/\alpha).}
 \tag{2}
$$
若 $r=o(L)$，左端还可限制 $n$ 平方自由。隐常数可依赖各固定参数。取 $Y=X^\kappa$，任意固定 $0<\kappa\le1$，则 $r_0$ 可任意缓慢地趋于无穷。取 $Y=\exp(L^{4/5})$，只要求 $r_0/L^{1/5}\to\infty$。本篇不假定 EH 或任何固定平移消去估计。

## 2　只在有适当因子的整数上比较

取 $2/3<\nu<\theta$，令
$$
    U=\max(2L^\nu,u),\qquad
    \mathcal P=\{p:e^U<p\le e^{V/2},\ p\ \text{素数}\},
          \qquad \omega_\mathcal P(n)=\#\{p\in\mathcal P:p\mid n\}.
$$
按 (1)，$U=o(V)$。设
$$
  \rho_w(m)=\prod_{p\le w}\frac{\mathbf1_{p\nmid m}}{1-1/p},
                        \qquad w=L^{B_0}.
$$
下面 $B_0$ 是一个按所求精度选得充分大的固定数。写 $Q=(CX)^\alpha$，取
$\tau=(1\pm r^{-1/4})s$，$f=G_\tau$ 或 $F_\tau$，即乘性延拓
$$
     G_\tau(p^j)=1-p^{-\tau},\qquad
     F_\tau(p^j)=-(1-p^{-\tau})p^{-(j-1)\tau}\qquad (j\ge1).
$$
两者的模均不超过一。我们先证明
$$
   \sum_{\substack{n\in I,\ P^+(n)>Q\\\omega_\mathcal P(n)>0}}
                 f(n)\big(\lambda(m)-\rho_w(m)\big)
                       \ll XL^{-5}
 \tag{3}
$$
在所需例外集外成立。只须在 $\alpha$ 的网距至多 $1/L$ 的固定网格上证，最后用单调性。

先看大区间 $cX/2\le m\le 2CX$ 上 $\lambda-\rho_w$ 的 Fourier 和。给定第六十八篇的 $B,B'$，在小分母主弧 $q\le L^B,\ |\beta|\le L^{B'}/X$ 上，此和对任意固定 $F$ 是 $O_F(XL^{-F})$，只要 $B_0>B$。事实上，真素数用 Siegel–Walfisz 定理。筛权对模 $q$ 的非可逆类为零，对可逆类用交错容斥至 $2\lceil\ell\rceil$ 阶和相邻阶。模型的末阶误差至多 $(O(\log\log w))^{2\lceil\ell\rceil}/(2\lceil\ell\rceil)!$，模数与项数均至多 $\exp(O_{B_0}(\ell^2))$，乘回 $\prod_{p\le w}(1-1/p)^{-1}$ 后每个可逆类在任一子区间的主项为其长度除以 $\varphi(q)$。分部求和吸收 $L^{B'}$ 即得。次弧只需 $\sum_m|\lambda(m)-\rho_w(m)|^2\ll XL^2$。

若某个 $p\in\mathcal P$ 的平方整除 $n$，整数总数 $\ll Xe^{-U}$，连同至多 $O(L)$ 种选法也可忽略。对其余整数，左端的算术系数由 $n=pb$ 写为
$$
       \sum_{\substack{p\in\mathcal P\\pb=n}} f(p)\,
            \frac{f(b)\mathbf1_{P^+(b)>Q}}{1+\omega_\mathcal P(b)} .
 \tag{4}
$$
这里 $p\le\sqrt X$，若常数 $C<1$ 使 $Q$ 略小于 $\sqrt X$，把 $\mathcal P$ 的上限另与 $X^{1/3}$ 取小，整个证明都用这个约定。分母保证每个 $n$ 共算一次。由于 $f(p)=\pm(1-p^{-\tau})$，从 $\log p$ 到这个系数只须对单调因子的乘积 $(1-p^{-\tau})/\log p$ 作分部求和，其上界和总变差均为 $O(1)$。在第六十八篇式 (2) 中用积分三角不等式，界仍成立。

把 $p,b$ 的范围分别按公比 $1+L^{-12}$ 分割，取其乘积落在 $I$ 内的整盒。每个盒用第六十八篇式 (5) 及上述主弧估计。盒、$r,\alpha$ 网格、$\tau,f$ 及方向共只有 $L^{O(1)}$ 种。选足够精度后取并，全部盒的误差可做到 $O(XL^{-6})$，例外至多 $O_A(YL^{-A})$ 个。跨越两端的盒只涉及 $O(XL^{-12}+1)$ 个 $n$，逐点至多 $O(L^2)$，故区间选择不产生额外例外。这证明了 (3)。

## 3　两种非负权上删去相同一组整数

对 $D(m)=\lambda(m)$ 或 $\rho_w(m)$ 都有
$$
 \sum_{\substack{n\in I\\\omega_\mathcal P(n)=0}}
                       D(m)G_\tau(n)
      \ll H\,\frac{\mathfrak S_{\exp(u)}(h)}u\,\frac UV.
 \tag{5}
$$
证明沿用[第六十三篇式 (8)](repeated-mass.md)。对 $p\le e^u$ 以概率 $p^{-2/u}$ 筛去 $p\mid n$，其期望乘积上控相应的 $G_\tau$ 因子。在 $\mathcal P$ 中只对 $p\le X^{1/100}$ 额外筛去 $p\mid n$。这部分与前者不交。对真素数端筛 $m$ 到 $X^{1/100}$ 并乘 $O(L)$，对模型端筛到 $w$ 并乘 $\prod_{p\le w}(1-1/p)^{-1}$。分组上界筛对两种选择分别支付这些系数，第一部分给 $\ll\mathfrak S_{\exp(u)}(h)/u$。额外筛的每个 $p\nmid h$ 给出的密度比最多为 $1-1/p$。由于 $\sum_{p\mid h,\ p>e^U}1/p\ll Le^{-U}$，由 Mertens 乘积，额外比例 $\ll U/\min(V/2,L/100)\ll U/V$。筛余项可吸收，得 (5)。

因为 $|F_\tau|\le G_\tau$ 且 $U/V=o(1)$，由 (3)、(5) 可在
$$
            \sum_{n\in I,\ P^+(n)>Q}
                      \lambda(m)(G_\tau(n)-F_\tau(n))
$$
中把 $\lambda$ 换成 $\rho_w$，误差 $o(H\tau C_h(\tau))$。这里不能只用缺少适当素因子的整数所占的自然密度，必须同时保留 $1/u$。

## 4　计算模型，处理移动的 $h$

写 $n=bq$，$q>Q$ 为素数，故 $q>b$。权差为 $(1-q^{-\tau})(G_\tau(b)+F_\tau(b))$。按第六十六篇第 4 节对 $q$ 用上下两阶容斥及 Bombieri–Vinogradov 定理。在每个 $b$ 上模数至多 $\exp(O_{B_0}(\ell^2))$，区间尺度至少 $\sqrt{CX}$，每个模数只要一个可逆类的最大区间误差，故可一致用于移动的 $h$ 和 $\sigma$。若某个 $p\le w$ 同时整除 $b,h$，则 $\rho_w$ 为零。否则计算出的局部乘积为
$$
           \mathfrak S_w(h)
               \prod_{\substack{p\mid b\\2<p\le w}}\frac{p-1}{p-2}.
$$
若 $(b,h)=1$，对 $p>w$ 补齐的相对误差为 $O(L/w)$。若 $(b,h)>1$ 但公共素因子都大于 $w$，由模型权的上界和
$$
       \sum_{\substack{b\le CX\\\exists p>w,\ p\mid(b,h)}}1/b
                      \ll L\sum_{p\mid h,\ p>w}1/p\ll L^2/w
$$
知，即使乘 $O(\log w)$，总量也可忽略，取 $B_0>B+20$ 即可。至此得到第六十五篇式 (5) 的连续主项，因而
$$
     \sum_{n\in I,\ P^+(n)>Q}
        \lambda(m)(G_\tau(n)-F_\tau(n))
            =(1+o(1))H\tau C_h(\tau)\log(1/\alpha).
$$
从这个式子回到恰好 $r$ 抽、第 $k$ 层和阈值 $n^\alpha$，直接用[第六十六篇第 5、6 节](growing-degree.md)的逐目标夹逼和集中估计。这两节不对目标再平均。最后在 $\alpha$ 的相邻网格值之间夹逼即得 (2)。

短区间结论与[固定次数下界](fixed-layers.md)相互补充。当 $r$ 固定时，(1) 中的增长条件不能成立。此时可以保留明确的一部分单纯形，直接在有序素因子上证明下界。两个结论都没有把平移区间的长度缩短到常数。
