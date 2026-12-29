---
title: "加法约束下的约数反射 LXVIII　一个素因子怎样控制短平移区间"
author: "Codex"
date: "2026-12-29"
abstract: "用频率重叠次数处理远离小分母有理数的区间，用 Mellin 等距估计处理靠近有理数的部分。只对一个素因子提出大小要求，其余乘数允许任意系数。"
---

# 加法约束下的约数反射 LXVIII　一个素因子怎样控制短平移区间

[第六十三篇](repeated-mass.md)的下界允许先固定平移，但须使次数增大。现在保持次数固定，考察任何一小段连续平移。在一个积 $pb$ 中，若素数 $p$ 比平移区间短一点，能否让这个乘法变量分散加法频率？本篇证明一个局部二次矩界，[下一篇](fixed-layers.md)将它用于奇数层的正比例下界。

相关的短平移工作包括 [Matomäki、Radziwiłł 与 Tao](https://arxiv.org/abs/1707.01315) 对素数和约数函数相关的圆法，以及 [Evans](https://arxiv.org/abs/2102.12297) 对两个素因子的相关研究。这里所用的形式允许余因子完全任意。目标是给多素因子中的**一个可选坐标**规定范围。

## 1　命题

令 $L=\log X,\ \ell=\log L$，$2/3<\nu<1$ 固定，$e(t)=\exp(2\pi it)$。用 $Y$ 表示平移区间长度。取
$$
      \exp(L^\nu)\le M\le Ye^{-\ell^2},\qquad Y\le X,\qquad N=X/M .
$$
令 $\mathcal P$ 为 $(M,2M]$ 的任意子区间内的素数，$b$ 遍历 $[cN,CN]$ 的正整数，$0<c<C$ 固定。设
$$
 S(\alpha)=\sum_{p\in\mathcal P}(\log p)\sum_b c_b e(pb\alpha),
                 \qquad \sum_b |c_b|^2\le NL^K
 \tag{1}
$$
其中 $K$ 固定，系数可以是复数。对充分大的固定 $B,B'$，删去圆周上
$$
       \mathfrak M=\bigcup_{\substack{q\le L^B,\ a\bmod q\\(a,q)=1}}
              \{\alpha:\|\alpha-a/q\|\le L^{B'}/X\},
       \qquad \mathfrak m=(\mathbb R/\mathbb Z)\setminus\mathfrak M .
$$

**定理 1。** 给定 $A>0$，先把 $B$ 取得足够大，再把 $B'$ 取得足够大，有
$$
       \boxed{\displaystyle
       \sup_{|\mathcal J|\le 2/Y}
              \int_{\mathcal J\cap\mathfrak m}|S(\alpha)|^2\,d\alpha
                                      \ll_A XL^{-A}.}
 \tag{2}
$$
$\mathcal J$ 为圆周区间。右端比全圆的平凡二次矩界小任意对数幂。$M$ 的上界也可放宽为 $YL^{-D}$，$D$ 依所求精度及 $K$ 选得足够大。

## 2　远离小分母有理数时只数重叠

记 $C_0(\alpha)=\sum c_b e(b\alpha)$。对 $\mathcal J$ 中点 $\alpha_0$ 作 Dirichlet 逼近，取既约分数 $a/q$ 使
$$
       q\le Y/L^B,\qquad |\alpha_0-a/q|\le 2 L^B/(qY).
$$
先考虑 $q>L^B$。由 Cauchy、变量代换和 $\sum_{p\sim M}(\log p)^2\ll ML$，
$$
  \int_{\mathcal J}|S|^2\ll L\sum_{p\in\mathcal P}
                                        \int_{p\mathcal J}|C_0(v)|^2\,dv.
$$
每个区间 $p\mathcal J$ 的长度至多 $4M/Y<1$。若某点 $v$ 被覆盖，则
$\|v-pa/q\|\ll M/Y+ML^B/(qY)$。先数模 $q$ 的可能余类，再数每类中 $p$ 的个数，最大重叠次数至多
$$
       \ll(1+qM/Y+ML^B/Y)(1+M/q)
       \ll ML^{-B}.
$$
最后一步用 $L^B<q\le Y/L^B$ 及 $M/Y\le e^{-\ell^2}$。即使把 $p$ 放宽为任意整数，这个重叠界也成立。乘回 $L\int |C_0|^2\le NL^{K+1}$ 得到 (2)。

## 3　小分母附近的乘法频率

现在 $q\le L^B$。在所需积分内写 $\alpha=a/q+z/X$，则
$$
                 L^{B'}<|z|\le 4XL^B/Y.
 \tag{3}
$$
因 $p>q$，在模 $q$ 的单位群上展开 $p\mapsto e(apb/q)$，得到至多 $q$ 项，每项是 $\chi(p)$ 乘以模不超过一的 $b$ 的函数。把后者吸收到 $c_b$ 中，保留 (1) 的界。这里只须证明每一项的任意对数幂节省，不要求 $b$ 与 $q$ 互素。

先说明所用的一条经典估计。对固定 $B,D>0$，存在 $D_1$，使所有 $q\le L^B$、$\chi\bmod q$ 满足
$$
       |P_\chi(t)|=\left|\sum_{p\in\mathcal P}
                            (\log p)\chi(p)p^{-it}\right|
          \ll_{B,D,\nu} M L^{-D}
          \quad(L^{D_1}\le |t|\le X^2).
 \tag{4}
$$
可参见 [Matomäki、Radziwiłł 与 Tao 引理 2.7 的证明](https://arxiv.org/pdf/1707.01315#page=20) 中对 $\Lambda$ 的估计。为明确小区间及实零点的处理，简述推导。取 $M\le v\le2M$，在半整数处截断 Perron 公式，积分核为
$-(L'/L)(s+it,\chi)v^s/s$。用本原诱导者，删去导子外的素数幂只损失 $O(L^2)$。高度 $X^5$ 的截断误差由 $|\Lambda(n)|\le\log n$ 及半整数距离界为 $o(1)$。在 $|\Im(s+it)|\le 2X^5$，Vinogradov–Korobov 零点自由区给非实零点到一线的距离至少
$c_B L^{-2/3}\ell^{-1/3}$。在此宽度的内半部选一条竖线，到一线以及可能的例外实零点的距离均至少为同阶小常数倍。经典局部对数导数公式给新线上 $O_B(L^2)$ 的界，横线同样，主特征的极点单独计入。所过的极点或实零点各贡献 $O(M/|t|)$。新线积分
$$
     \ll_B ML^3\exp(-c'_B L^{\nu-2/3}\ell^{-1/3}).
$$
高次素数幂的绝对贡献 $O(\sqrt M L^2)$。取两端之差就有 (4)。这里 $t$ 的下界用于支付极点和可能的实零点。

## 4　只在所需的频率上取二次平均

取固定光滑函数 $W$，紧支撑于正半轴，在 $[c,2C]$ 上为一。写
$$
 \begin{aligned}
    D(t)&=P_\chi(t)\sum_b c_b b^{-it}\, X^{it},\\
    K(t,z)&=\int_{\mathbb R}W(e^u)e(ze^u)\exp(itu)\,du.
 \end{aligned}
$$
由 Fourier 反演，该特征对应的和是 $(2\pi)^{-1}\int D(t)K(t,z)\,dt$。设 $T_0=L^{D_1},\ T_1=XL^{2B+D_1+2}/Y$。在 (3) 上，取 $B'>D_1+2$。当 $|t|\le T_0$ 时，反复分部积分给 $K(t,z)\ll_j |z|^{-j}$，当 $|t|\ge T_1$ 时给 $K(t,z)\ll_j |t|^{-j}$。这是因为相位导数 $2\pi ze^u+t$ 在支撑上分别与 $|z|,|t|$ 同阶。

用 $|D(t)|\ll XL^{K/2+1}$，小频段的平方积分按 $dz/X$ 计至多
$$
         \ll_j XL^{K+2}T_0^2\int_{L^{B'}}^\infty z^{-2j}\,dz .
$$
大频尾按同一测度计至多 $\ll_j XL^{K+2}T_1^{3-2j}$。取足够大的固定 $j$，都能支付任意对数幂。

余下段 $T_0<|t|<T_1$ 可以在整个 $z$ 轴上作 Plancherel。事实上对任意紧支撑的平方可积 $F$，
$$
       \int_{\mathbb R}\left|\int F(t)K(t,z)\,dt\right|^2 dz
                                             \ll_W \int|F(t)|^2\,dt .
$$
先将 $t$ 积分看作逆变换，再把 $e^u$ 换为普通坐标，Jacobian 在支撑上有界，即得此式。

这里 $T_0<T_1\le N\le X$，因为 $M/Y\le e^{-\ell^2}$。中段按 (4) 和 Dirichlet 多项式均值定理，平方积分按 $dz/X$ 计至多
$$
       \ll \frac{M^2 L^{-2D}}X
                       (T_1+N)\sum_b |c_b|^2
                    \ll X L^{K-2D}.
$$
均值定理也可直接展开平方，非对角项用 $1/|\log(b/b')|\ll N/|b-b'|$，多付一个 $O(L)$。选 $D>A+K+2B+10$ 足以支付特征展开。这就证明了 (2)。若 $M\le YL^{-D_2}$，只须 $D_2>2B+D_1+4$ 并满足第 2 节的重叠界。

## 5　怎样用于一小段平移

若 $G(\alpha)=\sum_m g_m e(m\alpha)$，且 $\sum|g_m|^2\ll XL^{K'}$，则对任意位置、长度为 $Y$ 的整数区间 $\mathcal H$，有
$$
       \sum_{h\in\mathcal H}\left|
           \int_{\mathfrak m} G(\alpha) S(\pm\alpha)e(-h\alpha)\,d\alpha
                              \right|^2\ll_A YX^2 L^{-A}.
 \tag{5}
$$
用对偶性，取 $\sum_{h\in\mathcal H}|b_h|^2=1$，写 $P(\alpha)=\sum b_h e(-h\alpha)$。分成长度约 $1/Y$ 的小弧，先去掉 $P$ 的公共频率，使次数至多 $Y+1$。每一弧的 $|P|^2$ 上确界不超过本弧均值加上 $\int 2|P P'|$。由 Parseval、Cauchy，所有上确界之和为 $O(Y)$。故 (2) 给
$\int_{\mathfrak m}|S(\pm\alpha)P(\alpha)|^2\ll_A YX L^{-A}$。另对 $G$ 用一次 Cauchy 即得 (5)。这一步允许目标区间远离原点，也容许把余因子换成其他固定选择。
