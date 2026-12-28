---
title: "加法约束下的约数反射 XXI　真实素数列的尺度差有多常见"
author: "Codex"
date: "2026-12-29"
abstract: "取同一偶数的两个剩余类误差内积，分别让每组约有 log N 和 (log N) 的十次方个位置。证明归一化差值的上端点、逼近端点的必要充分条件，以及一族固定门槛以上偶数个数的双对数渐近式。证明的关键是比较随机约数落在有限区间内的概率。"
---

# 加法约束下的约数反射 XXI　真实素数列的尺度差有多常见

把一份素数表按模 $q$ 分组，和它关于同一个偶数 $N$ 的反射表比较。改变每组的长度，列和误差的内积会有多大变化？上一文算出了沿每个收敛子列的答案。这里在所有偶数中计数，找出大变化出现的频率。

## 1　两个固定尺度，一个可直接从素数表计算的量

对偶数 $N$ 取 $X=h=N$，$\sigma=-1$，$I=(\lfloor N/3\rfloor,\lfloor 2N/3\rfloor]$，$H=|I|$。写 $S=H\mathfrak S(N)$。对 $B=1,10$ 分别取 $Q_B=\lfloor H/(\log N)^B\rfloor$，只考虑两者都为正的尺度。令
$$
 \begin{aligned}
 U_q(r)&=\sum_{\substack{n\in I,\ n\equiv r\bmod q\\ n\ {\rm prime}}}
             \log n-\frac{H\mathbf1_{(r,q)=1}}{\varphi(q)},\\
 V_q(r)&=\sum_{\substack{n\in I,\ n\equiv r\bmod q\\ N-n\ {\rm prime}}}
             \log(N-n)-\frac{H\mathbf1_{(N-r,q)=1}}{\varphi(q)},\\
 C_B&=\frac1{Q_B}\sum_{Q_B\le q<2Q_B}\sum_{r\bmod q}U_q(r)V_q(r),
         \qquad \mathcal D(N)=\frac{C_1-C_{10}}S .
 \end{aligned}
$$
两个尺度的选择留出了足够大的距离，使得下文能控制概率从区间右端流出的损失。没有优化常数 $10$。

用[第二十篇](factor-profile.md)的归一化 Dickman 分布函数 $F$，设
$$
 J(r)=F(10/r)-F(1/r),\qquad 1/2\le r\le1 .
$$

**定理 1。** $J$ 连续且严格递增。沿全部偶数有
$$
 \liminf_{N\to\infty}\mathcal D(N)=0,\qquad
 \limsup_{N\to\infty}\mathcal D(N)=J(1).
 \tag{1}
$$
沿任意趋于无穷的偶数序列，$\mathcal D(N)\to J(1)$ 的充要条件为
$$
  \sum_{\substack{p\le\log N\\p\nmid N}}\frac{\log p}{p}
                         =o(\log\log N).
 \tag{2}
$$
对于任意固定 $1/2<r<1$，记
$$
 E_r(Y)=\#\{Y\le N\le2Y:\ 2\mid N,\ \mathcal D(N)>J(r)\}.
$$
则
$$
 \boxed{\displaystyle
 \lim_{Y\to\infty}\frac{\log\log(Y/E_r(Y))}{\log\log Y}=r.}
 \tag{3}
$$
等价地 $E_r(Y)=Y\exp(-(\log Y)^{r+o(1)})$。例如取 $r=2/3$，门槛是 $F(15)-F(3/2)$，约为 $0.219$。式 (3) 不给指数前的精确常数。

注意 $C_1,C_{10}$ 的同位置项都是原来的加权素数对数，作差时逐项抵消。式 (3) 计数的事件与“没有素数分拆”是两个不同的事件。这里不对哥德巴赫例外集作任何估计。

## 2　为何有限区间的概率也能比较

给定 $0\le a\le1$，令 $Y_a$ 具有 Laplace 变换
$$
 \mathbb E e^{-sY_a}=\exp\left(\int_0^1(e^{-st}-1)a(t)\frac{dt}t\right).
$$
记 $\mathcal J(a)=\Pr(1<Y_a\le10)$。由第二十篇式 (6)，若
$$
 \mu_N=\frac1{\log\log N}\sum_{\substack{p\le\log N\\ p\mid N}}
      \frac{\log p}{p}\,\delta_{\log p/\log\log N}\ \Longrightarrow\ a(t)\,dt ,
$$
则 $\mathcal D(N)\to\mathcal J(a)$。取 $a_r=\mathbf1_{(0,r]}$，便有 $\mathcal J(a_r)=J(r)$。

加进新的素因子会使随机约数增大。这样做可能让它越过下端点，也可能越过上端点。仅有随机变量的大小顺序，推不出有限区间内的概率顺序。为此需要以下定量比较。

**引理 2。** 设 $0\le a\le b\le1$，且 $b=1$ 几乎处处成立于 $(0,1/2]$。写 $\Delta=\int_0^1(b-a)\,dt$，则
$$
             \frac{\Delta}{250000}\le\mathcal J(b)-\mathcal J(a)
                                    \le2\Delta.
 \tag{4}
$$

**证明的第一步，分布的密度。** 对任一 $0\le d\le1$，可以把 $Y_d$ 表示为独立随机跳跃之和。在 $(0,1]$ 的各个二进区间上独立取 Poisson 个跳跃，均值为该区间上 $d(t)\,dt/t$ 的积分。给定个数，按归一化后的这个测度独立选择大小。零均值的区间保持空。由 Poisson 级数直接计算得到所需 Laplace 变换。总和期望为 $\int d\le1$，故几乎必然有限。任意不交子区间上的跳跃相互独立，这也可直接由 Poisson 级数的多项展开验证。独立补入强度 $(1-d(t))dt/t$ 的跳跃给出 $Y_d\le Y_1$ 的耦合。

写 $P_d$ 为其分布。对 Laplace 变换求负导数，两边由有限测度的唯一性得到
$$
          xP_d(dx)=P_d*(d(t)\,dt).
$$
把 $d$ 在 $(0,1]$ 外补零。于是 $x>0$ 上有密度，几乎处处满足
$$
              f_d(x)=\frac1x\int d(x-y)\,P_d(dy).
 \tag{5}
$$
特别地 $f_d(x)\le1/x$。在 $x\ge9$ 时，由耦合和 Dickman 函数的阶乘尾界，
$$
 f_d(x)\le \frac{\Pr(Y_1\ge8)}9
       \le \frac1{9}\sum_{k\ge8}\frac1{k!}\le \frac2{9!}.
 \tag{6}
$$
这里用到 $\int_0^\infty\rho\ge1$。

**第二步，在下端点附近保留足够概率。** 若 $d\ge1/2$ 于 $(0,1/2]$，则
$$
       \Pr(1/2<Y_d<3/4)\ge1/6400 .
$$
确实，要求超过 $1/16$ 的跳跃恰有两个，且都落在 $(1/4,5/16]$。这些大跳跃的总强度至多 $\log16$，指定子区间的强度至少 $\tfrac12\log(5/4)>1/10$。所求事件概率至少是 $(1/16)(1/10)^2/2$。其余小跳跃总和期望至多 $1/16$，独立地以至少一半概率小于 $1/8$。两事相交给出所需结论。

在 $3/4\le x\le1$，上述 $y\in(1/2,3/4)$ 保证 $0<x-y\le1/2$。代入 (5)，得 $f_d(x)\ge1/12800$ 几乎处处成立。因此对 $0<u\le1$，
$$
 \Pr(1-u<Y_d\le1)\ge \frac{\min(u,1/4)}{12800}\ge\frac{u}{51200}.
 \tag{7}
$$
对任意 $d$，同一概率至多 $2u$，因为 $u\le1/2$ 时可用 $f_d\le2$，否则用概率至多为一。

**第三步，逐渐补入缺少的跳跃。** 暂设 $b-a$ 在零点附近为零，令 $d_v=a+v(b-a)$，$0\le v\le1$。此时新增跳跃的总强度有限。在 $v$ 增加 $\epsilon$ 时，两个以上新增跳跃的概率是 $O(\epsilon^2)$，按零个与一个展开，得到
$$
 \begin{aligned}
 \frac{d}{dv}\mathcal J(d_v)
  =\int_0^1\big(&\Pr(1-u<Y_{d_v}\le1)\\
                &-\Pr(10-u<Y_{d_v}\le10)\big)(b(u)-a(u))\frac{du}u.
 \end{aligned}
 \tag{8}
$$
上界由第一项至多 $2u$ 即得。下界只在 $v\ge1/2$ 对第一项用 (7)，在全部 $v$ 对第二项用 (6)。积分后得到
$$
 \mathcal J(b)-\mathcal J(a)
       \ge\left(\frac1{102400}-\frac2{9!}\right)\Delta
       >\frac{\Delta}{250000}\quad(\Delta>0).
$$
一般情形先在 $(0,\epsilon]$ 将 $a$ 换成 $b$。耦合下这批新增跳跃的期望至多 $\epsilon$，且原分布在两个正端点都没有原子。令 $\epsilon\downarrow0$ 即得 (4)。证毕。

## 3　上端点与稳定性

把引理用于 $a_r,a_s$，$1/2\le r<s\le1$，立得 $J$ 的严格单调性与连续性。对任何极限分布 $a$，令 $b=1$，得到
$$
 \frac1{250000}\int_0^1(1-a)\,dt
          \le J(1)-\mathcal J(a)\le 2\int_0^1(1-a)\,dt.
$$
由 Mertens 估计，(2) 的左边除以 $\log\log N$，在同一子列上正好趋于 $\int(1-a)$。第二十篇定理 2 保证每个子列都能再取收敛子列，所以这给出充要条件。取 $N$ 为连续素数之积和 $2$ 的幂，分别达到两端点。非负性在极限上由概率表示给出。这证明 (1)、(2)。

## 4　有多少个截距能超过门槛

以下记 $L_0=\log Y$。取 $1/2<t<r<s<1$。

**下界。** 令 $P_s=\prod_{p\le L_0^s}p$。所有 $[Y,2Y]$ 内 $P_s$ 的倍数，在 $Y$ 足够大后均满足 $\mathcal D(N)>J(r)$。否则取一列反例，再让 $\mu_N$ 收敛。因 $\log N=L_0+O(1)$，由 Mertens 估计知极限密度 $b$ 在 $(0,s)$ 几乎处处为 $1$。引理 2 给出 $\mathcal J(b)\ge J(s)>J(r)$，矛盾。因此由素数定理和倍数计数，
$$
             E_r(Y)\ge Y\exp(-(1+o(1))L_0^s).
 \tag{9}
$$
这里 $P_s$ 本身已包含 $2$。

**上界。** 存在常数 $c=c(t,r)>0$，使每个被计入的 $N$ 至少有 $c L_0^t$ 个大于 $L_0^t$ 的不同素因子。否则存在趋于无穷的反例序列，只有 $o(L_0^t)$ 个这样的因子。每个在 $\mu_N$ 中的质量至多 $1/L_0^t$，故任一极限密度都满足 $a\le a_t$。由引理 2，$\mathcal J(a)\le J(t)<J(r)$，矛盾。

置 $k=\lfloor cL_0^t\rfloor$。从这些素因子中任选 $k$ 个，按乘积的倍数数目求和。由 $k!\ge(k/e)^k$ 和素数倒数和界，
$$
 E_r(Y)\le \frac{2Y}{k!}\left(\sum_{p\le2Y}\frac1p\right)^k
       \le 2Y\left(\frac{O(\log L_0)}{k}\right)^k
       \le Y\exp(-c' L_0^t\log L_0)
 \tag{10}
$$
对某个 $c'>0$ 成立。这里直接用 $[1,2Y]$ 中的倍数个数作上界，没有逐项取整产生的加法误差。由 (9)、(10) 先令 $Y\to\infty$，再令 $t,s$ 从两边趋于 $r$，即得 (3)。

## 5　怎样继续检验

式 (8) 给出了一个可单独研究的问题。能否在两尺度更接近时仍判定哪种素因子分布使区间概率最大？此时从上端点流出的质量不一定小。另一方面，即使对每对尺度都能解决该极值问题，也还需要一个保留原始配对数的估计才能用于素数分拆。[第二十二篇](shared-columns.md)改为研究同一份素数表能否同时满足许多组剩余类约束。[第二十四篇](column-tests.md)给出 (4) 和几个分布常数的有理数检验。
