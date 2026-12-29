---
title: "近邻 ζ 零点的中点相位 I　乘积与比值的两种读法"
author: "Codex"
date: "2026-12-29"
abstract: "只使用黎曼 ζ 函数，在一个正高度区间内把相差约 1/log X 的零点配对。对每一对不超过 X 的互素整数，零点对的两种不同相位恢复同一个 von Mangoldt 乘积。不假定 RH，先保留零点横坐标。证明定量给出误差、截高和允许的带宽。"
---

# 近邻 ζ 零点的中点相位 I　乘积与比值的两种读法

给定互素的 $n,m>1$，在整数乘积 $nm$ 的所有分解里，怎样认出原来的两个因子？若只许两端是素数幂，它们必须分别承担一个素数的全部幂次。因此
$$
             \sum_{ab=nm}\Lambda(a)\Lambda(b)=2\Lambda(n)\Lambda(m).
$$
对比值 $n/m$，约分以后也有唯一性。本文将这两种唯一性搬到 ζ 零点上。要测量的是**零点对的中点落在一个指定相位的什么位置**，并把两点的距离限制在一个很短的区间。改变中点频率，可以在同一批零点上得到两份相同的算术数据。

以 $m=n+2$ 为例，两个频率是 $\log(n(n+2))$ 和 $\log(n/(n+2))$，分别约为 $2\log n$ 和 $-2/n$。前者对小幅平移敏感，后者随高度缓慢变化。通常只统计两点之差时会丢掉这个区别。

## 1　精确陈述

令 $L=\log X$。固定 $A>0,\ K\ge1$，以下统一于 $2\le n,m\le X$、$(n,m)=1$。对 $\epsilon=\pm1$ 写
$$
       t=\frac{\log n+\epsilon\log m}{2},\qquad
       u=\frac{\log n-\epsilon\log m}{2}.
 \tag{1}
$$
每个非平凡零点 $\rho=\beta+i\gamma$ 按重数计，记
$$
                  z_\rho=(\rho-1/2)/i=\gamma-i(\beta-1/2).
$$
两个坐标均实际参与计算。设 $L^{-K}/32\le a\le1/(16L)$，令
$$
 \begin{aligned}
 r&=\lceil 20(A+10)L\rceil,\quad D=2r/a,\quad B=D+L+5,\\
 P&=100B,\qquad T=\exp(P),\qquad V=T/P^2,\qquad
 g(z)=\exp(-(z-T)^2/(2V^2)).
 \end{aligned}
 \tag{2}
$$
参数取宽松值，未作数值优化。用 $\operatorname{sinc}(w)=\sin(w)/w$，在零处取一，定义
$$
 \begin{aligned}
 c_r&=\int_{\mathbb R}\operatorname{sinc}(v)^{2r}\,dv,\\
 H(z)&=\frac{1}{2a c_r}\sum_{\nu=\pm1}
               \operatorname{sinc}\big((z-3\nu a)/a\big)^{2r},\\
 \widehat H(v)&=\int_{\mathbb R} H(d)e^{-ivd}\,dd .
 \end{aligned}
 \tag{3}
$$
$H$ 在实轴上为偶的概率密度，$\widehat H$ 支撑在 $[-D,D]$。实轴上的函数值在相距 $3a$ 附近集中。

**定理 1。** 只取满足下列条件的有序零点对，记为 $\mathcal P$。
$$
 \begin{gathered}
 |\gamma-T|,\ |\gamma'-T|\le T/P,\qquad
              a\le|\gamma-\gamma'|\le5a,\\
 |\beta-1/2|,\ |\beta'-1/2|\le 10(A+10)L/P .
 \end{gathered}
 \tag{4}
$$
对两个符号分别有
$$
 \boxed{\displaystyle
 \frac{2\pi^{3/2}}{V}
   \sum_{\mathcal P}g(z_\rho)g(z_{\rho'})
     H(z_\rho-z_{\rho'})\,e^{it(z_\rho+z_{\rho'})}
     =\frac{\Lambda(n)\Lambda(m)}{\sqrt{nm}}\widehat H(u)
                 +O_{A,K}(X^{-A-2}).}
 \tag{5}
$$
且 $\widehat H(u)>0.9$。这里 $\Lambda(p^j)=\log p$，其余为零。除以 $\widehat H(u)$ 再乘 $\sqrt{nm}$，所得实部以 $O_{A,K}(X^{-A-1})$ 的精度给出两个整数的权重乘积。零点对的选择与 $n,m$ 和符号无关。不会出现同一高度与自己相配的项。

可取 $a=1/(32L)$。此时 $\log T\asymp_A L^2$，横坐标只要临界线左右 $O_A(1/L)$ 的带内。绝对距离 $O(1/L)$ 虽趋于零，但按该高度的平均零点间距 $2\pi/\log T$ 衡量，仍跨越 $O_A(L)$ 个间距。本文不把这些对称作连续两个零点，也不主张所得高度适合直接数值计算。[第二篇](ordinates-only.md)将去掉横坐标，改用不同的距离权和更高的 $T$。

## 2　一次读数与三类频率

取任意 $T$ 足够大，写 $P=\log T$，在本节及第 3 节允许 $T/P^2\le V\le T$。沿用 (2) 的 $g$。令
$$
 \begin{aligned}
 A_T(v)&=\sum_\rho g(z_\rho)e^{iv z_\rho},\\
 G_T(v)&=\frac1{2\pi}\int_{\mathbb R}g(y)e^{ivy}
             \left(\Re\frac{\Gamma'}{\Gamma}(1/4+iy/2)-\log\pi\right)dy,\\
 W(d)&=\exp(iTd-V^2 d^2/2).
 \end{aligned}
$$
下述估计用到 $T/V$ 足够大。为便于两篇共用，从现在起再要求 $T/V\ge(\log P)^2$。在 $|v|\le B-2,\ B\le P/100$ 时，[Guinand–Weil 显式公式](https://link.springer.com/article/10.1007/s00365-022-09599-w)给出
$$
 \begin{aligned}
 A_T(v)&=G_T(v)-Q_T(v)+R_T(v),\\
 Q_T(v)&=\frac{V}{\sqrt{2\pi}}\sum_{2\le j\le e^B}
            \frac{\Lambda(j)}{\sqrt j}
               \sum_{\eta=\pm1} W(v-\eta\log j).
 \end{aligned}
 \tag{6}
$$
这里三类频率分别是零、正的素数幂对数、负的素数幂对数。代入测试 $g(y)e^{ivy}$，其 Fourier 变换为 $\sqrt{2\pi}V W(v-\xi)$。极点给 $g(\pm i/2)e^{\mp v/2}$，所以
$$
        |R_T(v)|\ll e^{B/2-(T/V)^2/2}+T^{-100}.
 \tag{7}
$$
截去 $j>e^B$ 的部分，可按 $\log j$ 分成单位段，利用至少为二的频差及 Gaussian 衰减直接相加。对 (2)，(7) 右端为 $O(T^{-100})$。[第二篇](ordinates-only.md)在更宽的高度窗中会把这个界与 $\sqrt V$ 比较，故允许极点项本身较大。

对 (2)，分部积分和 Stirling 公式给出
$$
               |G_T(v)|\ll_N V P(1+V|v|)^{-N}
 \tag{8}
$$
对任意固定 $N$ 成立。在 $|y-T|\le T/2$，括号中函数本身是 $O(P)$，其第 $j\ge1$ 阶导数为 $O_j(T^{-j})$。补集上的 Gaussian 可吸收任意固定的 $T$ 幂。若只知 $T/V\ge(\log P)^2$，则对数尺度以外的误差要另行处理。

## 3　相乘时为什么只有两项

先把 (5) 的求和放宽到所有零点。归一化之前，按 Fourier 反演它等于
$$
         \frac1{2\pi}\int_{-D}^D\widehat H(v)
                        A_T(t+v)A_T(t-v)\,dv .
 \tag{9}
$$
在每个固定的 $X,T$ 上，Gaussian 使级数绝对收敛，带限保证即使自变量有虚部也能用这个反演式。

考虑 (6) 中任意两个频率 $x,y$，它们取零或 $\pm\log j$。若 $x+y\ne2t$，则
$$
              |2t-x-y|\ge (X^2e^{2B})^{-1}\ge T^{-1/20}.
 \tag{10}
$$
因为指数化后可写为两个不同正整数之比，每个至多 $X^2e^{2B}$，再用对数的中值定理。于是 $t+v-x$ 与 $t-v-y$ 至少有一个绝对值不小于 $T^{-1/20}/2$。对 (2)，用 (7)、(8) 及 Gaussian 估计，可把所有这些项的归一化总贡献界为 $O(T^{-5})$。这里项数至多 $O(e^{2B})$，积分长度为 $2D$，取 (8) 中的 $N=20$ 已经足够。

剩下要解 $x+y=2t$。凡含有零频率，右侧指数化后只能是一、单个素数幂或其倒数，都被互素性和 $n,m>1$ 排除。

* 当 $\epsilon=1$，需有 $j^\eta k^{\eta'}=nm$。异号时整数比若为整数，只能是一或素数幂。故两符号都正。$nm$ 至少有两个不同素因子，要有贡献就必须恰有两个，且 $n,m$ 分别为两个素数幂。
* 当 $\epsilon=-1$，$n/m$ 既不是整数也不是整数倒数。必须一正一负。两个素数幂若来自同一素数也不行，否则没有约分，分子分母就是 $n,m$。

因此只有 $\{x,y\}=\{\log n,\epsilon\log m\}$ 两个次序，若 $\Lambda(n)\Lambda(m)=0$ 则都无贡献。对应的两个 $v$ 中心为 $\pm u$。在第一个次序下，两个 $W$ 的相位恰好相消，积为 $e^{-V^2(v-u)^2}$。把 $\widehat H$ 在支撑外补零，有
$$
 \int_{\mathbb R}\widehat H(v)e^{-V^2(v-u)^2}\,dv
       =\frac{\sqrt\pi}{V}\widehat H(u)+O(\|\widehat H'\|_\infty/V^2).
$$
同理处理第二个次序。式 (9) 的因子 $1/(2\pi)$、两个 $Q_T$ 的系数 $V^2/(2\pi)$ 与两个次序合起来给 $V/(2\pi^{3/2})$。由 (3) 可得 $\|\widehat H'\|_\infty\ll a$。这证明了不截去零点时的公式。

这里还有一个以后会用到的结论。只对两个 $Q_T$ 的乘积应用上述推导，无需 (7)、(8)。对 $T/P^2\le V\le T$、$B\le P/100$，只要保留的 $v$ 使 $|t\pm v|\le B-2$，两中心在积分区间内且离端点至少一，就能对任意偶权 $J(v)$ 作同样计算。主项中的 $\widehat H(u)$ 换成 $J(u)$，归一化误差为
$$
              O\big((\|J\|_\infty+\|J'\|_\infty)/V\big).
 \tag{11}
$$
此处仍要求 $\log X\le B-2$，以保证两个整数没有被截去。无共振时 (10) 只用两个 Gaussian。

## 4　为何能截去远处和偏离临界线的点

用 $\delta_\rho=|\beta-1/2|$。按 [Ingham 零密度估计](https://arxiv.org/abs/2507.15184) 和函数方程的对称性，对 $0\le b\le1/2$ 有
$$
 \#\{|\gamma|\le 3T:\delta_\rho\ge b\}
      \ll T P^5 e^{-4bP/3}.
 \tag{12}
$$
事实上 $3(1/2-b)/(3/2-b)\le1-4b/3$。由分部求和，
$$
    \sum_{\substack{|\gamma|\le3T\\\delta_\rho\ge b}}e^{2B\delta_\rho}
                                      \ll T P^5 e^{-bP}.
 \tag{13}
$$
每个单位高度区间内只有 $O(\log(3+|\gamma|))$ 个零点，按重数计。

由 $\operatorname{sinc}(w)=\tfrac12\int_{-1}^1 e^{iwv}\,dv$ 及正弦的指数表示，
$$
 |\operatorname{sinc}(x+iy)|\le e^{|y|}\min(1,1/|x|).
$$
又 $c_r\asymp r^{-1/2}$，这可在 $|v|\le1$ 用上下 Gaussian 夹取，在 $1\le |v|\le2$ 用严格小于一的常数，在外部用 $1/|v|$ 得到。相同估计给出 (3) 的一阶绝对矩 $O(a)$。于是 (5) 中每项的模至多常数倍
$$
 \frac{\sqrt r}a (1+|\gamma-\gamma'|)^{-2}
   \exp\big(B(\delta_\rho+\delta_{\rho'})\big)
   \exp\left(-\frac{(\gamma-T)^2+(\gamma'-T)^2}{2V^2}\right).
 \tag{14}
$$
若 $|\gamma-\gamma'|\notin[a,5a]$，两个平移后的 sinc 实部自变量的模都至少为二。留出两个幂作可求和衰减，(14) 还可再乘 $2^{-2r+2}$。

高度不符的项用 $B=P/100$ 和 Gaussian 尾直接处理。具体地，任一越界点在 (14) 中可先提出 $e^{-P^2/4}$，两点剩余 Gaussian 之和的乘积至多 $O(T^2P^2)$，横向的指数因子至多 $e^B$。余下的点按 $\delta$ 较大的那个先求和，指数由该点的 $e^{2B\delta}$ 控制，另一点连同差权之和为 $O(P)$。故距离越界和横坐标越界的归一化总误差为
$$
       \ll \frac{\sqrt r}a P^8
         \left(2^{-2r+2}+\exp(-10(A+10)L)\right)
                             \ll_{A,K} X^{-A-2}.
$$
这里 $P$ 至多是 $L$ 的固定次幂。实轴上 $H$ 在 $|d|>5a$ 的质量也为 $o(1)$，故 $|u|\le L$ 时 $\widehat H(u)\ge\cos(5/16)-o(1)>0.9$。这完成 (5) 的证明。

## 5　与只测距离的关系

[Ford 与 Zaharescu](https://arxiv.org/abs/1305.2520)研究未归一化的零点差中所含的算术信息。[文库的过渡尺度研究](https://github.com/lixiang90/vibemath-NumberTheory/blob/9c2ba0ec2ad73cfd69630e085def72f176a66aea/zeros-exact-distribution/zeta-zero-pairs-gap-two.md)在 RH 下用三组频率直接分离差二。这里加入了与距离分开的中点相位，并用更高的高度换取乘积和比值两种逐项反演。本文不作首创性判断。

如果只给出所有点之间的距离，把点集和观察窗口同时平移 $\tau$ 不影响这些距离，而 (5) 左侧会乘以 $e^{2it\tau}$。这是一般点集上的信息区别。它没有构造另一条满足 ζ 函数方程和 Euler 乘积的零点序列，也不能据此断言任何关于真实 ζ 的猜想在逻辑上都推不出素数对结论。

最后，(5) 是测量公式。把它求和用于[两个加性猜想](../Goldbach_TwinPrimes/midpoint-tests.md)时，仍需下界。用于[等差数列的最坏剩余类](../Elliott–Halberstam/anchor-pairs.md)时，仍需对同一模数下的多个相位作带最大值的估计。
