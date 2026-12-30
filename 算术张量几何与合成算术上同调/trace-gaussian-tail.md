---
title: "素数图的条件配对 LVI　临界覆盖率在满覆盖附近的精确公式"
author: "Codex"
date: "2026-12-30"
abstract: "在零和正态分布上解带截断的边际方程，证明满足一阶矩条件的小扰动仍能由和恒定的联合分布实现。由此给出固定维数至少三时，正态边际的和在小正阈值处的精确尾容量。应用于素数表临界曲线，得到满覆盖缺额的渐近等价式。"
---

# 素数图的条件配对 LVI　临界覆盖率在满覆盖附近的精确公式

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

[第五十五篇](trace-transport.md)把临界覆盖率写成三个固定边际的极值。这是一个有独立文献的问题，可以对照 [Puccetti 与 Rüschendorf，Sharp Bounds for Sums of Dependent Risks](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDE2B2C38806F227D68580907AACD528/S0021900200119357a.pdf/sharp_bounds_for_sums_of_dependent_risks.pdf) 的对偶上界、区间内完全混合和区间外配对。困难在于，小正阈值时需要混合的截断正态密度跨过峰顶，且截断很宽，不能在整个区间上使用单调或凹密度条件。下文给出一个基于条件期望算子和 Hermite 多项式的证明。它也给出一个可以独立使用的局部稳定性引理。

## 1　定理与算术推论

固定整数 $n\ge3$，写 $k=n-1$。令 $\gamma$ 为一维标准正态概率，$\phi,\Phi$ 为其密度和分布函数，$\overline\Phi=1-\Phi$。设
$$
 M_n(h)=\max\Pr\{X_1+\cdots+X_n\ge nh\},\qquad X_i\sim\gamma .
$$
允许任意相关。最大值也等于支撑在这个闭半空间内、各边际至多 $\gamma$ 的非负测度的最大质量，补足证明同[第五十五篇](trace-transport.md)。由正态的对称性，该篇的 $F(-3h)=M_3(h)$。

对 $h>0$，取唯一的正根 $d$ 满足
$$
                \int_{-d}^{kd} x\phi(h+x)\,dx=0,\qquad
                       a=h-d,\quad b=h+kd .                       \tag{1}
$$

**定理 1。** 对每个固定 $n\ge3$，当 $h>0$ 充分小时，有精确公式
$$
                  M_n(h)=\overline\Phi(a)+k\overline\Phi(b).      \tag{2}
$$
对每个满足 $a\ge0$ 的 $h$，由单调密度的完全混合定理也有 (2)。所有 $h>0$ 都有 (2) 右侧给出的上界。特别地
$$
          1-M_n(h)\sim\frac{h}{\sqrt{2\log(1/h)}}\qquad(h\downarrow0).
                                                                    \tag{3}
$$

**素数表的推论。** 在[应用 XXVIII](../Goldbach_TwinPrimes/trace-critical-limit.md)的窗口与符号下，取固定 $s>0$，令
$$
      m_s(Y)=\left\lfloor L^2\ell^{-(1-3c)}
                           e^{-cs\sqrt E}\right\rfloor,\quad
       c=\log(4/3),\quad L=\log Y,\quad\ell=\log L,\quad E=\log\ell .
$$
则
$$
       \boxed{\displaystyle
          \lim_{s\downarrow0}\frac{3\sqrt{2\log(1/s)}}{s}
                    \left(1-\lim_{Y\to\infty} C_Y(m_s(Y))\right)=1 .}
                                                                    \tag{4}
$$
这是先让 $Y$ 增长、再缩小固定的短缺参数 $s$。它不允许直接指定随 $Y$ 变小的 $s(Y)$ 后要求相对误差。算术输入只在把内层极限换成 $F(-s)$ 时使用。

## 2　截断点和对偶上界

将 (1) 的积分记为 $I_h(d)$。与 $d$ 求导得到
$$
 \begin{aligned}
 I'_h(d)&=d\{k^2\phi(h+kd)-\phi(h-d)\},\\
 \frac{k^2\phi(h+kd)}{\phi(h-d)}
    &=k^2\exp\{-nhd-(k^2-1)d^2/2\}.
 \end{aligned}                                                      \tag{5}
$$
该比值从 $k^2>1$ 严格降至零。$I_h(0)=0$，极限为 $-h$，故恰有一个正根，且根处导数为负。在 $h=0$ 时对任意固定 $d>0$ 积分为 $\phi(d)-\phi(kd)>0$，所以 $h\downarrow0$ 时正根趋于无穷。

在实线上令 $g(x)$ 在 $x\le a$ 为零，在 $x\ge b$ 为一，中间线性。若 $\sum_i x_i\ge nh$，则 $\sum_i g(x_i)\ge1$。确实只须考虑所有 $x_i<b$ 的情形，此时各项至少是 $(x_i-a)/(b-a)$。对任一联合分布取期望，得到
$$
       M_n(h)\le n\int g\,d\gamma
                  =\Phi(b)-\Phi(a)+n\overline\Phi(b).             \tag{6}
$$
最后一步用 (1) 及 $b-a=nd$。

为达到 (6)，有两块质量要构造。对 $z>b$，将一个位置取成 $z$，其他 $k$ 个位置全取 $(nh-z)/k$，以 $\phi(z)\,dz$ 为质量，对每个特殊位置各做一次。每个坐标在 $[b,\infty)$ 上恰用完原密度。在 $x=h-u\le a$ 上使用 $k^2\phi(h+ku)$，由 (5) 和 $u\ge d$ 知它不超过 $\phi(x)$。这些向量的和恰为 $nh$，总质量 $n\overline\Phi(b)$。

故只剩下证明截在 $[a,b]$ 的密度能使 $n$ 项之和恒为 $nh$。若 $a\ge0$，归一化并线性换到 $[0,1]$ 后密度递减，均值恰为 $1/n$。可用 [Wang 与 Wang 定理 2.4](https://sas.uwaterloo.ca/~wang/papers/2011Wang-Wang-JMVA.pdf#page=7)。以下小 $h$ 的证明不依赖该定理。

## 3　截断零和正态分布的稳定性

取 $\rho=-1/k$。设 $(U_1,\ldots,U_n)$ 是交换的标准正态向量，不同坐标的相关系数为 $\rho$。可用独立标准正态减去样本平均后乘 $\sqrt{n/(n-1)}$ 构造，故 $\sum U_i=0$。记
$$
      D=\{\max_i |U_i|\le d\},\quad
      c_0=\frac{1-|\rho|}{2(1+|\rho|)},\qquad
      c_1=\frac{\rho^2}{2(1+\rho^2)} .
$$
因 $|\rho|\le1/2$，$c_0>c_1$。

**引理 2。** 对 $d\to\infty$，设 $g_d$ 是 $[-d,d]$ 上非负密度，不必归一化。若
$$
           \int_{-d}^d xg_d(x)\,dx=0,\qquad
           \|g_d/\phi-1\|_\infty=o(e^{-c_1d^2}),                   \tag{7}
$$
则对所有充分大的 $d$，有非负联合测度全部边际均为 $g_d(x)\,dx$，且支撑在坐标和为零的平面上。最大范数可取本性上确界。

**证明。** 在 $\mathcal H_d=L^2([-d,d],d\gamma)$ 内取实函数，向区间外延拓为零。记 $x$ 也表示恒等函数。定义
$$
        B_d f(x)=\mathbb E\left[\mathbf1_D \sum_i f(U_i)
                                                 \mid U_1=x\right].
$$
由交换性，
$$
         \langle f,B_d g\rangle
              =\frac1n\mathbb E\mathbf1_D
                       \left(\sum_i f(U_i)\right)\left(\sum_i g(U_i)\right).
$$
因此 $B_d$ 自伴、非负，且 $B_d x=0$。

先去掉 $\mathbf1_D$，对应全直线算子为 $I+kK$，$Kf(x)=\mathbb E[f(U_2)\mid U_1=x]$。标准正态下的 Hermite 多项式 $H_j$ 由 $e^{tx-t^2/2}=\sum H_j(x)t^j/j!$ 给出。计算两个生成函数的内积得 $e^{st}$，所以它们正交。正交补为零，因为与全部多项式正交的 $L^2$ 函数乘 $d\gamma$ 的双边 Laplace 变换整且在零处各阶导数全为零，再用 Fourier 唯一性即可。条件期望代入生成函数给 $KH_j=\rho^jH_j$。故在与 $x$ 正交的空间，
$$
               \langle f,(I+kK)f\rangle\ge(1-k^{-2})\|f\|_2^2 .   \tag{8}
$$
区间内与 $x$ 正交的函数零延拓后仍然正交。

给定 $U_1=x$ 且 $|x|\le d$，其余每一坐标的条件均值为 $\rho x$，方差 $1-\rho^2$，由并集界有
$$
 q_d(x)=\Pr(D\mid U_1=x)\ge1-2k e^{-c_0 d^2}.
$$
因 $(\sum_i f(U_i))^2\le n\sum_i f(U_i)^2$，截断从 (8) 左边扣去的量至多 $2nk e^{-c_0d^2}\|f\|_2^2$。故在 $x^\perp\subset\mathcal H_d$ 上，$B_d$ 有与 $d$ 无关的正下界，逆算子有界。确实其像闭，又由自伴性知像在此空间稠密。

令 $b_d=g_d/\phi-q_d$。由 (7) 及 $q_d$ 的偶性，$b_d\perp x$。取 $f=B_d^{-1}b_d$ 于这个子空间，则 $\|f\|_2\ll_n\|b_d\|_\infty$。还须保证 $f$ 小到不会引入负质量。给定 $U_1=x$ 时 $U_2$ 的分布相对 $\gamma$ 的密度 $k_x$，由一维正态密度平方配方有
$$
          \|k_x\|_{L^2(\gamma)}
                    =(1-\rho^4)^{-1/4} e^{c_1x^2}.
$$
将 $B_df=b_d$ 中第一项 $q_d(x)f(x)$ 移到一边，其他各项取绝对值并略去截断，便有
$$
 \|f\|_\infty\ll_n \|b_d\|_\infty+e^{c_1d^2}\|f\|_2=o(1).
$$
最后一步用 (7) 及 $c_0>c_1$。把原零和向量的联合概率乘以
$$
                      \mathbf1_D\left(1+\sum_i f(U_i)\right).
$$
这在充分大 $d$ 时非负。其第一边际相对 $\gamma$ 的密度为 $q_d+B_df=g_d/\phi$，其他边际相同，且没有改变坐标和。引理得证。

## 4　先配掉长尾，再用稳定性

回到小 $h>0$ 和 (1) 的正根。积分分部得
$$
           h(\Phi(b)-\Phi(a))=\phi(h-d)-\phi(h+kd).
$$
由 $d\to\infty$ 先知 $h\ll e^{-(d-h)^2/2}$，从而 $hd\to0$，再代回即得
$$
                        h\sim\phi(d),\qquad
                    d\sim\sqrt{2\log(1/h)} .                       \tag{9}
$$

减去 $h$ 后，目标密度为 $x\mapsto\phi(h+x)$，$-d\le x\le kd$，一阶矩为零。对 $d<z<kd$，用一份坐标 $z$ 和 $k$ 份 $-z/k$，质量 $\phi(h+z)\,dz$，每个特殊位置各做一次。于是在中心段 $[-d,d]$ 剩下的每份密度为
$$
       g_d(x)=\phi(h+x)-
             \mathbf1_{-d\le x<-d/k}\, k^2\phi(h-kx).              \tag{10}
$$
减去的联合测度交换且坐标和为零，故 $g_d$ 一阶矩仍为零。第一项除以 $\phi(x)$ 与一之差至多 $O(hd+h^2)$。第二项除以 $\phi(x)$ 后至多
$$
            k^2 e^{-(1-k^{-2})d^2/2}.
$$
这个衰减指数严格大于 $c_1$，而第一项由 (9) 也满足 (7)。所以 $g_d$ 在充分大 $d$ 时非负，且符合引理 2。将所得零和测度加回长尾部分，再把所有坐标加上 $h$，就给出了第 2 节所需的中心段联合测度。于是 (6) 取等，证明 (2)。

最后由正态尾积分分部 $\overline\Phi(t)\sim\phi(t)/t$，故
$$
        1-M_n(h)=\overline\Phi(d-h)-k\overline\Phi(h+kd)
                            \sim h/d .
$$
用 (9) 即得 (3)、(4)。证毕。

这个证明的适用范围是端点附近，另有第 2 节的单调密度区域。中间区域仍可用[上一篇的有限线性规划](trace-transport.md)作双边逼近。没有用连续极限中的等式推断有限范围的素数表已经足以填满全部位置。
