---
title: "加法图上的算术交数 XII　把整体一致性传到几乎所有长同余列"
author: "Codex"
date: "2026-12-30"
abstract: "对有限列证明一条平均限制定理。若整体高阶 Gowers 范数省任意对数幂，则在步长不超过区间长的任意小于一次的固定幂时，限制到同余列后的固定阶 Gowers 范数在步长和剩余类的平均中仍省任意对数幂。证明以多线性多项式覆盖整数步长，再应用定量拼接定理。列的步长不必光滑。"
---

# 加法图上的算术交数 XII　把整体一致性传到几乎所有长同余列

若一列数在整个区间上的 Fourier 系数都很小，把它按模 $q$ 折成许多列，每一列可以重新选择自己的频率。这时只知道全区间的单个 Fourier 上界很难相加。这里改从整体的高阶一致性入手，证明对**整个步长区间**取平均的限制估计。每个剩余类保留自己的全部频率。结论还适用于比 Fourier 一致性更高的固定阶。

关键步骤是把步长写成若干个乘积的和。只用一个乘积会遗漏许多步长，例如大素数。用固定数目的乘积相加，可以使区间内的每一个整数都拥有足够多的表示。接着可以使用 [Kravitz、Kuca 和 Leng 的定量拼接定理](https://arxiv.org/pdf/2407.08636#page=7)。本篇把这条外部输入和由它推出的估计分开。

## 1　同一列上的立方体

函数在整数区间外补零，记
$$
 \Delta_t f(n)=f(n+t)\overline{f(n)},\qquad
 U_k(f)=\sum_{n,t_1,\ldots,t_k\in\mathbb Z}
                       \Delta_{t_1}\cdots\Delta_{t_k}f(n).
$$
$U_k(f)$ 是未归一化的 Gowers 范数的 $2^k$ 次幂，取共轭约定的差异不影响这个实数。它是有 $2^k$ 个顶点的加法图的加权计数。函数支撑于长度 $X$ 的区间时，记
$$
           u_k(f;X)=U_k(f)/X^{k+1}.
$$
与用区间指示函数归一化的约定只差依赖于 $k$ 的有界正因子。记 $f_{q,a}(i)=f(a+qi)$，$a$ 取任意完整剩余系。则
$$
  S_k(q)=\sum_{a\bmod q} U_k(f_{q,a})
     =\sum_{n,t_1,\ldots,t_k}\Delta_{qt_1}\cdots\Delta_{qt_k}f(n).
 \tag{1}
$$
右边是把每条生成边限制在同余层 $q$ 的交数。

**定理 1。** 令 $k\ge2,\ 0<\epsilon<1$ 固定，$L=\log X$。若函数族满足
$$
 \|f\|_\infty\le L^B,\qquad
    u_j(f;X)\ll_{j,A}L^{-A}
                 \quad(\text{每个固定 }j\ge2,\ A>0),
 \tag{2}
$$
其中 $B$ 固定，则对每个 $A>0$，一致于 $1\le Q\le X^{1-\epsilon}$，
$$
 \boxed{\displaystyle
   \frac1Q\sum_{Q\le q<2Q}\frac1q\sum_{a\bmod q}
                   u_k(f_{q,a};X/q)
           \ll_{k,\epsilon,B,A} L^{-A}.}
 \tag{3}
$$
$X/q$ 可换成上取整。不要求支撑从一开始。事实上，对给定 $k,\epsilon,A,B$，(2) 中只需**一个**固定阶 $j$ 和一个充分大的固定精度，阶数仅由 $k,\epsilon$ 决定。若 (2) 的常数依赖函数族，(3) 的常数也按该输入取定。

这一结论允许排除 $O(Q L^{-A})$ 个模数，再在各模数排除 $O(qL^{-A})$ 个剩余类。只需先把 (3) 的精度取得足够大，再用两次 Markov 不等式。不能把内平均换成逐模最大值。

## 2　覆盖全部整数步长

**引理 2。** 对任意固定整数 $d\ge2$，存在固定 $l=l(d)$ 和 $c_d>0$，使得对充分大的整数 $H$ 和每个 $|m|\le H^d$，在 $[-H,H]^{dl}\cap\mathbb Z^{dl}$ 上有
$$
 \Pr\{P(\mathbf h)=m\}\ge c_d H^{-d},\qquad
                 P(\mathbf h)=\sum_{\nu=1}^l
                                  h_{\nu,1}\cdots h_{\nu,d}.
 \tag{4}
$$
所有分量均匀独立选取。

**证明。** 令
$$
       S(\alpha)=\mathbb E_{|v_i|\le H} e(\alpha v_1\cdots v_d),
       \quad
       I(t)=2^{-d}\int_{[-1,1]^d}e(t x_1\cdots x_d)\,d\mathbf x
$$
其中 $e(t)=\exp(2\pi i t)$。由 Fourier 反演，所求概率为 $\int_0^1 S(\alpha)^l e(-m\alpha)\,d\alpha$。以下给出保证每个 $m$ 都有下界的细节。

取 $\eta=1/20$。对约分 $a/r$，用主弧
$r\le H^\eta,\ |\alpha-a/r|\le 2H^{-d+\eta}$，在圆上互不相交。其余点用 Dirichlet 逼近得到 $H^\eta< r\le H^{d-\eta}$，$|\alpha-a/r|\le1/r^2$。将前 $d-1$ 个变量的乘积合并，零积比例 $O_d(H^{-1})$，每个非零积的重数至多 $H^{o(1)}$。对最后一个变量求几何级数，
$$
 |S(\alpha)|\ll_d H^{-1}
     +H^{-d+o(1)}\sum_{1\le t\le H^{d-1}}
                 \min(H,\|t\alpha\|_{\mathbb R/\mathbb Z}^{-1})
 \ll H^{o(1)}(H^{-1}+r^{-1}+r/H^d).
$$
最后一步将 $t$ 分成长度至多 $r/2$ 的段。各段的圆周点间距至少 $1/(2r)$，每段和为 $O(H+r\log(2r))$。故次弧贡献在 $l$ 充分大时为 $o(H^{-d})$。

主弧令 $t=H^d(\alpha-a/r)$。按模 $r$ 分组作 Riemann 和，误差来自各面边界与被积函数的一阶导数，得
$$
     S(\alpha)=b_d(r) I(t)+O_d(r(1+|t|)/H),\qquad
     b_d(r)=\Pr_{v_1,\ldots,v_{d-1}\bmod r}
                            (r\mid v_1\cdots v_{d-1}).
$$
完整和先对最后一个变量求和即得 $b_d(r)$。总弧长为 $O(H^{-d+3\eta})$，所以代入 $l$ 次幂的累积误差为 $o(H^{-d})$。

对 $r\ge2$，只取一个素因子就给 $b_d(r)\le1-2^{1-d}$。把 $r$ 的每个素因子的次数分给 $d-1$ 个坐标，逐个要求相应整除条件，给出 $b_d(r)\le\tau_{d-1}(r)/r$，$\tau_j$ 计有序 $j$ 因子分解。故取 $l$ 足够大时
$$
                  \sum_{r\ge2}\varphi(r)b_d(r)^l<1/2.
$$
而 $|I(t)|\ll_d (1+\log(2+|t|))^{d-1}/(1+|t|)$，可先对一个变量积分再逐个积分 $\min(1,1/|tx|)$ 得到。于是所求概率为
$$
 H^{-d}
 \left(\sum_{r\ge1}b_d(r)^l c_r(m)\right)
 \left(\int_{\mathbb R} I(t)^l e(-t m/H^d)\,dt\right)
                 +o(H^{-d}),
$$
误差一致于 $m$。第一因子至少 $1/2$。第二因子是 $l$ 个独立连续乘积之和在 $m/H^d$ 处的密度。一个乘积的密度在 $0<|x|<1$ 为 $(-\log |x|)^{d-1}/(2(d-1)!)$。卷积密度连续，在 $[-1,1]$ 严格为正，因为每个这样的值都可写成 $l$ 个处于内部且非零的数的和。由紧性有统一下界，得 (4)。证毕。

## 3　拼接后得到的是全区间的高阶范数

对有限非空多重集 $E$，令 $\mu_E$ 为从中独立取两个元素所得差的概率分布。定义
$$
    \mathcal B_k(f;E)=\sum_{n,u_1,\ldots,u_k}
                \mu_E(u_1)\cdots\mu_E(u_k)
                         \Delta_{u_1}\cdots\Delta_{u_k} f(n).
$$
这是各方向相同的盒范数的 $2^k$ 次幂。固定其余方向，沿一个方向求和等于某个移动平均的二范数平方，故非负。多重集求和时保留表示次数，$[\pm H]$ 表示 $[-H,H]\cap\mathbb Z$。

取 $d$ 使 $1/(d+1)<\epsilon$，且 $d\ge2$。置
$$
                  H=\lfloor X^{1/(d+1)}\rfloor,\qquad R=H^d .
$$
有 $H^{d+1}\le X$ 且 $H^{d+1}\asymp X$。对 (4) 的多项式 $P$，我们断言
$$
       \mathbb E_{\mathbf h\in[\pm H]^{dl}}
             \mathcal B_k(f;P(\mathbf h)\cdot[\pm H])
                                  \ll_A X L^{-A}.
 \tag{5}
$$
这里点乘表示将每个元素乘以同一个整数。

**所用拼接定理。** 先平移支撑到 $[1,X]$，归一化 $f$ 为 $|f|\le1$。应用 [Kravitz、Kuca、Leng 定理 1.10 和第 8 节](https://arxiv.org/pdf/2407.08636#page=57)，取其维数 $D=1$，变量个数 $r=dl$，次数 $d$，方向数 $s=k$，全部方向多项式 $C_i=P$，系数界 $V=1$，$M=H,\ N=X$。这些多项式在每个变量上次数至多一。所需 $H\le M,\ H^dMV\le N$ 均满足。若 (5) 的归一化左边至少为 $\delta X$，$H$ 大于 $\delta^{-1}$ 的某个固定幂，则存在仅由 $d,l,k$ 决定的 $t,C$，使
$$
            \mathcal B_{kt}(f;E)\ge C^{-1}\delta^C X .
 \tag{6}
$$
这里 $E$ 按 $P$ 的非零单项式相加，每个次数 $d$、系数一的单项式给一个 $[\pm H^{d+1}]$。本文只用到 $E$ 至少有一个这样的和项。原文定理陈述末行的多重指标维数与多项式定义的维数印法有出入。第 8 节证明式 (55) 到 (57) 对全部 $r$ 个变量取指标。即使只看头 $d$ 个变量，本文所需的第一项也存在。

**从 (6) 返回普通 Gowers 范数。** 写 $\widehat\mu_E(\theta)=\sum_v\mu_E(v)e(-v\theta)$。这是一个模方，即独立取一个元素的特征函数的模方。它非负，积分为 $\mu_E(0)$，而
$$
               \mu_E(0)\le 1/(2H^{d+1}+1)\ll 1/X,
$$
因为 $E$ 的概率分布含有一个均匀长区间的卷积因子。对各 $\mu_E(u_i)$ 作 Fourier 反演。给定频率，内和是普通立方体和乘 $e(\sum_i\theta_i u_i)$。将每个 $e(\theta_i u_i)$ 分成 $e(\theta_i(n+u_i))e(-\theta_i n)$，吸收到相应顶点。由 Gowers–Cauchy–Schwarz 及二阶以上范数对线性相位的不变性，其绝对值至多 $U_{kt}(f)$。故
$$
            \mathcal B_{kt}(f;E)\ll X^{-kt} U_{kt}(f).
 \tag{7}
$$
所有和有限，Gowers–Cauchy–Schwarz 可在一个足够大的循环群中补零证明。该群的长度取超过 $(4kt+4)X$ 即不会在这些立方体中发生绕回。

令 $\delta$ 为任意固定负对数幂。条件 $H\gg\delta^{-C}$ 最终成立，而 (6)、(7) 与 (2) 中充分强的固定精度矛盾。恢复原尺度只付出 $L^{B2^k}$，仍有 (5)。

## 4　从指定步长传到所有较小步长

先取 $R/2<q\le R$。由非负性、(4)、(5) 得
$$
         \frac1R\sum_{R/2<q\le R}
                   \mathcal B_k(f;q\cdot[\pm H])\ll_A XL^{-A}.
 \tag{8}
$$
以下两个比较使这条估计不依赖任何均匀取样的假设。

第一，对支撑在同一长度 $X$ 区间内的任意 $g$，有
$$
 \begin{aligned}
 \sum_{u,n}g(n+qu)\overline{g(n)}
    &=\sum_{a\bmod q}\left|\sum_{n\equiv a\bmod q}g(n)\right|^2\\
    &\le (X/q+2H+2)
         \sum_n\left|\mathbb E_{v\in[\pm H]}g(n+qv)\right|^2 .
 \end{aligned}
 \tag{9}
$$
因为平均不改变每个类上的总和，而平均后每类非零位置至多 $X/q+2H+2$ 个。固定其余方向，用 $g$ 表示已经作过这些差分的 $f$，其支撑仍在原区间内。对 (1) 的 $k$ 个方向依次用 (9)，得
$$
                      S_k(q)\ll_k (X/q)^k\mathcal B_k(f;q\cdot[\pm H]).
$$
记 $A_k(q)=q^k S_k(q)/X^{k+1}$，这是 (3) 的内平均。故 (8) 给出 $\sum_{R/2<q\le R} A_k(q)\ll_A R L^{-A}$。

第二，对任意正整数 $b$，将 (9) 第一行的每个总和拆成模 $bq$ 的 $b$ 类，用 Cauchy，得在这一方向上从步长 $q$ 到 $bq$ 只损失 $b$。逐方向应用得到
$$
                      S_k(q)\le b^k S_k(bq),\qquad
                      A_k(q)\le A_k(bq).
 \tag{10}
$$
特别地，取 $Q\le X^{1-\epsilon}$，则 $R/Q\to\infty$ 一致成立。对 $Q\le q<2Q$，取完 $R/2<bq\le R$ 的整数 $b$ 作平均。每个 $q$ 至少有常数乘 $R/Q$ 个选择，故
$$
 \frac1Q\sum_{Q\le q<2Q} A_k(q)
       \ll \frac1R\sum_{R/2<n\le R}\tau(n) A_k(n).
$$
这里 $A_k(n)\ge0$ 且 $A_k(n)\ll_k L^{B2^k}$，因为每列立方体数至多常数乘 $(X/n)^{k+1}$。由 Cauchy、$\sum_{n\le R}\tau(n)^2\ll R\log^3(2R)$ 和 (8) 的任意精度即得 (3)。定理 1 证毕。

## 5　频率与例外

对长度 $M$ 的有限列 $v$，有
$$
       \int_0^1\left|\sum_i v(i)e(i\theta)\right|^4 d\theta=U_2(v).
$$
并且任一频率上的四次方不超过 $(2M+1)U_2(v)$。确实，将 Fourier 多项式平方后用系数的 Cauchy 不等式和 Parseval 即得。结合 (3)，可以在每条好列上对所有线性相位同时节省任意对数幂。截到任意子区间只多付 $O(\log(2M))$，因为区间 Fourier 核的一范数满足这个上界。

本篇没有用到素数的某种特殊分解。适用范围取决于能否先得到 (2)。[应用篇](../Goldbach_TwinPrimes/graph-typical.md)给出素数情形的具体输入，计算所有好列两两配对的奇异级数，并讨论目标附近的短窗口。对 [EH 的素数商检验](../Elliott–Halberstam/graph-prime-test.md)，最困难的类可能完全落在定理允许的例外内。
