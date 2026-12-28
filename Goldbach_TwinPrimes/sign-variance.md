---
title: "加法约束下的约数反射 XXX　重复位置的方差常数与正态极限"
author: "Codex"
date: "2026-12-29"
abstract: "对所有模数共用一张随机符号表的读数，证明方差的渐近主项，给出与截距有关的欧拉乘积。额外的对数因子来自同一差值的两种步数分解。再用逐坐标替换及实对称矩阵的谱分解证明正态极限。"
---

# 加法约束下的约数反射 XXX　重复位置的方差常数与正态极限

[第二十九篇](signed-first.md)只要求方差趋于零。本篇进一步计算它的大小。若把每一个不同模数下的读数都当成独立随机量，就会漏掉一个随组长增长的因子。

## 1　结论

仍取 $0<B<1$ 固定，$L=\log X$，$Q=\lfloor H/L^B\rfloor$，$K=H/Q$，区间和直线同[第二十五篇](off-step.md)。两端分别取素数或固定粗合数类，质量为 $\alpha,\beta$。按公共坐标递增选每个非空类的第一个位置，在全部整数模数 $Q\le q<2Q$ 上共用一张独立等概率正负符号表。记第二十九篇式 (1) 的读数为 $Z$，期望为 $D_0$，方差为 $V$。本篇保留原始两个支撑，包括可能出现的中点。

用[第十九篇](column-switch.md)的 $c_h(p)$，即 $p\mid h$ 时为 $1/(p-1)$，否则为 $-1/(p-1)^2$。置
$$
 \mathfrak V(h)=\prod_p\left[
 (1-1/p)^2(1+c_h(p)/p)
      +\frac2p(1-1/p)(1+c_h(p))\right].
 \tag{1}
$$
每个因子为正且为 $1+O(p^{-2})$，因而 $\mathfrak V(h)$ 在两个正常数之间。

**定理 1。** 在全部允许的截距和区间上一致有
$$
 \boxed{\displaystyle
        V=(\alpha\beta(\log2)^2\mathfrak V(h)+o(1))
                         \frac{K^2\log K}{L^2}.}
 \tag{2}
$$
沿任意这类目标序列，对随机符号的分布有
$$
                    \frac{Z-D_0}{\sqrt V}\ \Longrightarrow\ N(0,1).
 \tag{3}
$$
中心使用实际被选中的共同位置平均数 $D_0$。把它换成全部真实位置数，需要额外控制被遮住的数目，不能只凭相对损失趋零。

## 2　把重复读数写成步数的公倍数

记 $w_{ij}$ 为左端选到 $i$ 且右端选到 $j$ 的模数个数除以 $Q$。对 $i\ne j$，暂时允许类内所有位置都参与，设
$$
    u_{ij}=x_i y_j\,m(|i-j|)/Q,\quad
       m(v)=\#\{Q\le q<2Q:q\mid v\},\qquad
    V_*=\sum_{i\ne j}u_{ij}^2 .
$$
第二十九篇式 (4) 给出 $V=\sum_{i<j}(w_{ij}+w_{ji})^2$。先计算 $V_*$，再控制选择第一个位置和反向配对的影响。

展开 $m(|i-j|)^2$，每个有序模数对恰按下式表示一次，
$$
   |i-j|=g a b v,\qquad q=bv,\qquad q'=av,\qquad (a,b)=1,
                    \qquad ga,gb\le K .
$$
这里 $g$ 是两个正步数的最大公因数。记
$$
    J_{a,b}=\{v>0: Q\le av,bv<2Q\},\qquad
    \mathfrak S_d(h)=\prod_{p\mid d}(1+c_h(p)).
$$
则
$$
 \begin{aligned}
 V_*&=\frac{2\alpha\beta}{Q^2 L^2}(1+O(1/L))\,\mathcal I
                      +O_A(H^2 Q^{-2}L^{-A}),\\
 \mathcal I&=\sum_{\substack{(a,b)=1\\g\max(a,b)\le K}}
      \mathfrak S_{gab}(h)\int_{J_{a,b}}(H-gab v)_+\,dv .
 \end{aligned}
 \tag{4}
$$
和中 $a,b,g$ 都是正整数，$dv$ 是实积分。证明时先给两列恢复对数权，相对误差 $O(1/L)$。对给定方向与 $i$，另一端 $m_{i\pm gabv}$ 走过模 $gab$ 的一个剩余类，$v$ 另受 $i\pm gabv\in I$ 限制。用第十九篇式 (6)，再对 $i$ 在模 $gab$ 的可逆类上用一次同式，同时可逆的比例给出 $\mathfrak S_{gab}(h)$。两个方向上的交集长度均为 $(H-gabv)_+$。所有参数个数及模数均为固定对数幂，故可留任意精度。这正是第十九篇式 (7) 的计算，保留了模数对的重数。

## 3　每个二进区间的贡献

将 (4) 按 $M\le\max(a,b)<2M$ 分组，$M=1,2,4,\ldots$，$M\le K$。写 $G=K/M$，令
$$
              u=a/M,\quad w=b/M,\quad t=g/G,\quad s=vM/Q .
$$
有贡献时 $1\le\max(u,w)<2$，$\min(u,w)\ge1/2$，且 $0<t\le1$。把该组除以 $HQK$，所得为
$$
 \frac1{M^2G}\sum_{a,b,g}
       \mathbf1_{(a,b)=1}\mathfrak S_{gab}(h)\,\Psi(u,w,t),
 \tag{5}
$$
其中
$$
 \Psi(u,w,t)=\mathbf1_{1\le\max(u,w)<2}\mathbf1_{0<t\le1}
        \int_{\substack{1\le us\le2\\1\le ws\le2}}(1-tuws)_+\,ds .
$$
积分本身要求若有正贡献则 $t\max(u,w)<1$，所以已经包含原来的步数上限。$\Psi$ 有界、紧支撑、Riemann 可积。

**算术平均。** 当 $M,G$ 同时趋于无穷时，(5) 为
$$
                    \mathfrak V(h)\int\Psi+o(1)
 \tag{6}
$$
且误差一致于 $h$。先把互素要求和乘积都截到 $p\le P$，在固定周期的各个剩余类上取 Riemann 和。模 $p$ 下，若 $a,b$ 都不被整除，权的条件平均为 $1+c_h(p)/p$，因为还要看 $g$。若恰有一个被整除，权为 $1+c_h(p)$。两者都被整除时权为零。合起来正好得到 (1)。

为放回尾项，令 $f(v)=v/\varphi(v)$。由 $\mathfrak S_{gab}(h)\le f(g)f(a)f(b)$，以及[第二十二篇式 (4)](shared-columns.md)的任意固定矩界，(5) 的绝对值在 $M,G\ge1$ 时有一致常数界，截断权的二阶平均也有界。某个 $p>P$ 同时整除 $a,b$ 的比例总计 $\ll\sum_{p>P}p^{-2}$，故删去这些点的代价由 Cauchy 不等式一致趋零。剩余局部因子的改动由常数乘
$$
               f(g)f(a)f(b)\sum_{\substack{p>P\\p\mid gab}}1/p
$$
控制。$p\mid gab$ 的比例为 $O(1/p)$，固定矩界及 Cauchy 不等式给出平均尾差 $O(\sum_{p>P}p^{-3/2})$。这证明 (6)。

**实积分。** 先对 $t$ 积分。可用的 $s$ 满足 $uws\ge\max(u,w)\ge1$，因此
$$
 \int_0^1(1-tuws)_+\,dt=\frac1{2uws}.
$$
再对 $s$ 积分得到 $\log(2\min(u,w)/\max(u,w))_+/(2uw)$，这里取对数值的正部。分 $u\ge w$ 和 $w\ge u$ 两半，取较大者 $z$ 及比值 $r$ 为坐标，得到
$$
       \int\Psi=\int_1^2\frac{dz}z\int_{1/2}^1\log(2r)\frac{dr}r
                  =\frac12(\log2)^3 .
$$
对任意固定 $R$，满足 $M<R$ 或 $G<R$ 的组数为 $O(1+\log R)$，每组归一化后有界。在其余组上应用 (6)，先让 $K$ 增长，再让 $R$ 增长。因组数为 $\log K/\log2+O(1)$，得到
$$
     \mathcal I=\left(\tfrac12(\log2)^2\mathfrak V(h)+o(1)\right)HQK\log K .
$$
代回 (4)，$V_*$ 具有 (2) 给出的主项。$\log K$ 来自每个内部二进区间都贡献了同一量级。

## 4　恢复第一个位置的选择

由 $0\le w_{ij}\le u_{ij}$，
$$
 0\le V_*-\sum_{i\ne j}w_{ij}^2
                \le2\sum_{i\ne j}u_{ij}(u_{ij}-w_{ij}).
$$
右边依旧按 (4) 的 $g,a,b,v$ 计数。对第二个模数 $q'=av$，若两个位置没有同时被选中，则同一端存在一个更早的入选位置。它形如 $i+\ell av$，$|\ell|\le K$。若在左端则与 $i$ 不同，若在右端则与 $j=i\pm gabv$ 不同。因此有三个不同的形式，变量为 $i,v$。即使两端斜率相同，截距仍相差非零的 $\sigma h$。

在每个 $M$ 组内，变量盒子可放宽为 $i\in I$、$0<v\le2Q/M$。用第二十二篇引理 2 的平方权，三个形式同时入选的点数为
$$
           O\left(\frac{HQ}{M L^3}(1+\log L)^{O(1)}\right).
$$
这里各斜率和非零差均为对数幂量级，盒子短边 $\gg X/L^{2B}$，该引理的取整估计仍成立。组内有 $O(M^2 K/M)$ 种 $a,b,g$，至多 $O(K)$ 种额外步数 $\ell$，故除以 $Q^2$ 并合并各组后，误差为
$$
        O\left(\frac{K^2\log(2K)}{L^2}\cdot
                         \frac K L (1+\log L)^{O(1)}\right)=o(V_*).
$$
同理，反向乘积 $\sum_{i\ne j} w_{ij}w_{ji}$ 要求 $x_i y_i x_j y_j=1$，有四个不同形式，不需要额外步数。相对于 $V_*$ 的误差至多 $O(L^{-2}(1+\log L)^{O(1)})$。这证明 (2)。

## 5　正态极限

写 $c_{ij}=w_{ij}+w_{ji}$ 对 $i\ne j$ 成立，$c_{ii}=0$，取对称矩阵 $C=(c_{ij})$。则 $Z-D_0=\tfrac12\varepsilon^\top C\varepsilon$，$V=\sum_{i<j}c_{ij}^2$。由第二十九篇式 (3)，
$$
       \|C\|_{\rm op}\le\max_i\sum_j|c_{ij}|\ll K/L .
$$
因为要产生非对角项，另一端必须在同类的另一个位置出现。因此由 (2)，
$$
                  \|C\|_{\rm op}/\sqrt V\ll1/\sqrt{\log K}=o(1).
 \tag{7}
$$

给出直接证明。将二次型除以 $\sqrt V$，逐个坐标用独立标准正态替换等概率符号。对第 $i$ 步固定其余变量，归一化二次型是 $U+z_i W_i$，其中
$W_i=\sum_j c_{ij}z_j/\sqrt V$。对特征函数在 $U$ 处展开到二阶，常数项、一次项和二次项的期望相同，余差至多 $O_\theta(\mathbb E|W_i|^3)$。独立、均值零、方差一、四阶矩至多三给出
$$
        \mathbb E|W_i|^3\ll\left(\sum_j c_{ij}^2/V\right)^{3/2}.
$$
所有行的括号之和为二，最大值至多 $\|C\|_{\rm op}^2/V=o(1)$，故总余差趋零。

替换完毕后正交对角化。若 $\lambda_i$ 是 $C$ 的特征值，因 $\operatorname{tr}C=0$，归一化二次型与
$$
            \sum_i\frac{\lambda_i}{2\sqrt V}(g_i^2-1)
$$
同分布，$g_i$ 独立标准正态。其方差为一，最大系数趋于零，绝对三阶矩之和也趋于零。由独立和的中心极限定理得 (3)。证毕。

一般二次型极限定理的背景可参见 [de Jong 的研究](https://doi.org/10.1007/BF00354037)。这里用到的关键算术信息是 (7) 中的分母比单行和多出 $\sqrt{\log K}$。正态极限定理刻画的是围绕 $D_0$ 的波动，在 $D_0=0$ 时同样成立，因而不能单靠它证明存在配对。

## 6　只问正负号

**推论 2。** 即使不知道真实配对数 $T_0$ 的大小，也有一致公式
$$
        \Pr_\varepsilon(Z>0)=\frac12+
              \frac12\mathbf1_{T_0>0}+o(1).
$$
在 $T_0=0$ 的任何子序列上，$D_0=0$，由 (3) 及标准正态在零点无原子，正号概率趋于一半。仅由分布对称性还不能排除零点有大原子。在 $T_0\ge1$ 的子序列上，$D_0\ge1-o(1)$ 而 $V=o(1)$，故正号概率趋于一。

因此若能独立证明对某个固定 $\delta>0$，正号概率总在 $1/2+\delta$ 以上，就能推出所需位置存在。这个正偏差尚未证明。[第三十一篇](sign-tests.md)列出有限样本中正号与零值的频率，特别把人为删改过的对照表和原始素数表分开。
