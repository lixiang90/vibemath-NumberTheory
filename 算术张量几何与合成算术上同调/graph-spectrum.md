---
title: "加法图上的算术交数 II　两尺度相减的精确频谱和符号界"
author: "Codex"
date: "2026-12-30"
abstract: "用相距一倍的模数权相减，得到去掉水平相等项后的核。它在任意给定直径内具有精确的有理频率展开。原始差分交数的负部在平方根尺度以上按任意幂衰减。给出近乎收缩的权、全尺度正性的另一种选择，以及紧支正性的障碍。"
---

# 加法图上的算术交数 II　两尺度相减的精确频谱和符号界

在[第一篇](graph-intersection.md)的恒等边上，$C_q(n)=\mathbf1_{q\mid n}$，$C_q^\circ(n)=\mathbf1_{n\ne0}C_q(n)$。把 $C_q$ 在一段模数上取正平均，来自不同整数的相交会积成很大的背景。若希望水平相等的系数仍为一，又想把均匀背景消掉，连续权应满足
$$
              \int W(u)\,du=1,\qquad \int W(u)\frac{du}{u}=0.
$$
困难在于负权可能破坏符号。本篇同时处理这两个要求。全部估计对任意有限复数列成立。

## 1　算子与结论

取固定的非负光滑函数 $w$，支撑于 $[1,R]$，积分为一，$R>1$。在正半轴以外补零。取 $Q\ge1$，置
$$
 \begin{aligned}
 W(u)&=w(u/2)-w(u),\qquad a_Q=Q^{-1}\sum_{q\ge1} W(q/Q),\\
 \mathcal A_Q(n)&=\frac1Q\sum_{q\ge1}W(q/Q)C_q(n),\\
 T_Q(n)&=-\frac1Q\sum_{q\ge1}W(q/Q)C_q^\circ(n),\\
 A_Q&=\delta_0-T_Q=\mathcal A_Q+(1-a_Q)\delta_0 .
 \end{aligned}
 \tag{1}
$$
两项矩条件直接由换元得出，Poisson 求和给 $a_Q=1+O_{w,j}(Q^{-j})$，$j$ 任意。$T_Q(0)=0$，$A_Q(0)=1$，对角的归一化完全精确。核 $K$ 作用为 $(K*f)(x)=\sum_y K(x-y)f(y)$。未经截断时，本文只把它用于有限配对。

**定理 1。** 设 $f$ 支撑在直径至多 $H$ 的整数区间上，$H\le Q^2$。定义偶函数
$$
 D(y)=\frac1{|y|}\sum_{\substack{k\ge1\\ k\ \text{odd}}}
                           w\left(\frac{k}{2|y|}\right),\qquad D(0)=0.
 \tag{2}
$$
对任意 $j\ge2$，有
$$
 -\eta\|f\|_2^2\le\langle A_Q*f,f\rangle
             \le(\|D\|_\infty+\eta)\|f\|_2^2,\qquad
 \eta=C_{w,j}(H/Q^2)^j .
 \tag{3}
$$
这里 $\|f\|_2^2=\sum_n|f(n)|^2$。若 $w$ 满足下文的二阶 Gevrey 导数界，可取 $\eta=C_w\exp(-c_w Q/\sqrt H)$，$H>0$。这也适用于乘上相位 $e(tn)$ 的核。对 $\mathcal A_Q$ 只需另付 $|1-a_Q|$。若 $H<Q$，直接有 $A_Q*f=f$ 在原区间上成立。

差权含有负项，(3) 是对这些项合成后的估计。极化后，对支撑在同一区间中的 $f,g$，有
$$
 \left|\langle A_Q*f,g\rangle+\eta\langle f,g\rangle\right|^2
 \le
 \left(\langle A_Q*f,f\rangle+\eta\|f\|_2^2\right)
 \left(\langle A_Q*g,g\rangle+\eta\|g\|_2^2\right).
 \tag{4}
$$
这只是带代价的 Cauchy 不等式。在二元素数问题中要控制一个可能为负的混合项，(4) 本身不足以解决它。

## 2　零频率处的常数

采用 $\widehat F(y)=\int_{\mathbb R}F(t)e(-ty)\,dt$。引入
$$
   F(t)=\sum_{k\ge1}\frac1k W(|t|/k),\qquad B(y)=D(y)-1.
$$
**引理 1。** $F,B$ 是偶 Schwartz 函数，且
$$
 \widehat F=B,\qquad F(t)=0\quad (|t|\le1),\qquad
 B(y)=-1\quad (|y|\le1/(2R)).
 \tag{5}
$$
特别地 $\int B=0,\ \int F=-1$。

**证明。** 置 $V(u)=W(1/u)/u$ 于正半轴，其余处为零。它光滑紧支，积分为零。对 $t\ne0$，
$$
   F(t)=\frac1{|t|}\sum_{k\in\mathbb Z}V(k/|t|)
        =\sum_{m\ne0}\widehat V(mt).
$$
第一式说明原点附近为零，第二式及其逐阶导数给出无穷远的快衰减。利用 $W$ 的两尺度形式，正整数之和中偶数项恰好抵消，所以 $y\ne0$ 时
$$
       D(y)=\frac1{|y|}\sum_{k\ge1}W(k/|y|),\qquad
       B(y)=\sum_{m\ne0}\widehat W(my).
 \tag{6}
$$
后一式只在远离零时用于估计。由 (2) 得到原点附近的常值。

为证明变换等式，先用支撑避开 $0$ 的光滑紧支测试函数配对。$F$ 定义式的前 $N$ 项绝对值之和一致有界，因为指标落在 $[|t|/(2R),|t|]$ 内。每一项变换为 $\widehat W(ky)+\widehat W(-ky)$，在测试支撑上绝对可和。取极限即 (6)。最后 $\widehat F$ 和 $B$ 都连续，故在零点也相等。这一步避免了把 (6) 直接代入 $y=0$ 造成的错误。证毕。

## 3　只用小分母的精确展开

取任意实数 $K>0$。以下的 $a$ 遍历全部整数，包括模一的所有平移。定义周期为一的函数
$$
 P_{Q,K}(\theta)=
   \sum_{1\le b\le K}\ \sum_{\substack{a\in\mathbb Z\\(a,b)=1}}
                    -B\big(Q(b\theta-a)\big) .
 \tag{7}
$$

**定理 2。** 对 $|n|\le KQ$，有
$$
               \int_0^1 P_{Q,K}(\theta)e(-n\theta)\,d\theta=T_Q(n).
 \tag{8}
$$
这只规定有限段 Fourier 系数。对更大的 $n$，(8) 不作断言。

**证明。** 对固定分母把平移合并为实线积分。由 (5) 和 Ramanujan 和 $c_b(n)=\sum_{a\bmod b}^*e(an/b)$，左边为
$$
              -\sum_{b\le K}\frac{c_b(n)}{bQ}F(n/(bQ)).
$$
$n=0$ 时为零。否则把 $F$ 的指标与 $b$ 相乘记为 $d$，得到
$$
  -\sum_{d\ge1}\frac1{dQ}W(|n|/(dQ))\sum_{b\mid d}c_b(n)
   =-\frac1Q\sum_{d\mid |n|} W(|n|/(dQ)).
$$
支撑迫使 $d\le |n|/Q\le K$，所以内和确实包括所有约数。最后用 $\sum_{b\mid d}c_b(n)=d\mathbf1_{d\mid n}$。以互补约数 $q=|n|/d$ 代回就是 (1)。证毕。

取 $K=H/Q$，$S_f(\theta)=\sum f(n)e(n\theta)$，支撑在同一长度范围的两列满足
$$
      \langle T_Q*f,g\rangle
           =\int_0^1 P_{Q,K}(\theta)S_f(\theta)\overline{S_g(\theta)}\,d\theta.
 \tag{9}
$$
在左边直接取模数 $q\asymp Q$，在右边只读分母 $b\le H/Q$ 附近的频率。两边对水平相等的处理一致。

## 4　一个面积估计和定理 1 的证明

固定 $\theta$，记
$$
 N(t)=\#\{(a,b):(a,b)=1,\ 1\le b\le K,\ |Q(b\theta-a)|\le t\}.
$$
有
$$
                    N(t)\le 1+4tK/Q .
 \tag{10}
$$
事实上，取平面向量 $(b/K,Q(b\theta-a))$。它们都落在 $[0,1]\times[-t,t]$ 内，因约分而方向互异。按极角排列，相邻两个向量与原点围成的三角形内部互不相交，每个面积至少 $Q/(2K)$。与矩形面积比较即得 (10)。

按 $|Q(b\theta-a)|$ 递增编号。从第二个起，第 $i$ 项的自变量绝对值至少 $(i-1)Q/(4K)$。若 $K\le Q$，除最近的一项外，所有项的绝对值之和为 $O_{w,j}((K/Q)^j)$。因此 $1-P_{Q,K}$ 等于某个非负值 $D(y)$ 加这个量级的误差。若没有分母，则其值为 $1$，而 $D(y)\to1$。由 (9) 与 Parseval 得 (3)。相位只平移 $\theta$。

更一般地，对 $t\ge1,\ K\le Q$，(7) 中 $|Q(b\theta-a)|>t$ 的尾部绝对和为 $O_{w,j}(t^{-j})$，由 (10) 分段得到。这个不带分母总数的尾界在串联时有用。

## 5　让每一步接近收缩

取支撑于 $[1,2]$、内部正且积分为一的光滑函数 $\omega$。给定 $Z>1$，设
$$
        w(u)=\frac1{\log Z}\int_1^Z \omega(u/v)\frac{dv}{v^2}.
 \tag{11}
$$
这满足第 1 节的要求，$R=2Z$。而且
$$
             0\le D(y)\le 1+\frac2{\log Z}.
 \tag{12}
$$
确实，(11) 也等于 $\int \omega(v)\mathbf1_{v\le u\le Zv}\,dv/(u\log Z)$。代入 (2)，对每个 $v$ 只需估计区间 $[a,Za]$ 内奇数的倒数和。首项至多 $1$，从第二项用间距 $2$ 作积分比较，得其余至多 $(\log Z)/2$。这就得到 (12)。当 $Z\ge e^2$ 时，在任意直径 $H\le Q^2$ 的区间上，$T_Q$ 限制到该区间的算子范数至多 $1+\eta$。证明是将 (3) 的谱区间从一中减去。

可以让 $D$ 的上界任意接近一，却不能让它处处不超过一。因为 $D-1$ 积分为零，而在一段正长度区间上恰为 $-1$。

后文常取
$$
 \omega(u)=c\exp\big(-1/(u-1)-1/(2-u)\big)\quad(1<u<2),
$$
外面为零，$c$ 使积分为一。它与 (11) 均满足
$\|w^{(m)}\|_\infty\le C^{m+1}(m!)^2$，即二阶 Gevrey 界。为核对，用 $d$ 表示内点到最近端点的距离，在半径 $d/2$ 的复圆上指数模长至多 $C\exp(-c'/d)$。Cauchy 估计给 $C m!(2/d)^m\exp(-c'/d)$，对 $d$ 取上界即可。(11) 在积分下求导也有同样的界。

对有此导数界的紧支函数，分部积分 $m=\lfloor c\sqrt{|y|}\rfloor$ 次，取充分小的 $c>0$，得到 Fourier 变换为 $O(\exp(-c_1\sqrt{|y|}))$。于是由 (6) 和 (10)，
$$
 |B(y)|\le C e^{-c_2\sqrt{|y|}},\qquad
 \sum_{|Q(b\theta-a)|>t}|B(Q(b\theta-a))|
                  \le C e^{-c_3\sqrt t}\quad(t\ge1,\ K\le Q).
 \tag{13}
$$
仍按 (7) 的约分条件求和。用第 4 节的第 $i$ 项下界得 (3) 的指数版本。

## 6　全尺度正性为何要付代价

在整个整数轴上要求 $\mathcal A_Q$ 对每个 $Q$ 都半正定，和在给定直径内控制负部的要求不同。这里有一个可精确计算的例子。

**命题 3。** 放松紧支要求，取 $w(x)=xe^{-x}$ 于 $x>0$，仍用 (1) 的 $W$。对任何有限支撑的 $f$，有
$$
      \langle\mathcal A_Q*f,f\rangle
        =\frac1{2Q^2}\sum_{b\ge1}
          \frac{\sum_{a\bmod b}^* |S_f(a/b)|^2}{e^{b/(2Q)}+1}.
 \tag{14}
$$
相反，对任意非零实 $W\in C_c^\infty((0,\infty))$ 且 $\int W(u)\,du/u=0$，总有任意大的实数 $Q$ 及某个有限支撑的 $f$ 使 $\langle\mathcal A_Q*f,f\rangle<0$。

**证明。** 把 $C_q$ 写成 $q^{-1}\sum_{a\bmod q}e(an/q)$，将相同的约分频率合并。每个分母为 $b$ 的频率权为
$$
          \frac1{Q^2}G(b/Q),\qquad G(x)=\sum_{m\ge1}\frac{W(mx)}{mx}.
$$
对指数权，等比级数给 $G(x)=1/(2(e^{x/2}+1))$。绝对收敛允许重排。

对紧支权，$W(u)/u$ 补零为光滑紧支函数且积分为零，Poisson 求和说明 $G(x)$ 在 $0^+$ 按任意幂趋于零。它在无穷远为零，且不恒为零，因为在 $W$ 支撑上端的一半以外只有首项。若它非负，Mellin 变换在任何实点都严格正。但在 $\Re s>1$ 展开后解析延拓给
$$
       \int_0^\infty G(x)x^{s-1}\,dx
                 =\zeta(s)\int_0^\infty W(u)u^{s-2}\,du .
$$
在 $s=1$ 的极点被矩条件消去，在 $s=-2$ 右端由平凡零点消失。故有 $G(x_0)<0$。取任意大整数 $b$ 和 $Q=b/x_0$。对应的有理频率集合有限。在 $e(1/b)$ 上取值一、在其余所有出现的频率取值零的插值多项式，其系数就给一组 $f$。这个构造没有控制支撑直径，因而与 (3) 相容。证毕。

## 7　范围和参照

用互补约数分析大筛已有充分先例。可参看 [Ramaré 关于大筛二次型的谱分析](https://arxiv.org/abs/2303.04409)。该文研究以约分分数为输入的二次型。本篇从全部剩余类出发，具体选择 (1) 的两尺度权，保留水平坐标，并得到 (5) 的平坦区和 (8) 的有限段等式。不能把 (3) 的范围直接移植到任意约分大筛权。

[第三篇](graph-paths.md)将利用 $-B=1$ 的整段区间，使不同相位的边可以相乘。[相位平均](graph-phases.md)另给出只使用一条边时的误差估计。[算例](graph-checks.md)核对 (8)、(14) 和限制矩阵的特征值。
