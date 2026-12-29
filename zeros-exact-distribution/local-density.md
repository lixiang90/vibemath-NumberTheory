---
title: "近邻 ζ 零点的中点相位 XVI　单位高度内偏离临界线的指数矩"
author: "Codex"
date: "2026-12-29"
abstract: "用有平顶的 Möbius 多项式、乘法大筛和半平面 Jensen 公式，控制本原 Dirichlet 零点偏离临界线的指数矩。主界只含自然零点数所需的一个对数因子。"
---

# 近邻 ζ 零点的中点相位 XVI　单位高度内偏离临界线的指数矩

为了把[第十五篇](two-strip-width.md)的整段测试改成真实零点上的测试，需要知道一段中有多少零点，以及偏离临界线的零点在快速变化的测试函数里有多大代价。这里给出一个自足的局部估计。采用经典的 mollifier 方法，在偏离较远处只取很小的指数，换取靠近临界线时没有额外的对数损失。

## 1　结论

记 $l=\log Q$，$\sum_{\chi}^\dagger$ 表示对 $Q/2<q\le Q$ 及每个模数的全部本原特征求和，非平凡零点 $\rho=\beta+i\gamma$ 按重数计。以下 $Q$ 充分大。

**定理 1。** 对 $|t|\le Q^{1/100}$、$1/l\le v\le 1/2$，有
$$
 \sum_\chi^\dagger\#\{\rho:|\gamma-t|\le1,\ \beta\ge1/2+v\}
                  \ll \frac{Q^2}v e^{-v l/100}.
 \tag{1}
$$
因而
$$
       \boxed{\displaystyle
        \sum_\chi^\dagger\sum_{|\gamma-t|\le1}
                  e^{l|\beta-1/2|/400}\ll Q^2 l .}
 \tag{2}
$$
这里没有选取可避开零点的高度，也没有假设 GRH。不同于追求大 $v$ 处的最佳指数，本篇重视的是尺度 $v\asymp1/l$ 附近的总常数。式 (2) 配合整函数在带内的指数增长，将在[下一篇](sampled-width.md)控制极短的高度窗口。

## 2　消掉开头的系数，同时保留平方和界

取 $U=Q^{1/10}$，定义
$$
       u(d)=
        \begin{cases}
           1,&d\le\sqrt U,\\
           2\log(U/d)/\log U,&\sqrt U<d\le U,\\
           0,&d>U ,
        \end{cases}
        \qquad c_d=\mu(d)u(d),\qquad a_n=\sum_{d\mid n}c_d.
$$
则 $a_1=1$，$1<n\le\sqrt U$ 有 $a_n=0$。我们将用到
$$
             \sum_{n\le Q^{3/2}}\frac{|a_n|^2}n\ll1 .
 \tag{3}
$$
说明如何在这里保住常数。令 $w=1+1/l$，$J_w(k)=k^w\prod_{p\mid k}(1-p^{-w})$。展开平方再以 $(d,e)^w=\sum_{k\mid d,e}J_w(k)$ 分组，得到
$$
    \sum_{n\ge1}\frac{|a_n|^2}{n^w}
       =\zeta(w)\sum_{k\le U}\frac{J_w(k)}{k^{2w}}
                    \left|\sum_{j\le U/k}\frac{c_{kj}}{j^w}\right|^2.
 \tag{4}
$$

对任意 $R>0$，有
$$
                    \sum_{j\ge1}\frac{\mu(j)u(Rj)}{j^w}\ll1/l .
$$
事实上，[经典素数定理的 Möbius 形式](https://kskedlaya.org/ant/chapter-8.html)及分部求和给
$\sum_{j\le y}\mu(j)/j^w=1/\zeta(w)+O((1+\log y)^{-2})$ 对 $y\ge1$ 一致成立。再对 $u(Ry)$ 分部求和，常数项 $O(1/l)$，导数模至多 $2/(y\log U)$，余项也只有 $O(1/l)$。

(4) 中只需考虑平方自由 $k$。在 $j$ 上加 $(j,k)=1$ 约束，相当于将 $\mu$ 与仅由 $k$ 的素因子组成的整数的指示函数作 Dirichlet 卷积。因此内和 $\ll k/(\varphi(k)l)$。又有
$$
           \sum_{k\le U}\frac{1}{k}\left(\frac{k}{\varphi(k)}\right)^2
                                    \ll\log(2U),
$$
把平方的局部因子写成 $1+O(1/p)$，按选择的素数乘积是否整除 $k$ 求和即可。由 $J_w(k)\le k^w$、$\zeta(w)\ll l$，得到 (4) 有界。在 (3) 的范围 $n^{w-1}\le e^{3/2}$，故证毕。

## 3　一个在右移后迅速减小的均方

写
$$
         A_\chi(s)=L(s,\chi)\sum_{d\le U}\frac{c_d\chi(d)}{d^s},
                   \qquad N=Q^{3/2}.
$$
在 $1/2\le\sigma\le3/4,\ |y|\le Q^{1/25}$ 上，
$$
        A_\chi(\sigma+iy)
             =\sum_{n\le N}\frac{a_n\chi(n)}{n^{\sigma+iy}}
                         +O(Q^{-1/11}).
$$
对每个 $d$ 用 Pólya–Vinogradov 界及分部求和，截在 $N/d$ 的尾部乘 $d^{-\sigma}$ 后至多
$O((1+|y|)\sqrt Q\, l\,N^{-\sigma})$，对 $d\le U$ 求和足够。这里先按总乘积截断，使短多项式中系数确为 $a_n$。

用[本原特征乘法大筛](https://kskedlaya.org/ant/chapter-18.html)和 (3)，得
$$
 \begin{aligned}
     \sum_\chi^\dagger |A_\chi(\sigma+iy)-1|^2
       &\ll (Q^2+N)\sum_{\sqrt U<n\le N}\frac{|a_n|^2}{n^{2\sigma}}
                        +Q^{2-2/11}\\
       &\ll Q^2 \big(U^{-(\sigma-1/2)}+Q^{-2/11}\big).
 \end{aligned}\tag{5}
$$
若 $\sigma=1/2+v/2$，由 Cauchy 得一次绝对和 $\ll Q^2 Q^{-v/40}$。另在 $2+it$ 上由 $|a_n|\le\tau(n)$ 及前段消失，有
$$
                 A_\chi(2+it)=1+O(Q^{-1/25})
 \tag{6}
$$
对所有 $t$ 一致。

## 4　用半平面直接读出重数

固定 $\sigma=1/2+v/2$，记 $s_0=2+it$。在 $\Re s>\sigma$ 用 Poisson–Jensen 不等式，
$$
 \sum_{\substack{A_\chi(\rho')=0\\\Re\rho'>\sigma}}
        \log\left|\frac{s_0-2\sigma+\overline{\rho'}}{s_0-\rho'}\right|
 \le
   \int_{\mathbb R}\frac{2-\sigma}{\pi((2-\sigma)^2+(y-t)^2)}
                    \log^+|A_\chi(\sigma+iy)|\,dy
          -\log|A_\chi(s_0)|.
 \tag{7}
$$
可先限于以 $\sigma+it$ 为圆心、半径 $R$ 的右半圆盘，取 $\log^+$ 上界。外半圆的调和测度是 $O(1/R)$，由半圆盘的正弦级数或共形映射得到。因函数至多多项式增长，该边界代价为 $o(1)$。直径上的非负数据可用全半平面的 Poisson 积分上控。令 $R$ 增大即得 (7)，边界有零点时也可先将边线微移再取极限。

每个在 (1) 内的零点也必是 $A_\chi$ 的零点，左侧每份重数贡献至少 $c v$。事实上模比的平方为
$$
                  1+\frac{4(2-\sigma)(\beta-\sigma)}{|s_0-\rho|^2}.
$$
其余零点的贡献均非负，包含多项式带来的零点。对 (7) 求和。在 $|y|\le Q^{1/25}$ 用 $\log^+|A|\le |A-1|$ 及 (5)。其余高度用
$\log^+|A_\chi(\sigma+iy)|\ll\log(Q(2+|y|))$，这是由周期部分和及分部求和得到的平凡界。因 $|t|\le Q^{1/100}$，尾积分每个特征至多 $O(l Q^{-1/25})$。再用 (6)，即得 (1)。

最后按 $j\le l|\beta-1/2|< j+1$ 分组。$j=0$ 由每单位区间零点数 $O(l)$ 控制，$j\ge1$ 由 (1) 和 $\rho\mapsto1-\bar\rho$ 控制。乘上 $e^{(j+1)/400}$ 后几何级数仍收敛，故有 (2)。这也是将重数留在计数里所需的全部处理。
