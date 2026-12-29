---
title: "近邻 ζ 零点的中点相位 V　用小素数和一个短窗恢复整段权重"
author: "Codex"
date: "2026-12-29"
abstract: "用已知的小素数排除一批不可能支持 von Mangoldt 权的整数。在每个剩余位置构造局部插值多项式，乘上带限衰减因子。用同一个宽度为 X 除以二重对数的正高度窗，恢复每个不超过 X 的整数上的权重，误差可达任意固定负幂。不设 RH，使用两个零点坐标。"
---

# 近邻 ζ 零点的中点相位 V　用小素数和一个短窗恢复整段权重

[第一篇](twisted-pairs.md)和[第二篇](ordinates-only.md)限制两个零点的距离，代价是所取高度很大。这一篇改变问题。若允许先用很小的素数排除一些位置，能把观测窗口本身缩到多短？

下面只取**一个正高度窗**，先线性读出各个整数的权，再按需要相乘。这里不要求两点距离很短，也不丢弃零点横坐标。与中点相位的共同点在于先确定哪些对数频率可能携带算术质量。

## 1　输入和定理

令 $L=\log X,\ \ell=\log L$。对 $z\ge2$ 定义候选整数集
$$
 \mathcal C_z=\{j\ge2:\ p\nmid j\ \text{对所有素数 }p\le z\}
         \ \cup\ \{p^a:\ p\le z\text{ 为素数},\ a\ge1\}.
 \tag{1}
$$
它包含 $\Lambda$ 的全部支撑，只用 $p\le z$ 的表就能生成。第一部分可能有许多合数。本篇用 $z=L$，后续的更短窗口会用更多已知小素数。所有公式中 $\rho=\beta+i\gamma$ 按重数取 ζ 的非平凡零点。

**定理 1（无条件）。** 固定 $A>0,\ C_0\ge1$。可取常数 $C_A$，使
$$
       R=C_A X/\ell,\qquad 2R\le T\le X^{C_0}
$$
时，只用 $\mathcal C_L$ 和同一批 $|\gamma-T|\le R$ 的零点，有显式的权 $K_n(\rho)$，满足
$$
           \boxed{-\sum_{|\gamma-T|\le R} K_n(\rho)
                        =\Lambda(n)+O_{A,C_0}(X^{-A}),\qquad 2\le n\le X .}
 \tag{2}
$$
不在 $\mathcal C_L$ 中的 $n$ 直接取零。权的绝对值及对零点坐标的一阶导数均至多为 $X$ 的固定次幂。可以在定理中取 $T=2R$，于是最高点为 $3R=o(X)$。也可以把窗移到很远的多项式高度。

这是一条完整坐标的显式公式。**没有从只有间距的统计中推出 (2)**。对已知 $X$ 来说，直接筛出素数当然更简单。本篇研究频率分辨需要多少高度范围，[下一篇](short-windows.md)还给出这种插值方式的宽度下界。

## 2　可复用的局部条件

对 $L^6\le n\le X$ 和 $L\le H\le L^2$，列出偏移
$$
       \mathcal A_n=\{d\in\mathbb Z:0<|d|\le H,\ n+d\in\mathcal C_z\}.
$$
下文仅要求在打算读取的 $n$ 上有
$$
             \sum_{d\in\mathcal A_n}\log(1+2H/|d|)\le C_1 L .
 \tag{3}
$$
它同时限制总个数和极近邻的代价。只按总个数粗估会多出对数。设
$$
   x_d=n\log(1+d/n),\qquad
   P_n(x)=\prod_{d\in\mathcal A_n}(1-x/x_d),\qquad
   \Phi_n(x)=P_n(x)\operatorname{sinc}(8x/H)^M,
 \tag{4}
$$
其中 $\operatorname{sinc}(v)=\sin(v)/v$，零处取一，$M$ 取至少 $10(C_1+A+20)L$ 的最小偶数。对 $2\le n<L^6$ 直接取 $P_n=1$、$H=1$，仍用同一 $M$。仅这批小 $n$ 在公式中改用局部值 $H=1$。

当 $n\ge L^6$ 时 $|x_d|\ge |d|/2$，由 (3) 有 $N=\deg P_n\le C_1L/\log 3$，且
$$
           |P_n(x)|\le X^{C_1}\max(1,|x|/H)^N .
$$
在实轴用 $|\operatorname{sinc}v|\le\min(1,1/|v|)$，得
$$
 \begin{aligned}
   &\Phi_n(0)=1,\qquad \Phi_n(x_d)=0,\\
   &|\Phi_n(x)|\ll X^{-A-8}(1+|x|/H)^{-2}\qquad(|x|\ge H/2),\\
   &\operatorname{supp}\widehat\Phi_n\subset[-8M/H,8M/H],\qquad
                          \|\widehat\Phi_n\|_1\ll X^{C_1+2}.
 \end{aligned}
 \tag{5}
$$
最后一行可从 sinc 是区间平均的 Fourier 变换看出。乘多项式只对卷积后的频率密度求有限阶导数，$M>N+2$ 保证所得为连续函数。也可先在分布意义下看支撑，再用 $\|\widehat\Phi_n\|_\infty\le\|\Phi_n\|_1\ll HX^{C_1}$。

对 $v>0$ 取
$$
       w_n(v)=e^{-L^2\log^2(v/n)-iT\log(v/n)}
                            \Phi_n(n\log(v/n)).
$$
若 $j\ne n$ 且 $|j-n|>H$，有 $|n\log(j/n)|\ge H/2$。小 $n$ 的版本中对每个 $j\ne n$ 都有 $|n\log(j/n)|\ge1/2$。在其他位置要么 $\Lambda(j)=0$，要么由插值零点消掉。因而对所有满足条件的 $n$，
$$
                 \sum_{j\ge2}\Lambda(j)w_n(j)
                       =\Lambda(n)+O(X^{-A-5}).
 \tag{6}
$$
例如在 $j\le X^2$ 逐项用 (5)，在更远处用对数 Gaussian 按 $\log(j/n)$ 的单位段求和即可。这个结论在算术侧甚至允许用任意支撑于 $\mathcal C_z$、大小不超过 $\log j$ 的复数列代替 $\Lambda$。

## 3　从局部条件到单个高度窗

按 $\widehat\Phi_n(u)=\int_{\mathbb R}\Phi_n(x)e^{-iux}dx$，取 Mellin 变换
$$
 \begin{aligned}
 K_n(s)&=\int_0^\infty w_n(v)v^{s-1}\,dv\\
  &=\frac{n^s\sqrt\pi}{2\pi L}
         \int\widehat\Phi_n(u)
              \exp\left(\frac{(s-iT+inu)^2}{4L^2}\right)\,du .
 \end{aligned}
 \tag{7}
$$
这是实际使用的权。令 $R_n=8Mn/H$，小 $n$ 时仍按局部值 $H=1$ 计算。对 $|\sigma|\le C_2 L$，
$$
   |K_n(\sigma+i\gamma)|
     \ll_{C_2} n^\sigma X^{C_1+2}
       \exp\left(-\frac{(|\gamma-T|-R_n)_+^2}{4L^2}\right).
 \tag{8}
$$
对 $s$ 求一次导数只多付多项式因子，在 $0\le\sigma\le1$ 也可用 Cauchy 公式。对全部读取点取同一
$$
              R\ge\max_n R_n+L^2,\qquad T\ge2R .
$$
足以取 $R\ll_{A,C_1}XL/H$，因为小 $n$ 只需 $O_{A,C_1}(L^7)$。这里及下文的共同窗使用大 $n$ 的 $H$。

在 $\Re s=2$ 上积分 $-(\zeta'/\zeta)(s)K_n(s)$，取因子 $1/(2\pi i)$，由 Mellin 反演即 (6) 左边。左移至 $\Re s=-D$，$D$ 取至少 $10(C_1+A+20)L$ 的最小奇数。与[经典显式公式的移线](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/zetacoursenotes1.pdf)相同，水平边在每个充分高的单位段中避开所有零点纵坐标至少常数倍的 $1/\log(2+|\Im s|)$。由单位段零点计数和对数导数的局部分式展开，$-1\le\Re s\le2$ 内只付对数平方，左侧由函数方程估计。对每个固定的 $X$ 先让这些水平边趋于无穷，(8) 使其贡献为零。

新竖线上函数方程、Stirling 公式及反射后级数的绝对收敛给出 $|\zeta'/\zeta|\ll\log(2+D+|\Im s|)$，奇数的选择使三角因子远离极点。由 (8) 和 $n\ge2$，新积分至多
$$
         \ll_{A,C_0,C_1} 2^{-D}X^{C_1+2}(R+L+1)L^2
                             \ll X^{-A-3}.
$$
越过 $s=1$ 的留数为 $K_n(1)$，越过零点的留数为 $-K_n(\rho)$，平凡零点按同一负号。极点和平凡零点的高度都是零，由 (8) 可忽略。非平凡零点删去 $|\gamma-T|>R$ 的部分时，用每单位段零点数 $O(\log(3+|\gamma|))$ 和至少 $L^2$ 的余量，代价小于 $X$ 的任何固定负幂。于是 (6) 给出 (2)。

## 4　最坏位置的局部拥挤度

现在取 $H=\lfloor L\ell\rfloor,\ z=L$。对 $1\le r\le H$，$|d|\le r$ 中 $n+d$ 没有 $p\le L$ 素因子的位置至多
$$
                         \ll r/\log(2r).
$$
只筛 $p\le r^{1/100}$ 就够，可用 [EH 系列 II 式 (4)](../Elliott–Halberstam/marked-selberg.md) 的一类上界筛，$r$ 有界时直接计数。按二进区间相加或用分部求和，这类偏移对 (3) 至多贡献
$$
               \ll H/\log(2H)+\int_1^H\frac{dr}{\log(2r)}
                           \ll H/\log(2H)\ll L .
$$
另一类是 $p^a,\ p\le L$。因 $n\ge L^6$，对每个 $p$ 在 $[n-H,n+H]$ 内至多出现一次，共 $O(L/\ell)$ 个，每个代价至多 $\log(1+2H)=O(\ell)$。故 (3) 对所有位置成立。代入第 3 节的宽度即证定理。

## 5　能从这里推到哪一步

取 (2) 的实部，再在所有真幂位置把它置零，就以同样精度恢复纯素数对数权 $\lambda$。真幂可用整数开根与乘回核对，无须识别其底数是否为素数。把两个读数相乘并在一条指定的加性直线上求和，误差为 $O(X^{1-A}L)$。对每个模数先取剩余类及端点最大值，累积至 $q\le X$，误差为 $O(X^{1-A}L)$，这里用每类最多 $1+X/q$ 项。

因此在[加性检验](../Goldbach_TwinPrimes/midpoint-tests.md)和 [EH 检验](../Elliott–Halberstam/anchor-pairs.md)中可以换用这一组读数。代价在于各整数的系数依赖其邻域，而最终的相位偏差仍须求界。[下一篇](short-windows.md)在每个等差数列内允许很少的例外，进一步减小 $R$。
