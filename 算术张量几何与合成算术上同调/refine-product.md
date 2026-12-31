---
title: "因子细分与极端奇偶性 VIII　任意固定水平下的乘积反例"
author: "Codex"
date: "2026-12-31"
abstract: "对每个严格小于一的水平，构造双向通过全部带标记筛界的联合测度。双单因子格为零，素数行列满足完整水平筛界，而每个双端合数形状都有严格介于零和二之间的密度。构造使用延迟方程及一个可逆的卷积恒等式。"
---

# 因子细分与极端奇偶性 VIII　任意固定水平下的乘积反例

[第五篇](refine-circle.md)在完整水平把所有格子化成一个未知数。[第一篇](refine-tilt.md)给出的反例在固定筛限十、水平超过 $9/10$ 后不再改变三与四因子格，因为其中已没有足够小的坐标。是否能在水平任意接近一时，仍然改变这个固定格子？

**定理 1。** 对每个 $0<d<1$，存在相对于 $\nu\otimes\nu$ 的对称联合密度 $p$，具有以下性质。

1. 它在两个方向都满足[第一篇](refine-tilt.md)水平 $d$ 的全部带标记筛界。固定任一端为单因子，另一端还满足完整水平的筛界。
2. $p((1),(1))=0$。
3. 每当两端都至少有两个因子，若因子总数为偶数，则 $0<p(x,y)<1$，若为奇数，则 $1<p(x,y)<2$。在两端每个坐标均有固定正下限时，这些不等式各有统一正余量，允许依赖 $d$ 及坐标下限。

特别是同一个模型同时有 $P=0,\ q_{33}>0,\ q_{34}<2$。这使[应用第二篇](../Goldbach_TwinPrimes/refine-sixteen.md)中的完整水平与任一固定水平有可检出的差异。所得余量可能很小，此处没有在每个水平都得到 $q_{34}\le1.66$。

[Ford 的工作](https://www.ford126.web.illinois.edu/wwwpapers/asymsieve.pdf)讨论了固定水平下一般筛序列可出现的自由度。此处针对双端连续标记筛界，同时固定极端素数行列。没有构造实际整数序列，也不据此声称 EH 或 GEH 的反例。

## 1　一个在分解后严格增大的乘积

令 $c=1-d$。在 $0\le t\le1$，对 $0\le\lambda\le1/4$ 定义
$$
 \begin{aligned}
 A_\lambda(t)&=1+\sum_{1\le r\le t/c}
                  \frac{(-\lambda)^r(t-rc)^r}{r!},\\
 w_\lambda(t)&=1+\sum_{1\le r\le t/c}
                  \frac{(-\lambda)^r t(t-rc)^{r-1}}{r!}.
 \end{aligned}                                                       \tag{1}
$$
约定零次幂为一，$A_\lambda(t)=0$ 于 $t<0$。以下省去参数时取 $\lambda=1/4$。

**引理 2。** $0<w_\lambda(t)\le1$。若 $\lambda>0$，则 $\log w_\lambda(t)/t$ 在 $(0,c)$ 上为零，在 $c$ 处下降，随后严格递减。

**证明。** 由有限和直接微分，在分段内部
$$
 A_\lambda'(t)=-\lambda A_\lambda(t-c),\quad
 w_\lambda(t)=A_\lambda(t)-\lambda c A_\lambda(t-c),\quad
 \partial_\lambda w_\lambda(t)=-t A_\lambda(t-c).
$$
后两式在分段端点也成立。由第一式和连续性，$1-\lambda\le A_\lambda(t)\le1$ 于 $[0,1]$，因为在首次可能为零之前，导数介于 $-\lambda$ 与零。故 $1-\lambda-\lambda c\le w_\lambda(t)\le1$。

设 $R(t)=A_\lambda(t-c)/A_\lambda(t)$。它在 $c$ 前为零，在 $c$ 处跃为一。之后
$$
                 (\log R)'(t)=\lambda\{R(t)-R(t-c)\}.
$$
在 $(c,2c)$ 内右端严格为正。若之后首次有 $R(t)\le R(t-c)$，则此前在 $[c,t)$ 严格递增，与连续性及 $t-c<t$ 矛盾。$t=2c$ 处也有 $R(2c)>R(c)$，若该点在定义域内。因此对任意正参数，
$$
     -\partial_\lambda\frac{\log w_\lambda(t)}t
         =\frac{R(t)}{1-\lambda cR(t)}
$$
在 $c$ 后严格递增。对参数从零积分即证。

对分解 $x$ 记
$$
        W(x)=\prod_i w(x_i),\qquad L(x)=W(x)-w(1).
$$
因 $\log W(x)$ 是 $\log w(x_i)/x_i$ 以 $x_i$ 为权的平均，$0\le L(x)<1$，且等于零当且仅当只有一项。若 $\max x_i\le b<1$，则
$$
               L(x)\ge w(b)^{1/b}-w(1)>0.                            \tag{2}
$$
这一步使扰动能在全由大坐标组成的形状上仍然可见。

## 2　卷积恰好在给定长度处截断

对总长 $t\le1$，用[第二篇](refine-law.md)的剩余测度 $\nu_{t,r}$ 记
$$
 D_a^w(t)=\sum_{r\ge1}(-1)^{r-1}
       \int_{\min y_i\ge a}\prod_i w(y_i)\,d\nu_{t,r}(y).
$$
把 $w$ 换成一所得 $D_a(t)=\rho(t/a-1)/t$，两者均在 $t<a$ 时为零。

**引理 3。** 当 $a\le c,\ t\ge c$ 时，
$$
             D_a^w(t)=D_a(t)-\lambda\rho((t-c)/a).                   \tag{3}
$$
当 $a\ge c$ 时，对所有 $t\le1$ 有
$$
                         |D_a^w(t)|\le D_a(t).                      \tag{4}
$$

**证明。** 在非负实轴上用加法卷积，单位为 $\delta_0$。将密度与对应测度按上下文通用。所有等式只在总长至多一的部分使用。设 $K_c(u)=\mathbf1_{u\ge c}$。因
$$
 K_c^{*r}(u)=\mathbf1_{u\ge rc}\frac{(u-rc)^{r-1}}{(r-1)!},
 \qquad
 \frac{1-w(u)}u=\log_*(\delta_0+\lambda K_c)(u),
$$
其中卷积对数按通常幂级数定义，第二式正是 (1)。当 $a\le c$，
$$
 \begin{aligned}
   \delta_0-D_a^w
      &=\exp_*\left(-\mathbf1_{u\ge a}\frac{w(u)}u\right)\\
      &=(\delta_0-D_a)*(\delta_0+\lambda K_c).
 \end{aligned}
$$
每个正长度核的支撑远离零，所以限制总长后级数只有有限项。由于 $\int_0^v D_a(u)du=1-\rho(v/a)$，展开即得 (3)。密度等式按分段连续代表理解，单项的切口按 (1) 取值。

特别地，$D_c^w(t)=(1-\lambda t)D_c(t)$ 于 $t\ge c$。若 $t\ge a\ge c$，按最小项取出得到
$$
       D_a^w(t)=D_c^w(t)+\int_c^a w(u)D_u^w(t-u)\frac{du}u .
$$
区间中的单项 $t$ 未删去，取出一项反转符号，故是加号。对于无权的 $D_a$ 同样成立。由于剩余总长至少减少 $c$，从 $t<c$ 开始按长度区间归纳，利用 $0<w\le1$ 就得到 (4)。证毕。

## 3　固定水平的筛界能容纳多大扰动

**引理 4。** 对 $0\le\beta\le c$，两种单端密度
$$
                     1\ \pm\ \epsilon(x)(1-\beta L(x))
$$
均通过水平 $d$ 的带标记筛界。

**证明。** 密度非负。固定标记 $z$，记 $s=\sum z_i<d,\ t=1-s,\ T=t/a,\ D=(t-c)/a$。先取 $D\ge1$。除去标记的固定符号，剩余偏差为
$$
       E=(1+\beta w(1))D_a(t)-\beta W(z)D_a^w(t).                    \tag{5}
$$
标记为空时 $W(z)=1$。完整水平的独立系数到上下界的距离均为 $D_a(t)$。把水平降到 $d$，上界增加 $\{F(D)-F(T)\}/a$，当 $D\ge2$ 时下界减小 $\{f(T)-f(D)\}/a$。$D<2$ 时下界由非负性直接处理。

记上述适用的每个增量为 $S$。由[第一篇第 2 节](refine-tilt.md)的导数界，
$$
      S\ge\frac2a\int_D^T\frac{\rho(v-1)}{v^2}\,dv
       \ge\frac{2c}{t^2}\rho(T-1)=\frac{2c}{t}D_a(t).               \tag{6}
$$
当 $a\ge c$，(4) 给出 $|E|\le(1+2\beta)D_a(t)$，由 (6) 足够。

当 $a\le c$，有 $D\le T-1$，在 (6) 的积分中只取 $[D,T-1]$ 又得
$$
                      S\ge 2\{\rho(D)-\rho(T-1)\}.
$$
这两个下界的平均至少为 $c\rho(D)$，因为 $t\le1$。另有 $W(z)\ge w(1)$，可将标记补上一个剩余项后应用引理 2，并用 $w(t)\le1$。由 (3)、(5)，
$$
 E=\{1-\beta(W(z)-w(1))\}D_a(t)+\beta W(z)\lambda\rho(D),
         \qquad 0\le E\le D_a(t)+c\rho(D).
$$
故仍足够。$D<1$ 时先把筛限放宽至 $t-c$，用已证的上界。证毕。

## 4　双端组合

取
$$
 \boxed{\displaystyle
 p(x,y)=1-\epsilon(x)\epsilon(y)\{1-cL(x)L(y)\}.}                     \tag{7}
$$
固定 $y$ 时 $\beta=cL(y)$ 落在引理 4 的范围，另一方向相同。若任一端为单因子，则该端 $L=0$，剩余端为纯奇偶密度，通过完整水平。若两端均为合数，则 $0<cL(x)L(y)<1$，由 (2) 可在有固定下限的区域得到统一余量。定理 1 得证。

在筛限十上，令 $\bar L_j$ 为 $H_j$ 上相对 $\nu_j$ 的平均，则
$$
          q_{33}=c\bar L_3^2,\qquad
          2-q_{34}=c\bar L_3\bar L_4 .
$$
例如 $d=19/20$ 时，可严格得到 $q_{33}>3\cdot10^{-49}$ 和 $2-q_{34}>10^{-45}$。说明这个很保守的数值界怎样复算。三项时前两坐标各限于 $[0.30,0.35]$，故最大项至多为 $0.4$。四项时前三坐标各限于 $[0.24,0.26]$，最大项至多为 $0.3$。这两个有标号盒的基准质量由算术几何平均不等式分别至少为 $27/(6\cdot20^2)$ 和 $256/(24\cdot50^3)$。利用 $b_3(10)<2,\ b_4(10)<1$，从 (2) 得
$$
 \begin{aligned}
 \bar L_3&\ge\frac{27}{6\cdot20^2\cdot2}
                      \frac{w(2/5)^5-w(1)^2}{2},\\
 \bar L_4&\ge\frac{256}{24\cdot50^3}
                      \frac{w(3/10)^{10}-w(1)^3}{3}.
 \end{aligned}
$$
这里用到零与一之间两数的 $r$ 次幂之差至多为原差的 $r$ 倍。[复核程序](refine_circle.py)直接按 (1) 计算有理数。这里只证实严格非零，尚未确定随 $d\uparrow1$ 的最优阶。与[四点差上界](refine-switch.md)之间还留有很大距离。
