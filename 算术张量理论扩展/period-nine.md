---
title: "二对数降到一次周期的九个代数自变量"
author: "Codex"
date: "2027-01-01"
abstract: "证明全实性与乘法相关性共同给出的九点分类，列出对应闭式。在周期轨道输入下，这恰是二对数可在所有曲线周期域上代数的完整例外表。"
---

# 二对数降到一次周期的九个代数自变量

取 $k=\overline{\mathbf Q}$，排除 $x=0,1$。令 $\varphi=(1+\sqrt5)/2$，$g=\varphi^{-1}$。考虑九点集

$$
\mathcal E=\{-1,1/2,2,\ g,g^2,-g,-\varphi,\varphi,\varphi^2\}.
\tag{1}
$$

本篇有三个层次。九点的算术分类是初等的。二对数的 Lie 余代数分类使用标准的动机二对数及调节子。关于**实际复数**在曲线周期域上的超越性还要使用[轨道与实现输入](period-inputs.md)。这三个层次的结论分开证明。

## 1. 初等九点引理

以 $[x]$ 表示 $x$ 在 $k^\times\otimes_{\mathbf Z}\mathbf Q$ 中的类。

**引理。** 对 $x\in k\setminus\{0,1\}$，以下两项等价。

* $\mathbf Q(x)$ 全实，并且 $[x]\wedge[1-x]=0$。
* $x\in\mathcal E$。

**证明。** 变换 $x\mapsto1-x$ 及 $x\mapsto1/x$ 保持域并保持两个乘法类张成空间的维数。这里 $[-1]=0$。若 $x$ 实，可用这两个变换把它送到 $0<r<1$。两类 $[r]$ 与 $[1-r]$ 都不为零。由于两个数都在 $(0,1)$，乘法相关给出互素正整数 $a,b$ 及 $t\in(0,1)$ 使

$$
 r=t^a,\qquad 1-r=t^b,\qquad t^a+t^b=1 .
\tag{2}
$$

确实，两数的某两个正整数次幂相同。约去最大公因数后用 Bézout 等式可将 $t$ 写成它们的整数次幂之积。因此 $\mathbf Q(t)=\mathbf Q(r)$，尤其 $t$ 全实。交换 $r,1-r$ 可设 $a\le b$。

若 $a=b$，则 $r=1/2$。以下令 $a<b$。$t$ 是首一整系数多项式 $X^b+X^a-1$ 的根，因常数项为 $-1$，是代数整数单位。它不可能有理，因为 $0<t<1$。该多项式只有一个正根。对负根 $-s$，若 $b$ 为奇，左端的两个幂之和或者为负，或者为 $s^a-s^b<1$，都不可能。若 $b$ 为偶，$a$ 必奇，故须 $s^b-s^a=1$，在 $s>1$ 上恰有一根。全实性与非有理性遂迫使 $t$ 为二次数，唯一另一个共轭为 $-s$。单位范数为 $-1$，所以 $s=1/t$。

代回负根方程得到 $t^{b-a}+t^b=1$。与 (2) 比较，$b-a=a$。互素性给出 $a=1,b=2$，即 $t=g$。把 $1/2$ 与 $g$ 分别作上述变换，得到三点和六点，恰为 (1)。反向由 $1-g=g^2$ 及变换不变性立得。$\square$

全实条件不能降到指定嵌入下为实。例如 $t^3+t=1$ 的正实根与 $1-t$ 乘法相关，但该三次多项式另有两个非实根，并且无有理根。

## 2. 动机二对数的零类

令 $c_n(x)$ 为动机经典多重对数在指标 $n$ 的 Lie 余代数中的类。用 [Dupont，§2.5、§9.1 公式 (60)](https://arxiv.org/pdf/2404.03770#page=33) 的框架约定，

$$
 c_1(x)=-[1-x],\qquad
 \delta c_2(x)=-[1-x]\wedge[x].
$$

它在嵌入 $\sigma$ 的单值 Lie 周期是 Bloch–Wigner 函数

$$
 D(z)=\operatorname{Im}\big(\operatorname{Li}_2(z)
                         +\log|z|\log(1-z)\big),\quad z=\sigma x .
$$

**命题。** $c_2(x)=0$ 当且仅当 $x\in\mathcal E$。

**证明。** 零类必有零余括号。又 $D(re^{i\theta})$ 对 $0<\theta<\pi$ 严格为正。事实上

$$
 \frac{d}{dr}D(re^{i\theta})
    =\frac{-\log r\,\sin\theta}{1-2r\cos\theta+r^2}.
$$

其从 $0$ 到 $\infty$ 的积分用 $r\mapsto1/r$ 相消，且先正后负，初值为零。下半平面由共轭变号。故零类的任何共轭都为实。由引理得 (1)。由于有限扩域后任意嵌入都可延拓，上述检测也适用于全体数域取并的类。

反过来，余括号为零意味着该类在 Lie 代数的全部括号上为零，故是一次扩张的类。在全实数域 $F=\mathbf Q(x)$ 上，这个空间为 $K_3(F)_{\mathbf Q}^{(2)}$，Borel 秩为复位数，即零。参见 [Deligne–Goncharov，§1.6](https://arxiv.org/pdf/math/0302267) 及 [Hain–Matsumoto，§3](https://library2.msri.org/books/Book41/files/hain.pdf)。$\square$

## 3. 例外表本身不需要周期猜想

令 $l=\log\varphi$，$b=\log2$。在 $x>1$ 时取从上半平面趋近的值。

| $x$ | $\operatorname{Li}_2(x)$ |
|---|---|
| $-1$ | $-\pi^2/12$ |
| $1/2$ | $\pi^2/12-b^2/2$ |
| $2$ | $\pi^2/4+i\pi b$ |
| $g$ | $\pi^2/10-l^2$ |
| $g^2$ | $\pi^2/15-l^2$ |
| $-g$ | $-\pi^2/15+l^2/2$ |
| $-\varphi$ | $-\pi^2/10-l^2$ |
| $\varphi$ | $7\pi^2/30+l^2/2+i\pi l$ |
| $\varphi^2$ | $4\pi^2/15-l^2+2i\pi l$ |

这些是经典函数方程的值。为便于核对，写 $F(x)=\operatorname{Li}_2(x)$。在 $0<x<1$，

$$
\begin{aligned}
 F(x)+F(1-x)&=\pi^2/6-\log x\log(1-x),\\
 F(x)+F(-x)&=F(x^2)/2,\\
 F(-x/(1-x))&=-F(x)-\tfrac12\log^2(1-x).
\end{aligned}
$$

第二式来自级数。其余两式用 $F'(x)=-\log(1-x)/x$ 和端点常数核对。在第一、二式代入 $g$，第三式代入 $g^2$ 可解出 $F(g),F(g^2),F(-g)$。其余用
$F(x)+F(1/x)=-\pi^2/6-\log^2(-x)/2$，在正割线上取互补侧的边界值。经典恒等式背景见 [Zagier 的二对数综述](https://www.maths.dur.ac.uk/users/herbert.gangl/zagier_dilog.pdf)。改变分支只加入 $\tau\log x$ 和 $\tau^2$ 的有理线性组合。

## 4. 在曲线周期域上的条件性分类

记 $B_1$ 为 $K=k(2\pi i)$ 上由全部维数至多一的代数对周期生成的域，允许奇异曲线、相对端点和不同数域。假设这些对象与二对数动机的有限联合图满足 O、R，使用上述经典二对数比较。则

$$
 \operatorname{Li}_2(x)\in\overline{B_1}^{\,\mathbf C}
 \quad\Longleftrightarrow\quad
 \operatorname{Li}_2(x)\in B_1
 \quad\Longleftrightarrow\quad x\in\mathcal E .
\tag{3}
$$

确实，曲线对权幅至多二，$B_1$ 已含全部 Kummer 对数。$\operatorname{Li}_2(x)$ 在指标二坐标上的线性项是 $c_2(x)$ 乘以非零 Tate 标量，其余在 $L_1$ 中。若该线性项非零，[高权平移](period-window.md)排除即使在 $B_1$ 上的代数性。若为零，用上表即可。这只需单个二对数动机，不用全体多重对数的生成定理。

同一分类适用于把 $B_1$ 换成所有一动机的周期域，乃至在其中另加入任意多具有 W 且权幅至多三的相容系统。所有此类推广都要求 O 适用于相应的联合图。更高阶情形见[经典多重对数的指标与层数](period-polylog.md)。
