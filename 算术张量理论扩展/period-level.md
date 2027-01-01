---
title: "双边界周期域的精确混合 Tate 部分"
author: "Codex"
date: "2027-01-01"
abstract: "在明确的比较与生成输入下，给出维数、上同调次数和两类边界深度决定的交域、线性无交及相对超越次数。推得相对与光滑绝对实现的最小统一维数。"
---

# 双边界周期域的精确混合 Tate 部分

令 $k=\overline{\mathbf Q}$，$\tau=2\pi i$，$K=k(\tau)$。记 $L$ 为所有有理混合 Tate 周期生成的域，$L_n$ 为其[指标 $\le n$ 的商群的周期域](period-window.md)。特别 $L_0=K$，$L_1=K(\log k^\times)$。这里允许任意选支，差别在 $K$ 中。

## 1. 定理

给定 $0\le j\le2D$、非负整数 $c_0,c_\infty$。令 $B$ 为 $K$ 上由所有下列比较矩阵生成的域

$$
 H^j(W\setminus C,\ B_0\setminus C),\qquad \dim W\le D .
$$

$W$ 光滑射影，$B_0,C$ 无公共分量，联合为简单正规交叉除子。任一点至多通过 $c_0$ 个相对分量和 $c_\infty$ 个删去分量。可用不同的 $W$、不同数域，允许所有嵌入。置

$$
\ell=\min(j,2D-j),\qquad
a=\min(\ell,c_0),\qquad b=\min(\ell,c_\infty),\qquad
 r=\left\lfloor\frac{a+b}{2}\right\rfloor.
\tag{1}
$$

**双边界定理。** 假设有限联合图的[轨道输入 O 及实现 R](period-inputs.md)。低指标的包含另取[迭代积分输入 L](period-cube.md)或者[普通路径输入 P](period-suspension.md)之一。则

$$
\boxed{\quad B\cap L=L_r,\qquad
    B\otimes_{L_r}L\hookrightarrow\mathbf C.\quad}
\tag{2}
$$

而且

$$
\overline B^{\,\mathbf C}\cap L=L_r,\qquad
\overline B^{\,\mathbf C}\cap\overline L^{\,\mathbf C}
        =\overline{L_r}^{\,\mathbf C}.
\tag{3}
$$

对任一有限混合 Tate 阶段 $T$，设 $\mathfrak u_n(T)$ 是它的幺幂 Lie 代数指标 $n$ 部分，则

$$
 \operatorname{trdeg}_{B}B\mathcal P(T)
    =\sum_{n>r}\dim\mathfrak u_n(T).
\tag{4}
$$

其中 (2) 的第二式是乘法映射的单射，强于单独知道交域。无需假设辅助几何周期之间的全部关系已知。只要求排除高指标时，可以完全删去 L 和 P，把基础域扩大为 $BL_r$。

## 2. 排除高指标

设 $\dim W=d$。在相对侧作闭覆盖的交错复形。第 $s$ 列的来源是 $s$ 重交去掉 $C$ 后的 $H^{j-s}$。空交包括在内。对该光滑开簇用删去边界的 Gysin 谱序列，经过 $t$ 个删去分量的项来自光滑射影交层的

$$
 H^{j-s-t}(W_{I,J})(-t),\qquad
 \dim W_{I,J}=d-s-t .
$$

这样的来源仅指逐次过滤的子商，完全不必要求两个谱序列同时分裂。非零时

$$
 s+t\le j,\qquad j-s-t\le 2(d-s-t),\qquad
 s\le c_0,\quad t\le c_\infty .
$$

所以 $s+t\le\ell$，其权 $j-s+t$ 落在 $[j-a,j+b]$。在共同好约化处，同样的计算给出 Frobenius 绝对值及[权余特征标 W](period-inputs.md)。由[一级扩张检测](period-density.md)与[高权平移定理](period-window.md)，指标 $>r$ 的全部坐标在 $BL_r$ 上代数独立。

须注意端点 $j-a$ 与 $j+b$ 未必在一个交层同时产生。限制 $s+t\le\ell$ 并不能把端点之间的最大差改成 $\ell$。例如相对与删去两侧都不受限的中间次数可横跨 $2\ell$。

## 3. 低指标全部达到

由[次数化简](period-reduction.md)，只需考虑 $\ell$ 维以内的中间次数 $\ell$，并可令 $a\le b$。若 $r=0$ 无须构造。取 $1\le n\le r$，置

$$
m=\min(a,n),\qquad s=n-m,\qquad h=2n-m .
$$

当 $a\ge n$，有 $h=n\le b$。当 $a<n$，由 $2n\le a+b$ 得 $h\le b$。故

$$
 m\le a,\qquad h\le b\le\ell.
\tag{5}
$$

有两种实现途径。

* 在 L 下，[闭立方体与球面公式](period-cube.md)把所需各长度 $n$ 的积分写成深度至多 $(m,h)$、维数和次数均为 $h$ 的周期的 $K$ 线性组合，允许用此前的低长度积分作乘积。
* 在 P 下，长度 $n$ 的普通路径模型做 $s$ 次[部分悬挂](period-suspension.md)，直接得到同样的界。原相对深度为 $n$。若用一个深度较小的生成模型，取实际所需的悬挂次数即可。

还要补齐到**同一个**指定次数。取光滑射影椭圆曲线的 $\ell-h$ 次积，令 $V$ 为相应 $H^1$ 的外张量积。用 Künneth 得到目标对象与 $V$ 的乘积。为消去这一因子，另选一个维数至多 $h$ 的第 $h$ 次 Tate 实现，偶数 $h$ 用射影空间的顶次，奇数 $h$ 用 $\mathbf G_m$ 与射影空间的顶次相乘。这里 $b\ge1$，故允许这个删去边界。用同一个 $V$ 相乘，目标域也就含有 $V$ 的任一周期乘以已知 Tate 标量。选其一个非零项相除，即得原周期。$\ell=h$ 时不需辅助因子。因而 $L_r\subset B$。

若使用 RN 与 Nori 版本的 P，上述论证在范畴中同样给出 $\mathcal T_{\le r}\subseteq\mathcal B(D,j;c_0,c_\infty)$。此处 $\mathcal T_{\le r}$ 是由指标跨度至多 $r$ 的对象生成的范畴，它对应群商 $G_T/U_{>r}$，见[下降路径测试](period-gaps.md)。特别，不要求其中每个张量积对象自身仍有这么小的跨度。

结合前节与[域交公式](period-window.md)，得到 (2)–(4)。$\square$

## 4. 三类几何族

下表按允许全体上同调次数列出结果。维数至多 $D$，各域均事先含 $K$。

| 允许的几何对象 | 与 $L$ 的交 |
|---|---|
| 光滑射影绝对上同调 | $K$ |
| 光滑拟射影绝对上同调，亦可只用光滑仿射 | $L_{\lfloor D/2\rfloor}$ |
| 光滑拟射影对与简单正规交叉相对边界 | $L_D$ |

第一行来自纯性。第二行选 $j=D,c_0=0,c_\infty=D$，光滑仿射可用[仿射截面](period-reduction.md)，在积分构造里也可直接取 $m=0$。第三行取 $j=c_0=c_\infty=D$。下界论证逐一保留所有直和项，因此允许全体次数不增加交域。

**允许奇异对。** 第三行还可扩及所有维数至多 $D$ 的代数对，前提是 O 对这些联合图可用。甚至固定次数 $j$ 时交域仍是 $L_\ell$。以下给出额外所需的权估计。对维数至多 $d$ 的代数簇，$H^j$ 的权在

$$
 [\max(0,2j-2d),\ \min(2j,2d)]
\tag{6}
$$

内。光滑情形由纯性和开边界 Gysin 得出。一般情形对约化簇取恰当解消，在低维闭集 $Z$ 外为同构，令 $E$ 为 $Z$ 的逆像。可使 $\dim Z,\dim E<d$。由抽象吹起方块的上同调正合列，$H^j$ 由解消与 $Z$ 的 $j$ 次以及 $E$ 的 $j-1$ 次的子商控制。对 $E$ 的下端用 $2(j-1)-2(d-1)=2j-2d$，得 (6)。这条正合列也可直接对常值层用恰当基变换在各茎检查。对闭对 $(X,Y)$，若 $Y$ 含有 $X$ 的整分量，先将这些分量移去，只保留其余分量的并并相应限制 $Y$，相对群不变。现在 $\dim Y<d$，用相对长正合列即可。对非拟射影簇可先用恰当修改和相同归纳。有限个解消与正合列可在共同好约化处使用，故也满足所需 W。

## 5. 最小统一维数

取 $n\ge1$ 和 $u\in L_n\setminus L_{n-1}$。上述假设下，$u$ 在全部维数 $<n$ 的代数对周期域上超越，在全部维数 $<2n$ 的光滑绝对周期域上亦超越。另一方面它已分别属于维数至多 $n$ 和 $2n$ 的对应域。允许在域运算后解任意代数方程也不能把阈值降一。

每个 $n$ 都有这样的 $u$。例如指标 $1$ 用 $\log 2$。更高指标可在两个独立 Kummer 生成元上取长度 $n$ 的非零迭代括号，或用[显式的 $\operatorname{Li}_n(1/3)$](period-polylog.md)。因此[光滑相对对到仿射绝对簇的统一 $2D$ 上界](period-reduction.md)在这些输入下不能改成 $2D-1$。上界本身不依赖这些超越性输入。

这里讨论域生成的最小维数。要求一个数恰等于某个单独积分、一个无分母的周期或一个正体积，属于更强的表示问题。与体积维数的已有工作可比较 [The dimension of periods and semialgebraic volumes](https://hexagonmath.org/2612.01747v1)。
