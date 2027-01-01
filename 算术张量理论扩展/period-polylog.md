---
title: "经典多重对数的最小维数与最少权层"
author: "Codex"
date: "2027-01-01"
abstract: "对代数自变量的 Li_n 同时计算最高非零 Tate 指标和最长非零括号。给出几何维数及权层数的条件性最优下界，区分单位根、乘法相关与一般自变量。"
---

# 经典多重对数的最小维数与最少权层

令 $x\in k\setminus\{0,1\}$，$k=\overline{\mathbf Q}$，$n\ge2$。这里 $\operatorname{Li}_n$ 为经典单变量多重对数。记 $\mathcal E$ 为[二对数九点集](period-nine.md)，$[x]\in k^\times\otimes\mathbf Q$，$K=k(2\pi i)$。先算动机的不变量，再讨论实际值。

## 1. 两个不同的问题

记 $c_n(x)$ 为动机 $\operatorname{Li}_n(x)$ 的 Lie 余代数类。若 $c_n(x)\ne0$，令 $q$ 为它在降中心列 $\gamma_q\mathfrak u$ 上限制非零的最大正整数，$\gamma_1\mathfrak u=\mathfrak u$。这量度最长的非零括号，和指标 $n$ 不一定相同。

**定理 1。** 下表覆盖全部 $x$。空白处以“零类”标出，表示 $c_n(x)=0$，此时不定义 $q$。

| 条件 | $n=2$ | $n\ge3$ |
|---|---:|---:|
| $[x]\wedge[1-x]\ne0$ | $q=2$ | $q=n$ |
| $x$ 非单位根，楔积为零，$x\notin\mathcal E$ | $q=1$ | $q=n-1$ |
| $x\in\mathcal E\setminus\{-1\}$ | 零类 | $q=n-2$ |
| $x$ 为阶至少 3 的单位根 | $q=1$ | $q=1$ |
| $x=-1$ | 零类 | 奇数 $q=1$，偶数零类 |

**解析输入。** 使用 [Dupont，公式 (6)、§2.5 及 §9.1](https://arxiv.org/pdf/2404.03770) 的动机多重对数、单值 Lie 周期与余括号。写 $B_j$ 为 Bernoulli 数，$B_1=-1/2$。对每个嵌入，$c_n$ 的单值读数为

$$
 P_n(z)=\operatorname{Re}_n\sum_{j=0}^{n-1}
       \frac{2^j B_j}{j!}\log^j|z|\ \operatorname{Li}_{n-j}(z),
\quad
 \operatorname{Re}_n=
 \begin{cases}\operatorname{Re}& n\text{ 奇},\\
               \operatorname{Im}& n\text{ 偶}.
 \end{cases}
\tag{1}
$$

当 $c_n=0$ 时所有读数必为零。我们不需要任一单独读数都是单射。

## 2. 证明表格

余括号满足

$$
 c_1(x)=-[1-x],\qquad \delta c_n(x)=c_{n-1}(x)\wedge[x].
\tag{2}
$$

在 $n=2$，由[九点定理](period-nine.md)得到零类的完整分类。非零时，楔积非零等价于能检测二重括号。指标二上不可能有更长括号。

**起始于指标三的情形。** $c_2=0$ 时，$x$ 为实数。对 $0<|x|<1$，

$$
 P_3(x)=\operatorname{Li}_3(x)-\log|x|\operatorname{Li}_2(x)
           +\tfrac13\log^2|x|\operatorname{Li}_1(x).
$$

每个多重对数的符号均同 $x$，由正项级数或交错级数得出。故 $P_3(x)\ne0$。对实 $x$ 有 $P_3(x)=P_3(1/x)$，可直接验证。令 $D=x\,d/dx$，$l=\log|x|$，则

$$
 DP_3(x)=-\tfrac13l\operatorname{Re}\operatorname{Li}_1(x)
                  +\tfrac13l^2 x/(1-x).
$$

用 $\operatorname{Re}\operatorname{Li}_1(1/x)=\operatorname{Re}\operatorname{Li}_1(x)+l$ 得两侧导数相同，常数由 $1$ 和 $-1$ 处连续极限固定。$P_3(-1)$ 也非零。因此 $c_3$ 非零且原始，即在全部二重括号上消失。

**向上传递。** 设 $x$ 非单位根，$m\ge2$ 且 $c_m$ 最长非零括号为 $q$。选指标 $m$ 的 $v\in\gamma_q$ 和指标一的 $u$，使 $c_m(v)[x](u)\ne0$。由 (2) 有 $c_{m+1}([v,u])\ne0$。它在 $\gamma_{q+2}$ 上消失，因为 $[x]$ 杀掉 $\gamma_2$，而 $c_m$ 杀掉 $\gamma_{q+1}$。所以最长长度准确加一。

**单位根。** 此时 $[x]=0$，所有 $c_n$ 都是原始类。设阶为 $m\ge3$，取嵌入使 $x=e^{2\pi i/m}$。偶数 $n$ 时用 $0<\theta=2\pi/m<\pi$ 及

$$
 \sum_{h\ge1}\frac{\sin(h\theta)}{h^n}
 =\frac{\sin\theta}{(n-1)!}
 \int_0^1\frac{(-\log t)^{n-1}}{1-2t\cos\theta+t^2}\,dt>0.
$$

奇数 $n\ge3$ 时，余弦级数首项在 $m=3$ 时为 $-1/2$，在 $m\ge5$ 时至少为 $\cos(2\pi/5)>1/4$，尾项绝对和小于 $1/4$。$m=4$ 时只剩偶数项，为非零交错级数。故这些 $c_n$ 均非零。对 $x=-1$，奇数时由同样的交错级数得到非零。偶数时因指标为偶且定义在 $\mathbf Q$ 上，原始空间的 Borel 秩为零。定理 1 得证。$\square$

## 3. 从 Lie 类到实际值

下文假设[O 与 R](period-inputs.md)适用于所有涉及的有限联合图。记 $L_n$ 为指标商域。取分次兼容的纤维基，使用多重对数动机的标准比较矩阵。它由第一行的各阶多重对数、其余块的 $\log x$ 除幂和 Tate 对角线组成。按[对数坐标](period-window.md)展开，得到

$$
 \operatorname{Li}_n(x)=b_n\,c_n(x)(Z_n)+u_{n,x},
 \qquad b_n\in K^\times,\quad u_{n,x}\in L_{n-1}.
\tag{3}
$$

统一框架时 $b_n$ 与 $x$ 无关。解释这一点时要区分两种对数。$Z$ 是比较点幺幂部分的群对数，$\log x$ 是一个普通 Kummer 周期。对幺幂表示求微分后，第一行各指标的线性式是 $c_m(x)$，其余严格上三角的微分只有 Kummer 的一步作用。指数展开的乘积项只含更低指标的这些线性式。基变换及 Tate 标量有相同的三角性质。因此 $u_{n,x}$ 实际只需要指标 $<n$ 的 $c_m(x)(Z_m)$、$\log x$ 及 $K$ 中的数。改分支加入的项也在 $K(\log x)$ 中。

令 $L^{[s]}$ 是所有权层数至多 $s+1$ 的混合 Tate 对象生成的周期域，$L^{[0]}=K$。由[权集合定理](period-gaps.md)，它对应杀掉 $\gamma_{s+1}$ 的群商。

**定理 2。** 对表中任一非零项，$\operatorname{Li}_n(x)\in L_n\cap L^{[q]}$。设辅助对象族中每一个成员至少满足下列条件之一。

* 权幅 $\le2n-1$。
* 非零权分次至多 $q$ 个，权之间距离任意。

若联合图有 O、R、W，则 $\operatorname{Li}_n(x)$ 在所有这些辅助周期共同生成的域上超越。特别，它在 $L_{n-1}L^{[q-1]}$ 上超越。

**证明。** 上述矩阵展开和表格说明所有所需线性式杀掉 $\gamma_{q+1}$。即使 $q=1$，普通对数也只需两层，故得到包含。若某低指标 $c_m$ 为零，直接略去该线性式。

取指标 $n$ 的 $v\in\gamma_q$ 满足 $c_n(x)(v)\ne0$。用有限自由截断将其展开为长度至少 $q$ 的词。每一词总降权 $2n$，且需要至少 $q+1$ 个不同权。两种辅助对象都不能容纳任何一条这样的路径。故[联合提升](period-gaps.md)让 $\exp(tv)$ 在固定辅助图和全部低指标时自由平移。由 (3)，目标值随 $t$ 作斜率非零的仿射变化，不可能满足一个系数固定的非零一元多项式。$\square$

## 4. 两个精确的最小值

对于非零项，相对对的最小域生成维数为 $n$，光滑绝对上同调的最小域生成维数为 $2n$。下界由定理 2 和[权区间](period-level.md)给出。上界只需该函数本身的长度 $n$ 迭代积分和[球面公式](period-cube.md)，无须所有混合 Tate 动机的生成定理。允许辅助周期相乘、相除并解代数方程，这两个最小值不变。

另一个问题是，若允许任意高权但限制每个混合 Tate 对象的不同权层数，最少需多少层？答案是 $q+1$。在相容 Nori 实现下放宽到全部 Nori 对象也不能更低。例如

| 数值 | 相对最小维数 | 光滑绝对最小维数 | 最少权层 |
|---|---:|---:|---:|
| $\operatorname{Li}_4(1/3)$ | 4 | 8 | 5 |
| $\operatorname{Li}_4(1/2)$ | 4 | 8 | 3 |
| $\operatorname{Li}_4(i)$ | 4 | 8 | 2 |
| $\zeta(5)$ | 5 | 10 | 2 |

末行由 $\operatorname{Li}_n(-1)=(2^{1-n}-1)\zeta(n)$ 得到。偶 zeta 值已在 $K$ 中。对表中 $n=2$ 的零类，[九点闭式](period-nine.md)给出答案，$-1$ 时在 $K$ 内。其余八点的值由非恒定的对数多项式给出，在 O 下分别需要相对维数一、绝对维数二及两层权。跨自变量的联合独立性另见[素数族和线性关系](period-rank.md)。
