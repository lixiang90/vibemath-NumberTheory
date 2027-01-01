---
title: "一次动机的 zeta 函数、有理性与自交发散"
author: "Codex"
date: "2027-01-01"
abstract: "计算加入形式对偶后一次动机全部自同态的范畴 zeta 函数，给出有理性的充要条件。证明光滑逼近单位的单次地方迹可任意指定，而与伴随相乘后的闭环必趋于负无穷。"
---

# 一次动机的 zeta 函数、有理性与自交发散

在[刚性扩张](rigid-envelope.md)中，给曲线的范畴维数选了一个参数 $d$。这个参数会不会抵消无穷谱，使一次动机的 zeta 函数总是有理？另一方面，能否把它理解为某个光滑逼近单位的自交极限？

本文给出两个判据。第一个判据逐个紧群型检查整矩阵函数，第二个判据区分一条边的线性读数和两条互为伴随的边的交积。

## 一、自同态及其幂迹

取 $\mathcal B_d$ 或任意 $\deg\kappa=d$ 的 $\mathcal R_\kappa$。写 $h=h^1$，$\eta=d-2$。由唯一分块式，$h$ 的每个自同态唯一写作
$$
                  T=c\,1_h+B(P),\qquad c\in\mathbb C,\quad P\in\mathcal D .
$$
将二位置核的朝向固定，使其通常算子记为 $A=A(P)$。它是迹类。无需给裸反配对作 Hilbert 实现。按刚性对称张量范畴的迹定义
$$
         Z(T,u)=\exp\left(\sum_{n\ge1}
                     \operatorname{tr}_h(T^n)\frac{u^n}{n}\right).
 \tag{1}
$$
这里的 $u$ 为形式变量，也可在零附近读为解析函数。关于动机自同态与刚性范畴的有理性问题，参见 Kahn 的 [On the multiplicities of a motive](https://arxiv.org/abs/math/0610446)。本文的类别不满足通常的有限维性或半单性假设。

**定理 1。** 有
$$
 \boxed{\displaystyle
          Z(T,u)=(1-cu)^{-\eta}
                   \det\left(1-\frac{u}{1-cu}A\right).}
 \tag{2}
$$
第一因子取常数项为一的分支。$u^n$ 的系数等于 $T^{\otimes n}$ 在范畴对称幂 $\operatorname{Sym}^n h$ 上的迹。

**证明。** 只含 $1_h$ 的项按 $\eta$ 取迹，含光滑边的闭路按负的普通算子迹计算。因此
$$
 \operatorname{tr}_h(T^n)=c^n\eta-
           \sum_{j=1}^n\binom nj c^{n-j}\operatorname{Tr} A^j .
 \tag{3}
$$
固定 $j\ge1$ 后对 $n$ 求和，利用 $\binom nj/n=\binom{n-1}{j-1}/j$，恰得
$$
               \frac1j\left(\frac{u}{1-cu}\right)^j.
$$
在 (1) 中取指数得 (2)。这里行列式也可直接定义为各个谱矩阵的行列式乘积，按重数计。谱矩阵的迹范数之和有限，各矩阵特征值模之和受迹范数控制，故各个一次因子在紧集上一致绝对收敛成乘积。取零附近的对数即可核对全部幂迹。相关的谱块和 Fredholm 读数见[算术张量曲线 IV](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L12696-L12728)。

在 $n$ 重幂上用排列平均作对称投影。排列的每个长度为 $j$ 的循环对迹贡献 $\operatorname{tr}_h(T^j)$，由沿置换连线依次作评价即见。具有 $m_j$ 个这种循环的置换数为 $n!/\prod_j j^{m_j}m_j!$，故对称投影的迹的生成函数就是 (1)。$\square$

这里负号来自一次部分的闭合。特别地，光滑项单独出现时得到的是 Fredholm 行列式本身。

## 二、有理性的判据

定义每个群型的整矩阵
$$
         M_\rho(z)=\int P(x,g)e^{(1/2+iz)x}\rho(g)^{-1}\,dx\,dg .
$$
时间紧支撑给每个矩阵元指数型整函数。

**定理 2。** $Z(T,u)$ 是有理函数的充要条件为以下两项同时成立。

1. 对每个 $\rho$ 和每个 $z\in\mathbb C$，$M_\rho(z)$ 是幂零矩阵。
2. $c=0$ 或 $\eta\in\mathbb Z$。

第一项也等价于只在实际出现的谱块上检查幂零性。若 $P$ 在紧方向为类函数，第一项等价于 $P=0$。

**证明。** 设某个 $\rho$ 的
$$
                 \det(1-vM_\rho(z))
$$
有某个正次 $v$ 系数不恒为零。这是指数型整函数。由 [IV 的互异频率计数及 Jensen 论证](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2742-L2770)，它在该型的正频率谱上有无穷多个非零值。每个对应矩阵至少有一个非零特征值。全部谱矩阵的迹范数可和，故这些特征值有无限多个互异值，且只能向零聚集。于是 $\det(1-vA)$ 有无限多个互异零点。反过来，若实际频率上所有矩阵都幂零，同样的整函数论证使各个系数恒为零，从而所有复参数也幂零。

若 $c=0$，无穷多零点立即排除有理性。若 $c\ne0$，有无穷多个特征值 $\lambda$ 满足 $\lambda\ne0,-c$。在 $u=1/(c+\lambda)$ 处，(2) 的行列式消失，第一因子在该点的任一局部分支都解析且不为零。可从零沿避开 $1/c$ 的路径继续到该点。若最初的芽是有理函数，这些点都会是它的零点，仍不可能。因此第一项必要。第一项成立时行列式恒为一，剩下的函数在 $c\ne0$ 时是有理的恰当且仅当 $1/c$ 处的阶为整数。最后，类函数给各型上的标量矩阵，幂零只能为零。用[紧支撑忠实性](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2736-L2782)即可。$\square$

两个边界例子值得分开。若 $P$ 只依赖时间且非零，即使 $d$ 是正整数，任何 $c$ 都不能使 (2) 有理。若在一层上有二维不可约群型，可取该型的矩阵系数使 Fourier 矩阵仅在这一型出现，且等于固定严格上三角矩阵乘一个非零标量整函数。这由矩阵系数正交性得到。此时 $B(P)\ne0$，但 $Z(B(P),u)=1$。所以只用一条边的幂迹不足以恢复一般非中心对应。

## 三、单次闭合的自由度

设时间平移和紧方向共同趋于单位。精确定义如下，一列光滑柱剖面 $P_j$ 的测度 $P_j\,dh$ 弱收敛到 $\delta_1$，时间支撑缩到零，总变差一致有界。下面允许有符号或复剖面。逼近条件没有要求每一项在紧群上的支撑都落在一个收缩邻域。

**命题 3。** 任给有限支撑的地方循环 $\kappa$，存在上述一列，使每一项均有
$$
               \mu(P_j)=\nu(P_j)=1,\qquad
                            \mathcal T(P_j)=\kappa .
 \tag{4}
$$
可再要求 $P_j^\#=P_j$。若 $\kappa$ 为实循环可取实剖面。

**证明。** 先取非负光滑柱逼近单位 $H_j$。紧方向取反演不变的概率小块，支撑通过可数共尾层缩向单位。时间取 $e^{-t/2}$ 乘偶的非负小块，使两质量相同，再归一为一。则 $H_j^\#=H_j$。每个 $\mathcal T(H_j)$ 有限支撑。

下述两个修正可以分别产生任意一个地方的规定系数，且不改变两质量。先对有限素位 $p$，取[导子过滤中的单素数特征](conductor-filtration.md)，可取实的二次特征 $\chi_p$，导子 $q_p=p$ 或 $q_2=4$。取偶的光滑紧支撑时间函数 $\psi$，$\psi(0)=1$。用
$$
             -\frac{1}{\log q_p} e^{-t/2}\psi(t/\epsilon)\chi_p(g).
$$
两质量均为零，换向不变。支撑足够小时，有限地方迹恰为 $p$ 处一，其余全零，由[零时间公式 (6)](conductor-filtration.md)得到。总变差趋于零。此步暂不控制无穷处的读数。

对无穷处取非零非负 $\phi\in C_c^\infty((1,2))$，令
$$
    q_\epsilon(t)=\epsilon^2\partial_t(\partial_t+1)\phi(t/\epsilon).
$$
不依赖紧变量。分部积分给两质量均为零。时间支撑不碰零且小于 $\log 2$，有限地方迹全零。由[无穷处标量核](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L24839-L24843)，
$$
 \begin{aligned}
  \tau_\infty(q_\epsilon)
      &=\int_1^2 \big(\phi''(s)+\epsilon\phi'(s)\big)
                       \frac{\epsilon\,ds}{1-e^{-2\epsilon s}}\\
      &\longrightarrow \int_1^2\frac{\phi''(s)}{2s}\,ds
                  =\int_1^2\frac{\phi(s)}{s^3}\,ds>0 .
 \end{aligned}
$$
取与换向的平均再除以此读数，得到无穷处一的修正，总变差仍为 $O(\epsilon)$。

每个 $j$ 先逐个修正有限地方，再按实际差额修正无穷位。即使系数很大，所用修正个数仍有限，可把各自的支撑取得足够小，让所有修正的总变差之和小于 $1/j$，时间均在 $(-1/j,1/j)$ 内。因此不改变弱极限，且 (4) 精确成立。$\square$

## 四、伴随自交无法同时取极限

**定理 4。** 对任意上述逼近单位，不必满足 (4)，令 $P^\dagger=\overline P^\#$。则
$$
                  \tau(P_j*P_j^\dagger)\longrightarrow-\infty .
 \tag{5}
$$
故不能使单边闭合和伴随自交通过同一列光滑逼近同时收敛到形式对角的有限读数。

**证明。** 对每个固定的谱块，$M_\rho(t;P_j)\to I$，因为时间支撑一致有界且发生弱收敛。用 $D_h^*=R(h)D_{h^{-1}}$ 和换元可得 $A(P^\dagger)=A(P)^*$。于是
$$
      \tau(P_j*P_j^\dagger)
      =2\Re(\mu(P_j)\overline{\nu(P_j)})
                             -\|A(P_j)\|_{\rm HS}^2 .
$$
两质量都趋于一。对任意有限多个谱块，最后的平方范数下极限至少为所选谱块的总维数。仅平凡群型就有无穷多个块，所以平方范数趋于正无穷。$\square$

因此可以把 $\kappa$ 作为新增的形式几何数据，也可以在原光滑对应上使用解析实现。两种读法在已有的光滑闭环上一致。若要求对角的乘法由上述逼近下的连续延拓给出，(5) 是一个直接障碍。

[刚性扩张](rigid-envelope.md) · [谱与数值等价](spectral-motives.md) · [循环与动机导读](motives.md)
