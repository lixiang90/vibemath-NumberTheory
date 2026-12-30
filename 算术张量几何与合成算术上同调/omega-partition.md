---
title: "分辨素因子奇偶性的算术交数 IX　大因子的两组等量分拆"
author: "Codex"
date: "2026-12-30"
abstract: "证明反射平方权的大坐标极限是两份独立的 Poisson–Dirichlet 分拆各缩小一半后合并。把频率差的积分解释为两个独立总长度相等处的密度，并证明该极限与最小坐标的正态波动独立。"
---

# 分辨素因子奇偶性的算术交数 IX　大因子的两组等量分拆

[第八篇](omega-minimum.md)从平方权取出最小因子。现在保留全部大因子。将坐标降序排列，末尾补零，用 $\ell^1$ 距离。最大坐标本来可以超过 $1/2$，但在 $k>r+1$ 时，若有这样的坐标，$H_r$ 已由[第二篇](omega-reflection.md)的差分恒等式消失。下面确定所有大坐标如何联合分布。

## 1　极限的具体取法

令 $\rho=r+1/2$。在 $(0,\infty)$ 上取强度 $\rho e^{-x}dx/x$ 的 Poisson 点过程，把所有点除以总和后降序排列。所得随机序列的分布记为 $\operatorname{PD}(0,\rho)$。这是单参数 Poisson–Dirichlet 分布的约定，参见 [Pitman 的讲义第 4 章](https://www.stat.berkeley.edu/~pitman/621.pdf#page=74)。取两份独立样本 $P^+,P^-$，定义
$$
        D_r=\operatorname{sort}\big(\{P_i^+/2\}_i\cup\{P_i^-/2\}_i\big).
                                                                    \tag{1}
$$
这里并集按重数计，排序后不记录来自哪一份。总长度为一。

**定理 1。** 固定整数 $r\ge1$，令 $k\to\infty$ 且 $k-r$ 为奇数。按第八篇的 $\mathbb P_{k,r}$ 抽取 $x$。则
$$
       \left(\operatorname{sort}(x),
         \frac{(2r+1)\log(1/\min x_i)-k}{\sqrt k}\right)
                   \Longrightarrow (D_r,Z),                         \tag{2}
$$
其中 $Z$ 为标准正态变量，与 $D_r$ 独立。两份分拆等量是极限中的情形。定理未给有限分解指定唯一的分组，也不要求一个整数有恰好等于平方根的真约数。

有两个可核对的结果。首先，当 $k\to\infty$ 时
$$
          \mathbb E\sum x_i^2\longrightarrow \frac1{2(\rho+1)}
                                             =\frac1{2r+3}.          \tag{3}
$$
其次，对每个 $\epsilon>0$，存在一个固定 $M$，使充分大 $k$ 下以至少 $1-\epsilon$ 的概率，前 $M$ 个大因子中可选一组使其总长度距 $1/2$ 小于 $\epsilon$。因为 (1) 的任一半都可用前若干项逼近，对有限坐标用开集下界即可。

## 2　大因子在频率积分中的权

取 $f$ 非负、连续且在 $(0,\infty)$ 紧支撑，$g=e^{-f}$。在[第七篇式 (4)](omega-energy.md)中，
$$
 Q_g=t+A(v)-A(u),\quad
 A(b)=2\int_0^\infty (g(x)-1)e^{-x}\cos(bx)\frac{dx}x .
$$
$A$ 有界，且 $|b|\to\infty$ 时趋零。由第七篇式 (6)、(7) 及第八篇引理 2，未归一坐标 $y=Tx$ 满足
$$
 \begin{aligned}
 \lim_{k\to\infty}\mathbb E\left[
       e^{-\sum f(y_i)}
        \mathbf1_{\{(2\rho\widetilde U-k)/\sqrt k\le z\}}\right]
       &=\Phi(z)\,\mathcal L(g),\\
 \mathcal L(g)&=\frac1{J_r}\int_{\mathbb R}
                 (1+v^2)^{-\rho}\exp(\rho A(v))\,dv .                 \tag{4}
 \end{aligned}
$$
$\Phi$ 是标准正态分布函数，$\widetilde U=\log(1/\min y_i)$。取 $z=+\infty$ 时也成立。

核实极限交换。对 $t<1$，第八篇已给出可忽略的绝对界。对 $1\le t\le k/(2\rho)$，以 $(t+C_g)^k$ 代替 $|Q_g|^k$，平移后用 Gamma 分布左尾，归一化积分趋零。其余范围内
$$
              (Q_g/t)^k=\left(1+\frac{A(v)-A(u)}{t}\right)^k
$$
绝对值一致有界。此时 $u\to\infty$ 一致，且在 (7) 的独立分布下 $k/t\to\rho$ 依概率成立。故该比值可在积分中换成 $\exp(\rho A(v))$。截点 $t\le(k+z\sqrt k)/\rho$ 的极限给出 $\Phi(z)$，与 $v$ 无关。这就得到 (4)。

## 3　为什么出现两个等量的点过程

先记一个 Poisson 点过程的总和为 $S$。把每个点独立放在单位区间的均匀位置上。任意区间长度为 $b$ 时，其内部点的总和有 Laplace 变换
$$
      \exp\left(b\rho\int_0^\infty(e^{-s x}-1)e^{-x}\frac{dx}x\right)
                           =(1+s)^{-b\rho}.
$$
不交区间的总和彼此独立。因此 $S\sim{\rm Gamma}(\rho,1)$。对有限分割作 Gamma 密度换元，分割比例与 $S$ 独立。细化二进分割就得到归一化随机测度与 $S$ 独立，故其降序原子质量 $P$ 也与 $S$ 独立。也可直接看出按大小偏置取一个原子的比例均值为 $1/(1+\rho)$。例如等分为 $m$ 份时，各份比例平方和的期望为 $(1+\rho/m)/(1+\rho)$，细化后趋于原子平方和。这证明 (3) 所用的常数。

现在取两份独立过程，记其点为 $Y_i^\pm$，总和为 $S_\pm$。对 $S_+-S_-$ 的分布乘上权 $\prod_i g(Y_i^+)g(Y_i^-)$，所得有限测度的 Fourier 变换是
$$
 \begin{aligned}
  &\exp\left(2\rho\int_0^\infty
                       (g(x)\cos(vx)-1)e^{-x}\frac{dx}x\right)\\
  &\hspace{20mm}=(1+v^2)^{-\rho}\exp(\rho A(v)).
 \end{aligned}                                                       \tag{5}
$$
它可积，故 (4) 的 $\mathcal L(g)$ 为加权与未加权两种密度在零点的比。这里通过密度计算，不对概率零的事件直接作除法。

具体地，记 $p_\rho(s)=s^{\rho-1}e^{-s}/\Gamma(\rho)$，$F_g(s)=\mathbb E\prod_i g(sP_i)$。因 $f$ 在零附近消失，$F_g$ 连续。差值在零处的加权密度为
$$
                       \int_0^\infty p_\rho(s)^2 F_g(s)^2ds .
$$
这来自两份密度的卷积，连续性也可由 $p_\rho F_g\in L^2$ 得到。归一化后 $s$ 的密度正比于 $s^{2\rho-2}e^{-2s}$。因此 $2s$ 有形状 $2\rho-1=2r$、速率一的 Gamma 分布，而且给定 $s$ 后，两份归一化分拆仍独立。所得未归一极限是 $T D_r$，其中 $T\sim{\rm Gamma}(2r,1)$ 与 $D_r$ 独立。它的 Laplace 泛函恰为 (4)。

## 4　从点过程回到全体有序坐标

(4) 给出远离零的任意紧区间上点过程与标准化最小坐标的联合弱收敛。可用连续函数逼近区间指标，再用有限个计数的联合生成函数确定分布。固定正数处没有原子，这也可由第 3 节的连续总长度看出。

还要防止有质量散失到零或无穷远。对 $y$，总长度始终为 $\operatorname{Gamma}(2r,1)$，极限过程有同一总长度分布。在连续紧支撑函数 $0\le f_j(x)\uparrow x$ 下，截断总和均由总长度支配，因而期望也收敛。再令 $j\to\infty$，截去质量的期望上极限为零。用 Markov 不等式即可把收敛推广到降序序列的 $\ell^1$ 距离。除以总长度是该空间在非零非负序列上的连续操作。$\log T/\sqrt k$ 依概率趋零，所以把 $\widetilde U$ 换成 $U$ 也不改变联合极限。这证明定理。

[应用第七篇](../Goldbach_TwinPrimes/omega-high-layers.md)将给出 $k$ 可随 $X$ 增长的整数版本。在有约束的直线上，还需要分别处理可求渐近值和只能作单侧估计的情形。
