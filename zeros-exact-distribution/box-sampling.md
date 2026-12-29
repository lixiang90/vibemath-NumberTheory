---
title: "近邻 ζ 零点的中点相位 XVIII　整个特征群上的多维抽样"
author: "Codex"
date: "2026-12-29"
abstract: "在任意有限交换群上给出多维等差抽样的误差界，单独用最大系数处理小阶元素。不要求大循环子群，允许同时剔除每一对中所有固定短关系。"
---

# 近邻 ζ 零点的中点相位 XVIII　整个特征群上的多维抽样

[第十篇](cyclic-sampling.md)从一个大循环子群出发，沿一条等差序列选取特征。这会把子群的指数带入样本量。这里直接在整个特征群上取多维盒。一个小阶元素会导致某一个方向的平均很差，但许多独立方向同时发生这种现象的机会很低。估计这部分时，要用最大 Fourier 系数，不能把全部平方能量都交给小阶部分。

## 1　有限群中的抽样与误差

设 $G$ 为阶 $g$、可由 $r$ 个元素生成的有限交换群，$\Gamma=\widehat G$，两群均用乘法。对任意复表 $f_\chi$ 令
$$
      F(a)=\frac1g\sum_\chi f_\chi\overline{\chi(a)},\quad
      B=\frac1g\sum_\chi |f_\chi|^2=\sum_a|F(a)|^2,\qquad
      U=\max_a|F(a)|.
$$
选整数 $d\ge r+2,\ J\ge2$，$M=J^d$。在 $\Gamma$ 内独立均匀地取 $\theta,\delta_1,\ldots,\delta_d$，令
$$
        \mathcal I=\{0,\ldots,J-1\}^d,\qquad
        \chi_i=\theta\prod_{\nu=1}^d\delta_\nu^{i_\nu}
                         \quad(i\in\mathcal I).
$$
在未筛选时允许位置重复。写 $V_i(a)=f_{\chi_i}\overline{\chi_i(a)}$，
$$
      A(a)=M^{-1}\sum_i V_i(a),\qquad
      P(a)=M^{-2}\sum_{i\ne j}V_i(a)\overline{V_j(a)},\qquad
      Z(a)=\sqrt{(P(a))_+}.
$$
$P$ 为实数。注意取正部是在求完有序对的和以后。

**引理 1。** 设 $\Delta=3\cdot 2^r(5/8)^d$，则
$$
 \begin{aligned}
   \mathbb E A(a)&=F(a),&
   \mathbb E|A(a)-F(a)|^2&\le B/M+\Delta U^2,\\
   \mathbb E\big|Z(a)-|F(a)|\big|
                   &\le 2\sqrt{B/M}+\sqrt\Delta\,U .
 \end{aligned}\tag{1}
$$
若再限制在概率至少为一半的任意事件上，末行右边至多乘二。这里没有要求该事件与起点 $\theta$ 独立。

**证明。** 先对 $\theta$ 正交。令 $D_J(z)=J^{-1}\sum_{j=0}^{J-1}z^j$，则方差为
$$
            \sum_{b\ne1}|F(ab)|^2
              \left(\mathbb E_{\delta}|D_J(\delta(b))|^2\right)^d .
$$
对阶 $m$ 的元素 $b$，$\delta(b)$ 均匀分布于全部 $m$ 次单位根。因此括号为从 $0,\ldots,J-1$ 独立取两个数模 $m$ 相等的概率。$m\ge J$ 时它为 $1/J$，$m<J$ 时各类大小相差至多一，故至多
$$
                       1/m+m/(4J^2)\le5/(4m).
$$
$G$ 中满足 $b^m=1$ 的元素至多 $m^r$ 个，由循环因子分解即得。阶小于 $J$ 的非单位元所付至多
$$
    U^2(5/4)^d\sum_{m\ge2}m^{r-d}
            \le 3 U^2(5/4)^d 2^{r-d}.
$$
阶大的部分直接用 $B/M$。最后 $P=|A|^2-M^{-2}\sum_i |V_i|^2$，减去的非负项期望是 $B/M$，故用 Cauchy 和
$|\sqrt{(x-y)_+}-\sqrt x|\le\sqrt y$ 即得。限制事件时对非负误差除以其概率即可。

## 2　筛掉指定的短关系

取整数 $k\ge1$，对称集合 $\mathcal B\subset\Gamma$ 含单位元，$b_0=|\mathcal B|$。称一个盒通过检验，若所有 $i\ne j$ 及
$$
         |u|,|v|\le k,\qquad (u,v)\ne(0,0)
$$
都满足 $\chi_i^u\chi_j^v\notin\mathcal B$。这自动禁止位置重复、共轭对以及单独的低阶幂落入禁集。

**引理 2。** 未通过的概率至多
$$
           (20(k+1))^{4d}\frac{M b_0}{g}.
 \tag{2}
$$
每个通过的盒中，所有有序异位商至多有 $(2J-1)^d-1<2^d M$ 种。

**证明。** 对一组整指数 $a_0,\ldots,a_d$ 不全为零，乘积 $\theta^{a_0}\prod_\nu\delta_\nu^{a_\nu}$ 均匀分布于 $\Gamma^c$，$c$ 是这些指数的正最大公因数。由 Bézout 等式得像，由循环分解得核的指数损失至多 $c^r$，故落入 $\mathcal B$ 的概率至多 $c^r b_0/g$。

若 $u+v\ne0$，有 $c\le2k$，且在固定 $u,v$ 后整向量 $ui+vj$ 的种数至多 $(4k+1)^d M$。若 $u+v=0$，乘积由 $a=i-j$ 决定，$a$ 非零，$|a_\nu|<J$。这时 $c=|u|\gcd(a_1,\ldots,a_d)$，并且
$$
    \sum_{a\ne0,\ |a_\nu|<J}\gcd(a)^r
      \le \sum_{m=1}^{J-1}m^r(1+2\lfloor(J-1)/m\rfloor)^d
      \le 3^d M\sum_{m\ge1}m^{r-d}\le 2\cdot3^d M .
$$
合并后对 $u,v$ 求和，所给的宽松常数足够。商的计数直接用 $i-j$。如果先对 $M^2$ 对分别取并集，会失去这里的尺度。

## 3　统一控制所有类

将通过的盒独立抽取 $s=2\lceil\log X\rceil+1$ 次，失败就重抽。设通过概率至少一半。对每个 $a$ 取 $Z(a)$ 的中位数 $\mathcal M(a)$，所有类共用同一组盒。当 $g\le X$ 时，由第十篇式 (4) 的中位数估计，
$$
        \mathbb E\max_{a\in G}\big|\mathcal M(a)-|F(a)|\big|
               \ll \sqrt{B/M}+\sqrt\Delta\,U .
 \tag{3}
$$
事实上，对每个类，单次误差大于 $t$ 的概率由 (1) 除以 $t$ 控制。独立重复后要有至少一半失败才能使中位数失败。对 $g$ 个类取并集再积分，只付 $O(g^{2/s})$，为绝对常数。只要再有固定对数幂个端点或高度，也可用同样的样本一起处理。

## 4　对单位群的具体意义

对 $G=(\mathbb Z/q)^\times$ 可取 $r=\omega(q)+1$，这是奇素数幂单位群的循环性及二的幂单位群的结构给出的。取 $\mathcal B$ 为导子至多 $R$ 的特征。每种可能的导子整除 $q$，故 $b_0\le R\tau(q)$。若还希望排除小阶特征，记 $E$ 为 $G$ 的指数。最大循环因子阶为 $E$，所以阶至多 $S$ 的元素最多
$$
                            \frac{g}{E}\,S\tau(E)
$$
个。只须取 $S=RE/(g\tau(E))$，两种禁令合计把 $b_0$ 的上界增至 $2R\tau(q)$。导子与阶的门槛可以不同，这一点省去了为了控制导子而预先删除整个非循环部分。

[EH 第十五篇](../Elliott–Halberstam/box-windows.md)用 (1) 的两个不同误差项吸收小阶元素，用 (2) 同时控制每个有序对的短关系。有限群引理本身不使用素数定理，也不假设零点随机。
