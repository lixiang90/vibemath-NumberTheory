---
title: "近邻 ζ 零点的中点相位 X　从零点差读出最大傅里叶系数的有限群引理"
author: "Codex"
date: "2026-12-29"
abstract: "在一个大循环子群上选取等差的特征限制，用异行乘积读出傅里叶系数的模。证明只需起点和生成元的随机性，允许删掉一部分选择，也允许按振幅再抽样。"
---

# 近邻 ζ 零点的中点相位 X　从零点差读出最大傅里叶系数的有限群引理

[第一至三篇](https://lixiang90.github.io/vibemath-NumberTheory/zeros-exact-distribution/articles/midpoint-spectrum.html)对普通 ζ 零点保留了中点相位，因为共同平移会改变某些算术读数。对带 Dirichlet 特征标签的零点有另一种可能。若只需要某个 Fourier 系数的模，能否直接比较两条不同特征下的零点，把所有公共相位消掉？

下面先解决一个与解析数论无关的有限问题，再在 [EH 第十一篇](../Elliott–Halberstam/chain-differences.md)中代入零点。目标是少用特征商，能忽略同一行内的全部配对，并且同时允许每个模数选择最坏剩余类。

## 1　沿一列等差的特征限制抽取

设 $G$ 为有限交换群，$H\subset G$ 循环，写 $N=|H|\ge2,\ I=[G:H],\ g=IN$。记号用乘法。任意复数表 $f$ 定义在对偶群 $\widehat G$ 上，写
$$
       F(a)=\frac1g\sum_{\chi\in\widehat G}f_\chi\overline{\chi(a)},
       \qquad B=\frac1g\sum_\chi |f_\chi|^2=\sum_{a\in G}|F(a)|^2 .
$$
固定 $2\le M\le N$。在 $\widehat H$ 中独立均匀地选取一个元素 $\theta$ 和一个生成元 $\delta$。选第 $j$ 行的全部特征
$$
  \mathcal B_j=\{\chi\in\widehat G:\chi|_H=\theta\delta^j\},
            \qquad 0\le j<M .
$$
每行恰有 $I$ 个元素。定义
$$
   V_j(a)=\frac1I\sum_{\chi\in\mathcal B_j}f_\chi\overline{\chi(a)},\quad
   A(a)=\frac1M\sum_j V_j(a),\qquad
   P(a)=\frac1{M^2}\sum_{j\ne k}V_j(a)\overline{V_k(a)} .
$$
$P$ 是实数，可以为负。记 $x_+=\max(x,0)$。

**引理 1。** 令 $C_N=\max_{d\mid N}d/\varphi(d)$。对任意 $a$，
$$
 \mathbb E A(a)=F(a),\quad
 \mathbb E|A(a)-F(a)|^2\le C_N B/M,\quad
 \mathbb E\left|\sqrt{P(a)_+}-|F(a)|\right|
                       \le (1+\sqrt{C_N})\sqrt{B/M}.
 \tag{1}
$$
全部异行特征商至多有 $2(M-1)I$ 种，因在 $H$ 上只依赖行号之差。每个商限制在 $H$ 上的阶至少为 $N/(M-1)$。

**证明。** 有限交换群的特征限制是满射，核为 $(G/H)^\wedge$，因而在余类上正交。作 Fourier 反演得
$$
 A(a)=\sum_{b\in H}F(ab)\theta(b)D_M(\delta(b)),\qquad
                  D_M(z)=\frac1M\sum_{j=0}^{M-1}z^j .
$$
先对起点求平均就得第一式。若 $b\ne1$ 的阶为 $d$，随机生成元的 $\delta(b)$ 在本原 $d$ 次单位根上均匀。这由约化映射 $(\mathbb Z/N)^\times\to(\mathbb Z/d)^\times$ 满射得到。

写 $M=kd+t,\ 0\le t<d$。除去单位根一后，整圈相消。由 $d$ 点 Parseval，
$$
  \sum_{\substack{z^d=1\\z\ne1}}|D_M(z)|^2
             =\frac{dt-t^2}{M^2}.
$$
故对本原根平均的上界为 $d/(\varphi(d)M)$，即使 $d<M$ 也成立。这里若把生成元换成任意元素，$z=1$ 的贡献未必小。对起点使用正交性再对生成元平均，得第二式。

最后 $P=|A|^2-D$，其中 $D=M^{-2}\sum|V_j|^2\ge0$。每行在随机起点下均匀，由 Cauchy 得 $\mathbb E D\le B/M$。用 $0\le |A|-\sqrt{P_+}\le\sqrt D$ 即得 (1)。

## 2　只知道一阶平均的改动

将 $f$ 换成 $f'$，写 $e=g^{-1}\sum_\chi |f'_\chi-f_\chi|$。以 $P'$ 表示新表的异行读数。对任意行向量 $v$ 令
$$
       a(v)=\left|\sum_jv_j\right|,\quad
       d(v)=\left(\sum_j|v_j|^2\right)^{1/2},\quad
       Z(v)=\sqrt{(a(v)^2-d(v)^2)_+}.
$$
虽然 $Z$ 在靠近零处不能直接用统一的 Lipschitz 常数，仍有
$$
  |Z(v')-|F(a)||\le
    |a(v)-|F(a)||+d(v)+
          \left|\sum_j(v_j'-v_j)\right|+d(v'-v).
 \tag{2}
$$
这是将 $Z(v')$ 与 $a(v')$ 比较再用三角不等式。取 $v_j=V_j(a)/M$，$v_j'=V_j'(a)/M$。最后两项的期望分别不超过 $e$，所以改表只需多付 $2e$。这个估计保留了原始表的二次平均 $B$。

还可要求 $(\theta,\delta)$ 属于事先规定的事件 $\mathcal E$，只要它的概率至少为 $1/2$。上面证明对非负误差项取条件期望，代价至多乘二。此时不再主张条件期望恰等于 $F$。

## 3　每行内还可以只抽个别零点

设每个 $f_\chi'$ 都分解为 $\sum_{\nu} b_{\chi,\nu} z_{\chi,\nu}$，其中 $b_{\chi,\nu}\ge0,\ |z_{\chi,\nu}|\le1$。允许零项，所有表均有限。令
$$
    m=\frac1g\sum_{\chi,\nu}b_{\chi,\nu},\qquad
    m_{\mathcal B}=\frac1{IM}\sum_{\chi\in\cup_j\mathcal B_j,\nu} b_{\chi,\nu}.
$$
选出整组行后，在组内按 $b_{\chi,\nu}$ 正比独立有放回抽 $K$ 个样本。对第 $s$ 个样本记行号为 $j_s$。形成向量
$$
        \widetilde v_j(a)=\frac{m_{\mathcal B}}K
           \sum_{s:j_s=j} z_{\chi_s,\nu_s}\overline{\chi_s(a)} .
$$
空表时全置零。给定行组后，$\mathbb E\widetilde v=v'$。因为每个样本只占一个坐标，
$$
  \mathbb E\!\left[\left|\sum_j(\widetilde v_j-v'_j)\right|^2
                  \ \middle|\ \mathcal B\right]\le m_{\mathcal B}^2/K,
 \qquad
  \mathbb E\big[d(\widetilde v-v')^2\mid\mathcal B\big]\le m_{\mathcal B}^2/K .
$$
未附条件时 $\mathbb E m_{\mathcal B}=m$。在 (2) 最后两项把改表和抽样误差分开，得下述结论。

**引理 2。** 带有上述条件选择时仍有
$$
    \mathbb E\left|Z(\widetilde v(a))-|F(a)|\right|\le
       2(1+\sqrt{C_N})\sqrt{B/M}+4e+4m/\sqrt K .
 \tag{3}
$$
$Z(\widetilde v)$ 只需计算 $j_s\ne j_t$ 的乘积。抽两次同一个特征的不同零点，即使零点不同也不参与这个读数。这里对零点总振幅只用一次平均，无须另估计每个特征的振幅平方。

## 4　同时选最坏端点和剩余类

若数据表依赖于有限参数 $y$，整套行组和抽样可以对所有 $a,y$ 共用，要求 $b_{\chi,\nu}$ 不随 $y$ 变，且 (3) 的右端有共同上界 $D_0$。令参数对 $(a,y)$ 的总数不超过 $J_0$。独立重复 $k\ge5$ 次，$k$ 是奇数，每个参数对取 $Z$ 的中位数 $\mathcal M(a,y)$。则
$$
       \mathbb E\max_{a,y}|\mathcal M(a,y)-|F(a,y)||\le
                         8 J_0^{2/k}D_0 .
 \tag{4}
$$
对每个参数对，单次误差大于 $t$ 的概率至多 $D_0/t$。至少一半重复失败才使中位数失败。独立性和并集界给最大误差的尾概率上界 $\min(1,J_0 2^k(D_0/t)^{k/2})$，积分即得 (4)。不同参数对之间从未要求独立。

对 $J_0\le X^2$，用 $O(\log X)$ 组就使额外因子有界。这里没有把同一组内的成对乘积看成独立观测。若再把组内乘积拆开用绝对值估计，就失掉了使用等差行号的主要好处。

## 5　平均平方的尺度

若只用有限群和二次平均，$M^{-1/2}$ 的量级一般不能删除。例如 $H=G$，$N>M$，取 $F$ 为某一个点的单位质量。把这个点相对 $a$ 的位置均匀变化。对每个生成元，在所有 $N$ 个相对位置上 $|D_M|^2$ 之和为 $N/M$。扣掉相对位置一，平均平方误差为 $(N/M-1)/(N-1)$，在 $N\ge2M$ 时至少为 $1/(2M)$。这个例子只针对引理 1 的未删项 $A$，没有给出实际 Dirichlet 零点的下界。
