---
title: "加法图上的算术交数 IV　同一个相位同时适用于平移、反射和剩余类"
author: "Codex"
date: "2026-12-30"
abstract: "把一次带有理相位的同余运算同一次大模数运算比较。对乘子误差先取相位绝对平均，再分别估计频率上确界和二范数。由此在四分之三次幂的模数上，对给定数列同时保留所有平移、反射、区间和逐模最坏剩余类，所得误差有显式幂次。"
---

# 加法图上的算术交数 IV　同一个相位同时适用于平移、反射和剩余类

[第三篇](graph-paths.md)给出适用于一切输入的串联恒等式。若已经知道要研究哪几列数，例如素数权和 von Mangoldt 权，可以只做一次相交。相位从一组明确的有理数中抽取。好相位可以同时适用于每个偶数、每个端点和每个剩余类。关键困难是最后一项的最大值在模数求和里面。

## 1　单步结论

令 $X\ge3$ 为整数，$L=\log(3X)$。沿用[第二篇](graph-spectrum.md)的光滑权 $W$ 和零对角核
$$
  T_Q(n)=-\frac{\mathbf1_{n\ne0}}Q\sum_{q\mid n} W(q/Q),
                 \qquad T_Q(0)=0 .
$$
本篇只用 $|n|\le X$，第三篇的裁剪在这里恒为一。取
$$
  K=X/Q,\qquad 3\le R\le K\le Q .
$$
在 $[R,2R]$ 中等概率取素数 $r$，再等概率取 $1\le c<r$。定义
$$
       Z_{r,c}(n)=e(-cn/r)T_Q(n)-T_{rQ}(n).
 \tag{1}
$$
对支撑在 $[1,X]$ 的给定数列 $f,g$，令 $f_J=\mathbf1_J f$，$I,J$ 取 $[1,X]$ 内所有整数子区间。对任意核 $Z$ 记
$$
 \begin{aligned}
 \mathcal B(Z)&=\sup_{\sigma=\pm1,\ h\in\mathbb Z,\ I,J}
    \left|\sum_{n\in I}(Z*f_J)(n)\overline{g(h+\sigma n)}\right|,\\
 \mathcal D_M(Z)&=\sum_{d\le M}\ \max_{a\bmod d}\ \sup_{I,J}
    \left|\sum_{\substack{n\in I\\n\equiv a\bmod d}}(Z*f_J)(n)\right|.
 \end{aligned}
 \tag{2}
$$
第二行允许**全部**剩余类，包括不可逆类。

**定理 1。** 固定 $B>0$，取 $Q=X^{3/4},\ R=X^{1/4}/L^B$。若 $\|f\|_2,\|g\|_2\le\sqrt X L$，则
$$
 \begin{aligned}
 \mathbb E\,\mathcal B(Z_{r,c})&\ll_B X^{3/4} L^{B+5},\\
 \mathbb E\,\sup_{1\le M\le X}
 \frac{\mathcal D_M(Z_{r,c})}{M+X^{3/4}}
              &\ll_B L^{2B+7}.
 \end{aligned}
 \tag{3}
$$
因此除至多 $O_B(1/L)$ 比例的选择外，两行去掉期望并在右边多乘 $L$ 后同时成立。固定有限多组输入可以共用一次选择。对余弦核也成立，理由是 $c$ 和 $r-c$ 同分布。

特别地，如果 $M\le X\exp(-(\log L)^2)$，两类比较的误差都小于 $X$ 乘任意固定负对数幂。这个结论没有对原数列假设任何素数分布性质。它估计的是**两个交数之差**，没有估计其中的水平相等项。

## 2　相位平均后误差在哪里

用第二篇式 (7) 的乘子 $P_{Q,K}$。为防混淆，把其中的 $B(y)$ 记为 $B_0(y)$。令
$$
 \begin{aligned}
 z_{r,c}(\theta)&=P_{Q,K}(\theta-c/r)-P_{rQ,K/r}(\theta),\\
 H(\theta)&=\mathbb E_{r,c}|z_{r,c}(\theta)|,\\
 V(\theta)&=\sum_{s\le K}\sum_{\substack{a\in\mathbb Z\\(a,s)=1}}
                          (1+Q|s\theta-a|)^{-4}.
 \end{aligned}
$$
对 $|n|\le X$，$z_{r,c}$ 的第 $n$ 个 Fourier 系数恰是 (1)。特别要注意 $H$ 在取期望之前已取绝对值。

**引理 1。** 一致地有
$$
 \begin{aligned}
 H(\theta)&\ll L\big(R^{-2}+K/Q+V(\theta)/R\big),\\
 \delta_\infty:=\|H\|_\infty&\ll L(R^{-1}+K/Q),\\
 \delta_2:=\|H\|_{L^2[0,1]}&\ll L(R^{-2}+K/Q).
 \end{aligned}
 \tag{4}
$$

**证明。** 先固定 $r,c$。左侧乘子中把某个约分中心移回，写
$$
         \frac as=\frac{a'}b+\frac cr,\qquad 1\le b\le K.
$$
若 $r\mid b$ 但 $r\nmid s$，则 $b=sr$。这样的项与右侧乘子中 $s\le K/r,\ r\nmid s$ 的项一一抵消，自变量恰为 $rQ(s\theta-a)$。余下只有两类。

第一类包括 $r\mid b,\ r\mid s$ 的左侧项和 $r\mid s$ 的右侧项。前者有 $s\mid b$，后者有 $s\le K/r$，均可用 $C(1+Q|s\theta-a|)^{-4}$ 控制。固定 $a/s$ 和 $r,c$ 时每侧至多一项。$s$ 在此素数区间内的因子至多 $\log K/\log R$ 个。用 $[R,2R]$ 内素数个数 $\gg R/\log R$，期望贡献 $\ll LV(\theta)/R$。

第二类是 $r\nmid b$。这时 $s=br\le2KR$。固定 $a/s$ 和 $r$ 后，约分前的等式 $a=ra'+bc$ 唯一确定 $c\bmod r$。所以对每个 $a/s$，可能的选择总概率 $\ll L/R^2$。按 $B_0$ 的快衰减，这部分至多
$$
     \frac{CL}{R^2}
     \sum_{s\le 2KR}\sum_{(a,s)=1}
               (1+Q|s\theta-a|/(2R))^{-4}
             \ll L(R^{-2}+K/Q).
$$
最后用了第二篇面积估计，半径 $t$ 内的项数至多 $1+16tKR^2/Q$，分段相加即可。相同估计给 $\|V\|_\infty\ll1$。对每个 $s$ 按完整周期积分，$\int_0^1 V\ll\sum_{s\le K}\varphi(s)/(sQ)\ll K/Q$。故 $\|V\|_2\ll\sqrt{K/Q}$。用 $2\sqrt{K/Q}/R\le R^{-2}+K/Q$ 得 (4)。证毕。

这里把 $r\mid s$ 单独留下十分重要。把第一类也当成均匀分布会给出一个不成立的逐点上界。反过来，如果通篇只用第一类的最坏值，逐模最大值的求和会有多余的损失。

## 3　所有平移和反射共用的上界

记 $F(\theta)=\max_J|S_{f_J}(\theta)|$，$S_u(\theta)=\sum_n u(n)e(n\theta)$，对 $g$ 也这样定义 $G$。有初等极大不等式
$$
                 \|F\|_2\ll L\|f\|_2,\qquad
                 \|G\|_2\ll L\|g\|_2 .
 \tag{5}
$$
把区间补零到二的幂，每个子区间可拆成每层至多两个二进区间。用 Cauchy，再将平方和放大到所有层的全部区间，逐层 Parseval 即得。

改变 $h$ 只会引入模一的指数因子，反射则把频率换成负频率。由有限段 Fourier 公式，
$$
 \mathbb E\,\mathcal B(Z_{r,c})
 \le\int_0^1 H(\theta)F(\theta)(G(\theta)+G(-\theta))\,d\theta
 \ll \delta_\infty L^2\|f\|_2\|g\|_2 .
 \tag{6}
$$
所以在 $h$ 上取最大值没有再付一个目标总数。

## 4　如何保留逐模最大值

对所有 $a,I$，几何级数给
$$
  \left|\sum_{\substack{n\in I\\n\equiv a\bmod d}}e(n\theta)\right|
       \le\min(2X/d,\ 1/\|d\theta\|_{\mathbb R/\mathbb Z})\qquad(d\le X).
$$
以 $1/0=+\infty$ 约定。将右边在 $d\le M$ 求和记为 $G_M^*(\theta)$。存在实三角多项式 $E_M$，使
$$
        G_M^*(\theta)\le CML+|E_M(\theta)|,\qquad
        \|E_M\|_2\ll\sqrt X L^{5/2}.
 \tag{7}
$$

为证此式，使用 Fejér 核
$\mathcal F_k(t)=k^{-1}|\sum_{j=0}^{k-1}e(jt)|^2$。对 $N\ge1$，
$$
  \min(N,1/\|t\|_{\mathbb R/\mathbb Z})
       \ll\sum_{\substack{k=2^i\le N\\i\ge0}}\mathcal F_k(t).
$$
取 $k$ 为不大于左边一半的最大二幂即可，左边小于二时取 $k=1$。对 $N=2X/d$ 相加，常数系数至多 $CML$。非零频率 $n$ 满足 $|n|\le2X$，且每个贡献源必须有 $d\mid n$，故系数至多 $CL\tau(|n|)$。由 $\sum_{n\le2X}\tau(n)^2\ll XL^3$ 得 (7)。这个约数界也可用 $\tau(n)^2\le\tau_4(n)$ 及四重调和求和直接得到。

逐点取最大值，先用 (7) 再用 (4)、(5)，得到一般参数下的估计
$$
 \begin{aligned}
 \mathbb E\,\mathcal D_M(Z_{r,c})
  &\le\int_0^1 H(\theta) F(\theta) G_M^*(\theta)\,d\theta\\
  &\ll L\|f\|_2\left(ML\delta_2+\sqrt X L^{5/2}\delta_\infty\right).
 \end{aligned}
 \tag{8}
$$
其中常数项只用 $\delta_2$，这是保留大模数范围的关键。定理参数下 $\delta_2\ll X^{-1/2}L^{2B+1}$，$\delta_\infty\ll X^{-1/4}L^{B+1}$。代入 (6)、(8)，对 $M$ 在二幂端点并上 $X$ 求和，利用 $\mathcal D_M$ 单调，损失至多 $O(L)$，得到 (3)。最后应用 Markov 不等式。证毕。

## 5　可以怎样使用这个结论

给定 $f$，定义含水平项的单边运算
$$
        f(n)-\sum_m e(-c(n-m)/r)T_Q(n-m)f(m).
$$
将 $Z$ 应用于 (2) 的两类测试，就能把这一步换为 $f-T_{rQ}*f$，承受的总误差由 (3) 给出。对 $f=\mathbf1_{[1,X]}\lambda$ 或 $\mathbf1_{[1,X]}\Lambda$，更大模数的非零位移步可以沿小步数等差数列直接计算。计算见[素数应用](../Goldbach_TwinPrimes/graph-pairs.md)及[逐模应用](../Elliott–Halberstam/graph-pins.md)。

这里的量词是先给数列，再从明列的相位表中选择。可以在给定精度下用绝大多数相位，也可以对相位取平均绝对值。若要在给出输入前就固定全部参数并保证对任何序列都精确到任意负幂，应使用[三步公式](graph-paths.md)。两种结论承担的任务不同。[复算](graph-checks.md)另检查有公因子的分支。
