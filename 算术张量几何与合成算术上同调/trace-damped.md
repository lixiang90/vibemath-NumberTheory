---
title: "素数图的条件配对 XLV　总变差有界的移位素数余弦核"
author: "Codex"
date: "2026-12-30"
abstract: "在 Green 的递归阻尼中逐层补入同模数的零相位项，平滑两处 Ramanujan 截断。所得实系数支撑在移位素数上，归一化后总变差有绝对上界，同时保留余弦和的幂次下界。"
---

# 素数图的条件配对 XLV　总变差有界的移位素数余弦核

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

本篇把 [Green 的移位素数余弦核](https://arxiv.org/pdf/2206.08001)（下称 G）改成可以按绝对值抽样的核。原定理给出有符号的权和频谱下界。仅有这两个性质，并不直接给出抽样代价。

**定理 1。** 存在绝对常数 $C,c>0$，对每个充分大的 $N$，有支撑在 $1\le d\le N,\ d+1$ 为素数上的实数 $a_d$，使
$$
 \boxed{\displaystyle
   \sum_d a_d=1,\qquad \sum_d|a_d|\le C,\qquad
       \inf_{\theta\in\mathbb R/\mathbb Z}
                 \sum_d a_d\cos(2\pi d\theta)\ge-N^{-c}.}          \tag{1}
$$
这里不声称 $a_d$ 非负。新加的要求是总变差有与 $N$ 无关的界。以下给出改动和与原证明的逐项衔接，使用[第四十三篇的公共参数](trace-positive-test.md)及[第四十四篇的平滑乘积](trace-smooth-sieve.md)。

## 1　每个振荡项同时提供一个零相位项

若两个周期函数满足 $|\widehat F(\xi)|\le\widehat G(\xi)$ 对每个有理频率成立，写 $F\prec G$，这里用归一化 Fourier 系数。记
$$
 \Phi_{r,b}(n)=r^{5/6}\mathbf1_{r\mid n}e(bn/r^3),\qquad
                               e(t)=e^{2\pi it}.
$$
每个 $\Phi_{r,b}$ 都有非负 Fourier 系数。用 [G 定义 11.1](https://arxiv.org/pdf/2206.08001#page=59) 的有限凸包，允许下标 $b=0$。若一个凸组合 $F=\sum\alpha_{r,b}\Phi_{r,b}$ 已给定，记
$$
          F^\circ=\sum\alpha_{r,b}\Phi_{r,0}.
$$
这依赖具体表示。以下每一步都保留表示。

重复 [G 命题 13.1](https://arxiv.org/pdf/2206.08001#page=76) 的递归，从空字取 $F_{\varnothing}=1$。在通常情形用所有 $j$，例外情形略去 $j=1$。给定 $F_v$，先由 G 命题 11.2 取 $\widetilde F$，满足
$$
    \chi_j(n+1)\mathbf1_{(n-1,q_j)=1}F_v\prec M\widetilde F.
$$
再取
$$
               F_{vj}=(\widetilde F+\widetilde F^\circ)/2 .
$$
所用的每个 $r$ 仍被 $q_j$ 的所有素因子整除，故 G 式 (13.5) 到 (13.6) 的步骤给出
$$
             V_j F_v\prec 2M V_0 F_{vj}.                           \tag{2}
$$
这里 $V_0(n)=\widetilde\Lambda_T(n+1)\widetilde\Lambda_T(n-1)
\widetilde H_T(n)$，波浪线表示对 $p\le T$ 的完整局部乘积。$V_j$ 把第一项换为 G 式 (13.1) 的 $\varphi_j(n+1)$。具体地，在 $p\mid q_j$ 上用新项支撑于 $p\mid n$，两端局部素数权都取 $p/(p-1)$。在其余素数上乘以 G 引理 8.7 的 Fourier 非负局部乘积。新增的零相位项使常数从 $M$ 变为 $2M$。

记 $h_j=N^{-\sigma_j/16}$，$b=\sum_j' h_j\le1/(2M)$，撇号取所用下标。在空字和全部有限字上取
$$
       D_0=(1-b)\sum_v\left(\prod_{j\ \text{在 }v\text{ 中出现}}h_j\right)F_v,
$$
按字母出现次数相乘。若原凸包表示总系数小于一，可在每次产生 $\widetilde F$ 时把余量加到该子类的一个零相位项上。于是各层权和正好为 $(1-b)b^{|v|}$。有限凸包闭，故可合并为有限表示。由 $2Mh_j\le1$ 和 (2)，固定 $j$ 有
$$
           h_j^2 V_j D_0\prec V_0D_0.
$$
事实上在右侧只需用尾字母为 $j$ 的那一部分。对共轭特征也有同样的式子。令 $D=\Re D_0$，通过共轭配对仍满足 G 式 (13.4)。选对称系数表示
$$
        D=\sum_{r,b}\alpha_{r,b}\Phi_{r,b},\qquad
        A_r=\sum_b\alpha_{r,b},\qquad
        \alpha_{r,0}\ge A_r/2,\qquad\alpha_{1,0}\ge3/4.             \tag{3}
$$
此处正是需要先在每一步加零相位项的原因。只在最后把 $D$ 换成 $(D+D^\circ)/2$，没有直接依据保持 (2) 的递归支配。

## 2　截断与频率误差

取 $E(n)=\mathbf1_{q_*\mid n}$，$D_Y$ 表示 (3) 限制在 $r\le Y$ 的部分，本篇以 $R_0=T^{c_2}$ 作此截断。取
$$
      \Psi(n)=\lambda(n+1) A(n-1)B(n)D_{R_0}(n)E(n)w(n),
                            \qquad 1\le n\le N,                     \tag{4}
$$
其中 $A,B$ 如[平滑筛式 (1)](trace-smooth-sieve.md)。写
$$
      \beta_j(\xi)=\widehat{V_j D E}(\xi),\qquad
                      \mathcal R=N^{1+o(1)}T^{-c_2/6}.
$$
我们需要的两个结论是
$$
 \begin{aligned}
    \sum_n\Psi(n)\cos(2\pi n\theta)&\ge-O(\mathcal R)
                                           &&(\text{全部 }\theta),\\
    \sum_n\Psi(n)&\ge c_0 S G_*\beta_0(0)-O(\mathcal R).
 \end{aligned}                                                       \tag{5}
$$

以下说明为何 G 的分析仍给出 (5)。$A,B$ 各是 G 的硬截断 $\Lambda_{Q_2},H_{Q_3}$ 在 $T^{c_1/2}\le Q_i\le T^{c_1}$ 上的概率平均，积分密度在指数变量上为 $-f'$。可先固定两个截断。

[G 引理 15.2](https://arxiv.org/pdf/2206.08001#page=83) 的 Fourier 一范数代价至多 $T^{2c_1+c_2+o(1)}$，故用其 $\Lambda^\sharp$ 代替 $\lambda$ 的误差仍至多 $O(NT^{-1/20})$。对平移 $n+1$ 在纯指数和中换元，首尾各一项用 G 推论 6.4 及零点数 $O(T)$ 界住。

对 G 引理 15.4 的截断系数，分母上界 $T^3$ 与一范数上界 $T^2$ 只用两个截断的上限。对完成误差用 [G 命题 14.2](https://arxiv.org/pdf/2206.08001#page=80)，得到
$$
       N^{o(1)}\left(T^{-c_2/6}+T^{5c_2/6-c_1/8}\right)
                         \ll N^{o(1)}T^{-c_2/6}.
$$
命题所用截断估计对任意相位下标成立，因 $\Phi_{r,b}$ 的频率分母至多 $r^3$，系数非负且总和为 $r^{5/6}$，绝对值与 $b$ 无关。已完成的系数不随 $Q_2,Q_3$ 变动。

由 (3) 及 (2) 的求和结果，$\beta_0$ 非负、对称、有 $N^{o(1)}$ 上界，所用下标有 $|\beta_j|\le N^{\sigma_j/8}\beta_0$，例外时另有 $\beta_1=\beta_0$。这是 G 引理 15.4 中与阻尼有关的全部支配条件。这里 $\beta_0$ 的上界直接用 G 引理 14.3。

为核对 (5) 中 $G_*$ 的位置，写 $\xi$ 为分母至多 $T^3$ 且最接近 $-\theta$ 的有理数，$\eta=\theta+\xi$。记
$$
       W_\rho(\eta)=\sum_{n\le N} n^{\rho-1}w(n)e(\eta n),
                         \qquad C(\eta)=\Re W_1(\eta).
$$
[G 式 (15.15) 至 (15.20)](https://arxiv.org/pdf/2206.08001#page=88) 给余弦和
$$
    \beta_0(\xi) C(\eta)
       -\tfrac12\sum_\pm\sum_{j\ge1}
           \beta_j(\pm\xi) W_{\rho_j}(\pm\eta)+O(\mathcal R).
$$
这里保留了取实部的因子 $1/2$。不同有理数间距至少 $T^{-6}$，其余频率可用 G 命题 12.1(3) 略去。完成误差求和用同一命题 (4) 以及 $\sum_j N^{-\sigma_j/4}\ll1$。上述估计对两个硬截断一致，故可以取平均。

用 [G 命题 12.1(4),(5)](https://arxiv.org/pdf/2206.08001#page=66)，所得下界为 $\beta_0(\xi)C(\eta)$ 乘以下系数，再减 $O(\mathcal R)$。通常情形系数为 $1-11\sum_j N^{-\sigma_j/8}\ge1/2$。例外情形系数为
$$
       1-N^{-\sigma_1/4}-11\sum_{j\ge2}N^{-\sigma_j/8}
                       \ge G_*(1-11/(2M))\ge G_*/2 .
$$
两系数均至多一。因 $C(\eta)\ge-O(N^{1-1/12})$ 且 $C(0)=S$，这就给出 (5)。此处所有额外的 $O(N^{1-1/12})$ 误差即使乘以 $N^{o(1)}T N^{1/384}$ 仍在 $\mathcal R$ 内。

## 3　逐项比较总质量和总变差

对 $r\le R_0$ 记 $m_r=[q_*,r]$。定义
$$
                  K=\sum_{r\le R_0} A_r r^{5/6} W(m_r).
$$
由 $|D_{R_0}|\le\sum_{r\le R_0} A_r\Phi_{r,0}$ 以及[第四十四篇定理 1](trace-smooth-sieve.md)，
$$
         \sum_n|\Psi(n)|\ll S G_* K + NT^{-1/3}R_0^{5/6}.            \tag{6}
$$

另一方面，$V_0$、$E$、每个 $\Phi_{r,b}$ 的 Fourier 系数非负。因此在 $\beta_0(0)$ 中可只保留 (3) 的零相位项，
$$
     \beta_0(0)\ge\frac12\sum_{r\le R_0} A_r r^{5/6}
                       \operatorname{Av}_n V_0(n)\mathbf1_{m_r\mid n}.
$$
由 G 引理 8.7，$V_0$ 本身的均值在两个正绝对常数之间。在奇素数 $p\mid m$ 处，强制 $p^a\Vert m$ 对应的整除条件 $p^a\mid n$，与不作条件时的均值之比是
$$
                   \frac{4}{p^a(1+1/p)}.
$$
二处为 $2/2^a$。这些比值的乘积与 $W(m)$ 的比值有正的绝对上下界，因为奇素数处两项之比为 $1-p^{-2}$。故 $\beta_0(0)\gg K$。同时由 $r=1$ 一项或 G 引理 15.4(8)，$\beta_0(0)\gg q_*^{-1}$。

因此 $S G_*\beta_0(0)\gg (N/L)T^{-2c_3}$。因 $2c_3<c_2/6$ 且 $T\ge N^{c_*}$，(5)、(6) 的误差都小一个固定幂。用 $\sum_n\Psi(n)$ 归一化 (4)，即得 (1)。证明不需要 Siegel 的无效下界。

[下一篇](trace-shifted-primes.md)将总变差界转成一张适用于所有集合的差表。该表允许用普通无权边，构造过程中记录符号的作用仅在于控制余弦和。

## 4　镜像和单点质量

**推论 2。** 定理 1 也适用于 $d-1$ 为素数的支撑。在两个方向都可要求
$$
                  |a_d|\le N^{-2/5},\qquad d>N^{1/4},               \tag{7}
$$
这里第二个条件只限制支撑。幂次 $c$ 可相应缩小。

说明镜像时的符号。用 $\lambda(n-1)A(n+1)B(n)D_{R_0}(-n)E(n)w(n)$，$n\le2$ 取零。第四十三篇把 $n+1$ 改为 $n-1$，公周期平均也相应反射。例外特征在该类上恒为 $\chi_1(-1)$。若它等于负一，则把 $G_*$ 改成一，因极点与该零点之和至多 $O(x)$。第四十四篇的条件 $p\mid n-1$ 改为 $p\mid n+1$，正因子前缀改用 $n(n+1)$，仅放大常数。

在 (5) 中，完成系数从 $\beta_j(\xi)$ 变成 $\chi_j(-1)\beta_j(-\xi)$，这是 G 式 (6.5) 和 (6.6) 的直接结果。在截断替换及 $(n-1)^{\rho-1}$ 改为 $n^{\rho-1}$ 时，$n\ge3$ 用同样的 $O(T/n)$，头两项用 $O(N^{1/2}T^{4})$ 即可。唯一需要另证的是 $\chi_1(-1)=-1$ 时，余弦主项**加上**了 $\Re W_{1-\sigma_1}(\eta)$。该项在零频非负，在所有频率均 $\ge-O(\sqrt N)$。确实，$w(n)n^{-\sigma_1}$ 在正半轴递减且凸。延伸到零使零处取第一项的两倍，再偶延拓，按二阶差分展开为非负的三角形序列之和。各三角形序列有非负 Fourier 变换，扣去零处并去掉 $n>N$ 的指数小尾即得所需界。因此同样得到 (5)，这时零频主项下界使用新的 $G_*=1$。

最后，$|A|,|B|\le T^{c_1+o(1)}$ 由 Fourier 一范数给出，$|D_{R_0}|\le T^{5c_2/6}$，$w(n)\le\sqrt N$。归一化分母 $\gg (N/L)T^{-2c_3}$，故每个系数均 $\ll N^{-0.49}$。删去 $d\le N^{1/4}$ 的全部系数并重新归一化，误差有幂次节省，得到 (7)。
