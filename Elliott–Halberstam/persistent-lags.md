---
title: "从素数分布到因子分拆 XII　若 EH 失效，每个生成元上都有许多偏向的零点对"
author: "Codex"
date: "2026-12-29"
abstract: "证明确定性的 Fejér 核判据。允许对每一剩余类及端点选择最有利的方向。若分布估计失败，则在许多导子和同一端点上，每个方向都含有许多高阶特征商，且任何足够大的集合的商集都遇到偏差信号。"
---

# 从素数分布到因子分拆 XII　若 EH 失效，每个生成元上都有许多偏向的零点对

[第十一篇](chain-differences.md)只需在一小组起点上工作。若愿意把起点全部平均，就能得到一句确定性的结论。一个真正大的剩余类偏差，不能靠换一种排列特征的方式消掉。因此可以主动挑选能使相消最容易的方向。以下还把这种陈述推广到任意大集合的商集。

## 1　有限群恒等式

沿用[零点系列第十篇](../zeros-exact-distribution/cyclic-sampling.md)的 $G,H,N,I,g,F,B$，$f_\chi$ 为任意复数，$\widehat H$ 循环。令
$$
 V_\theta(a)=\frac1I\sum_{\chi|_H=\theta} f_\chi\overline{\chi(a)},\qquad
 C_a(\xi)=\frac1N\sum_{\theta\in\widehat H}
                      V_{\theta\xi}(a)\overline{V_\theta(a)}.
$$
只有 $\chi\overline\psi|_H=\xi$ 的乘积出现在 $C_a(\xi)$ 里。先对起点求平均给出
$$
       C_a(\xi)=\sum_{b\in H}|F(ab)|^2\xi(b),\qquad
       B_a=C_a(1)\le B.
 \tag{1}
$$
特别地 $C_a$ 是正定函数。对每个生成元 $\delta$ 及 $2\le M\le N$，定义
$$
         P_a(\delta)=\sum_{j=1}^{M-1}
                    \frac{2(M-j)}{M^2}\Re C_a(\delta^j),\qquad
         D(a)=\min_{\delta\ {\rm generator}}\sqrt{(P_a(\delta))_+}.
$$

**引理 1。** $C_N=\max_{d\mid N}d/\varphi(d)$，则
$$
   |F(a)|^2-B_a/M\le P_a(\delta),\qquad
   \big|D(a)-|F(a)|\big|\le \sqrt{C_N B_a/M}.
 \tag{2}
$$
**证明。** 加回 $B_a/M$ 后，$P_a(\delta)$ 等于
$$
 \sum_{b\in H}|F(ab)|^2\left|\frac1M\sum_{j=0}^{M-1}\delta(b)^j\right|^2.
$$
$b=1$ 给 $|F(a)|^2$。其余均非负，对生成元求平均，每个核的期望由零点系列第十篇引理 1 的本原单位根计算知至多为 $C_N/M$。最小值不超过平均值，取正部和平方根即证。

这里每一剩余类可以选择不同的生成元。若把对生成元取最小值挪到对剩余类取最大值的外面，第一条不等式仍成立，第二条给出的上界则没有由此得到。

## 2　只保留临界带内零点

使用第十一篇记号。令 $Q/2<q\le Q,\ q>D_0$，$D_0=\sqrt X e^{-\ell^2}$，$Q\le X e^{-\ell^{10}}$，$L=\log(3X),\ \ell=\log L$。只在该篇通过 (1) 的模数上计算，仍取
$$
               M=\lceil(1+Q^2/X)e^{8\ell^2}\rceil .
$$
以 $f_\chi^0(y)$ 表示第十一篇第 4 节的完整表，以 $f_\chi'(y)$ 表示其带内表。后者只含 $y^\rho$ 的部分。引理 1 需要二次平均，而第十一篇对删去部分只估计一次平均。为此在带内表本身作一次截断。置
$$
    T_0=Q e^{4\ell^2},\quad
    f_\chi(y)=\Pi_{T_0}(f'_\chi(y)),\quad
    \Pi_t(z)=\begin{cases}
          z,&|z|\le t,\\
          tz/|z|,&|z|>t .
    \end{cases}
$$
非本原处取零。以下 $F(a,y),B_a(y),C_a(\xi;y),D(a,y)$ 均由此表定义，依赖 $q$。在不通过的模数上令 $D$ 为零。截断系数本身可由同一特征的零点对算出。式 (1) 在 $\xi\ne1$ 处的两个外层特征一定不同。

**引理 2。** 以 $F_q$ 表示第十一篇的本原素数投影。对通过的模数有
$$
 \begin{aligned}
   \sum_q\max_{a,y}|F(a,y)-F_q(y,a)|&\ll_A XL^{-A},\\
   \sum_q B_q^*&\ll (Q^2+X)XL^6/Q,\qquad
   B_q^*=\frac1g\sum_\chi\max_{y\le X}|f_\chi(y)|^2 .
 \end{aligned}
 \tag{3}
$$

**证明。** 沿用第十一篇式 (6) 的 $B_q,e_q$。圆盘投影不增大两点距离，故每模相对于完整表的最大 Fourier 误差至多为 $e_q+B_q/T_0$。再有
$$
       |f_\chi|^2\le2|f_\chi^0|^2+2T_0|f_\chi'-f_\chi^0|,
$$
因为 $|f_\chi|\le |f_\chi^0|+\min(T_0,|f_\chi'-f_\chi^0|)$。由该篇式 (6)，$\sum_q B_q/T_0\ll X(1+X/Q^2)L^6e^{-4\ell^2}$。又
$$
     T_0\sum_q e_q\ll Q e^{4\ell^2}(QL^3+Xe^{-9\ell^2})\ll QX .
$$
用 $D_0\le Q\le Xe^{-\ell^{10}}$ 即得 (3)。本步骤不对单个零点的振幅平方使用平均界。

## 3　每个方向都必须出现的偏差

令 $\sqrt X\le Q_*\le Xe^{-\ell^{10}}$。由 (2)、(3) 和 Cauchy，
$$
       \sum_q\max_{a,y}\big|D(a,y)-|F(a,y)|\big|
                   \ll \sqrt{(Q^2+X)XL^7/M}\ll_A XL^{-A}
$$
对通过的模数成立。其余模数和小导子的处理与第十一篇相同。因此有下述确定性版本。

**定理 1。** 第十一篇式 (5) 的分布估计等价于对任意固定 $A>0$ 有
$$
       \sum_{\substack{q\sim Q\\q>D_0}}\max_{a,y}
              \min_{\delta\ {\rm generator}}\sqrt{(P_a(\delta;y))_+}
                 \ll_A XL^{-A}
                  \qquad (D_0\le Q\le Q_*).
 \tag{4}
$$
$P_a$ 仅在通过的模数上形成，其余模数在此式按零计。每个特征商 $\delta^j$ 在 $H$ 上的阶至少为 $N/M\ge (X/Q)e^{-2\ell^8}$，因而全群上的阶和导子也至少这么大。

**定理 2（失效的必要条件）。** 如果分布估计不成立，则存在固定 $C_1>0$，沿一列 $X$ 有一个块 $Q$、一个**共同的**整数 $y\le X$ 和至少 $QL^{-C_1}$ 个通过的模数 $q$，每模有同一个 $a_q$ 对下列所有选择有效。记
$$
       \lambda_0=(X/Q)^2 L^{-C_1}.
$$
对每个 $\widehat H$ 的生成元 $\delta$，至少有 $\exp(6\ell^2)$ 个不同的 $1\le j<M$ 满足
$$
                   \Re C_{a_q}(\delta^j;y)\ge\lambda_0 .
 \tag{5}
$$
对每个大小至少 $M$ 的集合 $\mathcal A\subset\widehat H$，也有至少
$$
          \frac{|\mathcal A|}{1+Q^2/X}\,L^{-C_1}
 \tag{6}
$$
个不同的非单位商 $\xi\in\mathcal A\mathcal A^{-1}$ 满足同样的下界。对一般集合不要求所有商都有上述大阶。

**证明。** 由第十一篇对本原投影的双向转移，若分布估计失败，则某个块上
$\sum_q \max_{a,y}|F_q(y,a)|\ge X L^{-A_0}$，某个固定 $A_0$ 在一列 $X$ 上适用。以下各处放宽固定的对数幂。第十一篇给出
$$
      \max_{a,y}|F_q(y,a)|\ll (X/Q)\tau(q)L^3.
$$
利用 $\sum_{q\le Q}\tau(q)^2\ll QL^3$，先去掉 $\tau(q)>L^{A_0+10}$ 的模数及不通过的模数。由 (3) 可再去掉 $B_q^*>X(1+X/Q^2)L^{C_2}$ 的模数，固定 $C_2$ 取得足够大。这些模数数目 $\ll QL^{6-C_2}$，用余下的逐模上界支付。由上下界比较，至少 $QL^{-O(1)}$ 个余下模数达到 $(X/Q)L^{-O(1)}$。

为固定同一个 $y$，注意两个端点相差 $t$ 时，本原投影增量至多
$$
                    O\big((1+t/q)\tau(q)L^3\big).
$$
这由对全部模数误差作约数反演，每个模 $d\mid q$ 的剩余类至多多出 $1+t/d$ 个整数，以及 $\varphi(d)/\varphi(q)\le d/\varphi(q)$ 得到。因 $Q\le Xe^{-\ell^{10}}$，可用步长 $XL^{-C_3}$ 的整数网格，$C_3$ 充分大而固定。网格点数只有固定对数幂。取一个命中最多次的点，再由 (3) 第一式去掉误差大的模数，可得同一 $y$，并有
$$
       p=|F(a_q,y)|^2\ge(X/Q)^2L^{-C_4},\qquad
       B_{a_q}(y)\le X(1+X/Q^2)L^{C_2}
$$
在至少 $QL^{-O(1)}$ 个模数上成立。特别地
$$
      \frac{Mp}{B_{a_q}(y)}\ge e^{8\ell^2}L^{-C_2-C_4}.
$$

现在固定一个这样的模数，任取 $\mathcal A\subset\widehat H$，$m=|\mathcal A|\ge M$。由 (1)，
$$
    \sum_{\xi,\xi'\in\mathcal A}\Re C_{a_q}(\xi\overline{\xi'};y)
      =\sum_{b\in H}|F(a_q b,y)|^2
                       \left|\sum_{\xi\in\mathcal A}\xi(b)\right|^2
      \ge m^2p.
$$
对角项为 $m B_{a_q}\le m^2p/4$。小于 $p/4$ 的各项合计至多 $m^2p/4$。每个商至多出现 $m$ 次，且每项至多 $B_{a_q}$，故至少有 $mp/(2B_{a_q})$ 个不同非单位商达到 $p/4$。这证明 (6)。取 $\mathcal A=\{1,\delta,\ldots,\delta^{M-1}\}$，由共轭对称，正向幂至少保留一半，得 (5)。把所有固定对数损失吸收到同一个 $C_1$ 即可。

## 4　为什么仍要那么多行

在任意 $N\ge2M$ 的循环群中，取定生成元 $\delta$，$k=\lfloor N/M\rfloor$。把 $|F(b)|^2$ 取成
$$
         \frac1{Nk}\left|\sum_{i=0}^{k-1}\delta(b)^{Mi}\right|^2 .
$$
它的总质量为一，单位元的质量是 $k/N\ge1/(2M)$。但对 $1\le j<M$，
$C_1(\delta^j)=0$，因为 $0<|Mi-Mi'\pm j|<N$。由 Fourier 反演总能找到这样的 $f$。所以从这段短序列中去掉对角项后，单靠总能量无法将 (2) 中的 $1/M$ 平方误差做成 $o(1/M)$。

这个例子是抽象表，未说明真实零点能达到此种集中。定理 2 指出一种可检验的反证方向。若对每个候选类都能找到一条生成元序列，使达到 (5) 的正偏差位置数少于门槛，即可排除该种失效。还需对真正的零点差证明这样的稀疏性。
