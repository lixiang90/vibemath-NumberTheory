---
title: "素数图与 EH III　典型终点可以检验任意稀疏起点"
author: "Codex"
date: "2026-12-30"
abstract: "在大于八分之五次幂并留有余量的模数段中，证明典型终点列的短平移误差可以对任意事后给定的非负稀疏权估计。逐个标号的例外数至多是单列平均间距乘一个任意小的对数幂和精度平方倒数。连续整数标号与素数标号分别给出逐点恢复式。"
---

# 素数图与 EH III　典型终点可以检验任意稀疏起点

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

若只能对两条都很正常的列计算配对数，就难以研究最坏类。以下只在**终点**上作删除。起点的选择可以由已经看到的整条终点列决定，甚至可以专取与它关联最强的一批位置。

## 1　参数和三个估计

固定 $0<\eta<3/16$，$X^{5/8+\eta}\le Q\le X^{1-\eta}$，$Q\le q<2Q$，记
$$
  L=\log X,\qquad N=X/q,\qquad
                  \delta_q=q/\varphi(q),\qquad B=L/\delta_q.
$$
沿用[理论 XVIII](../算术张量几何与合成算术上同调/trace-random-residues.md)的 $z_t(n)=\lambda(n+qt)/\delta_q,\ c_t(n)=c_{z,t}(n)$，筛限 $z=L^F$。这一篇及随后用到本篇的结果都引入了[定量短区间 Gowers 估计](https://arxiv.org/pdf/2610.03707v2#page=2)。

**定理 1。** 任取固定 $A,K>1$ 和 $0<\rho<1$，可取充分大的固定 $F>K+2$。每段除 $O(Q L^{-A})$ 个模数，每个保留模数除 $O(q L^{-A})$ 个类，在每一条留下的单位列
$$
                    \mathcal I_b=\{n\in[1,X]:n\equiv b\bmod q\}
$$
上同时有以下结论。常数允许依赖所有固定参数。

**第一条，逐个标号。** 任取 $0\le f(n)\le1$，支撑于 $\mathcal I_b$，$M=\sum f(n)\ge N L^{-K}$，以及 $L^{-K}\le\Delta\le1$。则
$$
 \boxed{\displaystyle
   \#\left\{|t|\le L^K:
         \left|\sum_n f(n)(z_t(n)-c_t(n))\right|>\Delta M\right\}
                 \ll B\, L^\rho\Delta^{-2}.}                     \tag{1}
$$
同一个例外类表适用于全部这样的 $f$。实际坏标号可以依赖于 $f$。

**第二条，连续标号。** 对任意 $H$ 个连续整数构成的 $\mathcal T\subset[-L^K,L^K]$，$H\ge B$，除 $O(NL^{-A})$ 个 $n\in\mathcal I_b$ 外，
$$
                \left|\frac1H\sum_{t\in\mathcal T}z_t(n)-1\right|
                         \ll L^\rho\sqrt{B/H}.                       \tag{2}
$$

**第三条，素数标号。** 设 $q$ 偶，$B\log L\le H\le L^K$，$\tau=\pm1$，$P$ 跑过 $[H/2,H]$ 的 $s_H$ 个素数。设
$$
        D_q(n,H)=\max\left(\frac14,\frac1{s_H}\sum_P
                    \prod_{\substack{p\le H\\p\nmid q}}
                    \frac{\mathbf1_{p\nmid n+\tau qP}}{1-1/p}\right).
 \tag{3}
$$
省略了 $D_q$ 对方向的依赖。则除 $O(N L^{-A})$ 个 $n\in\mathcal I_b$ 外，
$$
        \left|\frac{\sum_P z_{\tau P}(n)}{s_H D_q(n,H)}-1\right|
                         \ll L^\rho\sqrt{B/H}.                     \tag{4}
$$
式 (2)、(4) 的位置例外允许随标号范围改变。甚至可以先提高精度，删去对数幂个整数端点选择的全部例外。若只求相对误差趋零，可以把 $H$ 取成 $L^{1+\epsilon}$，并令 $\rho<\epsilon/2$。若希望误差不超过 $O(L^{-J})$，可取 $H=\lceil L^{2J+1+\epsilon}\rceil$，且预先令 $K$ 足够大。

## 2　高次矩的使用方式

在[理论 XVIII 式 (4)](../算术张量几何与合成算术上同调/trace-random-residues.md)先固定足够大的整数 $m$。区间 $n<X^{9/10}$ 的部分可直接略去，因它只有 $O(NX^{-1/10}+1)$ 个位置，损失任何固定对数幂均可吸收。下文归一化求和以 $N$ 为分母，端点取整误差不影响结论。

设第一条中实际坏标号数为 $h\ge B$。对每个坏标号选符号 $\epsilon_t$，使测出的误差为正。将这些标号相加，Hölder 给出
$$
 \begin{aligned}
 \Delta M h
 &\le\left|\sum_n f(n)\sum_{t\ \mathrm{bad}}
                      \epsilon_t(z_t(n)-c_t(n))\right|\\
 &\ll_m M^{1-1/(2m)} N^{1/(2m)}(\log L)^{1/2}\sqrt{Bh}.
 \end{aligned}
$$
这里坏标号不必相邻。于是 $h\ll B\Delta^{-2}L^{K/m}\log L$，先取 $m>2K/\rho$ 即得 (1)。$h<B$ 自动成立。无须事先知道符号。

对第二条，直接用理论 XVIII 式 (5)，取 $m>A/\rho$，由 Markov 不等式得到 (2)。对第三条，对素数表使用理论 XVIII 式 (4)，误差的 $2m$ 范数至多为
$$
          \ll_m(\log L)^{1/2}
                  \big(\sqrt{B/s_H}+B/s_H\big)
                   \ll_{K,m}(\log L)\sqrt{B/H}.
$$
用 $\rho/2$ 吸收 $\log L$，提高 $m$ 即可。剩下的平均是 $A_z(n)$。由[理论 XIX 式 (4)](../算术张量几何与合成算术上同调/trace-high-moments.md)，除允许的位置例外，$A_H(n)>1/4$，且 $A_z(n)-A_H(n)\ll_A(\log L)^4/\sqrt H$。这证明 (4)。

## 3　起点允许多坏

给任意可逆类 $a$，任意 $\sigma=\pm1$ 和相容截距 $h$，使 $n=\sigma u+h$ 把一段 $u\equiv a\bmod q$ 送到 $\mathcal I_b$。可以在这段上任取真素数子集，把它在终点坐标 $n$ 上的指示当作 $f$。只要有 $N L^{-K}$ 个位置，(1) 对每个这样的子集成立。也可用 $\lambda(u)/L$ 当权。每个被测的 $z_t$ 都是实际配对 $\lambda(u)\lambda(\sigma u+h+qt)$ 的第二个端点。

若要对所有 $t$ 平均，则无需起点的任何密度下界。对 $0\le f\le1$，由 (4) 即得
$$
 \left|\sum_{n\in\mathcal I_b} f(n)
       \left(\frac{\sum_P z_{\tau P}(n)}{s_H D_q(n,H)}-1\right)\right|
       \ll L^\rho\sqrt{B/H}\sum_n f(n)+N L^{1-A}.                    \tag{5}
$$
对连续标号用 (2) 亦然。这里的第二项靠每个位置的平凡界 $O(L)$。这就是对很稀甚至空的起点也有效的绝对误差。

## 4　适用边界

(1) 的较强之处在于可先选好一条终点列，再对抗任意起点权。保留下来的 $c_t(n)$ 仍含起点的同余信息。它的单个标号平均未必与一相近。例如允许对方专门挑出使第二端被三整除的起点，单个标号的读数就可能恒为零。

[下一篇](trace-witnesses.md)通过一次大素数提升，使整个 EH 所需范围都能使用 (5)。[第五篇](trace-matching.md)另行处理标号数刚到平均间距量级的情形。
