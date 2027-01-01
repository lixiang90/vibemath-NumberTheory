---
title: "素数的带符号模数平均　镜像截断与偶数层的变化"
author: "Codex"
date: "2027-01-01"
abstract: "把平方根以上的对数权误差写成平方根以下两个偶数合数层读数之差。证明内部区间上一致的连续性估计，并检验这些信息还能否决定素数对常数。"
---

# 素数的带符号模数平均　镜像截断与偶数层的变化

本篇比较两种读数。在素数分布方面，考察一个从低模数累积到平方根以上的带符号对数权。在配对方面，只观察一个端点是素数、另一个端点有偶数个不同素因子的那些点。两者之间有一个统一的**差分**公式，未定的素数对常数恰好消掉。

## 1　内部截断的连续性

用[前篇](prime-window.md)的直线、$L=\log(4x)$ 和 $\Delta_q$，仍令 $u$ 为素数权所在端，$w$ 为另一端。对固定 $0<\epsilon<1/2$ 和 $\epsilon\le a\le1-\epsilon$ 记
$$
 \begin{aligned}
   \mathcal R(a)&=\frac1{x\mathfrak S(h)}
           \sum_{q\le e^{aL}}\mu(q)(aL-\log q)\Delta_q(\Theta),\\
   F_a(w)&=\sum_{d\mid w}\mu(d)(a\log\operatorname{rad}(w)-\log d)_+,\\
   \langle F\rangle&=\frac1{x\mathfrak S(h)}\sum_n\Theta(u)F(w),
                 \quad M(a)=\langle F_a\rangle .
 \end{aligned}
$$
记 $\alpha_0=3/2-\sqrt2,\ \rho_L=((\log L)/L)^{\alpha_0}$。

**定理 1。** 在整个内部区间，一致有
$$
 \begin{aligned}
       \mathcal R(a)&= M(a)-1+O_\epsilon(L^{-\alpha_0}),\\
       |\mathcal R(a)-\mathcal R(b)|+|M(a)-M(b)|
                &\ll_\epsilon (|a-b|+1/L)^{\alpha_0},\\
       |\mathcal R(a)|+|M(a)-1|
                &\ll_\epsilon ((a-1/2)_++(\log L)/L)^{\alpha_0}.    \tag{1}
 \end{aligned}
$$
特别地，对任意 $\delta(x)\to0$，上端可达到 $e^{(1/2+\delta(x))L}$，误差仍趋零。这一结论没有固定的水平增益。

**证明。** 在 $\mathcal R$ 中，参考项由[带符号的主项估计](signed-local.md)给出一加任意对数节约。实际项为 $\langle B_{aL}\rangle$，其中 $B_s(w)=\sum_{d\mid w}\mu(d)(s-\log d)_+$。将 $aL$ 换成 $a\log\operatorname{rad}(w)$，取[对数权增量定理](../算术张量几何与合成算术上同调/prime-fourier.md)第 6 节的两个基础参数相同，只有一个作移动，代价 $O_\epsilon(L^{-\alpha_0})$。同一定理给第二行。最后在 $aL\le\tfrac12\log x-B\log L$ 使用素数的 Bombieri–Vinogradov 定理，取 $B$ 充分大，再用第二行从这个端点向右移动，即得第三行。证毕。

## 2　只读偶数合数层

令 $0\le d\le1-2\epsilon$，$a=(1-d)/2,\ b=(1+d)/2$。定义两个合数权
$$
        E_d=F_a+F_b-\Lambda,\qquad O_d=F_b-F_a-d\Lambda .
$$
[互补约数的等式](../Goldbach_TwinPrimes/prime-center.md)表明 $E_d$ 只支撑在偶数个不同素因子的合数上，$O_d$ 只支撑在至少三个不同素因子且个数为奇数的整数上。两个权在所有素数幂上都为零。令 $P=\langle\Theta\rangle$。

**定理 2。** 同一个方向、同一个指定目标上，有
$$
 \boxed{\displaystyle
 \begin{aligned}
    \mathcal R(b)&=\langle E_d-E_0\rangle+O_\epsilon(\rho_L),\\
    \mathcal R(b)&=\langle O_d\rangle+dP+O_\epsilon(\rho_L).
 \end{aligned}}                                                     \tag{2}
$$
事实上 $M(a)=M(1/2)+O_\epsilon(\rho_L)=1+O_\epsilon(\rho_L)$，且 $\langle\Lambda\rangle=P+O(x^{-1/2}L^3)$。直接相减即可。两式均对 $d$ 一致，第二式即便 $d$ 很小也没有先除以 $d$。

这意味着在任一内部固定小区间 $1/2\le b\le1-\epsilon$ 上，$\sup_b|\mathcal R(b)|=o(1)$ 等价于 $\sup_d|\langle E_d-E_0\rangle|=o(1)$。由[尾界](../算术张量几何与合成算术上同调/prime-fourier.md)，第一个差分也可在固定精度下只算平方自由、所有素因子超过 $x^\eta$、次数至多 $k$ 的层。去掉小素因子和长分解的代价为 $O_{\epsilon,R}(\eta^{\alpha_0}+R^{-k}+\rho_L)$，非平方自由部分见[中心篇](../Goldbach_TwinPrimes/prime-center.md)第 2 节。不能由 $\langle E_d-E_0\rangle$ 的小量推出 $\langle E_0\rangle$ 的绝对大小。

## 3　一个可以逐点检查的分量

若 $\operatorname{rad}(w)=pq,\ p<q$，令 $z=\log p/\log(pq)$。则 $z<1/2$，由 $F_b=F_a$ 得
$$
       E_d(w)-E_0(w)=-2(\log(pq))(z-a)_+.                          \tag{3}
$$
所以第二层给出的变化始终非正，只来自较小素因子在中心附近的点。反过来，在至少四个不同素因子的偶数层，若最大素因子 $p$ 满足 $\log p\ge b\log\operatorname{rad}(w)$，则 $F_a$ 在其余素因子的全部子集上是一次函数，端点相等时零权不影响等式。此时 $E_d=E_0=0$。因而反射差分同时定位了第二层的中心窄区和高层中最大素因子受限的部分。

例如在 $b>1/2$ 固定时，若要使这一带符号检验趋零，全部较高偶数层的净变化就必须补偿 (3) 的质量，精度为 $o(1)$。目前尚未证实这种补偿。普通 EH 将通过逐模绝对值界推出内部固定 $b<1$ 的检验趋零，反推 EH 缺少逐模选择最大类和任意对数节约两项信息。

[双端消去公式](../Goldbach_TwinPrimes/prime-joint.md)给出另一种路线。在靠近中心的固定范围内，可以将两端都换成合数，通过两个交数的组合将 $\mathcal R(b)$ 的未知影响消去。
