---
title: "素数对与中心截断 I　逐目标的偶数层公式"
author: "Codex"
date: "2027-01-01"
abstract: "把可用的平均公式移动到每个整数的不同素因子乘积的平方根。证明固定差二和每个大偶数的中心公式，逐点排除奇数个不同素因子的合数层，并估计移动误差。"
---

# 素数对与中心截断 I　逐目标的偶数层公式

取 $n\in(x,2x]$，$m=h+\sigma n$，其中 $\sigma=\pm1$，$h$ 为非零偶数，$|h|\le5x$，两端均在 $[x/2,5x/2]$。取一端为 $w$，另一端为 $u$。用 $\Theta(u)=\mathbf1_{u\ {\rm prime}}\log u$，$L=\log(4x)$，$\mathfrak S(h)$ 为[剩余类篇](../Elliott–Halberstam/prime-window.md)的奇异级数。设
$$
   \langle F\rangle=\frac1{x\mathfrak S(h)}\sum_n\Theta(u)F(w),
                    \qquad P=\langle\Theta\rangle .
$$
两个方向的 $P$ 相同。差二取 $m=n+2$，哥德巴赫取 $m=N-n,\ x=N/3$，此时保留两端均在 $[N/3,2N/3]$ 的中央有序表示，端点按原区间处理。

## 1　在每个整数自己的中心反射

设 $r=\operatorname{rad}(w)=\prod_{p\mid w}p$，记 $k=\omega(w)$，并令
$$
  F_a(w)=\sum_{d\mid w}\mu(d)(a\log r-\log d)_+,\qquad
              E_0(w)=2F_{1/2}(w)-\Lambda(w).                      \tag{1}
$$
这里 $E_0$ 的下标表示离中心的距离为零。和[按重数反射](../算术张量几何与合成算术上同调/omega-reflection.md)不同，本文在不同素因子的集合上作运算，中心取 $\sqrt r$。对平方自由数，该偶数权与 [Wakid 研究稿式 (4)](https://hexagonmath.org/pdf/2612.07344v1#page=2)中的合数权一致。该文已有二元哥德巴赫上的双合数转移。本组同时研究差、和、变化截断和两种奇偶性交数。

对 $0<a<1$ 有精确式
$$
                F_a(w)-(-1)^k F_{1-a}(w)=\Lambda(w).               \tag{2}
$$
事实上把 $d$ 限于 $r$ 的约数，令 $d\mapsto r/d$，则 $\mu(r/d)=(-1)^k\mu(d)$。正部减负部得到完整的一次函数，常数项消失，$-\sum_{d\mid r}\mu(d)\log d=\Lambda(r)=\Lambda(w)$。于是 $k$ 奇数时 $E_0=0$，包括所有素数幂。$k$ 偶数时 $E_0=2F_{1/2}$，且只支撑在合数上。

## 2　逐目标公式

**定理 1。** 两个方向分别满足
$$
 \boxed{\displaystyle
    \langle E_0\rangle=2-P+
       O\left(\left(\frac{\log L}L\right)^{3/2-\sqrt2}\right).}      \tag{3}
$$
式 (3) 中还可将 $E_0$ 换成 $\mu^2 E_0$。常数与 $h$ 无关，不需选取例外尺度或例外目标。

**证明。** 记 $B_s(w)=\sum_{d\mid w}\mu(d)(s-\log d)_+$，其中 $s$ 是自然对数。取 $s_*=\tfrac12\log x-B\log L$，$B$ 充分大。由素数的 Bombieri–Vinogradov 定理和[参考主项](../Elliott–Halberstam/signed-local.md)有
$$
                     \langle B_{s_*}\rangle=1+O(L^{-3}).
$$
具体地，在模数 $\le e^{s_*}$ 处求带对数的可逆类偏差，预留充分对数节约。非互素类的单个素数及参考类按同文第 4 节处理。

先转到 $s=\tfrac12\log w$，与固定的 $\tfrac12\log x$ 相差 $O(1)$。[对数权的增量估计](../算术张量几何与合成算术上同调/prime-fourier.md)式 (1) 取 $R=1$，给出
$$
   \left\langle|B_{(\log w)/2}-B_{s_*}|\right\rangle
                  \ll ((\log L)/L)^{3/2-\sqrt2}.                   \tag{4}
$$
在不平方自由的 $w$ 上还可删去整个 $B_{(\log w)/2}$。有 $p\le L^{100}$ 整除 $w$ 的部分，用同一估计的小素因子界，令 $b=100\log L$。余下非平方自由数有 $p^2\mid w,\ p>L^{100}$，共 $O(xL^{-100})$ 个，利用 $|B_s|\le L\tau(w)$、$\sum_{w\le4x}\tau(w)^2\ll xL^3$ 和 Cauchy 即可。

对 $\sqrt{\operatorname{rad}(w)}$ 的截断，由[同文第 6 节](../算术张量几何与合成算术上同调/prime-fourier.md)可在 (4) 中直接将 $\log w$ 换成 $\log r$，并且上述小素因子界仍成立。这里利用的是重复因子在余因子计数中给出的额外分母。仅把每个固定参数的界套到随整数变化的截断上，无法直接推出这一点。

故 $\langle F_{1/2}\rangle$ 及 $\langle\mu^2F_{1/2}\rangle$ 都为一加 (3) 中的误差。真素数幂只有 $O(\sqrt x L)$ 个，其加权贡献为 $O(x^{-1/2}L^3)$。代入 (1) 即得 (3)。证毕。

若不用上述频率估计，仍可由[上确界与短区间积分](../Elliott–Halberstam/prime-window.md)式 (7) 和[共同支撑上的积分](../算术张量几何与合成算术上同调/prime-support.md)式 (6) 得到未乘 $\mu^2$ 的 (3)，误差改为 $O(L^{-1/200})$。先排除 $w/r>L^{200}$，其余点移动距离仅 $O(\log L)$，代价 $O(L^{-1/40}\sqrt{\log L}\log(2+\log L))$。排除部分用第四篇第 6 节开头的计数及 Cauchy。这给出独立于加权 Plancherel 方法的一条推导。

## 3　哪些层能使读数上升

当 $k=2$，$r=pq,\ p<q$，直接计算得 $E_0=2\log p>0$。当 $k=4$，$E_0\le0$。后者由[反射篇命题 2](../算术张量几何与合成算术上同调/omega-reflection.md)作用于平方自由的 $r$ 得出，$E_0=(\log r)H_1(r)$。也可把四个素因子的对数作为区间长度，四个区间指标的卷积在中心有最大值，中心二阶导数恰为 $E_0/2$。

若 $k\ge3$ 且某个 $p\mid r$ 大于 $\sqrt r$，入选约数恰为其余 $k-1$ 个素因子的全部子集。对一次函数取至少两次差分为零，故 $E_0=0$。所以在第二层以外，可能有正贡献的只有至少六个不同素因子且每个都小于 $\sqrt r$ 的偶数层。

式 (3) 需要对带符号的偶数层给出严格小于二的上界，才能推出素数对正比例下界。[第二篇](prime-even.md)将层数和最小素因子固定化。[第三篇](prime-joint.md)把两端都限制在合数上，并在双线性运算中分开奇偶两部分。这些是对原问题的转移，均未给出所需的严格界。
