---
title: "分辨素因子奇偶性的算术交数 XI　中间区间的联合 Poisson 逼近"
author: "Codex"
date: "2026-12-30"
abstract: "在总因子数和总对数长度都固定时，证明反射平方权的中间因子计数接近独立 Poisson 变量。对可随层数增加的所有区间，给出整张联合表的总变差界。"
---

# 分辨素因子奇偶性的算术交数 XI　中间区间的联合 Poisson 逼近

[第九篇](omega-partition.md)确定了大坐标，[第八篇](omega-minimum.md)给出了最小坐标的位置。现在在二者之间同时选许多区间。总次数 $k$ 已经固定，其奇偶性也固定。各区间的次数还能有多少独立变化？

## 1　整张计数表的误差

沿用 $\mathbb P_{k,r}$，$r\ge1$ 固定，$k>r$，$k-r$ 奇。写 $D=2r+1=2\rho$。取
$$
        H=k^{3/4},\qquad I_j\subseteq [H,k/D-H]\qquad (1\le j\le d).   \tag{1}
$$
区间半开、互不相交，长度为 $w_j$，总长为 $W$。数
$$
                         N_j=\#\{i:-\log x_i\in I_j\}.
$$
写 $\Pi$ 为独立 Poisson 变量的联合表，第 $j$ 个均值为 $D w_j$。$d_{\rm TV}$ 是离散概率质量之差的绝对值之和的一半。

**定理 1。** 任意固定 $A,B>0$，在 $1\le d\le k^B$ 上一致有
$$
              d_{\rm TV}(\mathcal L((N_j)_j),\Pi)
                         \ll_{r,A,B} k^{-A}.                          \tag{2}
$$
更一般地，给定非负 $f\in C_c^\infty(0,\infty)$，置 $F(x)=\exp(-\sum f(x_i))$，$D_r$ 为[第九篇](omega-partition.md)的两份分拆。则
$$
 \sum_{\mathbf n\in\mathbb N_0^d}
 \left|\mathbb E[F(x)\mathbf1_{N=\mathbf n}]
        -\mathbb E[F(D_r)]\Pi(\mathbf n)\right|\ll_{r,A,B,f} k^{-A}.    \tag{3}
$$
不要求各区间等长或具有正的最小间隔。两侧的 $H$ 也可以换为任意固定正数乘 $k^{3/4}$。常数可依赖该倍数。

证明先放开总长度，然后在积分中再读一次总长度，最后仅在总长度接近一时取样。若直接对一个随机平移后的区间作计算，不能据此断言原区间具有相同精度。

## 2　同时记录总长度与整张表

取独立的 $T\sim{\rm Gamma}(2r,1)$，$y=Tx$。把 $x$ 换成 $y$ 后的计数向量记为 $\widetilde N$。用 $\|\cdot\|$ 表示生成级数的系数绝对值之和。它对乘法次可乘。下文的 $O(k^{-A})$ 若用于生成级数，均指这个范数。写 $\mathbf z^{\mathbf n}=\prod z_j^{n_j}$，令
$$
        \mathcal P(\mathbf z)=
                \exp\left(D\sum_j w_j(z_j-1)\right).
$$
**引理 2。** 对任意固定 $M>0$，一致于 $|\lambda|\le k^M$，有
$$
 \mathbb E\left[e^{i\lambda T}F(y)\mathbf z^{\widetilde N}\right]
   =\mathbb E\left[e^{i\lambda T}F(TD_r)\right]\mathcal P(\mathbf z)
                   +O_{r,A,B,M,f}(k^{-A}).                           \tag{4}
$$
右边 $D_r$ 与 $T$ 独立。这里 $\lambda$ 是实频率，和 Liouville 函数无关。

用[第七篇式 (4)](omega-energy.md)的双频积分。把其中的 $g$ 取成 $g_0(y)=e^{i\lambda y-f(y)}$，在 $-\log y\in I_j$ 处再乘 $z_j$。按系数作积分由第七篇的绝对可积界保证。记 $u=\xi+\eta,\ v=\xi-\eta,\ t=\log((1+u^2)/(1+v^2))$。有
$$
 \begin{aligned}
 Q_g &= t+A_\lambda(v)-A_\lambda(u)+\sum_j (z_j-1)q_j,\\
 A_\lambda(b)&=2\int_0^\infty (g_0(y)-1)e^{-y}\cos(by)\frac{dy}y,\\
 q_j&=2\int_{-\log y\in I_j}
               (\cos(vy)-\cos(uy))g_0(y)e^{-y}\frac{dy}y .
 \end{aligned}                                                        \tag{5}
$$
$|A_\lambda|\ll_f 1+\log(2+|\lambda|)$，可按 $y=1/(1+|\lambda|)$ 分开。若 $u$ 很大，对光滑的 $(g_0(y)-1)e^{-y}/y$ 作分部积分得 $|A_\lambda(u)|\ll_f (1+|\lambda|)^2/u$。导数的一范数界可在 $y\le1$ 用 $(e^{i\lambda y}-1)/y=\int_0^\lambda i e^{isy}ds$，其余用指数衰减。

## 3　不能为每个区间各付一个常数

关键的一致估计为
$$
               \|Q_g\|\le t+C_f\log(2+d+|\lambda|).                   \tag{6}
$$
把 $g_0$ 换成一的代价对所有区间和补集合计是 $O_f(1+\log(2+|\lambda|))$，因为它们不交。换掉后各系数实且和为 $t$，只须估计负部。令 $V=\max(1,|v|)$。在 $y\le1/V$，负部由 $1-\cos(vy)$ 控制，总积分有界。在 $1/V<y<(d+1)/V$，绝对值积分至多 $O(\log(1+d))$。若 $|v|<1$，后一段以外的尾部直接用指数衰减。若 $|v|\ge1$，在 $y\ge(d+1)/V$ 上，每个区间的余弦积分都由分部积分界为 $O(1/(d+1))$，因为 $u\ge |v|$。补集也只含至多 $d+1$ 段。将三段相加即证 (6)。

在第七篇式 (6) 的频率积分中，仅保留
$$
             |t-k/\rho|\le H/2,\qquad |v|\le k^{M_1}.                 \tag{7}
$$
$M_1$ 可依赖要求的误差、$r,B,M,f$。以下按原 $H$ 叙述，缩小端点余量时同时缩小 (7) 的宽度。各误差均以 $J_r k!/\rho^{k+1}$ 为比较分母，$J_r=\int(1+v^2)^{-\rho}dv$。归一化真实分母与它只有指数小的相对差。

- $t<1$ 时保留 $r+1$ 次用第七篇的绝对可积界。$\|Q_g\|$ 也不超过把正弦乘积取绝对值所得的积分。余下各次使用 (6)，总量至多为常数乘 $(C\log k)^{k-r-1}$。
- $t\ge1$ 时式 (6) 给 $(t+C\log k)^k$。平移 $t$ 后至多付出一个固定的 $k$ 幂。离中心 $H/2$ 以上的部分由 Gamma 指数矩估计为 $O(\exp(-c_r H^2/k))$ 乘该幂。另一部分 $|v|>k^{M_1}$ 由 $(1+v^2)^{-\rho}$ 给出 $O(k^{-2rM_1})$ 乘同一幂。此处 $C$ 与 $M_1$ 无关。

故 (7) 以外的总误差可以小于任意指定的 $k^{-A}$。

## 4　积分后正好出现 Poisson 表

在 (7) 上，标记区间内 $y,|v|y,|\lambda|y$ 都是 $O(e^{-cH})$，且 $uy\ge e^{cH}$。故 $f(y)=0$，$\cos(vy)$ 项给 $2w_j+O(e^{-c'H})$，$\cos(uy)$ 项用分部积分得 $O(e^{-c'H})$。固定的 $k$ 幂均可吸收在指数中。由 (5) 可用
$$
               t+A_\lambda(v)-2W+2\sum_j w_j z_j                     \tag{8}
$$
替代 $Q_g$。因 $2W\le k/\rho-4H$，(8) 的系数范数至多 $t+|A_\lambda(v)|$。用幂差公式并按上一节的平移界积分，误差小于任意固定负幂。第七篇式 (6) 的修正因子 $D_r(t,v)$ 可换成一。

把新积分扩大至全部 $t\ge2W$ 及 $v\in\mathbb R$。仍用 $t+O(\log k)$ 控制新多项式的范数，增加的两路尾部由上一节同样的估计控制。对 $t$ 积分，精确得到
$$
 \begin{aligned}
 &\frac{\rho^{k+1}}{k!}\int_{2W}^\infty e^{-\rho t}
       \left(t-2W+A_\lambda(v)+2\sum_j w_j z_j\right)^kdt\\
 &\hspace{12mm}=e^{-DW}\sum_{l=0}^k
             \frac{(\rho A_\lambda(v)+D\sum_j w_j z_j)^l}{l!}.
 \end{aligned}                                                        \tag{9}
$$
延长到无穷和的范数代价至多为 $e^{\rho |A_\lambda(v)|}$ 乘均值 $DW+\rho|A_\lambda(v)|$ 的 Poisson 变量大于 $k$ 的概率。均值至多 $k-DH$，故误差小于任意指定的负幂。这一步允许复数系数。剩下的表达式是
$$
             \frac{\mathcal P(\mathbf z)}{J_r}
              \int_{\mathbb R}(1+v^2)^{-\rho}e^{\rho A_\lambda(v)}dv.
$$
由第九篇式 (5) 及其密度证明，把两个点过程同时乘上 $g_0$ 时，多出的因子仅为 $e^{i\lambda(S_++S_-)}$。差在零处的密度比正是 $\mathbb E[e^{i\lambda T}F(TD_r)]$。这也可由 $p_\rho(s)^2$ 积分中直接乘 $e^{2i\lambda s}$ 看出。引理得证。

## 5　恢复总长度一

取非负、非零且光滑紧支撑于 $(-1,1)$ 的 $\chi$。给两边乘上 $\chi((T-1)/\epsilon)$ 再以共同期望归一，$\epsilon=k^{-E}$，记所得测度为 $\mathbb P_\epsilon$。分母与 $\epsilon$ 可比，因 $T$ 的 Gamma 密度在一处为正。对 (4) 作 Fourier 反演，得
$$
   \mathbb E_\epsilon[F(y)\mathbf z^{\widetilde N}]
         =\mathbb E_\epsilon[F(TD_r)]\mathcal P(\mathbf z)
                                  +O(k^{-A}).                        \tag{10}
$$
这里可以预先指定 $E,A$，取 $M>E+1$。频率在 $k^M$ 以内时用 (4) 中更大的精度，因为缩放的 Fourier 变换一范数不变。外侧用原来两个期望的系数范数不超过一及 $\widehat\chi$ 的快速下降，足以除以 $\epsilon$。

在此测度下 $x$ 仍有原分布，$|\log T|\le2\epsilon$。若 $N\ne\widetilde N$，某个 $-\log y_i$ 必落在一个端点的 $2\epsilon$ 邻域内。对各邻域用 (10) 的 $f=0$、单区间情形，允许端点余量减半。一个邻域有点的概率至多 $4D\epsilon+O(k^{-A'})$。共至多 $2d$ 个邻域，取 $E,A'>A+B+2$ 即可。又
$$
       |F(Tx)-F(x)|\le\|f'\|_\infty |T-1|\sum x_i\ll_f\epsilon,
$$
对 $D_r$ 也一样。(10) 遂给出 (3)，取 $f=0$ 得 (2)。证毕。

[下一篇](omega-bits.md)给出把这些计数只保留模二后能读出多少信息。[整数与原图上的版本](../Goldbach_TwinPrimes/omega-windows.md)同时转移整张表，包含随 $k$ 改变的分段。

## 6　两端各留固定正比例时的指数精度

**推论 3。** 若所有区间都在 $[\delta k,(1/D-\delta)k]$，其中 $0<\delta<1/(2D)$ 固定，且 $d\le k^B$，则 (2)、(3) 的误差均可改为 $O(e^{-c k})$，某个 $c>0$ 可依赖 $r,\delta,B,f$。

说明常数的选取，尤其是归一化时的损失。在 (7) 中改用 $|t-k/\rho|\le\delta k/2,\ |v|\le e^{\beta k}$，并在 (4) 取 $|\lambda|\le e^{\alpha k}$。先把 $\beta$ 固定在 $(0,\delta/10)$。对 (6) 和 (8) 的范数，平移量最多是 $C_f(\alpha k+O_B(\log k))$。在 $\alpha=0$ 时，(7) 以外的 Gamma 尾、$v$ 尾、(9) 的 Poisson 尾都有严格正的指数衰减率。它们可分别用固定的指数矩参数和 $e^{-2r\beta k}$ 估计。把 $\alpha$ 取足够小，平移不超过 $\delta k/8$，所有额外因子 $e^{O_{r,f}(\alpha k)+O_{r,B,f}(\log k)}$ 仍可吸收。$t<1$ 时的比值由 Stirling 公式至多为 $(O_{r,f}(\alpha)+o(1))^{k-r-1}$ 乘固定多项式。(7) 内 $\cos(uy)$ 的振荡、$|v|y$、$|\lambda|y$ 和 $A_\lambda(u)$ 的界均保留固定指数余量。这就把 (4) 的误差改成 $O(e^{-c_1k})$。

最后在第 5 节取 $\epsilon=e^{-c_2 k}$，$0<c_2<\min(c_1,\alpha)/3$，预先也对余量减半的区间取同样的常数。除去分母后，尾积分可用 $\widehat\chi$ 的任意固定次衰减控制，$2d$ 个端点损失也仍为指数小。因此推论成立。仅有任意多项式精度时不能对 $2^d$ 个格子逐格作相对比较，此处留下正比例空白正是为了在[实际表示中逐格配平](../Goldbach_TwinPrimes/omega-windows.md)。
