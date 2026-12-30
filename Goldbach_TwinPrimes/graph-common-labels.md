---
title: "加法图上的素数配对 X　四个目标共用一个辅助素数"
author: "Codex"
date: "2026-12-30"
abstract: "在超过三分之一次幂且留有固定余量的总窗口中，对每个对数幂以内的模数和全部可逆类，估计逐项绝对误差的和。几乎所有辅助素数同时给出两个和与两个差的正确主项，还可让很多不同中心共用同一张短表。"
---

# 加法图上的素数配对 X　四个目标共用一个辅助素数

[第八篇](graph-zero-density.md)在 $2/15$ 以上的总窗口中控制误差之和。[第九篇](graph-prime-trees.md)由终点度数出发，让四条边共用一个中心素数。这里取更长的窗口，把绝对值移到每个偏移上，因而可以让**四对独立的端点使用同一个辅助素数**。[下一篇](graph-prime-octuples.md)再把这些边组成不交的八元组。

## 1　逐项绝对误差

固定 $0<\epsilon<1/4$ 及 $A,B>0$，令 $X$ 为大整数，$L=\log X$。设
$$
       1\le q\le L^B,\qquad X^{1/3+\epsilon}\le qH\le X^{1-\epsilon}.
 \tag{1}
$$
任选符号 $\sigma,\tau=\pm1$、整数 $|h_0|\le3X$、可逆类 $a,b$ 满足 $b\equiv\sigma a+h_0\bmod q$。写 $h_t=h_0+\tau qt$。记
$$
 \begin{aligned}
    R(h;I,J)&=\sum_{\substack{u\in I,\ v=\sigma u+h\in J\\
                       u\equiv a,\ v\equiv b\bmod q}}\lambda(u)\lambda(v),\\
    D(h;I,J)&=\operatorname{length}\{x\in I:\sigma x+h\in J\},\\
    \mathfrak S^{(q)}(h)&=\prod_{p\nmid q}
                  \frac{1-(2-\mathbf1_{p\mid h})/p}{(1-1/p)^2},
                      \qquad \delta_q=q/\varphi(q).
 \end{aligned}
$$
$\lambda$ 在素数处取自然对数，别处为零。$I,J$ 遍历 $[0,X]$ 内的区间。

**定理 1。** 对所有上述选择，一致有
$$
 \boxed{\displaystyle
 \sum_{\substack{1\le t\le H\\h_t\ne0}}
       \sup_{I,J}\left|R(h_t;I,J)
         -\frac{D(h_t;I,J)}q\delta_q^2\mathfrak S^{(q)}(h_t)\right|
       \ll_{\epsilon,A,B} H(X/q)L^{-A}.}                         \tag{2}
$$
没有删去模数或类。某个 $t$ 是否例外可以随所选的中心和类而变。

**推论 2。** 取 $X$ 偶、$I=J=[X/4,3X/4]$，$X^{1/3+\epsilon}\le H\le X^{1-\epsilon}$。任给 $D_0>0$，在 $[H/2,H]$ 上除至多 $O_{\epsilon,D_0}(HL^{-D_0})$ 个素数 $P$ 外，下列四个方程**同时**各有 $\gg X/L^2$ 对不同的真素数 $u,v\in I$，
$$
             v-u=2+2P,\quad v-u=2-2P,\quad
             v+u=X+2P,\quad v+u=X-2P .                            \tag{3}
$$
每个方程都可以用自己的 $u,v$。还可先要求 $P$ 在任一固定模数的一个可逆类中。

取 $q=2$，把 (1) 的固定余量改小即可。四个交长均为 $X/2+O(H+1)$，局部乘积均有统一正常数下界。由 (2) 和 Markov 可得，还能在每个加权计数上保留 $O(XL^{-D_0})$ 的主项误差，只须先取 $A>2D_0+3$。反射自环至多一个。素数定理给出候选数的量级，所以例外是任意预定负对数幂比例。

## 2　每块上对所有频率的估计

本篇直接使用 [Matomäki、Radziwiłł、Shao、Tao、Teräväinen 定理 1.1(ii)](https://arxiv.org/pdf/2411.05770v2#page=4) 的线性相位特例。下述证明只用这项文献输入及初等容斥、Fourier 估计。它不要求定量的三阶 Gowers 范数。

置 $M=\lceil qH\rceil$。按长度 $M$ 将 $[1,X]$ 分块，允许整体平移网格。任给固定 $T>0$，存在这样的网格及各块的参数 $z_{\mathcal K}$，使
$$
 \log z_{\mathcal K}\asymp L^{1/10},\qquad
 C_{\mathcal K}(n)=\prod_{p<z_{\mathcal K}}(1-1/p)^{-1}
                       \mathbf1_{(n,\prod_{p<z_{\mathcal K}}p)=1}
$$
满足以下估计。除了 $O_T((X/M)L^{-T})$ 个块，对其余每个块 $\mathcal K$，
$$
    \sup_{\alpha\in\mathbb R,\ I'\subset\mathcal K}
       \left|\sum_{n\in I'}(\lambda(n)-C_{\mathcal K}(n))e(n\alpha)\right|
                                      \ll_T M L^{-T}.              \tag{4}
$$
$e(x)=\exp(2\pi i x)$，$I'$ 为子区间。

具体地，舍去起点小于 $X/L^{T+3}$ 的块和两端残块。其他起点按 $[Y,2Y]$ 分段，$Y^{1/3+\epsilon/2}\le M\le Y^{1-\epsilon/2}$。取文献中的 $z=\exp((\log Y)^{1/10})$，对一维圆群及其基本字符应用所引定理。该文的星号上界包含所有子区间。用其更高精度，坏起点总测度为 $O_T(XL^{-T-2})$。对实网格平移取平均，坏块数的期望至多为此量除以 $M$，可选取合适的网格。由 $\sum_{n\le X}|\Lambda(n)-\lambda(n)|\ll\sqrt X L^2$，再去掉高次素数幂质量超过 $ML^{-T}$ 的块，损失仍在允许范围。坏块也任取符合大小条件的 $z_{\mathcal K}$，供下文计算模型。端点若用整数点数，常数个位置的差异均可吸收。

对 $n=a+qi$，按可加字符展开 $n\equiv a\bmod q$，把 $e(i\xi)$ 写成常相位乘 $e(n\xi/q)$，即得
$$
 \sup_\xi\left|\sum_{a+qi\in I'}
         (\lambda-C_{\mathcal K})(a+qi)e(i\xi)\right|
                                  \ll_T H L^{B-T}.                \tag{5}
$$
此处只损失 $q$ 倍相对精度。这是限制 $q\le L^B$ 的原因。每条列上的两个函数均以 $O(L)$ 为上界，任一块内平方和为 $O(HL^2)$。

## 3　逐块求绝对误差

固定 $I,J$。第一块给定后，第二块至多有常数种可能，因为 $t$ 变化所带来的平移至多 $qH\le M$。交换两端也是如此。对每一对块先限制到 $I,J$，将两个端点的 $\lambda$ 依次换成各自的 $C_{\mathcal K}$。

沿第一列及第二列，写 $u=a+qi,\ v=b+qj$，有 $j=\sigma i+c+\tau t$，其中 $c=(\sigma a+h_0-b)/q$ 是整数。设 $f$ 为正在替换的一端之差，$g$ 为另一端的权，对整数上的 Fourier 变换用 Parseval 得
$$
 \sum_{t\in\mathbb Z}\left|\sum_i f(i)g(\sigma i+c+\tau t)\right|^2
             \le\sup_\xi|\widehat f(\xi)|^2\sum_i|g(i)|^2 .
$$
若是另一端正在替换，先交换两列即可。两块都好时，由 (5) 再对 $1\le t\le H$ 用 Cauchy，绝对值之和为 $O_T(H^2 L^{B+1-T})$。若有坏块，直接界为 $O(H^2 L^2)$。共有 $O(X/M)$ 对块需要计入，含坏块的块对数为 $O_T((X/M)L^{-T})$。故总替换代价可以小于 $H(X/q)$ 乘任意预定负对数幂。没有对各 $t$ 的符号作同向假设。

## 4　两个块可以使用不同的筛限

固定 $h=h_t\ne0$ 及两块 $\mathcal K_1,\mathcal K_2$。令 $D'$ 为将 $I,J$ 分别截到两块后对应的实交长。记 $z_i=z_{\mathcal K_i}$。展开两个筛模型的乘积。$p\mid q$ 时，两条可逆类保证均不被筛掉，归一化给 $\delta_q^2$。对 $p\nmid q$ 分两种情况。

* 若 $p<\min(z_1,z_2)$，禁掉 $2-\mathbf1_{p\mid h}$ 个类。
* 若只有一端筛掉 $p$ 的倍数，只禁掉一个类，正好与该端归一化相消。

给出容斥的误差细节。每个素数上禁掉至多两个类，记其个数为 $\nu_p$。用相邻奇偶两阶 Bonferroni 取阶数 $j$ 在 $C\log L$ 附近。每个指定交用中国剩余定理，取整误差总和至多
$$
   \exp(O_C((\log L)L^{1/10}))=X^{o(1)}.
$$
均匀密度近似的余量至多 $(\sum_{p<\max z_i}\nu_p/p)^j/j!$。因括号内为 $O(\log L)$，$C$ 可取到吸收任意指定对数幂及两端的归一化。这个估计也适用于局部积为零的情形。故模型计数等于
$$
   \frac{D'}q\delta_q^2\mathfrak S^{(q)}(h)
                 +O_U\big((M/q)L^{-U}+X^{o(1)}\big)               \tag{6}
$$
其中 $U$ 任意固定。补回 $p\ge\min z_i$ 时，分整除和不整除 $h$ 两组，所需尾和分别为 $O(L/\min z_i)$ 和 $O(1/\min z_i)$。已保留的积至多为对数幂。这里用到 $0<|h|\le4X$，也解释了排除零截距的必要性。

对每个 $t$ 加总 (6)，交长加回 $D$。端点的零测度差异不影响实交长。由于 $M/q\asymp H$ 有固定幂次下界，$X^{o(1)}$ 项可吸收。结合上节，已对固定 $I,J$ 得到任意指定精度。

最后将四个区间端点置于网格，步长至多 $X L^{-V}$。挪动端点改变真计数至多 $O((1+(X/q)L^{-V})L^2)$，主项变化同样是 $(X/q)L^{-V}$ 乘固定对数幂。后者可用 $\mathfrak S^{(q)}(h)\ll\prod_{p\mid h}(1-1/p)^{-1}\ll L$。先取 $V>A+10$，再将固定端点的精度增大到 $A+4V+5$，对网格端点求和即可把上确界移到每个 $t$ 内。定理 1 得证。

## 5　一份很短的表，同时服务很多个中心

在推论 2 的范围，固定 $B>0$ 和任意固定可逆辅助类 $c\bmod d$。在 $[H/2,H]$ 该类中的素数上随机排列。对任意固定 $a_0>0$，以 $1-o(1)$ 的概率，**每个长度 $k\ge a_0 L/\log L$ 的前缀**同时具有下述性质。

任取 $q\le L^B$、两条相容可逆类、$|h_0|\le3X$、两个符号及预定精度 $D_1>0$，前缀中除 $o(k)$ 个标号 $P$ 外，$h_P\ne0$ 且 (2) 中对应单项的上确界至多 $(X/q)L^{-D_1}$。这里 $D_1$ 先固定，例外标号可以依赖各项选择。故同样一张表可以服务每个中心，给定固定数目的目标后还可对它们取交。

**证明。** 使用 (2)，对数幂模数的存在只需把 (1) 的固定余量略缩。对任一选择，整表中坏标号比例为 $O_T(L^{-T})$，$T$ 可任意取定。固定 $0<\eta<1$，在随机前缀内有至少 $j=\lceil\eta k\rceil$ 个坏项的概率至多
$$
    \binom{k}{j}(O_T(L^{-T}))^j
             \le \left(O_T(L^{-T})e/\eta\right)^j .
$$
这是在给定 $j$ 个位置上无放回抽样的直接上界。对固定 $\eta$，取 $T$ 充分大，该界可小于任意指定的 $X^{-C}$。中心、模数、类和前缀合计只有 $X^{O(1)}$ 种可能。取并集再让 $\eta$ 缓慢趋零即得。

这个表长只保证有许多标号符合逐项渐近式。要求用不相交的端点覆盖正比例素数时，另有[第九篇第 5 节](graph-prime-trees.md)的长度限制。下篇用 $k/L\to\infty$ 的表讨论覆盖问题。
