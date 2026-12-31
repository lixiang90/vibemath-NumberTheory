---
title: "双端合数的次数分离 I　从同一格的两个表示到两条素数差"
author: "Codex"
date: "2026-12-31"
abstract: "把双端余因子表的二阶矩化为两条共用一个整数参数的差分计数。证明所需的一维相关估计，允许在素数与有固定个数大素因子的平方自由数之间选择，并保留移动区间的绝对误差。"
---

# 双端合数的次数分离 I　从同一格的两个表示到两条素数差

[上组的指定目标下界](../Goldbach_TwinPrimes/joint-fixed.md)留下一个问题。左端恰有三个不同素因子，右端已固定两个素数 $q,r$，余下的 $v$ 可能有一至三个素因子。怎样在同一格中把三种可能分开？

我们保留两端的标记乘积 $a,b$，在固定直线
$$
                 b v=h+\sigma a u,\qquad \sigma=\pm1                  \tag{1}
$$
上计数。若 $(a,b)=1$，同格的第二个表示必为
$$
             (u',v')=(u+bt,\ v+\sigma at),\qquad t\in\mathbb Z .     \tag{2}
$$
因此，先对 $h$ 求二阶矩，右边就只需分别研究两个端点上位移为 $bt,at$ 的相关。保留 $a,b$ 两个整数是这里的要点。

本组是研究稿，尚未独立审定。[第二篇](degree-moment.md)证明联合表的误差估计。[原窗口中的分层](../Goldbach_TwinPrimes/degree-original.md)和[六个表示的配组](../Goldbach_TwinPrimes/degree-six.md)允许例外目标。[逐个目标的下界](../Goldbach_TwinPrimes/degree-fixed.md)不允许例外，结论相应不同。[双向筛的分类](degree-parity.md)给出一个[只检验双端合数的素数对判据](../Goldbach_TwinPrimes/degree-transfer.md)，其中的检验条件尚未逐目标证明。

## 1　单端的计数函数

取 $L=\log X$，以下 $\epsilon>0$ 固定，$X^\epsilon\le M\le X$。区间 $J$ 在 $[c_0 M,C_0 M]$ 内，比较常数固定且为正。固定正整数 $j$。对 $j=1$ 取素数集，对 $j\ge2$ 取恰有 $j$ 个不同素因子的平方自由数，每个因子至少为 $X^z$，$z>0$ 固定。以 $F_J$ 记该集合与 $J$ 相交后的指标。

用下面的递推，$b_1(t)=\mathbf1_{t\ge1}$，$j\ge2$ 时
$$
 b_j(t)=
 \begin{cases}
    0,&t\le j,\\
    \displaystyle\int_j^t b_{j-1}(s-1)\frac{ds}{s-1},&t>j .
 \end{cases}
$$
定义实密度
$$
 g_J(y)=\frac{\mathbf1_J(y)}{\log y}
       \begin{cases}
          1,&j=1,\\
          b_j(\log y/(zL)),&j\ge2 .
       \end{cases}                                                     \tag{3}
$$
区间外一律补零。其上确界与总变差之和为 $O(1/L)$。令
$$
 C_J(k)=\sum_u F_J(u)F_J(u+k),\qquad
 D_J(k)=\int_{\mathbb R}g_J(y)g_J(y+k)\,dy .
$$
$D_J$ 对实位移也有定义。记
$$
 C_2=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right),\quad
 w(l)=\prod_{\substack{p\mid l\\p>2}}\frac{p-1}{p-2},\quad
 \mathfrak S(k)=2C_2\mathbf1_{2\mid k}w(|k|)\quad(k\ne0),
 \qquad \mathfrak S(0)=0 .
$$

**定理 1。** 对任意 $H>0$，
$$
      \sum_{0<|k|\le 2 C_0 M}
       \sup_J |C_J(k)-\mathfrak S(k)D_J(k)|\ll_H M^2 L^{-H}.         \tag{4}
$$
隐常数可依赖固定参数。这里只需要每个给定 $M$ 的估计。后面用二进分段选取 $M$。不把 $k=0$ 放进主项，因为 $C_J(0)=\sum F_J$ 给出另一项。

## 2　小模数上的真实密度

对 $d\le L^B,\ (r,d)=1$ 及任意 $A>0$ 有
$$
        \sum_{u\equiv r\bmod d} F_J(u)
        =\frac1{\varphi(d)}\int g_J(y)\,dy+O_{A,B}(ML^{-A}).         \tag{5}
$$
$j=1$ 为 [Siegel–Walfisz 定理](https://kskedlaya.org/ant/chap-errorbounds2.html)。多因子情形先用有序素数列再除以 $j!$。重复因子只涉及 $O_j(M X^{-z}+\sqrt M)$ 个整数。固定前 $j-1$ 个素数，最后一个在一个区间及一个可逆剩余类中。所有变量至少为固定正幂。逐个用素数定理替换，误差可在剩余变量上按倒数求和。具体地，替换变量的上限为 $O(M/\prod_{i\ne i_0}p_i)$，这些倒数和至多损失固定对数幂，积分变量同样如此。第一次替换取出剩余类因子，以后只用模一。

令乘积为 $y$，对数坐标为 $s_i=\log p_i/\log y$。在 $\sum s_i=1$ 上的积分为
$$
     \frac1{j!}\int_{s_i\ge zL/\log y}
                  \frac{ds_1\cdots ds_{j-1}}{\prod_i s_i}
           = b_j(\log y/(zL)).
$$
等式由在分子写入 $\sum s_i=1$ 后消去一个分母，再按其余变量的和积分得到，亦见[粗合数计数第 2 节](../Goldbach_TwinPrimes/rough-pairs.md)。这证明 (5)。保留 $\log y$ 的变化是获得任意对数精度的必要步骤。

## 3　主弧和小弧

令 $e(t)=\exp(2\pi i t)$，$S(\alpha)=\sum F_J(u)e(\alpha u)$，$I(\beta)=\int g_J(y)e(\beta y)\,dy$。取 $P=L^B$。主弧取既约 $r/d$，$d\le P$，$|\beta|=|\alpha-r/d|\le 2P/M$，按圆周距离理解。充分大时互不相交。由 (5) 及分部求和，
$$
 S(r/d+\beta)=\frac{\mu(d)}{\varphi(d)}I(\beta)+O_{A,B}(ML^{-A}),
 \qquad |I(\beta)|\ll\frac{M}{L(1+M|\beta|)}.                       \tag{6}
$$
这里 $A$ 可任取。所有素因子都大于小模数，故非可逆类无项。

给定 $V>0$，取 $B$ 足够大，主弧外有
$$
                           |S(\alpha)|\ll_V ML^{-V}.                 \tag{7}
$$
说明所需小弧估计。Dirichlet 逼近给出 $(r,d)=1,\ P<d\le M/P,\ |\alpha-r/d|\le d^{-2}$。素数时使用 [Vinogradov–Vaughan 界，式 (3.2)](https://real.mtak.hu/164172/1/PJ_DESCARTES_Conjecture1109.pdf#page=7)及分部求和，代价至多为
$(M/\sqrt d+M^{4/5}+\sqrt{Md})L^{O(1)}$。

多因子时分离一个素数与其余乘积，取二进段 $U,V_1$，$UV_1\asymp M$，两者至少为固定正幂。因子表示重数有界。限制乘积在 $J$ 中可用截断 Perron 公式分离，端点取半整数，积分线实部 $1/L$、高度 $X^{10}$，绝对积分代价 $O(L)$，总截断误差 $o(1)$。对分离后系数模长有界的双线性和，Cauchy 不等式后平方至多为常数乘
$$
 U V_1\left(U+\sum_{1\le t\le 2V_1}
                         \min(U,\|\alpha t\|^{-1})\right)
 \ll U V_1 (1+V_1/d)(U+d\log(2d)).
$$
最后将 $t$ 分为长至多 $d/2$ 的段，每段圆周间距至少 $1/(2d)$。重复因子再用第 2 节的幂节约。求和即得 (7)。

## 4　取回差分系数

$C_J(k)$ 是 $|S|^2$ 的 Fourier 系数。小弧各系数平方和由 (7) 和 Parseval 至多为 $O_V(M^3L^{-2V})$，在所需的 $O(M)$ 个位移上用 Cauchy。主弧用 (6)，误差精度预留所有 $P$ 的固定次幂。延长 $\beta$ 积分到实轴，每个 $k$ 所费
$$
         \ll \sum_{d\le P}\frac1{\varphi(d)}
                  \int_{|\beta|>2P/M}|I(\beta)|^2d\beta
         \ll M(1+\log P)^2/P .
$$
主项为 $D_J(k)\sum_{d\le P}\mu^2(d)c_d(k)/\varphi(d)^2$，$c_d(k)$ 为 Ramanujan 和。对 $k\ne0$ 补齐 Euler 乘积即得 $\mathfrak S(k)$。由 $|c_d(k)|\le(d,k)$ 及
$\sum_{1\le k\le 2C_0M}(d,k)\ll M\tau(d)$，被截去的系数按位移求绝对值和为 $O(MP^{-1/2})$。

以上对固定区间有任意对数精度。要在求和号内取上确界，将端点夹在网格间距 $M/L^D$ 的内外区间，预留 $O(L^{2D})$ 个区间。更改端点影响 $C_J$ 至多 $O(M/L^D+1)$，影响 $D_J$ 至多 $O(M/L^{D+2})$。由 $w(k)\ll\log(2|k|+2)$，先取 $D>H+3$，再选 $V,B,A$，得 (4)。

## 5　将一维误差交给联合表

若 $B_0\ge1$ 是另一标记的尺度，对 $b\in[B_0,2B_0)$ 和 $t\ne0$ 只在 $|bt|\ll M$ 求和，$k=bt$ 的重数至多 $\tau(|k|)$。式 (4) 允许这一损失。事实上，对 $\tau(|k|)>L^D$ 用平凡误差 $O(ML)$ 和 $\sum_{k\ll M}\tau(k)^2\ll M L^3$，其余用 (4) 的更高精度。这个重数控制允许两端标记处在同一尺度，也不要求某个特定剩余类具有单独的素数渐近式。
