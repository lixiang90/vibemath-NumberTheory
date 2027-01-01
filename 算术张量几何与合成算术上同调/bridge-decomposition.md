---
title: "奇偶偏差与联合交数 I　让两个合数端替代素数端"
author: "Codex"
date: "2027-01-01"
abstract: "以素因子的对数位置为尺度，把素数指标拆成截断约数和与只在合数上取值的带符号权。给出双端恒等式、单端质量和误差估计。两端均取合数时留下的相关项可以用乘法函数研究。"
---

# 奇偶偏差与联合交数 I　让两个合数端替代素数端

[上一组的乘积模型](refine-product.md)表明，固定水平的连续筛界可以允许素数对密度为零而所有双端合数格都有正质量。要增加算术信息，这次保留随尺度改变的素因子区间。这样既能在真实整数上读取奇偶性，又能把剩余难点写成指定剩余类的误差。

本组为研究稿，未经独立审定。使用已发表或已有公开文稿中的解析数论结果时列出出处。没有证明孪生素数猜想、二元哥德巴赫猜想或 EH。特别要注意，[本文所需的分布条件](../Elliott–Halberstam/bridge-level.md)在模数范围上超过普通固定指数的 EH。

## 1　直线与两个尺度

取 $\sqrt X\le x\le X$，$I=(x,2x]$。令
$$
      m=h+\sigma n,\quad n\in I,\quad \sigma=\pm1,\quad
      0<|h|\le5x,\quad 2\mid h .
$$
要求整个区间上 $x/2\le m\le5x/2$，写 $I'=h+\sigma I$。这包括 $h=2,\sigma=1$ 和 $h=3x,\sigma=-1$ 且 $3x$ 为偶数的情形。下文令
$$
 \begin{aligned}
 T&=4x,\quad L=\log T,\qquad z=\exp((\log X)^a),\quad \ell=\log z,\\
 \mathfrak S(h)&=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
                   \prod_{\substack{p\mid h\\p>2}}\frac{p-1}{p-2},\\
 \mathcal U&=x\mathfrak S(h)/L^2,\qquad
       \Phi(A,B)=\frac1{\mathcal U}\sum_{n\in I}A(n)B(m).
 \end{aligned}
$$
$0<a<1$ 固定，[平移相关一篇](bridge-correlation.md)会要求它充分小。这里 $\log z$ 是 $\log X$ 的一个小正幂，$z$ 仍超过每个固定对数幂。$R_y(u)$ 表示 $u$ 无小于 $y$ 的素因子，符号也用作指标。素数指标记为 $\mathbb P$，$P=\Phi(\mathbb P,\mathbb P)$。

暂时不删去平方因子或整除 $h$ 的因子。两端权若都支撑在 $R_z$ 上且至多为固定对数幂，改回[旧稿](../Goldbach_TwinPrimes/refine-prime.md)中的平方自由及 $(nm,h)=1$ 限制只差 $o(1)$。事实上有大平方因子的整数至多 $O(x/z+\sqrt x)$ 个，与 $h$ 共享大素因子的点数 $\ll L(x/z+1)$。旧稿允许的单纯形下限按 $T$ 计，换成同量级的参数时需要另检验边界。

## 2　从对数权中取出小余因子

固定整数 $R\ge4$。对任一端 $u$，定义
$$
 \begin{aligned}
 D_R^\pm(u)
   &=R_z(u)
     \sum_{\substack{dv=u,\ v>1,\ d>T/z^R\\\mu(d)=\pm1}}
                     \frac{\log(T/d)}L,\\
 D_R&=D_R^+-D_R^-,\qquad A_R=D_R^++D_R^- ,\\
 B_R(u)&=R_z(u)\sum_{\substack{d\mid u\\d\le T/z^R}}
                         \mu(d)\frac{\log(T/d)}L .
 \end{aligned}                                                       \tag{1}
$$
这里 $\mu$ 是 Möbius 函数，$\lambda(u)=(-1)^{\Omega(u)}$ 是 Liouville 函数。两个 $D_R^\pm$ 都非负，且只在合数上取非零值。余因子 $v$ 介于 $z$ 和 $z^R$ 之间，左端可取。其素因子不足 $R$ 个，故这两个权均为 $O_R(L^R)$。即使端点是素数幂也按 (1) 定义。

**引理 1。** 在这两个区间上，对充分大的 $X$，
$$
       \mathbb P(u)-D_R(u)=B_R(u)
             +R_z(u)\mu(u)\frac{\log(T/u)}L
             +\mathbb P(u)\frac{\log(T/u)}L
             -R_z(u)\mathbf1_{\substack{u=p^j\\j\ge2}}
                                      \frac{\log p}{L}.             \tag{2}
$$
这是精确恒等式。对素数，两个 $\log(T/u)$ 项相消。

**证明。** 在 $R_z$ 上，因 $T/z^R<x/2$，约数 $u$ 本身总在截断以上，且是被 $v>1$ 排除的唯一项。用
$$
 \sum_{d\mid u}\mu(d)\log(T/d)=\Lambda(u)
$$
即得 (2)。在 $R_z$ 外，区间内素数不可能出现，两边都为零。证毕。

设 $K$ 为另一端权。若 $\sum |K|\ll x/L$，且
$$
        \sum_{n\in I} R_z(n)|K(m)|\ll \mathfrak S(h)x/(L\ell),        \tag{3}
$$
$K$ 至多为固定对数幂，则 (2) 在 $\Phi(\,\cdot\,,K)$ 中可以用 $B_R$ 代替 $\mathbb P-D_R$，总误差 $O(1/\ell)+o(1)$。交换端点同理。[第二篇](bridge-transfer.md)给出使用 (3) 时所需的筛估计。仅靠 $\log(T/u)=O(1)$ 和 $\sum|K|\ll x/L$ 会损失一个不可忽略的常数。

## 3　端点质量

在 $J=I$ 或 $I'$ 上写 $b_J(K)=L\sum_{u\in J}K(u)/x$。对固定 $R$，
$$
          b_J(D_R)=o(1),\qquad b_J(A_R)\le R^2+o(1).                 \tag{4}
$$
第二个式子只用了粗略上界。事实上
$$
 b_J(A_R)=M_R+o(1),\qquad M_R=e^{-\gamma}\int_1^R B(s)\,ds,
 \qquad B(s)=\sum_{j\ge1}b_j(s),                                    \tag{5}
$$
其中 $b_j$ 是[因子单纯形体积](sparse-kernel.md)，不要与区间均值 $b_J$ 混淆。

先证无符号式。固定 $v<z^R$，$d$ 处于长度 $x/v$ 的区间中。用[筛法基本引理](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)筛去 $p<z$，取水平 $x^{1/3}$，由 Mertens 公式得 $R_z(d)$ 的比例为 $(e^{-\gamma}+o(1))/\ell$。删去不平方自由的 $d$ 不影响主项。以 $s_v=\log v/\ell$ 计，$\log(T/d)=s_v\ell+O(1)$。边界条件 $d>T/z^R$ 与直接取 $v<z^R$ 的差仅在 $z^R/8\le v<z^R$ 出现。此处粗整数的倒数和为 $o(1)$，由下式及固定宽度夹逼可得
$$
       \sum_{\substack{1<v<z^R\\R_z(v)=1}}
                    \frac{\psi(s_v)}v
          \longrightarrow \int_1^R \psi(s)\frac{B(s)}s\,ds .         \tag{6}
$$
对任一固定分段连续有界 $\psi$，按 $v$ 的素因子个数分层，对各素数使用倒数和的素数定理，除以排列数，按总长 $s$ 缩放即得 (6)。重素因子的贡献 $o(1)$。这证明 (5)。又 $B(s)\le s$，故 (4) 的第二项成立。

对有符号式，记 $e(t)=\exp(2\pi it)$。我们证明更强的
$$
  \sup_{\theta\in\mathbb R}
       \left|\sum_{u\in J}D_R(u)e(\theta u)\right|
                         \ll_{R,a,H}x L^{-H}                         \tag{7}
$$
对任意固定 $H>0$ 成立，且允许将 $J$ 换成中央区域内任一子区间。先注意
$$
   \mu(d)R_z(d)=\sum_{\substack{bc=d\\p\mid b\Rightarrow p<z}}\mu(c).
$$
按素数幂检查即知。在 $d\asymp x/v$ 的部分，对 $b\le x^{1/4}$ 用 [Davenport 的 Möbius 指数和界，见例 3](https://www.numdam.org/item/10.5802/aif.2401.pdf#page=4)，频率可任意，求和损失至多 $\prod_{p<z}(1-1/p)^{-1}\ll\ell$。$b>x^{1/4}$ 时由 Rankin 估计，
$$
      \sum_{\substack{b>x^{1/4}\\p\mid b\Rightarrow p<z}}\frac1b
       \le e^{-\log x/(4\ell)}
              \prod_{p<z}(1-p^{-1+1/\ell})^{-1}
              \ll \ell^{O(1)}e^{-\log x/(4\ell)}.
$$
乘积界由 $p^{1/\ell}\le e$ 及素数倒数和得到。最后以分部求和处理 $\log(T/d)/L$，再对 $v$ 求和。此处 $\sum_{v<z^R}R_z(v)/v\le\prod_{z\le p<z^R}(1-1/p)^{-1}\ll_R1$。这证明 (7) 及 (4)。

## 4　一个只留下双端合数的恒等式

再固定 $u_0>2$，记 $U=R_{T^{1/u_0}}$，$C=U-\mathbb P$。$C$ 只计合数。由双线性，
$$
 \boxed{\begin{aligned}
 P-\Phi(D_R,D_R)
      ={}&\Phi(\mathbb P-D_R,U)\\
         &-\Phi(\mathbb P-D_R,C)+\Phi(D_R,\mathbb P-D_R).
 \end{aligned}}                                                     \tag{8}
$$
其中最后一项的负权可用 $D_R^+$ 和 $D_R^-$ 分开。第一个配对可用半水平分布处理，另两个配对将由**右端的 $C$ 与左端的 $D_R^+,D_R^-$** 的分布控制。所有额外分布条件都可施加在合数权上。其难处在模数的大小。

在左边，$\Phi(D_R,D_R)$ 是四个双端合数交数带符号相加，任何素数端点都不给贡献。由于 $D_R$ 读到了素因子次数的符号，(7) 对它有很强的抵消，但不能单由 (7) 推出指定差二的相关抵消。[第三篇](bridge-correlation.md)单独解决这一步在多数尺度上的问题。[差二应用](../Goldbach_TwinPrimes/bridge-twins.md)和[偶数和应用](../Goldbach_TwinPrimes/bridge-goldbach.md)分别给出 (8) 的结论及现存限制。
