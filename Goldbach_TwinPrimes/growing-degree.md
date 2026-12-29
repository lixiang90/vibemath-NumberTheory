---
title: "加法约束下的约数反射 LXVI　真实高层配对中大素因子的分布"
author: "Codex"
date: "2026-12-29"
abstract: "计算层数在 log r 附近并且有素因子超过 n 的 α 次幂的配对权。对几乎所有移动目标，允许 r 任意缓慢地趋于无穷。对每个固定非零偶差，在明确的预印本假设下得到另一个一致范围。"
---

# 加法约束下的约数反射 LXVI　真实高层配对中大素因子的分布

[第六十篇](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/perm-cycles.html)的随机置换计算先固定次数，用指定类 EH 转到真实整数，再增大次数。本篇直接让次数随算术尺度增大。证明不需要输入目标素数配对数。要付出的代价在下面两条结论中分别写出。

## 1　两个适用范围

采用[第六十三篇](repeated-mass.md)的 $I,H,X,h,\sigma,m,\lambda,L,\ell$。固定 $\epsilon>0$，$0<\delta<1/2$。令
$$
 \begin{aligned}
  &1/2\le\alpha\le1-\delta,\quad r\to\infty,\quad r\le L,\quad s=r/L,\\
  &Y_{r,\alpha}=\sum_{\substack{n\in I\\P^+(n)>n^\alpha}}
         \lambda(m)\!\!\sum_{\substack{k\ge3,\ k\ {\rm odd}\\
                              |k-\log r|\le\epsilon\log r}}W_{r,k}(n).
 \end{aligned}
$$
在 $P^+(n)>n^\alpha$ 时，大素因子在每个分解中都单独出现。用[第六十五篇](harmonic-filter.md)的显式正数 $C_h(s)$，它满足
$C_h(s)\asymp\mathfrak S_{\exp(1/s)}(h)$。

**定理 1（无条件的平均结论）。** 给定 $A>0$ 和任意 $r_0(X)\to\infty$。在 $0<|h|\le2CX$ 的偶数中除去 $O_A(XL^{-A})$ 个，余下目标同时对两种方向、所有允许的 $I,\alpha$ 及所有整数 $r_0(X)\le r\le L$ 有
$$
          \boxed{\displaystyle
        Y_{r,\alpha}=(1+o(1)) H C_h(r/L)\log(1/\alpha).}
 \tag{1}
$$

**定理 2（固定差，另假定 M）。** $h$ 为固定非零偶数，$\sigma=1$。假定本篇第 4 节的乘性函数估计 (M)。对每个固定 $\xi>0$，在 $L^{1/2+\xi}\le r\le L$ 的非空范围内，(1) 成立。

两条定理在 $r=o(L)$ 时都可以只保留 $n$ 平方自由的部分，依据第六十三篇式 (2) 的末行。在 $r\ell=o(L)$ 时，(1) 中 $C_h(r/L)$ 可换为 $\mathfrak S(h)$。固定 $h$ 时只需 $r=o(L)$ 即可作此替换。

例如对几乎所有 $X<N\le2X$ 的偶数，取 $m=N-n$、$I=(N/3,2N/3]$ 和 $r=\lfloor\log\log\log X\rfloor$，大于平方根的素因子所对应的高层配对权为
$$
                 (1+o(1))\frac N3\mathfrak S(N)\log2 .
$$
在定理 2 的假设下，取 $h=2$、$r=\lfloor L^{3/4}\rfloor$ 也有相应的 $\log 2$ 主项。这两个例子都没有使用 EH。

## 2　先只检验两个有界乘性函数

置 $Q=(CX)^\alpha$。整个证明的算术部分是对
$$
 T(\theta)=\sum_{\substack{n\in I\\P^+(n)>Q}}
            \lambda(m)\big(G_\theta(n)-F_\theta(n)\big)
 \tag{2}
$$
证明
$$
              T(\theta)=(1+o(1)) H\theta C_h(\theta)\log(1/\alpha),
 \qquad
       \theta=(1\pm r^{-1/4})r/L .
 \tag{3}
$$
$G_\theta,F_\theta$ 见[第六十一篇式 (6)](cycle-cover.md)。每个函数的模都不超过一。对任意一个这样的乘性函数 $f$，
$$
         f(n)\mathbf1_{P^+(n)>Q}
                    =f(n)-f(n)\mathbf1_{P^+(n)\le Q}
$$
是两个模至多一的乘性函数之差。使 $Q$ 不依赖于 $n$ 正是为了保留这个性质。

若 $P^+(n)>Q$，写 $n=dq$，$q>Q$ 是唯一的大素数，且 $d<q$。于是被加的差为
$$
                  (1-q^{-\theta})(G_\theta(d)+F_\theta(d)).
$$
下面两节分别把 (2) 化成[第六十五篇式 (5)](harmonic-filter.md)的 $\mathcal J(\theta,\alpha)$。从 $\mathcal J$ 到 (3) 的估计对 $\theta L\to\infty$ 一致，故这里不需要预先规定 $r$ 的增长速度。

## 3　平均目标的证明

先将 $\alpha$ 限在包含两个端点、网格宽度不超过 $1/L$ 且点数为 $O(L)$ 的网格上。由[第六十四篇第 3.2 节](rough-sign.md)的 Fourier 估计及二进分块，将 $\lambda(m)$ 换为
$$
             W_R(m)=\sum_{j\le R}\frac{\mu(j)c_j(m)}{\varphi(j)},
                            \qquad R=L^D .
$$
$c_j$ 为 Ramanujan 和。具体地，给定 $A$ 后选取充分大的 $D$，用与 $h$ 无关、模不超过二的权 $(G_\theta-F_\theta)\mathbf1_{P^+>Q}$ 来代替该节的 $F$，对至多 $O(L^2)$ 个参数组合取并。除去 $O_A(XL^{-A})$ 个目标，一致于 $I$，替换误差为 $O(XL^{-5})$。

固定 $d$，在 $q>Q,\ dq\in I$ 上对素数 $q$ 按模 $j$ 使用 Siegel–Walfisz 定理。$q$ 的尺度至少是 $\sqrt{CX}$，$1-q^{-\theta}$ 有界单调。给定 $E$，每个类的误差为 $O_E((X/d)L^{-E})$，故取 $E>3D+10$，可支付对类、模数及 $d$ 的全部求和。因
$$
        \frac1{\varphi(j)}\sum_{v\bmod j}^*c_j(h+\sigma dv)
                        =\frac{c_j(h)c_j(d)}{\varphi(j)},
$$
所得主项是第六十五篇的积分，把每个 $\mathfrak S(h) A_h(d)$ 换为
$$
          \sum_{j\le R}\frac{\mu(j)^2c_j(h)c_j(d)}{\varphi(j)^2}.
$$
补齐无穷和后逐素数计算恰得 $\mathfrak S(h)A_h(d)$，包括 $(h,d)>1$ 时的零。注意 $h$ 偶，素数二的局部因子也符合此式。

说明补齐的代价。对平方自由 $j$ 有 $|c_j(d)|\le(j,d)$。由 $(j,d)=\sum_{v\mid j,\,v\mid d}\varphi(v)$ 可得
$$
   \sum_{d\le CX}|c_j(d)|/d\ll L\tau(j),\qquad
   \sum_{0<|h|\le2CX}|c_j(h)|\ll X\tau(j).
$$
每个 $d$ 的积分至多 $O(X/(dL))$。所有目标上的绝对尾误差之和至多
$$
          \ll X^2 \sum_{j>R}\frac{\tau(j)^2}{\varphi(j)^2}
                             \ll X^2 R^{-1/2}.
$$
这是不依赖 $I,r,\alpha$ 的共同上界函数的总和。预先将 $D$ 选得足够大，再删去 $O_A(XL^{-A})$ 个目标，逐目标尾部误差可取 $O(XL^{-5})$。这证明网格上的 (3)。因 $T(\theta)$ 随 $\alpha$ 非增，$\log(1/\alpha)$ 一致连续且有正下界，网格可去掉。

## 4　固定差的证明

本节另采用 Hughes 预印本 [Theorem 3](https://arxiv.org/pdf/2612.15815#page=2) 中的一项估计，作为假设 **(M)**，未独立核证该预印本。对任意固定 $\eta>0$，固定 $h\ne0$，$m\in I+h$，记
$$
       \rho_w(m)=\prod_{p\le w}\frac{\mathbf1_{p\nmid m}}{1-1/p}.
$$
所需输入是对所有模不超过一的乘性函数 $f$，一致有
$$
 \left|\sum_{m\in I+h}(\lambda(m)-\rho_w(m))f(m-h)\right|
                  \ll_{\eta,h} X L^{-1/2+\eta},
                         \qquad w=L^{B_0}.
 \tag{M}
$$
$B_0$ 取充分大的固定数，两个端点使用同一个 $w$，由预印本的区间范围可以这样选。取 $0<\eta<\min(\xi,1/2)$，第 2 节的四个函数各应用一次 (M)，误差是 $o(H\theta C_h(\theta))$。这里实际只需要这四个函数的误差。

还须计算 $\rho_w(h+dq)$ 在大素数 $q$ 上的主项。固定 $d$。若 $(d,h)>1$，因 $h$ 固定，充分大时 $\rho_w$ 逐项为零。否则先取 $q>w$ 的素数。每个 $p\le w$、$p\nmid dh$ 要删去一个可逆类，其余素数不加限制。若 $p=2$，由于 $2\mid h$，它不参与删类。用交错容斥截在 $2\lceil\ell\rceil$ 阶及相邻的低一阶，模型端两者之差至多
$$
              \frac{(O(1+\log\log w))^{2\lceil\ell\rceil}}
                        {(2\lceil\ell\rceil)!}\ll_E L^{-E}
$$
对任意固定 $E$ 成立。涉及模数至多 $w^{2\lceil\ell\rceil}=\exp(O_{B_0}(\ell^2))$。每个平方自由模数只给一个可逆类。按 [Bombieri–Vinogradov 定理](https://kskedlaya.org/18.785/bombieri.pdf) 在 $q$ 的两个端点及中间端点求和，分部求和可带上 $1-q^{-\theta}$。端点均在 $[Q,CX/d]$ 且 $Q\ge\sqrt{CX}$，所以对每个 $d$，总误差可取 $O_E((X/d)L^{-E})$，包括 $\prod_{p\le w}(1-1/p)^{-1}$。分部求和先对模数求误差绝对值，再对端点积分即可。

剩余乘积是 $\mathfrak S_w(h)\prod_{p\mid d,\ 2<p\le w}(p-1)/(p-2)$。补齐局部因子的相对误差 $O_h(L/w)$，因为 $d$ 至多有 $O(L)$ 种素因子。由非负性可直接作相对比较。于是也得到 (3)。

## 5　抽样尾部的统一控制

记
$$
      b_j(n)=\Pr(K\ge3\text{ 为奇数},\,\mathcal C_j)
$$
为第六十一篇中的覆盖概率。它随 $j$ 非降。对所有整数 $j\ge r$，有无条件上界
$$
       \sum_{n\in I}\lambda(m)b_j(n)\ll
                              H(j/L)\mathfrak S_{\exp(L/r)}(h).
 \tag{4}
$$
若 $j\le L$，用第六十三篇式 (2) 的总上界及 $b_j=(j-2)W_j/(2\log n)$。由于 $j\ge r$，较短的截断乘积至多是较长者的常数倍。若 $j>L$ 用 $b_j\le1$ 即可。

给定 $n$，令 $R_\pm$ 的 Poisson 均值为 $(1\pm r^{-1/4})r(\log n)/L$。上侧次数小于 $r$ 的概率为 $O(\exp(-c_1\sqrt r))$。下侧次数大于 $r$ 时，按 $2^i r<R_-\le2^{i+1}r$ 分段，用 $b_{2^{i+1}r}$ 从上方控制 $b_{R_-}$。第一段的概率 $\ll\exp(-c_1\sqrt r)$，$i\ge1$ 的段 $\ll\exp(-c_1 2^i r)$，这些界由 Poisson 指数矩直接得到。故由 (4)，
$$
     \sum_{n\in I}\lambda(m)
          \mathbb E[\mathbf1_{R_->r} b_{R_-}(n)]
            \ll Hs C_h(s)\exp(-c_2\sqrt r).
$$
这里必须保留 $s=r/L$，单用逐点尾概率在 $r$ 极慢增长时不够。

由第六十一篇式 (6)，在 $P^+(n)>Q$ 上，$2\mathbb E b_{R_\pm}$ 给出 (2) 中的乘性差，另需扣去一层。此处有一层的数只能是素数。用标准双线性式的上界筛，具体可照第六十二篇第 4 节同时筛 $n,m$ 到 $X^{1/100}$，这一层对加权总量的贡献 $\ll H\mathfrak S(h)/L$。相对于 $Hs C_h(s)$ 至多 $O((1+s\ell)/r)=o(1)$。由第六十五篇式 (3)，$C_h((1\pm r^{-1/4})s)\sim C_h(s)$。将两侧夹逼合并并乘回 $J/(r-2)=(1+o(1))/s$，得到 (1) 在 $P^+>Q$ 且暂不限制层数时的版本。

## 6　去掉边界并集中层数

用 $P^+(n)>n^\alpha$ 替换公共阈值，至多涉及 $p\asymp X^\alpha$ 的素数。以 $p\mid n$ 为条件用 Brun–Titchmarsh 界，若 $p\mid h$ 则实际和为零，故额外质量
$$
          \ll_\delta (L/r)H\sum_{p\asymp X^\alpha}1/p
                       \ll_\delta H/r .
$$
这里用了 $W_r\ll L/r$。误差是 $o(H C_h(s))$。

最后证明一个不依赖任何平移输入的集中结论。仍令 $u=L/r$，固定小的 $\gamma>0$。先丢掉含有 $p\le e^{\gamma u}$ 的整数。用第六十三篇第 5 节的乘积上界及式 (8)，其中取 $a=p$，其证明对一次幂同样成立。总质量至多
$$
       \ll H\mathfrak S_{\exp(u)}(h)
                 \sum_{p\le e^{\gamma u}}\frac{\log p}{u(p-1)}
       \ll \gamma H\mathfrak S_{\exp(u)}(h).
$$
若筛界小于二则没有这一项。其余整数的未加 $W_r$ 的素数权质量 $\ll_\gamma H\mathfrak S_{\exp(u)}(h)/u$。对这些整数，由第六十三篇式 (6) 的第一个证明，用 $a=1$ 及固定的 $\gamma$ 代替 $B$，$\omega(n)/\log r$ 依概率趋于一。若 $e^{\gamma u}<2$ 就取筛界一，此时 $u$ 有界，仍有该集中性。对额外的重数，由第六十二篇对高次幂的估计，
$$
            \mathbb E(\Omega-\omega)
        \ll_\gamma (1+u)\sum_{p>e^{\gamma u}}\sum_{j\ge2}p^{-j}+o(1)
        \ll_\gamma 1.
$$
这里大于 $X^{1/3}$ 的高次幂先按含大平方因子的整数计数，每个整数至多再损失 $O(L)$。故除 $o(1)$ 的比例外，$\omega,\Omega$ 均落在所需范围内。每种分解的层数在两者之间，以 $W_r\ll u$ 支付例外，先令 $X$ 增大再令 $\gamma\downarrow0$ 即证 (1)。

这说明大素因子的对数长度在 $[1/2,1)$ 的累计主项由 $dt/t$ 决定。对固定差，第 4 节的输入在 $r$ 降到 $\sqrt L$ 附近时失去相对精度。对指定偶数，第 3 节的例外集仍在。以上论证均未给出由增长次数回到有界次数的转移。
