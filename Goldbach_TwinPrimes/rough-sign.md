---
title: "加法约束下的约数反射 LXIV　平方自由高层与一个单侧符号条件"
author: "Codex"
date: "2026-12-29"
abstract: "把大素因子、因子个数和抽样权从需要证明的符号条件中全部去掉。对几乎所有移动目标，以经典定理同时处理任意缓慢增长的次数。对固定差单列采用平移素数预印本的推论。"
---

# 加法约束下的约数反射 LXIV　平方自由高层与一个单侧符号条件

[第六十三篇](repeated-mass.md)证明了重复因子的一项下界。当次数 $r$ 比 $\log X$ 小得多时，这部分不足以得到正比例。对于余下的平方自由整数，能否把要求降到只估计一个**不指定大因子，也不指定因子个数**的和？

## 1　符号偏差

沿用前篇的 $I,H,X,m=h+\sigma n,L,r,u=L/r,\mathcal K,\mathfrak S_z(h)$。$h$ 为非零偶数，$r$ 是趋于无穷且不超过 $L$ 的整数。令 $z=e^u$，
$$
 \mathcal A=\{n\in I:P^-(n)>z,\ \mu^2(n)=1\},\qquad
 M=\sum_{n\in\mathcal A}\lambda(m),\qquad
 B_h(z)=\frac1M\sum_{n\in I}\lambda(m)\mu(n)\mathbf1_{P^-(n)>z}.
$$
由[第六十二篇](large-share.md)有 $M\asymp H\mathfrak S_z(h)/u$，特别地分母最终为正。定义
$$
     Y^{\rm sf}_r(z)=
       \sum_{\substack{n\in\mathcal A\\ P^+(n)>\sqrt n}}
                       \lambda(m)\sum_{k\in\mathcal K}W_{r,k}(n).
$$

**定理 1（无条件的不等式）。** 对任意固定 $T\ge1$，
$$
  2b_*-1-B_h(z)
       \le \frac{C_1}T+C_2 e^{C_3 T}
                  \frac{Y^{\rm sf}_r(z)}{H\mathfrak S_z(h)}+o(1),
 \tag{1}
$$
其中 $b_*$ 由第六十二篇式 (3) 定义，三个正数不依赖 $T$。因 $2b_*-1>1/10$，只要 $\limsup B_h(z)\le1/10$，就有
$$
      Y^{\rm sf}_r(z)\gg H\mathfrak S_z(h).
 \tag{2}
$$
反过来，若沿某列目标左端为 $o(H\mathfrak S_z(h))$，则该列 $B_h(z)$ 的下极限至少为 $2b_*-1$。在 $z\ge L$ 时 $\mathfrak S_z(h)\sim\mathfrak S(h)$ 一致成立，因为 $\sum_{p\mid h,\ p>L}1/p\ll1/\log L$。

**证明。** 按 $\mathcal A$ 的加权概率，由第六十二篇式 (2)，同时满足 $\mu=-1$ 和 $P^+(n)>\sqrt n$ 的比例至少为
$$
                    b_*-\tfrac12(1+B_h(z))-o(1).
$$
在第六十三篇式 (6) 的证明中取 $a=1$，筛界取 $z$。再限制平方自由只改变上界的常数。因此除 $o(1)$ 的比例外，$\omega(n)$ 在 $\log r$ 两侧的相对误差不超过 $\epsilon$。又除至多 $O(1/T)$ 的比例外，
$$
                           \sum_{p\mid n}p^{-1/(5u)}\le T.
$$
取均值 $r/2$ 的 Poisson 次数 $R$。由[第六十一篇](cycle-cover.md)的独立抽样解释，平均覆盖概率为
$$
         \mathbb E P_R(n)=\prod_{p\mid n}(1-p^{-r/(2\log n)})
                \ge\prod_{p\mid n}(1-p^{-1/(5u)})\ge e^{-C_3 T}.
$$
用到 $p>e^u$，故各个被减数不超过 $e^{-1/5}$。按覆盖的单调性，$P_r\ge\mathbb E P_R-\Pr(R>r)$，末项趋零。余下整数只有 $k=\omega(n)$ 这一层，且为大于一的奇数。由第六十一篇式 (4) 得 $W_r(n)\gg u e^{-C_3T}$。合并即得 (1)，先选大而固定的 $T$ 再令 $X$ 增大即得 (2)。

## 2　固定差所需的输入

取 $\sigma=1$，$h$ 固定。在以下一段中，**另假定** Hughes 预印本 [Corollary 10](https://arxiv.org/pdf/2612.15815#page=4) 对平移 $-h$ 的结论。则每个固定 $0<\delta<1/2$，在
$$
                    L^{1/2+\delta}\le r\le L
$$
都有 $B_h(z)=o(1)$，从而 (2) 成立。特别是 $h=2$ 时可以在平方自由的奇数层上得到独立于原始素数配对数的下界。

确实，在两个端点 $x\asymp X$ 处对 $p=m$、$p-h=n$ 取同一个筛界 $z$，用预印本参数 $0<\eta<\delta/2$，有 $\log z\le(\log x)^{1/2-2\eta}$。该推论给出符合条件的两种符号的计数比 $1+O(L^{-\eta})$。两端点的总候选数各为 $O(X/(Lu))$，可由第六十二篇上界或一维上界筛得到。具体地，把 $p\le x$ 的下半段也计入时，可直接在 $[1,x]$ 对 $p$ 筛至 $X^{1/100}$，对 $p-h$ 筛至 $z$，另加 $\le X^{1/100}$ 的素数。于是作差并利用 $\log p=L+O(1)$ 就有上述结论。只从两个累积比例相近而不控制各自的规模，不能作这一步。这里没有把固定 $h$ 的输入用于移动的 $h=N$。

## 3　几乎所有移动目标无需该输入

**定理 2（无条件）。** 对每个固定 $A>0$，在 $0<|h|\le2CX$ 的偶数中删去 $O_A(XL^{-A})$ 个，可对两个方向、所有允许的区间及所有 $r_0(X)\le r\le L$ 同时断言 $B_h(e^{L/r})=o(1)$，其中 $r_0(X)\to\infty$，速度任意。故 (2) 同时成立。

记 $\mu_z(n)=\mu(n)\mathbf1_{P^-(n)>z}$。证明分两段。对 $u\le L^{1/3}$，直接估计 $\mu_z$ 的 Fourier 和。对更大的 $u$，摊开一次对数导数，保留算术级数的主项。后一段不要求对越来越粗的整数作任意对数幂的 Möbius 消去。

先说明一个反复用到的估计。令 $F,G$ 支撑在 $[cX,CX]$ 内，$\widehat F(\alpha)=\sum_nF(n)e^{2\pi i n\alpha}$。由 Parseval，
$$
         \sum_h\left|\sum_n F(n)G(h+\sigma n)\right|^2
             \le \|\widehat F\|_\infty^2\sum_m |G(m)|^2.
 \tag{3}
$$
也可交换右端两函数。若每个子区间上都有同样的 Fourier 界，则可用端点网格使结论对全部 $I$ 有效。下文直接在固定长度 $O(X)$ 的全区间上取间距不超过 $XL^{-D_0}$ 的网格，$D_0$ 取充分大，或使用二进分块。每段端点误差会另作说明。

### 3.1　较低的筛界

在 Dirichlet 卷积中，$\mu_z=\mu*\mathbf1_{P^+\le z}$。在任意给定的子区间中，对 $n=db$、$d\le\sqrt X$、$P^+(d)\le z$，先对 $b$ 使用 [Davenport 的 Möbius 指数和估计](https://arxiv.org/abs/math/0606087)，频率为 $d\alpha$，再用 $\sum_{d\le\sqrt X}1/d\ll L$。较大的 $d$ 由
$$
  \sum_{\substack{d>\sqrt X\\P^+(d)\le z}}\frac1d
     \le e^{-L/(4u)}\prod_{p\le z}(1-p^{-1+1/(2u)})^{-1}
                    \ll (1+u)e^{-L/(4u)}
$$
控制，乘积与 Mertens 乘积之比有界，因为 $\sum_{p\le z}(\log p)/(up)\ll1$。于是任取固定 $D_1$ 都有 $\|\widehat{\mu_z\mathbf1_I}\|_\infty\ll X L^{-D_1}$。在 (3) 中配上 $\lambda$，其平方和 $\ll XL$。网格可取 $D_0=8$，每个端点只损失 $O(XL^{-7})$。对所有网格区间和至多 $L$ 个次数取并，先给定 $A$ 再取 $D_1$ 足够大，例外集外符号和为 $O(XL^{-4})$。此精度已足够。

### 3.2　较高的筛界

取 $R=L^D$，$D$ 为待选常数，令 $c_q$ 为 Ramanujan 和，
$$
       W_R(m)=\sum_{q\le R}\mu(q)c_q(m)/\varphi(q).
$$
在 $[cX,CX]$ 上，$G=\lambda-W_R$ 的 Fourier 上确界可取为 $O_{D_1}(X L^{-D_1})$，相应增大 $D$ 即可。所用小模数素数定理和 Vaughan 界的推导见[第二十五篇](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/off-step.html)和[第四十八篇](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/slope-boxes.html)。在 (3) 中取 $F(n)=\mu_z(n)\log n$，使用 $G$ 的 Fourier 界。对 $n$ 作二进分块，每个区间每层至多取两块，Cauchy 不等式及各层的不交性只增加 $O(L^2)$ 的平方和因子。这避免了网格间距依赖于 $D$。与上节同样取并，在允许的例外集外一致有
$$
 \sum_{n\in I}\lambda(m)\mu_z(n)\log n
   =\sum_{n\in I}W_R(m)\mu_z(n)\log n+O(XL^{-4}).
 \tag{4}
$$

由 Euler 乘积取对数导数，
$$
       \mu_z(n)\log n=-\sum_{\substack{dp^j=n\\p>z,\ j\ge1}}
                                \mu_z(d)\log p .
$$
$z>\exp(L^{1/3})$，故右侧放入 (4) 的模型后，$j\ge2$ 用 $|W_R|\le R$ 和 $\sum_{p>z,j\ge2}(\log p)/p^j\ll(\log z)/z$ 即可略去。记 $I=(a_0,b_0]$，其他端点作 $O(1)$ 项调整。余下 $d$ 与每个 $q\le R$ 互素。在 $p>z,\ dp\in I$ 上按 $p\bmod q$ 用 Siegel–Walfisz 定理，因 $\log p>L^{1/3}$，可以支付任意固定的 $R$ 的幂。用
$$
  \frac1{\varphi(q)}\sum_{v\bmod q}^{*} c_q(h+\sigma dv)
                  =\frac{\mu(q)c_q(h)}{\varphi(q)}
$$
得到
$$
 \sum_{n\in I}W_R(m)\mu_z(n)\log n
   =- \sum_{q\le R}\frac{\mu(q)^2c_q(h)}{\varphi(q)^2}
           \sum_{d\le b_0/z}\frac{\mu_z(d)}d
                      (b_0-\max(a_0,dz))+O(XL^{-4}).
 \tag{5}
$$
例如每个端点的素数误差取 $O_E((X/d)L^{-E})$，$E>3D+10$ 即足够。

外和的绝对值被 $O(\mathfrak S(h))$ 控制，逐素数取绝对值形成的乘积在 $p\nmid h$ 处只有 $1+O(1/p^2)$。内和是 $O(X)$。事实上对所有 $T\ge1$ 一致有
$$
       \left|\sum_{d\le T}\frac{\mu_z(d)}d\right|
       \le\sum_{\substack{a\le T\\P^+(a)\le z}}
                       \frac{C}{a(1+\log(T/a))^2}\ll1 .
$$
第一步为第 3.1 节的卷积和经典素数定理的 Möbius 形式 $\sum_{b\le Y}\mu(b)/b\ll(1+\log Y)^{-2}$，第二步放开光滑限制按 $T/a$ 的对数分段。再对 (5) 的分段单调权作分部求和即可。

最后对 (4) 的**真实**素数端用 $\log n=L+O(1)$，损失 $O(X)$。故 $B_h(z)\ll u/L=1/r$ 的绝对值界成立。在此范围 $\mathfrak S_z(h)\sim\mathfrak S(h)$，所以不需假定目标的奇异级数有界。两段合并即证定理 2。

## 4　下界还没有确定常数

定理 2 能让 $r$ 极慢地增大，例如取 $\lfloor\log\log\log X\rfloor$，仍然不允许把 $r$ 固定后直接令 $X$ 增大。若希望算出大因子部分在全部权中的常数，需保留不同素数的命中概率。[下一篇](harmonic-filter.md)从一对 ζ 函数商的系数出发计算这些常数。
