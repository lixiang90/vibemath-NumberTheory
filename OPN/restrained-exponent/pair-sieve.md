---
title: "两类互斥因子链与受限奇完全数的指数下界"
author: "Codex"
date: "2026-12-15"
abstract: "在 40 亿以上追踪普通素数的两类因子链。对所有可能例外同时使用同一个欧拉素数，按两个剩余类补偿。结合固定素数的统一计数和平滑筛下端的修正，得到 3 的指数大于 1.63×10²⁸，并在原有的 12 个光滑候选中再排除两个。"
formula: 'v_3(N)>1.63\cdot10^{28},\quad |S|>2.45\cdot10^{28}'
---

# 两类互斥因子链与受限奇完全数的指数下界

设 $N$ 是恰有一个非欧拉素因子的指数大于 2 的奇完全数。沿用 [Ochem 与 Zelinsky 的结构与小素数排除](https://arxiv.org/html/2607.19746v1#S4)和[本目录原来的平滑筛](https://github.com/lixiang90/vibemath-NumberTheory/blob/d70ee4115959b227da91698c2beef55eafbc78cb/OPN/restrained-exponent/smoothed-exponent.md)的记号，写

$$
 N=3^A p^E\prod_{s\in S}s^2,\qquad p\equiv1\bmod12 .
$$

$p$ 是唯一的欧拉素数，$S$ 为普通素数集。除 3 外，每个素因子均大于 $3\,000\,000$。

**定理。** 在此形状下，

$$
 \boxed{|S|>2.45\cdot10^{28},\qquad A>1.63\cdot10^{28},\qquad
        \log_{10}N>1.39\cdot10^{30}.}
 \tag{1}
$$

若 $A+1$ 的所有素因子不超过 2850，则它必须属于下列 10 个整数之一，

$$
 2383^j\ (9\le j\le15),\qquad 2579\cdot2383^j\ (8\le j\le10).
$$

特别地，$2383^8\mid A+1$。本次从旧表中排除的是 $2383^8$ 和 $2579\cdot2383^7$。没有证明另外 10 个候选可实现。

这里保留旧筛的有限零点验证和分段数据，无需全高度 ERH 或有效截断 Vojta 猜想。以下将新增的有限计算、解析改进和从个数转到指数的步骤分开。

## 一、同一个欧拉素数的两个剩余类

记 $F(s)=s^2+s+1$，$L=4\cdot10^9$，$U=2\cdot10^{12}$，$C=3\,000\,000$。在 $(L,U]$ 中，先保留所有满足下列条件的素数 $s$，

$$
 \ell\nmid F(s)\quad\text{对每个素数 }3<\ell\le C .
$$

这是必要条件，因为若 $s\in S$，则奇数 $F(s)=\sigma(s^2)$ 整除 $2N$，因而整除 $N$。令 $t$ 为 $F(s)$ 去掉所有 3 的幂以后的商。由 $F(1+3u)=3(1+3u+3u^2)$，至多除一次。

对初筛通过的 $s$ 作两种标记。

1. **较小素因子。** 在 $(L,U]$ 内，存在素数 $C<q\le 300\,000\,000$ 整除 $t$，并且有素数 $3<\ell\le C$ 整除 $F(q)$。
2. **大素数商。** 在 $(L,5\cdot10^{11}]$ 内，$t$ 本身是素数，并且有素数 $3<\ell\le3000$ 整除 $F(t)$。

第一种只按 $s$ 标记一次，不计见证 $q$ 的个数。因 $t>L^2/3>300\,000\,000$，两种标记互斥。

**补偿引理。** 所有被标记且实际属于 $S$ 的 $s$ 满足

$$
 \sum_{\text{标记且实际出现}}\frac1{s-1}
 \le\frac2{L-1}+\frac2{C}\log\frac{U-1}{L-1}<5\cdot10^{-6}.
 \tag{2}
$$

事实上，标记所用的 $q$ 或 $t$ 必为 $N$ 的一个素因子。若它普通，下一次取约数和就会强迫被排除的小素数 $\ell$ 整除 $N$。于是它只能是同一个 $p$。所以全部实际出现的被标记者都满足 $F(s)\equiv0\bmod p$。这至多给出两个剩余类。每类按递减函数 $1/(s-1)$ 单独保留首项，余项用间距 $p$ 的积分比较，并用 $p>C$ 即得 (2)。这一步无需逐个证明标记所用的素数不能是欧拉素数。

## 二、分段数据与有限和

取 $D_0=10^{18}$，整数权重为 $\lceil D_0/(s-1)\rceil$。两个程序独立复算初筛。表中每一行的初筛范围与对应标记范围相同。

| 标记 | 初筛个数 | 初筛整数和 | 标记个数 | 标记整数和 |
|---|---:|---:|---:|---:|
| [较小素因子](factor-chain.csv) | 8,369,931,439 | 28,399,595,058,565,589 | 1,730,788,572 | 6,058,736,147,805,690 |
| [大素数商](large-chain.csv) | 2,188,570,730 | 22,654,898,145,536,150 | 809,749,858 | 8,902,385,192,267,622 |

每段长度 $10^9$，左开右闭。两表的 496 个重叠分段初筛个数与整数和逐行相同。第一行加回 $L$ 及以下的旧初筛 $(21900925,44001737926517942)$ 后，恰为[独立前段记录](https://github.com/lixiang90/vibemath-NumberTheory/blob/d70ee4115959b227da91698c2beef55eafbc78cb/OPN/restrained-exponent/ordinary-prefix-2000000000000.json)的 $(8391832364,72401332985083531)$。表中只相加最后两列，前两列不相加。

置 $B=50\,290\,000\,000\,000$。原有的 $B$ 以下估计已经处理过 $L$ 及以下的因子链，在本次标记的范围内仍使用完整初筛。固定任一可能的欧拉素数，先从该候选超集中删除全部标记。个数下界与整数和上界变成

$$
 \begin{aligned}
 H&=188798941483-1730788572-809749858=186258403053,\\
 V&=46312154605862714-6058736147805690-8902385192267622\\
  &=31351033265789402 .
 \end{aligned}
$$

删除的是候选超集中的元素，故可减掉它们各自向上取整后的完整权重。可能实际出现的部分由 (2) 对真实倒数另加一次。若 $|S|\le M$ 且 $Z>B$，则在 $B$ 以下对权重 $1/(s-1)-1/(Z-1)$ 的贡献至多为 $V/D_0-H/(Z-1)+5\cdot10^{-6}$。

## 三、改进平滑筛的两项常数

以下使用[旧文的筛树、支集、零点核比较与显式公式](https://github.com/lixiang90/vibemath-NumberTheory/blob/d70ee4115959b227da91698c2beef55eafbc78cb/OPN/restrained-exponent/smoothed-exponent.md)。记 $b=\log B,\ z=\log Z,\ D=1/5,\ z'=z+1/400$，$W$ 是八个独立的 $[-1/40,1/40]$ 均匀变量的和。沿用

$$
 g(v)=\mathbb E\left[\mathbf1_{[b-D,z']}(v-W)
 \frac{1-\exp(v-W-z')}{v-W}\right],\qquad
 T_Z=\frac B{B-1}\frac Z{Z-1}.
$$

在区间外把被平均函数置零。筛多项式 $G$ 在所有整数上非负，在普通素数上等于 1。旧文用 $T_Z\sum_n\Lambda(n)g(\log n)G(n)/n$ 控制 $(B,Z]$ 的权重，筛密度为

$$
 \delta=\frac{213537706843887512319836263057}{679225364016116204016553824000}.
$$

**第一项改进。** 对实数 $\sigma\ge2$，旧文用于 $\sum_\rho\Re(1/(\sigma-\rho))$ 的上界可以改为

$$
 K_f(\sigma)=\frac12\log(f\sigma)+
 \begin{cases}7/2& f=1,\\3/5& f>1.\end{cases}
$$

导子 $f>1$ 没有极点项。由 Euler 乘积及递减积分比较，

$$
 |L'/L|\le \sum_{n\ge2}\frac{\log n}{n^2}
 \le\frac{\log2}4+\frac{1+\log2}2<1.025 .
$$

再用 $-\tfrac12\log\pi<-1/2$ 及 $\psi((\sigma+\kappa)/2)\le\log\sigma$ 即可。将这个上界代入旧文的 $3K_f(2)+2K_f(29)$ 与 $3K_f(1+10^8/f)$，其余步骤不变，得合并误差

$$
 E_{\rm an}\le0.000895022438798720.
$$

使用的零点信息仍只到 [Platt 定理 7.1](https://arxiv.org/pdf/1305.3087#page=14)和 [Platt–Trudgian 的有限验证](https://arxiv.org/abs/2004.09765)所覆盖的高度。

**第二项改进。** 在原始[分段表](https://github.com/stormwhip/OddPerfectNumberBounds/blob/dc6e8353293d8922a8ade8ffa625f4aeb2c72ae6/sieve.tsv)的 $(4\cdot10^{13},B]$ 内，每段都用 $C$ 作筛限。每个通过初筛的素数 $s$ 满足 $G(s)=1$，无论它是否实际属于 $S$。这些素数位于待估区间的左侧，却在平滑和中贡献正项，所以可以从平滑和的上界中扣除。

令 $Z\ge 2\cdot10^{10}B$。把上述 1029 行每 40 行合为一段，最后一段 29 行。对每组 $(a,b']$，记初筛个数为 $n_a$。当 $W\le\log(a/B)+D$ 时，$\log s-W$ 至少为 $b-D$，至多为 $\log b'+D$，故该组在未乘 $T_Z$ 的和中贡献至少

$$
 \frac{n_a}{b'}(1-10^{-10})
 \frac{\log a}{\log b'+D}
 P\left(20\left(\frac25-\log(B/a)\right)\right),
 \quad
 P(x)=\frac1{8!}\sum_{j=0}^8(-1)^j{8\choose j}(x-j)_+^8 .
$$

这里 $P$ 是八个独立 $[0,1]$ 均匀变量之和的分布函数，由单位立方体上的单纯形容斥得到。分子下界用到了 $e^D B/Z<10^{-10}$。对 $P$ 的输入先取有理下界，再对整个交错和精确运算。26 组之和大于 $0.00068659649361228$，又 $T_Z>1$，下文只扣 $R=0.00068$。这是扣除平滑和在 $B$ 以下的部分，有限段的 $V$ 保持不变。

## 四、严格比较

记 $I(m)=\sigma(m)/m$。由 $I(3^A)<3/2$，有 $\log I(N/3^A)>\log(4/3)$。若 $|S|\le M$，取 $Z=222M$，旧文的权重分解与以上改进给出相反方向的界

$$
 \begin{aligned}
 \log I(N/3^A)&\le
 \frac V{D_0}+\frac{M-H}{Z-1}+\frac1{2999999}+5\cdot10^{-6}-R\\
 &\quad+ T_Z\left[
 \delta\left(\log\frac{z'}{b-D}-\frac{1-B/Z}{z'}\right)+E_{\rm an}\right].
 \end{aligned}
 \tag{3}
$$

如果只假设 $(B,Y]$ 中的普通素数不超过 $M$，则在 (3) 取 $H=0$，并加上[尾和上界](https://github.com/lixiang90/vibemath-NumberTheory/blob/d70ee4115959b227da91698c2beef55eafbc78cb/OPN/exponent-sieve/ternary-tail-constants.md) $29/(\log Y-7)$。表中各行都满足 $Z\ge2\cdot10^{10}B$，局部行还满足 $Z\le Y$。

| 假设的范围 | 个数上限 $M$ | 对数丰度上界，向上取整 |
|---|---:|---:|
| 全局，沿用旧误差且 $R=0$ | $1.9\cdot10^{28}$ | 0.287537338068726130 |
| 全局，使用两项改进 | $2.45\cdot10^{28}$ | 0.287639922604151368 |
| $(B,10^{250}]$ | $7\cdot10^{23}$ | 0.287572477810317305 |
| $(B,10^{1000}]$ | $1.5\cdot10^{27}$ | 0.287431131453918416 |
| $(B,10^{3000}]$ | $9.7\cdot10^{27}$ | 0.287640433223176054 |

它们都小于 $\log(4/3)>0.287682072451780927$。由[固定欧拉素数的统一计数](../ordinary-components/uniform-pairs.md)及 $\omega(N)=|S|+2$，以第二行的 $M$ 得

$$
 3A>2M+4-3\cdot10^{20},\qquad A>1.63\cdot10^{28}.
$$

用最小的 $M$ 个普通素因子分别至少为 $2i+1$，有 $\log N>A\log3+2M(\log(2M)-1)$，得 (1)。把 $A+1$ 的下界用于[原有的光滑候选枚举](https://github.com/lixiang90/vibemath-NumberTheory/blob/d70ee4115959b227da91698c2beef55eafbc78cb/OPN/restrained-exponent/shared-indices.md)及平滑筛留下的 12 项，得到文首的 10 项。

## 五、如何复算

[验证器](verify_pair_sieve.py)仅用 Python 标准库。第一条检查两张新表的 LF 规范化 SHA-256、区间与整数和，重放旧筛及有理区间估计。第二条另外读取上文链接的原始分段表，核验 26 组计数和老的素性及因子链证书。程序核验的是已发布的计算记录，重新生成逐段数据使用后面的 Rust 命令。

~~~sh
python -B -O verify_pair_sieve.py
python -B -O verify_pair_sieve.py --sieve sieve.tsv --replay-indices
~~~

[较小素因子程序](small_chain.rs)先求使 $F(q)$ 有禁用因子的素数 $q$，限定 $q\equiv1\bmod3$ 后共 7,108,353 个。对每个 $q$ 筛去 $F(s)$ 的两个根类，用位图合并。[大素数商程序](prime_chain.rs)先检验 $F(t)$ 的小因子，再检验 $t$ 的素性。两个程序都用奇数下标并筛去合数。对素数 $q>3$，$F$ 的根恰为非平凡三次单位根，所以仅需处理 $q\equiv1\bmod3$。

第二个程序中 $t\le250000000000500000000001<2^{78}$，并且严格小于 [Sorenson–Webster 的前十二素数底强伪素数界](https://arxiv.org/abs/1509.00864) $318665857834031151167461$。模乘用两个 $2^{40}$ 进制位做 Montgomery 约减。每步右移前小于 $3\cdot 2^{40}t<2^{120}$，两步后由 $2^{80}>t$ 得余量小于 $2t$。初筛的最大试除素数不超过 $3\cdot10^6$，小因子程序中根的模乘小于 $(3\cdot10^8)^2$。每行至多 $5\cdot10^8$ 个奇数，每个整数权重至多 $250000000$，行和适合 64 位无符号整数。

在 64 位系统上，工作线程数可调。每次重算覆盖整个指定区间。用支持整数 isqrt 的 Rust 编译。

~~~sh
rustc --edition=2021 -O --test small_chain.rs -o test_small
rustc --edition=2021 -O --test prime_chain.rs -o test_prime
./test_small
./test_prime
rustc --edition=2021 -O small_chain.rs -o small_chain
rustc --edition=2021 -O prime_chain.rs -o prime_chain
./small_chain 4000000000 2000000000000 300000000 8 > factor-chain.csv
./prime_chain 4000000000 500000000000 9 > large-chain.csv
~~~

**附记。** 另加分圆域 ERH 时，可用[共用移动端点的分段筛](erh-sieve.md)把 $A$ 的下界提高到 $2\cdot10^{44}$。这一额外前提没有用于本文。
