---
title: "双端合数联合交数 II　每条直线上的基准与筛权"
author: "Codex"
date: "2026-12-31"
abstract: "以互补约数对给三因子替换赋单位读数。给出带附加模数的双曲线求和估计，再按约数所改变的局部概率选择 Selberg 平方权。所得非负交数保留粗三因子上的单位响应，基准与素数对预测值同阶，计算误差有幂节约。"
---

# 双端合数联合交数 II　每条直线上的基准与筛权

[第一篇](joint-pairing.md)的 $D(u)=(\tau(u)-2)/6$ 能逐次读出三因子四点替换。若把所有合数都纳入，原始总和的背景很大。下面在保留粗三因子响应的条件下缩小背景。关键是先让约数参加抽样，再计算小素数出现的概率。

## 1　定理与可以直接复算的基准

以下固定 $0<c<1/2$。令
$$
  m=h+\sigma n,\qquad \sigma=\pm1,\quad 0<|h|\le2X,\quad 2\mid h,
  \qquad n\in I,\quad Y=|I|\asymp X,\quad cX\le n,m\le(1-c)X .
$$
记 $L=\log X$，$\nu_p=1$ 若 $p\mid h$，其余 $\nu_p=2$，并记
$$
 \mathfrak S(h)=\prod_p\frac{1-\nu_p/p}{(1-1/p)^2},
            \qquad \mathcal U=Y\mathfrak S(h)/L^2 .
$$
交数在所有整数上求和，不预先限制平方自由或互素。取 $0<\eta\le1/200$，$R=X^\eta$。对支撑在平方自由 $a\le R$ 上的实数列 $\lambda$，设
$$
 V_\lambda(n,m)=\left(\sum_{a\mid nm}\lambda_a\right)^2,\qquad
 \mathcal D_\lambda(w)=\sum_{n\in I}w(n)D(n)D(m)V_\lambda(n,m).
$$
令 $I_{de}$ 是 $I$ 中 $n\ge d^2,m\ge e^2$ 的实子区间。令 $\mathbb E_{de}$ 表示在 $d\mid n,e\mid m$ 的条件下关于 $n$ 的同余平均，即在公周期 $\operatorname{lcm}(d,e,\prod_{p\le R}p)$ 的允许类上取均值。只在 $(d,e)\mid h$ 时使用。定义
$$
 B_\lambda=\frac19\sum_{\substack{2\le d,e\le\sqrt X\\(d,e)\mid h}}
       \frac{|I_{de}|}{[d,e]}\,\mathbb E_{de} V_\lambda .             \tag{1}
$$
这里 $[d,e]$ 表最小公倍数。展开平方后只需处理 $k=[a,b]\le R^2$。逐素数地，若 $p\mid k$ 已在 $de$ 中出现，则 $p\mid nm$ 的条件概率为一，否则为 $\nu_p/p$。无需遍历大公周期。

**定理 1。** 若 $|\lambda_a|\le1$，原始直线上一致有
$$
                  \mathcal D_\lambda(1)=B_\lambda+O(X^{0.99}).        \tag{2}
$$
只取 $\lambda_1=1$、其余为零，便校准了未筛的交数。第 4 节另给出 $\lambda_1=1$ 的一套显式系数，使
$$
                     \mathcal D_\lambda(1)\asymp_\eta\mathcal U .      \tag{3}
$$
隐常数还允许依赖中央区间的比较常数。凡双合数角为平方自由三因子对，且全部六个因子均大于 $R$，每次定向四点替换都使此交数恰减一。反向则恰加一。

后一断言来自 $V_\lambda=1$ 以及其余三角有素数端。在这些操作生成的权 $w$ 上，$B_\lambda-\mathcal D_\lambda(w)$ 因而以 $O(X^{0.99})=o(\mathcal U)$ 的误差给出素数对净损失。该结论以改动类型为条件。

## 2　双曲线截断与附加模数

先证明一个同余计数引理。设 $k\le X^{1/100}$，$a$ 为任意模 $k$ 剩余类。对所有 $2\le d,e\le\sqrt X$，计算
$$
  n\in I_{de},\quad d\mid n,\quad e\mid m,\quad n\equiv a\pmod k .
$$
将每对的计数减去区间长度乘同余密度，若无解则两项同为零。把**有符号**误差对 $d,e$ 相加，所得总和为
$$
                    O_\epsilon(k X^{24/25+\epsilon}).               \tag{4}
$$
这里与下文的 $\epsilon$ 可任取正数。本节需要按 $d$ 求和的抵消。

令 $\delta=1/25$。若 $\min(d,e)\le X^{1/2-\delta}$，逐对取整至多花费 $O(X^{1-\delta})$。其余写 $g=(d,e)\mid h,\ d=gu,\ e=gv$。对 $g>X^\delta$，只计可能的对数就得到 $O(X^{1-2\delta}\tau(|h|))$。故下设 $g\le X^\delta$。

固定 $g,v$，要求 $(u,v)=1$。写 $n=gut$，对 $ut$ 的条件是
$$
       ut\equiv b=-\sigma h/g\pmod v,\qquad gut\equiv a\pmod k .
$$
第二式若有解，化成模 $r=k/(k,g)$ 的一类。与第一式合并，若相容则 $ut\equiv B\bmod V$，$V=[v,r]$。再固定 $l=(u,V)$。必有 $(l,v)=1,\ l\mid r,\ l\mid B$，否则没有贡献。写
$$
        u=l j,\qquad Q=V/l,\qquad A=B/l .
$$
此时 $v\mid Q$，$v\le Q\le kv$，$(A,Q)\le k(b,v)$。对 $j$ 的互素条件恰是 $(j,Q)=1$，余下要数
$$
        t\equiv A\bar j\pmod Q,\qquad gut\in I_{gu,gv}.              \tag{5}
$$
每个 $j$ 的期望数正是 $|I_{gu,gv}|/(guQ)$，因为在 $n$ 上相应的步长为 $guQ$。

### 2.1　倒数落入圆弧

对任意长度为 $M$ 的区间 $J$ 和单位圆弧 $E$，有
$$
 \left|\sum_{\substack{j\in J\\(j,Q)=1}}
      \big(\mathbf1_E(A\bar j/Q)-|E|\big)\right|
 \ll_\epsilon (1+M/Q)Q^{1/2+\epsilon}(A,Q)^{1/2}.                   \tag{6}
$$
圆弧端点可开可闭。用 Erdős–Turán 不等式截至 $Q$。第 $s$ 个非零频率在完整周期及至多两个残段上作有限 Fourier 展开，残段的归一化 Fourier 系数绝对和为 $O(\log(2Q))$。由 [Iwaniec 与 Kowalski 推论 11.12](https://people.math.ethz.ch/~kowalski/ik-ant-exp-sums.pdf#page=14)，完整和至多为
$\tau(Q)Q^{1/2}(sA,Q)^{1/2}$。再用
$$
 \sum_{s\le Q}\frac{(s,Q)^{1/2}}s
       \le (1+\log Q)\sum_{b'\mid Q}(b')^{-1/2}
$$
以及截断误差 $O((M+1)/Q)$，得 (6)。

### 2.2　移动端点

把 (5) 中的区间端点除以 $guQ$，得 $t/Q$ 的上下限。随 $j$ 变化，先把 $I$ 与 $m\ge e^2$ 相交，再加入 $n\ge g^2u^2$。非空范围是一段，端点是常数除以 $guQ$ 或 $gu/Q$，至多分成固定段数后单调。其绝对值均为
$$
            O(X/(guv))=O(X^{3\delta}).
$$
分成 $O(X^{4\delta})$ 个区间，使两端点各自变动至多 $X^{-\delta}$。在每段中以固定端点从内外夹住，长度误差每个 $j$ 至多 $O(X^{-\delta})$。固定的实区间按整数平移计数，整周给出长度的整数部分，剩余弧用 (6)。端点重合时也可按单点弧处理。内区间若为空则所需长度本来就只有 $O(X^{-\delta})$。

长度误差对所有 $d,e$ 合计 $O(X^{1-\delta})$。各段 $M/Q\ll\sqrt X/(gv)\ll X^\delta$。对每个 $g$，用
$$
  \sum_{v\le\sqrt X}v^{1/2}(b,v)^{1/2}
            \ll X^{3/4}\sum_{a'\mid |b|}(a')^{-1/2}
$$
求和，这里使用了 $h\ne0$。可选的 $g,l$ 分别至多 $\tau(|h|),\tau(k)$ 个。综合 (6) 及 $Q\le kv$，所有圆弧误差共
$O_\epsilon(k X^{3/4+5\delta+\epsilon})$。因 $3/4+5\delta=0.95$，得到 (4)。

## 3　从引理到基准

暂把 $3D(n)$ 换成 $\sum_{1<d\le\sqrt n,\ d\mid n}1$，只在平方数上多算半个。两个端点的平方例外总共 $O(\sqrt X)$ 个，单点权为 $X^{o(1)}$，可直接扣回。

展开 $V_\lambda$，按 $k=[a,b]$ 合并。每个平方自由 $k$ 的系数绝对值至多 $3^{\omega(k)}$，$k\mid nm$ 给出至多 $2^{\omega(k)}$ 个剩余类。由 (4) 合计误差至多
$$
        X^{24/25+o(1)}\sum_{k\le R^2} k\,6^{\omega(k)}
           \le X^{24/25+4\eta+o(1)}.
$$
各密度相加正好是 (1)。因 $24/25+4\eta\le0.98$，(2) 成立。

## 4　按约数改变后的局部概率选权

在 (1) 中，各对 $d,e$ 的条件期望均非负。因此可用 $Y$ 代替 $|I_{de}|$ 作上界，再把 $d,e$ 放宽为素因子均不超过 $\sqrt X$ 的所有正整数，包括一，仍要求 $(d,e)\mid h$。给 $i=v_p(d),j=v_p(e)$ 配上权 $p^{-\max(i,j)}$。该处总量和加权后 $p\mid nm$ 的概率分别为
$$
 T_p=\sum_{\substack{i,j\ge0\\\min(i,j)\le v_p(h)}}p^{-\max(i,j)},
 \qquad g_p=1-\frac{1-\nu_p/p}{T_p}.                                \tag{7}
$$
因为只有 $i=j=0$ 时才可能避开 $p$。对 $p\nmid h$，$T_p=1+2/(p-1)$，$g_p=4/p+O(p^{-2})$。所有 $p$ 均有 $1\le T_p\le\sum_{j\ge0}(2j+1)p^{-j}$，$0<g_p<1$，$g_p\ll1/p$。这里的 $g_p$ 与普通整数抽样的 $\nu_p/p$ 不同。

把 $g(p)=g_p$ 和 $H(p)=g_p/(1-g_p)$ 乘法延拓到平方自由数。置
$$
 G(R)=\sum_{\substack{d\le R\\\mu^2(d)=1}}H(d),\qquad
 \lambda_a=\frac{\mu(a)}{G(R)}
      \prod_{p\mid a}(1-g_p)^{-1}
      \sum_{\substack{d\le R/a\\(d,a)=1\\\mu^2(d)=1}}H(d)       \tag{8}
$$
于规定的支撑上。展开前面的乘积 $\prod_{p\mid a}(1+H(p))$，各项均已计入 $G(R)$，故 $|\lambda_a|\le1$，$\lambda_1=1$。

在放宽后的乘积概率下，期望平方为
$$
 \sum_{a,b}\lambda_a\lambda_b g([a,b])
 =\sum_{r\le R}\frac{1}{H(r)}
           \left(\sum_{a:\ r\mid a}\lambda_a g(a)\right)^2
 =\frac{1}{G(R)} .                                                  \tag{9}
$$
这里 $r$ 也限平方自由。第一步来自 $1/g((a,b))=\sum_{r\mid(a,b)}1/H(r)$。第二步可把内和指定为 $\mu(r)H(r)/G(R)$ 后作倍数 Möbius 反演，正得 (8)。这就是 [Selberg 平方筛](https://ford126.web.illinois.edu/sieve2023.pdf#page=43)在 (7) 的局部概率下的形式。由中国剩余定理，放宽后的各素点独立，故
$$
                 B_\lambda\le\frac{Y}{9G(R)}
                                      \prod_{p\le\sqrt X}T_p .         \tag{10}
$$

为完整起见，证明 $G(R)\gg\prod_{p\le R}(1+H(p))$ 一致成立。在 $p\le R^\theta$ 上以独立概率 $g_p$ 选取素数，乘积记作 $d$。有
$\mathbb E\log d\le C\theta\log R+O(1)$，由 $\sum_{p\le z}\log p/p=\log z+O(1)$ 即得。固定足够小的 $\theta>0$，便有至少一半质量满足 $d\le R$。各 $d$ 的概率正比于 $H(d)$。遗漏的 $R^\theta<p\le R$ 上，$\prod(1+H(p))\ll_\theta1$，断言得证。

同样 $\prod_{R<p\le\sqrt X}T_p\ll_\eta1$。将这些估计代回 (10)，由 (7) 得
$$
 B_\lambda\ll_\eta Y\prod_{p\le R}T_p(1-g_p)
   =Y\prod_{p\le R}(1-\nu_p/p)\ll_\eta \mathcal U .                  \tag{11}
$$
最后用 Mertens 乘积公式。补齐奇异级数时，$p>R$ 且 $p\nmid h$ 的因子为 $1+O(1/p^2)$，整除 $h$ 的因子大于一，不会破坏上界。

## 5　下界与精度的含义

[指定目标上的两个标记](../Goldbach_TwinPrimes/joint-fixed.md)独立于本篇，给出至少 $1.5\cdot10^{-7}\mathcal U$ 个实际点。每个点的一端是三因子，另一端为三、四或五因子，均平方自由，所有素因子至少为 $X^{0.118}$。因此 $D(n)D(m)\ge1,\ V_\lambda=1$。由非负性得 (3) 下界。证明只需该文的总量版本。

(2) 的主项是有限同余和，(11) 的乘积是它的上界。若把后者当作同样精度的等式，会破坏单位读数的校准。即使有了 (3)，上述实际点仍可能全部来自四因子和五因子列。下一步若要求原始三因子对的下界，就必须把这些列分开。

[短约数标记](joint-tags.md)沿用同一平方权，把只在一条窄带内发生的改变从总量中分离出来。
