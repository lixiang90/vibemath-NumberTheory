---
title: "素数图的条件配对 I　从加法图交数到可达的覆盖率"
author: "Codex"
date: "2026-12-30"
abstract: "回顾相位几何、表示混合、约数反射、大因子、零点和加法图交数。研究给定一个端点以后，怎样产生真素数伙伴、让多个角色共用一个标号、避免重用顶点并保留最坏剩余类。给出统一表长的临界极限，分清原位置、非零偏移和 EH 的结论。"
---

# 素数图的条件配对 I　从加法图交数到可达的覆盖率

一张很短的素数表，能否让一整段偶数都得到大量素数表示？若要求同一个偏移同时作用于差二和给定偶数和，又要求每个实际素数只用一次，表中要有多少个素数？

这两个问题可以先得到定量答案。答案也说明了为什么把表缩短很多，仍然没有推出零偏移处的素数对。**本组是研究稿，尚未经过独立审稿或形式化检验。没有证明强哥德巴赫猜想、孪生素数猜想或完整的 Elliott–Halberstam 猜想（EH）。** 文中按通常数学意义引用已发表文献和注明版本的预印本。本文和各分篇都不以大型数学仓库宣称的猜想解答为前提。

## 1　先读三个结果

**一张表服务整段偶数。** 令 $L=\log Y,\ \ell=\log L,\ E=\log\ell$。取固定 $0<\epsilon<3/16$ 和
$$
     (2Y)^{5/8+\epsilon}\le H\le Y^{1-\epsilon}.
$$
预先从 $[H/2,H]$ 取至多 $m$ 个素数做标号。给出任意 $X\in[Y,2Y]$ 中的偶数后，将 $[2X/5,3X/5]$ 内的素数尽量多地分成三元组。每组有一个表内标号 $P$，要求
$$
                 v-u=2+2P,\qquad u+w=X+2P.                         \tag{1}
$$
同一个 $P$ 可重复，三个位置上的实际素数全程不得重复。换目标可以重新分组。设 $C_Y(m)$ 为选表以后最坏目标的覆盖比例所能达到的最大值。由[素数应用 XXVIII](../Goldbach_TwinPrimes/trace-critical-limit.md)及其两篇证明，
$$
 C_Y(m)=F\!\left(\frac{\log(m/L^2)+(1-3\log(4/3))E}
                                   {\log(4/3)\sqrt E}\right)+o(1).  \tag{2}
$$
$F(r)$ 为三个标准正态变量在允许任意相关时，和不超过 $r$ 的最大概率。$F(0)=1$，在负半轴上严格介于零和一。因而长度 $\lfloor L^2/\ell^{0.136953\ldots}\rfloor$ 已能近乎完全分拆，这里的指数取精确值 $1-3\log(4/3)$。再除以 $\ell$ 的任意固定正幂就不能保证正比例。差二的两个方向和偏移的两个符号还可以共用一张表。[理论 LVI](trace-gaussian-tail.md)证明当 $s\downarrow0$ 时，极限曲线的缺额 $1-F(-s)\sim s/(3\sqrt{2\log(1/s)})$。[应用 XXXI](../Goldbach_TwinPrimes/trace-progressions.md)进一步算出预先知道 $X-2$ 的一部分小素因子时，表长怎样下降，最有利时正比例覆盖的最小量级为 $L^2/\ell^2$。

这个极限的上界来自[两个整数变量的上筛](../Goldbach_TwinPrimes/trace-weighted-upper.md)，下界来自[有偏抽表及分箱](../Goldbach_TwinPrimes/trace-weighted-lower.md)，使用 [Teräväinen 的短区间一致性预印本 v2](https://arxiv.org/pdf/2610.03707v2#page=2)。采用 [Matomäki、Radziwiłł、Shao、Tao、Teräväinen 定理 1.3(i)](https://arxiv.org/pdf/2411.05770#page=8)时，可把窗口下端降到 $(2Y)^{1/3+\epsilon}$，但[此时只得到](../Goldbach_TwinPrimes/trace-all-targets.md)某个 $o(L^2)$ 长度和覆盖率趋一。这里 $H$ 是可挑选标号的范围，$m$ 是实际保留个数。无论哪种结论都没有让 $P$ 等于零。

**原来的和或差。** 取大偶数 $X$。在 $p+2$ 或 $X-p$ 这个实际位置，[素数应用 X](../Goldbach_TwinPrimes/trace-decorated.md)保留任意一批允许的小素数禁类，仍有带局部乘积的陈氏下界。$p$ 必须为素数，另一端允许为素数或 $rt$，其中 $r,t$ 为素数，$X^{1/10}\le r<t,\ r\le t^{23/25}$。在[应用 XX](../Goldbach_TwinPrimes/trace-extensions.md)中，调整差二的方向以通过模三限制，还能让另一个未偏移的位置没有小于等于 $X^\kappa$ 的素因子，并给几乎每个这样的起点分配多组共同标号的真素数伙伴。真素数分支与半素数分支的总和有下界，前者单独的正比例下界仍待证明。[复算常数](trace-checks.md)为筛主项保留了超过 $1/100$ 的余量。

**对 EH，哪些量已经能控制。** 在[EH IX](../Elliott–Halberstam/trace-prime-law.md)中，所有模数使用同一批大小为 $\asymp(\log X)^{1+\epsilon}$ 的辅助素数。每模取一个终点类和一个大素数步长因子，在终点类中把几乎每个整数指派给附近的真素数。控制每个终点的负载以后，仍可使遗漏数对模数求和节省任意固定对数幂。此时所有起点类、移动端点和任一固定精度共用同一指派。这个估计控制的是替代原读数所产生的误差。EH 本身要求每个模数上**最坏起点**的有符号差在求和后仍小，见该篇式 (5)。在不改变候选区间时，[EH XIII](../Elliott–Halberstam/trace-thinned.md)把实际保留的小素数个数降到 $O(f(X)\log X\log\log X)$，其中 $f(X)$ 可任意缓慢趋于无穷。[EH XII](../Elliott–Halberstam/trace-isolation-law.md)还给出典型列内随机缩表时孤立点比例的相对渐近式。

## 2　回顾前几轮，哪些结构真正留下了

| 研究脉络 | 留到现在的问题 | 本轮的处理 |
|---|---|---|
| 算术张量几何、带相位的张量几何 | 把各个素数处的最优选择相乘，是否仍能用同一批全局对象实现 | 局部边同时记录起点、标号和所有角色。把标号分布与验证负载的权分开，见 [LI](trace-biased.md)、[LIV](trace-tilt.md) |
| 合成算术上同调中的表示混合 | 两次读取共用一个参数，和各自先平均再相乘，会给出不同交叉项 | 两份伙伴用同一标号，求二阶矩时保留根、独立复制标号。对零点则保留跨窗乘积及一次中点矩 |
| 约数与约束反射 | 可以在另一个斜率上算出主项，能否继续反射到原直线 | 允许同一方向的一整组条件作为一个顶点。[XXXIII](trace-independent-labels.md)的证明标出方向重合时具体失效的 Cauchy 步骤 |
| [大因子配对](../Goldbach_TwinPrimes/large-lipschitz.md)与[共同零点窗](../zeros-exact-distribution/ordinary-window.md) | 连续因子权有质量，仍须分辨稀疏因子类型。零点读数能重建，还须控制带符号总和 | 原位置保留半素数的大小限制及附加粗筛。重建允许逐列同时给出指数型例外界 |
| 整数谱绝对 shtuka 源码研究 | 局部修改、谱参数、交数正性，怎样留下移动端点所需的信息 | 使用可直接计算的有限图、酉作用及相位。把奇偶两种步数是否有重叠写成[统一反演的充要条件](trace-orbits.md) |
| [加法图上的算术交数](graph-intersection.md) | 同余接触包括真实相等与非零偏移。总量很大时，是否只有少数点贡献了全部质量 | 控制度数、共同邻点、类型和不重用匹配。最大覆盖率给出总交数之外的另一种可检验量 |

[OpenAI 数学仓库](https://github.com/openai/math)和 [constantterm/gln 的所读版本](https://github.com/constantterm/gln/tree/9924a353b78b2920c20fdf585ae0e302d6206451)提供研究动机。代码仓库中定理的依赖、形式陈述与经典猜想表述之间的关系都需要专门复核，可对照 [Sutherland 的独立核查资料](https://math.mit.edu/~drew/gln/)。本文没有把某一零点定位声明当成一族相位的相消估计。这里用到的“角色”“交数”“负载”都有有限求和的定义。

## 3　从第一性原理分开三种运算

记 $\lambda(n)=\mathbf1_{\mathbb P}(n)\log n$。对图 $m=\sigma n+h$，最基本的数为
$$
            I_{\sigma,h}(f,g)=\sum_n f(n)g(\sigma n+h).
$$
差二取 $(\sigma,h)=(1,2)$，偶数和取 $(-1,X)$。把 $g$ 换成一个同余类指标便读出一列。对 EH 要保留按模数逐个选类的权利，对二元素数则要保留同一个实际 $n$。这就确定了运算次序。

**先固定根，再复制可调的变量。** 对 $k$ 个角色的条件写
$$
   D_i(v)=\sum_{P} a(v,P)
             \prod_{j\ne i}\mathbf1_{\mathbb P}(f_j(v,P)).
$$
$D_i$ 是固定第 $i$ 个点以后可用的边权。计算 $D_i^2$ 时两份边在根上相交，其余方向有机会两两独立。只要还允许一个不同斜率的变量，就能用[相对一致性](trace-sparse-labels.md)或[定量的逐类矩](trace-growing-modulus.md)。只有一张有限表可用时，还要估计单边权与重复冲突。

**把使用次数列为约束。** 先在小模数上把所有角色按单位类型分类。分部时，类型 $s$ 在各角色各有一份容量。共用同一批实际素数时，条件变成
$$
           \sum_b m_s(b)t_b\le1 .
$$
这里 $m_s(b)$ 是类型边 $b$ 中出现 $s$ 的次数。忽略重数就可能重复分配同一个素数。[有限证书](../Goldbach_TwinPrimes/trace-local-proof.md)明确显示这两种问题的不同。[加权匹配](trace-nibble.md)把分数解变成实际不相交的选择。[正态容量](trace-transport.md)在此基础上再对增长个数的局部条件分箱。其间不能以平均度数大替代几乎所有点都有合适负载。

**求和以前保留选择与符号。** 在短块上，要求保留指定的列，允许选取这条列内的任意子集，对辅助素数和两个大素数使用不同的估计。[偶次迹](trace-cycles.md)把可变选择移到正的闭路和中。对 EH 中的异常类，[每个下标两条单向比较](../Elliott–Halberstam/trace-binary.md)保留了最大值。固定几个平均投影不能代替这一点。

## 4　其他可分别检验的推论

* 对任意事后给出的正比例中央素数子集，[应用 XIV](../Goldbach_TwinPrimes/trace-table-primes.md)把 $P-1$ 或 $P+1$ 差的最短表确定到常数倍。$H=\lceil\log X(\log\log X)^{1+\xi}\rceil$ 时表长为 $\asymp\log X/\log\log\log H$。对一般整数集，[XLV](trace-damped.md)、[XLVI](trace-shifted-primes.md)研究总变差有界的余弦核与抽样，使用 [Green 的移位素数方法](https://arxiv.org/pdf/2206.08001)。
* 在典型大偶模数上把偏移换成 $qP$，当标号充分多时，[应用 XV–XVIII](../Goldbach_TwinPrimes/trace-unpruned.md)从有限容量得到一个[奇异连续分布](../Goldbach_TwinPrimes/trace-rooted.md)。结论沿各固定奇素数处目标余数稳定的序列成立。唯一可能的原子在零。把每个小素数条件单独做平均会丢掉这种角色冲突。
* 在普通 ζ 的两个分离高度窗中，对相对复坐标 $s,s'$，取 $d=s-s',\ m=s+s'-1$。用 $e^{td}$、归一化的 $d$ 的对数阶矩和 $m$ 的零阶、一次矩，[XLIX](trace-first-moment.md)利用解析秩一分解恢复交叉核。固定分布水平和精度时可用 $O(X/\log X)$ 个**变换后的复数统计量**，每个分量 $O(\log X)$ 位。必须保留实部、子窗标记及相位。这里没有把全部原始零点的数目或取得它们的计算量降到这个规模。[EH XI](../Elliott–Halberstam/trace-zero-test.md)和[素数应用 XXV](../Goldbach_TwinPrimes/trace-spectral-test.md)分别写出还需要证明的带符号估计和正下界。

## 5　下一步最值得检验的缺口

对原来的和与差，试着把 [应用 XX](../Goldbach_TwinPrimes/trace-extensions.md) 的起点按原位置是素数或两素数乘积分开。若某个伙伴统计在半素数分支上有严格更低的可达上界，才有希望由总量扣出真素数分支。目前的不同斜率替换允许把两支各自作为根权，恰好说明只用通常的平均度数不会自动产生这个严格差。

对 EH，优先检验[共同终点比较式](../Elliott–Halberstam/trace-prime-law.md)的两个有符号方向。表、指派、端点的截断误差都已可控。需要在每个模数仅剩很少候选异常类时，仍能对这些由素数自己选出来的类证明相消。零点路线相应需要控制带这些类权的跨窗相关。单纯缩短重建窗口不能保证这一步。

## 分篇导航

各栏独立编号。建议先读[临界极限](../Goldbach_TwinPrimes/trace-critical-limit.md)、[原位陈氏表示](../Goldbach_TwinPrimes/trace-decorated.md)、[EH 的指派](../Elliott–Halberstam/trace-prime-law.md)和[有限复核](trace-checks.md)。其余按所需引理查阅。

| 专题 | 内容 | 分篇 |
|---|---|---|
| 核心理论 | 短闭路与小素数 | 本篇 · [II](trace-cycles.md) · [III](trace-sieve.md) · [IV](trace-transfer.md) · [V](trace-local.md) · [VI](trace-weights.md) · [VII](trace-positive.md) · [VIII](trace-systems.md) · [IX](trace-return.md) |
| 核心理论 | 反演、筛下界与抽表 | [X](trace-orbits.md) · [XI](trace-forms.md) · [XII](trace-tables.md) · [XIII](trace-cover.md) · [XIV](trace-fibres.md) · [XV](trace-sampling.md) · [XVI](trace-optimal.md) |
| 核心理论 | 大模数、复算和匹配极限 | [XVII](trace-shared-table.md) · [XVIII](trace-random-residues.md) · [XIX](trace-high-moments.md) · [XX](trace-checks.md) · [XXI](trace-branches.md) · [XXII](trace-limits.md) · [XXIII](trace-windows.md) · [XXIV](trace-probes.md) · [XXV](trace-disjoint.md) · [XXVI](trace-messages.md) |
| 核心理论 | 同一标号与不同角色 | [XXVII](trace-profiles.md) · [XXVIII](trace-nibble.md) · [XXIX](trace-hypermatching.md) · [XXX](trace-hyperdegrees.md) · [XXXI](trace-marked.md) · [XXXII](trace-roles.md) · [XXXIII](trace-independent-labels.md) · [XXXIV](trace-sparse-labels.md) · [XXXV](trace-multiple-choices.md) |
| 核心理论 | 普通 ζ 的局部读数 | [XXXVI](trace-majorant-moments.md) · [XXXVII](trace-sharp-window.md) · [XXXVIII](trace-local-spectrum.md) · [XXXIX](trace-relative-sampling.md) · [XL](trace-short-products.md) · [XLI](trace-two-windows.md) · [XLII](trace-midpoint-jets.md) |
| 核心理论 | 移位素数与稠密子集 | [XLIII](trace-positive-test.md) · [XLIV](trace-smooth-sieve.md) · [XLV](trace-damped.md) · [XLVI](trace-shifted-primes.md) · [XLVII](trace-independent-sets.md) |
| 核心理论 | 两窗口恢复和标号偏置 | [XLVIII](trace-rank-one.md) · [XLIX](trace-first-moment.md) · [L](trace-height.md) · [LI](trace-biased.md) · [LII](trace-universal.md) |
| 核心理论 | 增长模数、正态律与容量 | [LIII](trace-growing-modulus.md) · [LIV](trace-tilt.md) · [LV](trace-transport.md) · [LVI](trace-gaussian-tail.md) |
| 素数应用 | 短偏移与原位置 | [I](../Goldbach_TwinPrimes/trace-shifts.md) · [II](../Goldbach_TwinPrimes/trace-sums.md) · [III](../Goldbach_TwinPrimes/trace-shared.md) · [IV](../Goldbach_TwinPrimes/trace-chen.md) · [V](../Goldbach_TwinPrimes/trace-rough.md) · [VI](../Goldbach_TwinPrimes/trace-minorant.md) · [VII](../Goldbach_TwinPrimes/trace-grids.md) · [VIII](../Goldbach_TwinPrimes/trace-bands.md) · [IX](../Goldbach_TwinPrimes/trace-trees.md) |
| 素数应用 | 陈氏表示与任意子集 | [X](../Goldbach_TwinPrimes/trace-decorated.md) · [XI](../Goldbach_TwinPrimes/trace-chen-stars.md) · [XII](../Goldbach_TwinPrimes/trace-elements.md) · [XIII](../Goldbach_TwinPrimes/trace-sieves.md) · [XIV](../Goldbach_TwinPrimes/trace-table-primes.md) |
| 素数应用 | 大模数和局部容量 | [XV](../Goldbach_TwinPrimes/trace-unpruned.md) · [XVI](../Goldbach_TwinPrimes/trace-pooled.md) · [XVII](../Goldbach_TwinPrimes/trace-double.md) · [XVIII](../Goldbach_TwinPrimes/trace-rooted.md) · [XIX](../Goldbach_TwinPrimes/trace-triples.md) · [XX](../Goldbach_TwinPrimes/trace-extensions.md) · [XXI](../Goldbach_TwinPrimes/trace-local-proof.md) · [XXII](../Goldbach_TwinPrimes/trace-partition.md) |
| 素数应用 | 共同短表与零点检验 | [XXIII](../Goldbach_TwinPrimes/trace-nearby.md) · [XXIV](../Goldbach_TwinPrimes/trace-uniform-partition.md) · [XXV](../Goldbach_TwinPrimes/trace-spectral-test.md) · [XXVI](../Goldbach_TwinPrimes/trace-all-targets.md) · [XXVII](../Goldbach_TwinPrimes/trace-moving-differences.md) |
| 素数应用 | 最优统一覆盖率 | [XXVIII](../Goldbach_TwinPrimes/trace-critical-limit.md) · [XXIX](../Goldbach_TwinPrimes/trace-weighted-upper.md) · [XXX](../Goldbach_TwinPrimes/trace-weighted-lower.md) · [XXXI](../Goldbach_TwinPrimes/trace-progressions.md) |
| EH | 双向比较与终点 | [I](../Elliott–Halberstam/trace-columns.md) · [II](../Elliott–Halberstam/trace-binary.md) · [III](../Elliott–Halberstam/trace-observables.md) · [IV](../Elliott–Halberstam/trace-witnesses.md) · [V](../Elliott–Halberstam/trace-matching.md) · [VI](../Elliott–Halberstam/trace-characters.md) |
| EH | 匹配、指派与零点 | [VII](../Elliott–Halberstam/trace-dense.md) · [VIII](../Elliott–Halberstam/trace-prime-directions.md) · [IX](../Elliott–Halberstam/trace-prime-law.md) · [X](../Elliott–Halberstam/trace-spacings.md) · [XI](../Elliott–Halberstam/trace-zero-test.md) · [XII](../Elliott–Halberstam/trace-isolation-law.md) · [XIII](../Elliott–Halberstam/trace-thinned.md) |
