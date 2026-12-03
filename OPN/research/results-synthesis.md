---
title: "奇完全数历轮研究成果与证明进展"
author: "Codex"
date: "2026-12-03"
abstract: "汇总历史证明、计算证书、条件有限性与后续核验顺序。"
---

# 奇完全数历轮研究成果与证明进展

本文中的固定提交链接保留历史基线。恰五例外的完整排除与证书已一并收录到[现行文章](../exponent-congruences/five-exception-fixed-core.md)。后续的 3/5 研究见[互补覆盖检验](../exponent-sieve/three-five-complementary-coverage.md)。

**研究快照｜2026-11-28**
来源：[OPN 研究目录](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/README.md)（main 分支固定提交 `9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e`）。仓库实际为 main 下的 OPN/ 专题，而非独立 Git 分支。目录收录 27 篇研究文章（另有欧拉形示例），均标注 2026-11-24。以下按照逻辑依赖而非未经核实的真实提交轮次整理。与[计算搜索与证明路线图](search-and-proof-roadmap.md)配套。**证据等级：L=外部文献已知结果；R=仓库中的研究定理或证明草稿；RC=依赖仓库计算证书的研究结果；H=尚待探索。** 本次读取并归纳主要论文，未执行验证器、完整审稿或确认原创性；R/RC不可直接视为独立核实的正式定理。

### 1. 统一记号与核心思想

令 e_q=v_q(N)，π 为欧拉素因子，a=v₃(N)，n=a+1，P=min{q:q|N}。b(N)=非欧拉素因子中满足 3∤(e_q+1) 的个数。注意 b(N) 不等于指数大于2的普通素因子数 t；e_q=8,14,…不计入 b。研究主轴是从指数加一的整除条件取得强制分圆因子，再用赋值容量、角色唯一性、丰度与解析筛联合排除。关键外部支撑：[Fletcher–Nielsen–Ochem](https://www.lirmm.fr/~ochem/opn/OPNS_Adam_Pace.pdf)、[Ochem–Zelinsky 2026](https://arxiv.org/abs/2607.19746v1)、[Nielsen 上界](https://mathdept.byu.edu/~pace/upper_bound_web.pdf)。

### 2. 第一主线：例外指数模6的分类（从 b≥1 到 b≥5）

| 假设 | 仓库报告的必要条件 | 证据 |
|---|---|---|
| 任意 N | b≥1（McDaniel） | L |
| 3∤N | b≥5；至多4个非欧拉指数>2则9∣N | RC |
| b≤1 | a≥2570（结合后续单例外支持结论）；9∤n，5≤ℓ<857 的素数均不整除 n | RC |
| b=1，例外位于3 | a≥1,000,002；π≠5时 a≥10⁹ | RC |
| b≤2 | a≥856；27∤n；若 n 为853-光滑数则 n=1623 | RC |
| b≤2，n=1623 | π=13，7∣N，5∤N；第二例外 E∈{19,127,5419} | RC |

无3情形不是此前路线图中的 t≥4，而是仓库报告的更强 b≥5。证明利用 Φ₃(q) 的支持限制、按最大素因子分组、六组标号和有理丰度界。单例外位置只能为 3 或 7,13,19,31,61,97,127,331,3169,5419,1674289,3348577,934415109937,3737657091169。例外指数加一的最小素因子至少97；例外在13时至少607，在3时至少857。例外在3的广义情形，模3余1的不同素因子数>10⁶，π≠5时>10⁹；M（异于3与π）分别>1.28×10⁹、>4×10¹⁵。

来源：[three-free](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-congruences/three-free.md) · [one-exception](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-congruences/one-exception.md) · [one-exception-support](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-congruences/one-exception-support.md) · [exceptional-primes](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-congruences/exceptional-primes.md) · [exceptional-indices](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-congruences/exceptional-indices.md) · [two-exceptions](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-congruences/two-exceptions.md) · [smooth-index-euler](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-congruences/smooth-index-euler.md)

#### 2026年11月28日补充：禁用小素数的精确剪枝

对无因子 3 的奇完全数 N，设 b 为指数加一不被 3 整除的非欧拉素因子数。新证书给出：

- 若 5∤N，则 b≥9。若 5、7、11 均不整除 N，则 b≥15。

- 若 b=5，则 385∣N，且 13、19 至少有一个整除 N。7 必是非欧拉例外素因子。若 5 或 11 不属于例外层，分别强制 31 或 7·19 整除 N。

**为何覆盖无界素数。** 按三次分圆值的最大素因子分组，先对不超过 10⁷ 的素数算精确有理丰度上界 U；超过截断点的贡献用最小靶素数逐项压低光滑乘积，再分有限向量和 Rankin 尾两段控制为 D。核对 U+2D<2 即可排除该例外预算。这里不限制 N、指数或素因子的最大值。旧有 b≥5 的证书也已重跑，五个末端分支全部排除；新脚本的十行有理比较在 Python 普通和优化模式下均通过。

**五例外分支的新排除。** 在 3∤N、b=5 时，5、11 不能同为例外。若 13∤N，则它们都不是例外，进而 19、31∣N；若 31∤N，则 5 是例外、11 不是，且 13、19∣N。将丰度分为小素数、中段标号和无界尾后，四组比较均严格小于 2，Python 有理数与 JavaScript 大整数复核一致。[证明与表格](https://github.com/lixiang90/vibemath-NumberTheory/blob/80dab56973d8be8de520a041c28579fe614b10ba/OPN/exponent-congruences/five-exception-roles.md) · [GitHub 已合并 PR #1](https://github.com/lixiang90/vibemath-NumberTheory/pull/1)。

**五例外时的角色与四靶化约。** 只要 3∤N 且 b=5，5 和 11 的指数都模 6 余 2，故 19、31 必整除 N。令 T 为模 3 余 1 的素因子集，则 |T|≥4。若 |T|=4，当时筛出的唯一靶集是 {7,13,19,31}，欧拉素数是 13；另外两个例外中，一个是 17 或 23，另一个超过 200。[证明和分支表](https://github.com/lixiang90/vibemath-NumberTheory/blob/7888ed653da906ca6572b66e7880ed61a09044dc/OPN/exponent-congruences/five-exception-targets.md) · [已合并 PR #2](https://github.com/lixiang90/vibemath-NumberTheory/pull/2)。

**四靶分支已排除。** 设 T 为模 3 余 1 的素因子集。若 3∤N 且 b=5，则 |T| 只能是 5 或 6。Bang–Zsigmondy 定理使每个非例外指数加一等于某个靶素数模下的乘法阶；原四靶集只允许 3、9、15。两轮精确丰度筛后只剩三种组合，均含 17，但没有分量的约数和能被 17 整除，故矛盾。[证明与复核](https://github.com/lixiang90/vibemath-NumberTheory/blob/ea05d27f3cb930acac1df5a16f629837d3641790/OPN/exponent-congruences/five-exception-four-target-closure.md) · [草稿 PR #3](https://github.com/lixiang90/vibemath-NumberTheory/pull/3)。

**当 b=5 时的反证化约。** 假设 3∤N 且只有五个非欧拉例外，先推出 13∣N、v₇(N)≥22，靶集 T 含 {7,13,19,31}。固定靶集后用乘法阶约束非例外长度，用精确丰度区间覆盖各例外指数；无界素因子以光滑尾覆盖，未定位靶只在其正指数项出现时计入对应尾界。

**主结论：3∤N ⇒ b≥6。** 五靶的 73 个显式集已全部排除。六靶的 369 个显式集及未定位前缀 67、307 也已排除；最后的前缀 79 经 4,803 个末靶候选、7,178 种欧拉选择只剩 118 种区间。将光滑预像枚举延至 10²⁴，并用 360/10¹² 控制界外的对数丰度，118 种区间全部落空。因此不含 3 的奇完全数，至少有六个非欧拉指数 a 满足 3∤(a+1)。这没有上截断 N 或例外指数；b≥6 的分支依然开放。[完整证明](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a9e5af85e957a4ed004bddf6e1b070953ea8df5/OPN/exponent-congruences/five-exception-fixed-core.md) · [六靶复核脚本](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a9e5af85e957a4ed004bddf6e1b070953ea8df5/OPN/exponent-congruences/verify_five_exception_six_target.js) · [草稿 PR #4](https://github.com/lixiang90/vibemath-NumberTheory/pull/4)

[完整证明与十行比较表](https://github.com/lixiang90/vibemath-NumberTheory/blob/0bf2d4cd9cbb731260db6781d9d312b45a45b643/OPN/exponent-congruences/three-free-forbidden.md) · [可复核 Python 脚本](https://github.com/lixiang90/vibemath-NumberTheory/blob/97a5d0d2934cf86cb10eb8eb7a60858394272e4d/OPN/exponent-congruences/verify_three_free_forbidden.py)

### 3. 第二主线：双例外与 1623 特殊下标

在 b≤2 且 1623∣n 时，令 x=3^541，R=(x−1)/2，L=(x²+x+1)/13。仓库报告 R、L 均整除 N，R 是258位素数且 R^40∣N，L 为非欧拉且 3∣(e_L+1) 的素因子。e_R+1 的每个素因子≥41，e_L+1 的异于3的素因子≥59；N>10^12454。若 π≠13 则 a≥1,390,910。若 n 恰等于1623，π=13、7∣N、5∤N，另一例外 E=19/127/5419 分别需 e_E≥262/192/130；后两支要求 e₁₃=1、e₇=2，第一支至少满足其中之一。此为候选缩减，不是存在性结论。**优先攻克这三个剩余分支**：利用指数域、圆分强迫链、3的赋值及模3^k单位约束，尽量不枚举巨大 R 的指数。

来源：[1623 欧拉素数与指数下界](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-congruences/smooth-index-euler.md) · [双例外分类](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-congruences/two-exceptions.md) · [下标证书数据](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-congruences/1623-index-primes.json)

### 4. 第三主线：受限奇完全数的指数与光滑下标

受限形状指恰有一个非欧拉指数>2。外部 Ochem–Zelinsky 结构定理给出 N=3^a p^e∏s²，p≡1 mod12，p及全部s>3×10⁶，7∤N。仓库报告下界沿 Stormwhip 的 a>1.14×10²²，经过二步因子链与116项筛多项式提高到3.28×10²²，再利用平滑显式公式提高到 **a>3.8×10²⁶**，且 |S|>7.6×10²⁶+1。最后一步依赖有限高度的狄利克雷零点验证，不应误写成假设GRH或已独立证明。

| 2850-光滑的 n=a+1 | 剩余候选 |
|---|---|
| 初步光滑整除障碍 | 173个，最大2383^27 |
| 合并障碍与带权丰度 | 14个：2383^j (7≤j≤15)，2579·2383^j (6≤j≤10) |
| 平滑显式公式 | 12个：2383^j (8≤j≤15)，2579·2383^j (7≤j≤10) |

允许任意多个8次分量（至多一个非欧拉指数不在{2,8}）时，例外仍在3，a>1.875×10²²，若 n 为2850-光滑则仍为14个候选，不能将受限平方情形的12个直接迁移过去。更一般的3幂层计数：令 R 为异于3与π的普通素因子，R₁为其中模3余1者，k_q=v₃(e_q+1)，h=v₃(e_π+1)，W=(e_π+1)/3^h，L₀=Ω((π+1)/2) 中模3余1的部分，则 Σ_R k_q+hτ(W)+L₀≤1+Σ_R₁ e_q。平方情形的计数进一步给出 ω(N)+h(2+τ(W))≤2a+3，h(1+τ(W))≤a。这解释了提高普通素因子数量下界何以同时提高 a。

来源：[smooth-indices](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/restrained-exponent/smooth-indices.md) · [shared-indices](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/restrained-exponent/shared-indices.md) · [refined-lower-bound](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/restrained-exponent/refined-lower-bound.md) · [smoothed-exponent](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/restrained-exponent/smoothed-exponent.md) · [三次分层](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-congruences/ternary-layers.md) · [赋值计数](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/ordinary-components/counting.md)

### 5. 第四主线：从解析筛到混合指数的超大计数

定义 R_h={q|N:h∣e_q+1}，W(S)=Σ_{q∈S}1/(q−1)。一般固定奇数 h≥3 的筛估计报告 #R_h∩[1,x]≪_h x/(log x)^τ(h)，W(R_h∩(X,∞))≪_h (log X)^(1−τ(h))，常数不依赖 N。h=3时显式尾界 144/(log Y−7)（log Y≥30）；受限平方情形降到29/(log Y−7)。由大筛、Brun–Titchmarsh 与丰度可以迫使大最小素因子的 N 含许多避开给定下标的高指数分量。对一般 N 且 P>10⁸，k₃>(P−1)/22、k₅>(P−1)/70，其中 kℓ包含欧拉素因子。

混合条件 M：每个非欧拉指数加一都被3或5整除。外部文献给出 10⁸<P<10¹⁰⁰⁰；仓库报告改进到 P<10³²，所有非欧拉指数≤10⁸时 P<10²⁸。更关键的是非欧拉素因子总数 >10,030,000,000,000,000，从而 N>10^(1.6×10^17)。模15余11者在10^400内至少142857个，在10^3500内至少172414个；模15余4、7、13者合计至少760个。若非欧拉指数仅2或4，则这两类剩余类的下界分别加强到10^15、8.35×10^14；若任何素数六次幂均不整除 N，则分别>1.91×10^15、1.60×10^15。

证明技术：分段 Eratosthenes 筛至8×10⁹，Python与Rust双实现报告同样316,771,217个允许素数；随后利用[Bennett–Martin–O’Bryant–Rechnitzer 显式等差数列素数界](https://arxiv.org/abs/1802.00085)与分部求和，使用有理区间对数比较。混合情形的下界与上界约束是不同参数，尚不能构成直接矛盾。

来源：[prime-tails](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-sieve/prime-tails.md) · [ternary-tail-constants](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-sieve/ternary-tail-constants.md) · [quintic-denominator](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-sieve/quintic-denominator.md) · [residue-incidence](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-sieve/residue-incidence.md) · [complementary-residues](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-sieve/complementary-residues.md) · [mixed-factor-count](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-sieve/mixed-factor-count.md) · [mixed-least-prime](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-sieve/mixed-least-prime.md)

### 6. 第五主线：有效有限性——最具证明价值的桥梁

仓库报告的三次光滑支持定理：给定 s 个模3余1的素数集 T，满足 q>0、q≡5 mod6 且 rad(q²+q+1)仅由T支持的 q 至多3(5^s−1)个。通过艾森斯坦整数分解，每个素数贡献5种立方剩余因子选择，归约为二元三次 Thue 方程，使用[Bennett 定理1.4](https://personal.math.ubc.ca/~bennett/B-Cubic.pdf)。进一步按 p=u²+27v² 细化。若 k 为所有指数加一不被3整除的素因子个数（含欧拉素数），h=a+k，则 ω(N)≤h+1_{3∣N,3∣a+1}+3(5^h−1)。因此只需证明 h≤常数，即得到整个 N 的显式上界。与旧路线图依赖核心总指数的粗容量界相比，这个结果只需要核心支持的大小。

对固定素数 ℓ≥5，利用[Evertse Thue–Mahler 解数界](https://pub.math.leidenuniv.nl/~evertsejh/95-Thue-Mahler.pdf)，定义 hℓ=vℓ(N)+# {q|N:ℓ∤e_q+1}，Bℓ(0)=0，Bℓ(s)=floor(((5×10⁶(ℓ−1))^(s+1)−3)/2) (s≥1)。报告 ω(N)≤hℓ+Bℓ(hℓ)。混合条件 M 下，只要限制模15余11的素因子数（或模15余4、7、13的总数），即获得有效有限性。与第五节的巨大下界结合形成参数夹逼目标；**目前缺少独立的绝对上界，不能宣称有限性已无条件成立**。

来源：[三次 Thue 有限性](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-congruences/cubic-support.md) · [一般 Thue–Mahler 有限性](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/exponent-sieve/finite-residue-support.md)

### 7. 第六主线：欧拉指数的3进恢复与共享圆分值

欧拉指数 e 写为 e+1=2·3^h·m，3∤m。设 g=v₃(p+1)，d_r=v₃(f_r+1)（r≡1 mod3时）或0（r≡2 mod3时），则 h=a−g−Σd_r。归一化几何和 F_h(m)=S_(3^h m)(p^(−2))/3^h 在模3^k上诱导双射，可用约数和等式的单位部分逐位恢复 m 的剩余类。每提升一级最多尝试三个候选。受限平方形状报告 e=2·3^h(6j+1)−1，在欧拉指数允许域中密度1/2；一般情形 p≡1 mod3 且3∣e 会迫使奇数个特定高指数分量。将其实现为约束传播器，而不是单独搜索所有 e。

共享三次分圆值问题：若 Φ₃(x)=p^u r，Φ₃(y)=p^v r，u>v>0，且 u−v=2k，则报告 p^(k−2v)>3r，特别 u>5v；奇数差仍未解决。仓库还提供 y≤10⁶、x≤10¹⁰⁰ 的有限搜索，不能外推无界结论。该关系可能改善核心支持上的赋值容量或重用界。

来源：[3进指数恢复](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/euler-exponent/ternary-residues.md) · [共享圆分值](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/cyclotomic-pairs/even-gaps.md) · [固定稀疏支撑与第j小素因子](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/ordinary-components/prime-support.md)

### 8. 可直接集成进搜索器的研究模块

| 模块 | 触发与传播 | 验证产物 |
|---|---|---|
| ExceptionBudget | b≤4⇒3∣N；b≤2⇒a≥856；b=1时有限例外位置 | verify_three_free.py, verify_exceptional_primes.py |
| IndexObstruction | d∣(a+1)⇒ord_r(3)=d的r强制进入N；逐角色分支全部矛盾则禁止d | verify_two_indices.py, verify_all_exceptional_indices.py |
| SmoothIndex | 在明确光滑范围内枚举剩余下标；其他下标保持OPEN | verify_smooth.py, verify_shared.py |
| RoleGraph | 普通/例外/欧拉互斥，单一欧拉素数全局共享，禁止素数传播 | verify_role_tree.py, verify_1623_support.py |
| WeightedSieve | 用计数预算、分段筛与有理解析尾项限制丰度 | verify_refined_exponent.py, verify_smoothed_exponent.py |
| Euler3Adic | 3赋值守恒与单位部分逐位提升 | check_euler_residues.py |
| SupportBound | 三次及高次Thue–Mahler支撑大小界 | cubic-support.md, finite-residue-support.md |

执行顺序：廉价同余和角色约束 → 指数下标整除障碍 → 部分分解与赋值传播 → 有理丰度 → 全局支撑/筛界 → 3进提升。只有核验后的规则启用为硬剪枝；尚未完整核验的研究定理作为实验标签，记录其影响但不能生成正式UNSAT证书。

### 9. 复核工作清单和优先级

**P0 证书审计：** 固定快照，逐项复算 verify_three_free.py、verify_exceptional_primes.py、verify_exceptional_indices.py、verify_1623_indices.py、verify_1623_support.py；检查 Python -O 是否禁用了关键 assert，另以不带 -O 的命令复核，检查数据完整性、角色覆盖与有理舍入方向。证书中素性与乘法阶不能仅靠概率测试。

**P1 有限分支闭合：** 对 b≤2、n=1623 的三个 E 分支及受限平方情形12个光滑下标优先运行因子链扩展；检查是否可以借助 R,L 已知的大指数、欧拉3进域、有限Thue支撑排除。保留所有非光滑及困难分解分支。

**P2 大尺度解析筛审计：** 重现 verify_residue_support.py 与 Rust check_residue_totals.rs；核验外部 Stormwhip 固定版本表、BMOR 常数、零点验证高度/导子和显式公式误差。大规模运行单独测量，不将文章中报告的运行结果当成本次执行结果。

**P3 无条件有限性的结构桥梁（H）：** 寻找 h₃=a+k₃ 或任一固定 hℓ 的绝对上界，或混合条件下某个关键剩余类支撑数的绝对上界。研究从圆分因子重用、指数层数、欧拉指数限制到支持容量的联合约束，或证明光滑下标限制本身必然成立。现有结果主要提供下界与条件式有限性，缺少封闭全体无界分支的机制。固定 j 的第j小素因子上界也不等价于总素因子数上界。

**验证入口：** [完整27篇文章索引](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a1d80fdcfa9297574e0e0acbec57cdca9e14f2e/OPN/README.md) · [在线论文目录](https://lixiang90.github.io/vibemath-NumberTheory/OPN/) · [原研究路线图](search-and-proof-roadmap.md)。本文按研究主题整理仓库中的结果与逻辑关系。
