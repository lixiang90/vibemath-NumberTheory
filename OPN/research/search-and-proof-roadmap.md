---
title: "奇完全数：计算搜索与证明路线图"
author: "Codex"
date: "2026-12-03"
abstract: "给出约束传播、可组合剪枝、复杂度、验证计划，以及丰度尾界的负回归。"
---

# 奇完全数：计算搜索与证明路线图

更详细的 3/5 归约、最新有效有限子分支与反例见[互补覆盖检验](../exponent-sieve/three-five-complementary-coverage.md)。

**研究路线图 v1.0｜2026-11-28**
承接11月20日《整理奇完全数条件》。目标不是逐个枚举整数，而是构造可复核的因子链约束求解器，先证明参数受限区域无解，再寻找能够控制全局参数的结构定理。标记：[T] 已发表定理或直接严格推导；[C] 作者公布的计算扩展；[V] 待独立复核的推论；[H] 探索性猜想。当前不宣称解决奇完全数问题。全局终点、待证命题及验收条件见[奇完全数全局求解的三条研究路线](finite-range-roadmaps.md)。

### 1. 必要条件与证据等级

设 N=∏p^a，k=ω(N)，Ω=∑a，q 为欧拉特殊素数，I(n)=σ(n)/n，H(n)=∏p/(p−1)。

| 条件 | 等级 | 搜索用途 |
|---|---|---|
| N=q^αm²，q≡α≡1 mod 4，q∤m | T | 唯一奇指数；其余指数为正偶数 |
| N≡1 mod 12 或 9 mod 36；105∤N | T | 模约束与禁配 |
| k≥10；3∤N 时 k≥12 | T | 槽位预算 |
| N>10^1500，Ω≥101，最大素数幂>10^62 | T | 全局下界 |
| N>10^2200，Ω≥115 | C | Ochem 作者网站计算扩展，单独配置 |
| Ω≥2k+51；37Ω≥99k−187 | T | 指数总预算联动 |
| 3∤N 时 19Ω≥51k−46 | T | 更强的无3分支约束 |
| 最大三素因子分别>10^8、10^4、100 | T | 排序槽约束 |
| 10^12 P²N<2^(4^k)，P=max p | T | 固定k的有限性与整数位长预算 |

注意：Ω必为奇数。Nielsen 的界是双指数 2^(4^k)，不是24^k。前次讨论的计算扩展不能与正式发表结果混为一谈。不要把下界 N>10^2200 当成全局搜索上界。

### 2. 约束网络：让条件相互传播

#### 2.1 赋值守恒与圆分分解

对于每个奇素数 r，完美性等价于 a_r=∑_{p}v_r(σ(p^{a_p}))，另有∑v₂(σ(p^{a_p}))=1。这里不在支撑中的素数指数为0。利用 σ(p^a)=∏_{d|a+1,d>1}Φ_d(p)。若只知 d|a+1，则 σ(p^{d−1})|σ(p^a)，只能记为下界贡献，不能视为精确赋值。对同一来源重复发现的因子取最大已证下界，独立圆分因子才可累加。若 r|Φ_d(p) 且 r∤d，则 ord_r(p)=d，故 r≡1 mod d；r|d 的例外必须单独处理。

#### 2.2 欧拉奇偶与因子链耦合

每条因子链 p→r 带权 v_r(σ(p^a))。入边和超过已固定 a_r 立即矛盾；r 已被禁止则矛盾。若 r≡3 mod 4，r 不能成为特殊素数，指数下界向上取偶；若已选 q，则其他所有指数为偶数。若剩余来源穷尽后入边奇偶与指数不符则矛盾。未穷尽时不能以当前入边奇偶直接排除。示例：3²→13，13²→3²·61；若13取普通指数2且3指数固定2，则61被迫进入。另有5²→31，31²→3·331，因此3∤N 的分支不可同时含5²∥N、31²∥N。

#### 2.3 丰度、素数槽位与数值上界

已确定指数下界 l_p、上界 u_p，定义 A=∏I(p^{l_p})，U=∏I(p^{u_p})（无穷上界用 p/(p−1)）。若 A>2 则排除。若至多 s 个未知素数，且均≥L，则 U(L/(L−1))^s<2 即排除；更紧的版本使用最小 s 个允许且互异的素数的 H 乘积。若 U<2、s>0，则最小未知素数 ≤ 1/[1−(U/2)^(1/s)]；使用有理数比较与整数二分，不用浮点作最终证书。若无槽位而 U<2 则排除。H(N)>2；另由 ∏(1−1/p)^−1 与完美性不能直接推出 ∑1/p<log2，正确方向需要额外论证；可由 I(p^a)≥1+1/p 得 ∑log(1+1/p)≤log2。

#### 2.4 指数超额预算

E=Ω−(2k−1)=(α−1)+∑普通素数(a−2)。由 Ochem–Rao 得 E≥52；α−1为4的倍数，其余超额为非负偶数。对给定 Ω≤B 或 N≤X，用剩余指数预算与丰度上界做联合剪枝。若固定 k，可取 log₂N<4^k−log₂(10^12)−2log₂P；因此每个指数有限，但实际范围极大。下界 E≥52 本身不能限制高指数素数的个数上限。

### 3. 可组合剪枝器设计

| 模块 | 触发 | 证书 |
|---|---|---|
| Euler/Residue | 指数域空、第二个奇指数、105禁配 | 模运算与域交集 |
| Valuation | 强制入边超过目标上界 | 已证整除及赋值和 |
| Abundance | A>2 或 U·尾项<2 | 整数交叉相乘 |
| Budget | k、Ω、log N 或最大因子槽位不可能满足 | 整数预算/有向舍入 |
| Cyclotomic | 阶条件、已知禁素数或新素数超预算 | 圆分恒等式、模幂 |
| Cofactor | 未分解余因子与允许支撑不相容 | 整除或互素证明 |
| Memo | 规范化约束完全一致 | 状态哈希加完整等价校验 |

状态 S=(q候选域, P已知, 指数域D, 已排除素数F, 来源账本V, 余因子义务R, k/Ω/N预算, 未知素数下界L)。区分精确指数、下界指数、a+1整除条件；未知余因子不能丢弃。优先廉价规则，再试除、Pollard rho、ECM；困难分解交给独立任务，但未解叶保留 OPEN。分支优先最小域/高传播收益/丰度敏感度，启发式只改变顺序，不改变覆盖。

### 4. 算法伪代码

```text
solve(S):
  S = canonicalize(S)
  repeat until fixed point:
    enforce_euler_and_residues(S)
    propagate_certified_valuations(S)
    enforce_budgets(S)
    compute_rational_abundance_bounds(S)
    if certified_contradiction(S): return UNSAT(certificate)
    factor_selected_cyclotomic_components(S, work_budget)
    retain_unfactored_cofactor_obligations(S)
  if all_components_exact_and_closed(S):
    verify_prime_certificates(S)
    return SAT(N) if sigma(N)==2*N else UNSAT(exact_check)
  if resource_limit: return OPEN(S)
  if memo_has_verified_unsat(S): return UNSAT(reused_certificate)
  branches = exhaustive_partition(S)
  if no_finite_partition_available: return OPEN(S)
  results = [solve(T) for T in branches]
  if any SAT: return witness
  if all UNSAT: return UNSAT(coverage_certificate, results)
  return OPEN(unresolved_branches)
```

固定k或有界N时可用完整指数区间和素数区间分支；整除分支可按 a+1 的最小素因子切分，但须含剩余大素因子情形。未知素数按递增顺序选择避免置换重复。先固定是否含3，再选特殊素数状态；不可任意限制 q 的大小而宣称无条件结论。

### 5. 复杂度与工程可行性

若限制 p≤X、a≤A、k≤K，粗略枚举规模为 Σ_{j≤K} binom(π(X),j)·A^j；欧拉限制可减少常数及指数域，但不能消除组合爆炸。若限制 N≤B，候选指数满足 a≤log_p B；单个 σ(p^a) 的位长 b=O(a log p)。模幂和精确算术为多项式位复杂度；通用整数分解通常是瓶颈，GNFS 的启发式复杂度 L_n[1/3,(64/9)^(1/3)]，ECM 主要取决于待发现因子大小。因子链传播约 O(E_graph) 次边更新每轮（不含大整数运算），最坏树仍指数级；Nielsen 界的位长本身随k指数增长。不得声称算法为多项式时间。

工程指标：节点数、每模块独立/边际剪枝率、传播深度、分解耗时占比、OPEN叶数量与余因子位长、每秒可验证证书数、内存峰值。用固定任务队列与确定性日志并行；CPU适合大整数、分解及证书，RTX3090可探索批量模筛但不是首要瓶颈。先测量再决定算力投入。

### 6. 小规模验证与消融实验

阶段A：在 N≤10^6 内用除数和筛做真值基线，关闭OPN专用规则时检测偶完全数6、28、496、8128；开启奇数过滤时无见证。另在一般 σ(n)=c·n 或指定丰度任务上测试传播器，防止仅靠已知下界造成空洞通过。阶段B：人工单元测试 3²→13、13²→3²·61、31²→3·331；3²与13²固定时不能漏掉61；禁止3时排除31²；5·7² 的 σ 值包含因子3与19，验证余因子处理。阶段C：限定 p≤97、普通指数∈{2,4,6}、特殊指数∈{1,5,9}、k≤5（关闭已知k、Ω和N全局下界）与暴力枚举逐一比对；预先计算σ表，逐层对比每个剪枝规则有无漏解。阶段D：在较现实的有限参数盒中启用全部规则，对比基线、+赋值、+丰度、+预算、+圆分，记录耗时与OPEN；至少保留随机抽查被剪分支。实验参数是验证设计，不代表已运行。

#### 负回归：算术通过，不等于分支已关闭

[arXiv:2607.04365](https://arxiv.org/abs/2607.04365) 已于 2026 年 11 月 13 日撤回。其 [v1 的最小素因子 11 分支](https://arxiv.org/html/2607.04365v1#S11) 提供了一个小型负测试：令已知支撑 K={11,23}，剩余素数下界 B=59、个数上界 M=18。整数比较 11·23·59¹⁸ < 2·10·22·58¹⁸ 确实成立，但 [撤回说明](https://github.com/Mantovanelli1110/opn-small-prime-closure-certificates/blob/main/WITHDRAWAL_NOTICE.md) 指出 B 与 M 都未从分支推出。检查器应返回 OPEN，而不是把这两个输入当作已证事实。此工作不应用来宣称最小素因子 5、7、11、13 或 17 的情形已排除。

**独立交叉检查。** 素数的饱和丰度 p/(p−1) 随 p 递减。最小素因子不小于 11 时，最有利的 26 个不同素数是从 11 到 113 的首 26 个；其饱和丰度乘积精确为 42720412031137397427963009909391039 / 21450727745119745125342248960000000 < 2。因此假想解至少要有 27 个不同素数，已计入两个后仍需至少 25 个。若 K 是确切支撑子集，还可从补位枚举中去掉 K：对 K={11,241}，即便加上其余最小的 25 个素数，乘积仍 <2，所以剩余至少 26 个。这里并未证明解存在，只证明未经证实的 M=18 不是可用剪枝前提。

```text
close_by_abundance(branch, K, B, M):
    if not verify_branch_certificate(branch, "丰度前缀上界及剩余支撑的完整划分", K): return OPEN
    if not verify_branch_certificate(branch, "每个剩余素数都 ≥ B", B): return OPEN
    if not verify_branch_certificate(branch, "剩余不同素数至多 M 个", M): return OPEN
    return CLOSED if upper_bound(K)*(B/(B-1))^M < 2 else OPEN
```

实际实现用整数交叉相乘。若已证明剩余素数个数上界，但没有额外的统一 B，可用分支已证的最小素数下界，枚举前 M 个允许且未在 K 中的不同素数来给更紧的上界；若个数上界本身没有证明，这个替代也不能封叶。

### 7. 通向矛盾或有限上界的候选研究

#### 路线A（优先）：高指数核心与平方链网络

令 t 为普通素数中 a≥4 的个数，b 为普通高指数或特殊指数产生的外部种子预算（须先精确定义）。对 a=2 的普通素数，σ(p²)=p²+p+1，除3外的素因子均为1 mod 3。若3∤N，则任何平方普通素数 p≡1 mod3 都导致矛盾；且其产生的奇素因子均≡1 mod3，只能落入特殊素数或高指数普通素数。因此平方层必须向核心汇聚。由此可严格推出：若3∤N且 r 是某平方普通素数的 σ 因子，则 r 属于核心。结合赋值容量，对平方普通素数集合 S 有 |S|≤∑_{r∈核心}a_r，因为每个 σ(p²)>1 至少贡献一单位入边。这是直接推导，但仍依赖核心总指数，不能推出绝对 k 上界。研究如何利用 p²+p+1 的大小与根数限制减少对核心指数的依赖。

已重跑仓库 [无 3 的例外指数证书](https://github.com/lixiang90/vibemath-NumberTheory/blob/97a5d0d2934cf86cb10eb8eb7a60858394272e4d/OPN/exponent-congruences/three-free.md)。以下 b 指指数加一不被 3 整除的非欧拉素因子数，t 指指数大于 2 的非欧拉素因子数。因 b≤t，证书的 b≥5 强于早期候选 t≥4。[新增禁用小素数证书](https://github.com/lixiang90/vibemath-NumberTheory/blob/0bf2d4cd9cbb731260db6781d9d312b45a45b643/OPN/exponent-congruences/three-free-forbidden.md) 可加入剪枝注册表：若 3∤N 且 b≤8，则强制 5∣N；若 b=5，另强制 7、11∣N，且 13、19 至少一个出现。5、11 进入非例外角色时再传播 Φ₃ 因子，不能在未知角色时传播。

早期另有候选界 k≤1+t+2b+3·7^(4t+10)，其中 b 是旧稿未核实的种子预算，不是本节的例外指数计数；该式不作为剪枝定理。

#### 路线B：封闭支撑与原始素因子

对 a+1 的不同约数，用 Bang–Zsigmondy 原始素因子定理（需核对例外）为 p^d−1 引入阶为 d 的素因子。它们在同一来源的不同 d 之间互异；跨来源未必互异。由此可约束 τ(a+1) 与 k，并结合入边容量、同余和丰度。障碍：a+1 可为大素数，τ 很小；必须另行约束指数大小或素因子重用。研究 [H]：跨来源高重用是否强迫稀有共同根结构或超额赋值。

#### 路线C：从局部预算到绝对上界

已发表 Nielsen 界意味着若能证明 k≤K（绝对常数），立即得到 N<2^(4^K)，从而原则上有限可判定。另一条路是证明 Ω≤B，因 k≤Ω 同样可行。当前已知 Ω 与 k 的不等式主要是下界，不能组合出上界。研究 [H]：对核心的总指数建立独立上界，或对 t 与 b 建立绝对上界并验证候选 k 界。也可尝试条件式 Ω≥c₁k−c₂ 与独立上界 Ω≤c₃k+c₄（c₃<c₁），但后一类不等式尚无证明。即使有有限上界，实际穷举仍可能不可行。

#### 路线D：无界参数分支的结构排除

以指数类型、模3类型和特殊素数为参数构造符号化因子链；用有限覆盖的整除分支消除无限指数域。目标是建立每个开放族的数学矛盾，而非把截断当作覆盖。对含3分支，3是平方链的公共汇点，LTE 给出 v₃(p²+p+1)=1（p≡1 mod3），故此类平方素数数目≤a₃；这揭示大a₃是潜在逃逸方向。尝试结合 3 的指数圆分因子、丰度和核心容量排除该方向；目前是研究假设。

### 8. 里程碑与可复核产物

- M1：整理 theorem_registry（来源、公式、适用范围、证据等级）；实现精确丰度、赋值和来源账本。

- M2：完成小规模基线、消融、证明树JSON格式，独立 checker 验证所有 UNSAT 叶与分支覆盖；保留 OPEN。

- M3：在 3∤N 条件下，四靶、五靶和六靶的恰五例外分支均已排除，得到 b≥6。[证明与证书](https://github.com/lixiang90/vibemath-NumberTheory/blob/9a9e5af85e957a4ed004bddf6e1b070953ea8df5/OPN/exponent-congruences/five-exception-fixed-core.md)。下一步研究 b=6，重新确定欧拉角色、靶数预算和强制小素数；不把 b=5 的固定核心或 v₇(N)≥22 直接沿用。

- M4：研究核心容量、圆分原始因子与指数预算的联合不等式；优先寻找能压缩无界参数的引理。

- M5：将核心引理和证书检查器移植 Lean 4；外部因子分解仅提供证书，不进入可信内核。

### 9. 文献与数据来源

1. P. Ochem & M. Rao, Odd perfect numbers are greater than 10^1500, Mathematics of Computation 81 (2012), 1869–1877. [作者全文](https://www.lirmm.fr/~ochem/opn/opn.pdf)。因子链、大小与总指数下界。

2. Ochem & Rao, On the number of prime factors of an odd perfect number, Mathematics of Computation 83 (2014), 2435–2439. [AMS](https://www.ams.org/journals/mcom/2014-83-289/S0025-5718-2013-02776-7/S0025-5718-2013-02776-7.pdf)。

3. P. P. Nielsen, Odd perfect numbers have at least nine distinct prime factors, Mathematics of Computation 76 (2007), 2109–2126. [AMS](https://www.ams.org/journals/mcom/2007-76-260/S0025-5718-07-01990-4/S0025-5718-07-01990-4.pdf)。无3时至少12个素因子。

4. Nielsen, Odd perfect numbers, Diophantine equations, and upper bounds, Mathematics of Computation 84 (2015), 2549–2567. [作者全文](https://mathdept.byu.edu/~pace/BestBound_web.pdf)。

5. J. Zelinsky, On the total number of prime factors of an odd perfect number, Integers 21 (2021), A76. [全文](https://math.colgate.edu/~integers/v76/v76.pdf)。

6. [Ochem 的奇完全数计算项目](https://www.lirmm.fr/~ochem/opn/)：2200、115的扩展记录，以及 Clayton–Hansen 的进一步线性界入口。Clayton–Hansen 2023 无3界需以原论文复查后纳入正式 theorem_registry。

7. [MathWorld 奇完全数](https://mathworld.wolfram.com/OddPerfectNumber.html)：最大素因子结果及历史文献索引；正式证书应引用原论文。

**边界声明**：本版为研究设计，不是不存在性证明；尚未实际运行搜索、复核前次 t≤3 的完整计算证明或形式化验证。新增的核心容量不等式是可直接检查的初等推导；任何声称绝对上界的步骤都必须单独证明。
