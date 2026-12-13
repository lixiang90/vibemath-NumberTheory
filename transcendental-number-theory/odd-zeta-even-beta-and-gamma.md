---
title: "奇数 ζ 值、偶数 β 值与有理点 Γ 值的联合代数关系"
date: "2026-12-13"
abstract: "在文中列明的周期与 Dirichlet L 值独立性假设下，给出三族特殊值连同 π 和素数对数的联合超越次数。利用费马曲线的闭路积分，把 Γ 值纳入系数域的代数扩张。另用四次分圆路径解释奇偶分工，并附两项 Lean 条件推论。"
---

# 奇数 ζ 值、偶数 β 值与有理点 Γ 值的联合代数关系

记 Dirichlet β 函数与 Catalan 常数为

$$
\beta(s)=\sum_{j=0}^{\infty}\frac{(-1)^j}{(2j+1)^s},
\qquad G=\beta(2).
$$

考虑六个实数

$$
\pi,\quad \log 2,\quad G,\quad\zeta(3),\quad
\Gamma(1/5),\quad\Gamma(2/5).
$$

即使知道其中每个数都超越，也无法据此排除六个数之间的多项式关系。更细地，把它们分成两组，分别证明每组代数无关，仍没有处理两组变量同时出现的项。本文用一个共同的系数域解决这个问题。

**结果的地位。** 本文是条件性研究。数值推论使用 OpenAI 公开的周期轨道定理、对数独立性及 Dirichlet 特殊值命题，具体范围见第 2 节。文末的 Lean 文件验证其中的特化步骤。我们没有在本地重编这些上游命题的全套证明。

## 1. 联合超越次数

令 $k=\overline{\mathbb Q}\subset\mathbb C$。取四个有限集，允许为空。$R$ 为素数集，$J$ 由不小于 3 的奇数组成，$B$ 由正偶数组成，$X\subset\mathbb Q\cap(0,1)$。令

$$
K=k\big(\pi,(\log r)_{r\in R},
(\zeta(j))_{j\in J},(\beta(b))_{b\in B}\big).
$$

取 $X$ 的公分母 $N\ge3$。对 $u\in(\mathbb Z/N\mathbb Z)^\times$ 与 $x\in X$，记 $C_X(u,x)=\{ux\}-1/2$，其中花括号表示小数部分。

**条件定理。** 在第 2 节的假设甲、乙、丙下，

$$
\begin{aligned}
&\operatorname{trdeg}_k K(\Gamma(x):x\in X)\\
&\qquad=1+|R|+|J|+|B|
       +\operatorname{rank}_{\mathbb Q} C_X.
\end{aligned}
$$

这条公式允许任意跨权的代数关系。每个多项式只用有限多个变量，所以可逐个有限子集讨论无限族。

例如 $X=\{1/5,2/5\}$，只看 $u=1,2$ 两行，把矩阵乘以 10 后得到

$$
\begin{pmatrix}-3&-1\\-1&3\end{pmatrix}.
$$

行列式为 $-10$，所以开头的六个数贡献 $1+1+1+1+2=6$ 维，因而联合代数无关。再取子集 $\{\pi,G\}$，由 $\zeta(2)=\pi^2/6$ 可知 $\zeta(2)+2G$ 与 $\zeta(2)-2G$ 均为超越数。事实上这两个组合也彼此代数无关，因为从它们可以线性还原 $\pi^2$ 与 $G$。

## 2. 具体使用的外部结果

下列源码链接固定在 OpenAI 数学库的 [2026 年 12 月 12 日提交](https://github.com/openai/math/commit/0a7d702ba75db81ba09de7600adeefcd637588c1)。这里把数值命题逐条列作输入，便于区分哪些结论依赖它们。

**甲，周期轨道。** 采用 [Monodromy and algebraic relations among periods，定理 7.3](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L3210-L3223) 对所用相容系统的结论。简言之，在逆比较矩阵处成立的代数系数多项式关系，也在连通算术群给出的整个轨道上成立。本文将它用于 Kummer 系统和曲线一阶上同调的直和。所需的相对秩证明见[配套文章第 4 节](gamma-rank-and-conductors.md)。

**乙，对数。** $\pi$ 与不同素数的实对数在 $k$ 上代数无关。对应的[上游命题](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/MixedTate/NumericalPeriods.lean#L16-L25)为 `algebraicIndependent_pi_primeLogs`。

**丙，Dirichlet 特殊值。** 令 $F_1$ 为代数数域上由 [1-动机的比较矩阵条目](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/MixedTate/OneField.lean#L17-L40)生成的域。采用命题

$$
\big(L(n,\chi): n\ge2,\ \chi\text{ 本原},
\ \chi(-1)=(-1)^{n-1}\big)
\quad\text{在 }F_1\text{ 上代数无关}.
$$

这是 [DirichletOverOne.assembled](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Proofs/CommonPeriodFields.lean#L413-L416) 中的第一项，具体见[系数域](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/MixedTate/OverOne.lean#L13-L17)、[两项命题](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/MixedTate/Dirichlet/Over.lean#L12-L14)和[特征索引](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/MixedTate/Dirichlet/Index.lean#L21-L55)。第 5 节另用第二项。

这里用到 $F_1$ 的两个几何性质。Tate 与 [Kummer 周期](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/MixedTate/OneKummer.lean#L15-L32)给出 $\pi,\log r\in F_1$。光滑射影曲线的正则一形式在闭链上的积分，通过 Jacobian 的一阶周期识别，也属于 $F_1$。

## 3. 费马曲线把 Γ 值带入代数扩张

**引理。** 任意正有理数 $x$ 都满足 $\Gamma(x)\in\overline{F_1}$，这里及下文的代数闭包均取在 $\mathbb C$ 内。

取 $N\ge3$。在费马曲线 $x^N+y^N=1$ 的光滑射影模型上，沿正象限弧 $\delta$ 从 $(0,1)$ 到 $(1,0)$。令 $1\le j\le N-2$。换元 $t=x^N$ 得

$$
\int_\delta y^{j-N}\,dx
=\frac1N\,\mathrm B(1/N,j/N).
$$

微分在 $y=0$ 处由 $x^{N-1}dx=-y^{N-1}dy$ 可知正则，在无穷点的阶为 $N-j-2\ge0$。这条弧本身有边界。取本原 $N$ 次单位根 $\rho$，令 $\sigma_x,\sigma_y$ 分别把对应坐标乘以 $\rho$。链

$$
(1-\sigma_x)(1-\sigma_y)\delta
$$

的两个端点都被消去，积分则乘上非零代数数 $(1-\rho)(1-\rho^j)$。因此所列 Beta 值都在 $F_1$ 中。最后一项 $j=N-1$ 由反射公式等于 $\pi/\sin(\pi/N)$，同样属于 $F_1$。

令 $b_j=\mathrm B(1/N,j/N)$。把 [Euler 的 Beta 公式](https://dlmf.nist.gov/5.12.E1)连乘，中间项逐个消去，得到

$$
\prod_{j=1}^{N-1} b_j=\Gamma(1/N)^N\in F_1.
$$

再由 $\Gamma((j+1)/N)=\Gamma(1/N)\Gamma(j/N)/b_j$ 逐项递推。分母 2 用 $\Gamma(1/2)^2=\pi$，正整数和其余正有理参数用平移公式，引理得证。上述周期计算也见 [Long 与 Le Blanc，命题 9.1 的证明](https://hexagonmath.org/pdf/2612.01535v1#page=23)。

关键在于只需得到对 $F_1$ 的代数性。这样就能把丙中的系数域扩张到容纳这些 Γ 值的域。

## 4. 两个导子与同一张独立表

取导子 1 的平凡特征和导子 4 的非平凡特征 $\chi_{-4}$。前者在 $-1$ 处取 1，后者取 $-1$，且

$$
\chi_{-4}(2r)=0,\qquad
\chi_{-4}(2r+1)=(-1)^r.
$$

于是对 $m\ge0$，丙中有两列互不重合的索引，

$$
L(2m+3,\mathbf1)=\zeta(2m+3),\qquad
L(2m+2,\chi_{-4})=\beta(2m+2).
$$

它们在 $F_1$ 上联合代数无关，在 $\overline{F_1}$ 上仍然如此。这里用了代数扩张不改变有限族的超越次数。

现在令 $K_0=k(\pi,(\log r)_{r\in R})$。由乙，$\operatorname{trdeg}_k K_0=1+|R|$。取 Tate 线和从 1 到各 $r$ 的 Kummer 路径组成的系统，周期域正是 $K_0$。由甲及配套文章的相对秩定理，加入 $\Gamma(x)$ 后增加 $\operatorname{rank}_{\mathbb Q}C_X$ 维。

第 3 节表明，这时得到的整个域都包含在 $\overline{F_1}$ 内。把一个假想的混合关系按奇 ζ 与偶 β 的各自幂次收集，系数就在该域中。由丙，每个系数只能分别为零。因而加入两族又增加 $|J|+|B|$ 维，第 1 节的公式得证。

对于每个奇素数 $p$，取 $\Gamma(a/p)$，其中 $1\le a\le(p-1)/2$。这些列的奇特征都具有导子 $p$。不同奇素数对应的导子互异，分母 4 的 $\Gamma(1/4)$ 又只对应导子 4。它们在公分母上的特征分量互不相交，故可与 $\pi$、素数对数、奇 ζ 和偶 β 同时列入一族代数无关数。

## 5. 对偶 β 值还可扩大系数域

记 $\mathcal Z$ 为[全部收敛的普通多重 ζ 值](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/MixedTate/MZVField.lean#L14-L26)。再取原 Dirichlet 命题的**第二项**，即仅限非平凡特征时，所列 $L$ 值在 $F_1(\mathcal Z)$ 上仍然代数无关。

令

$$
E=k\big(\pi,(\log r)_{r\ {\rm prime}},
(\Gamma(x))_{x\in\mathbb Q_{>0}},\mathcal Z\big).
$$

由费马曲线引理，$E\subseteq\overline{F_1(\mathcal Z)}$。导子 4 的特征非平凡，所以在这一额外假设及上述周期识别下，

$$
\boxed{\beta(2),\beta(4),\beta(6),\ldots
\quad\text{在 }\overline E\text{ 上代数无关}.}
$$

这里无须假设所有普通多重 ζ 值相互独立，也无须知道 Γ 值之间的全部关系。这个结论不能只从第 1 节的维数公式推出，因为系数域已经扩大。

## 6. 同一条积分路径上的奇偶分工

还可以从四次分圆的角度理解两族为何成对出现。取 $\mathbb P^1\setminus\{0,1,\infty\}$ 上从 0 的正单位切点到普通点 $i$ 的路径。沿径向取值，令 $D_n=\mathrm{Li}_n(i)$。直接分开幂级数的奇项与偶项可得

$$
\begin{aligned}
D_1&=-\tfrac12\log2+\tfrac{\pi i}{4},\\
D_n&=-2^{-n}(1-2^{1-n})\zeta(n)+i\beta(n)
\quad(n\ge2).
\end{aligned}
$$

例如 $D_2=-\pi^2/48+iG$。[伯努利多项式的傅里叶公式](https://dlmf.nist.gov/24.8)给出 $\zeta(2m)\in\mathbb Q\pi^{2m}$ 和 $\beta(2m+1)\in\mathbb Q\pi^{2m+1}$。固定 $\pi$ 后，每一行只引入一个新数。偶权引入 β，奇权从 3 起引入 ζ。各行新数的系数都非零，因而这是一组可逆的三角换元。

在动机层面，把 $A=dt/(1-t)$ 和 $B_0=dt/t$ 按积分先后次序排列，$D_n$ 对应单块字 $AB_0^{n-1}$。使用 [Deligne 的四次分圆结果](https://www.numdam.org/article/PMIHES_2010__112__101_0.pdf#page=30)和 [Brown，§4 的动机字基](https://arxiv.org/pdf/1407.5165#page=17)。在 $A<B_0$ 的字典序下，若干单块的洗牌乘积中，最大字由各块按长度降序连接得到。因为取到一个 $A$ 后，若能继续取 $B_0$ 却先取另一个 $A$，结果就严格变小。首块只能选最长者，再逐块归纳。长度 $j$ 的块若出现 $m_j$ 次，最大字系数为 $\prod_j m_j!$。不同块多重集有不同最大字。这给出了取值前的独立性证明。

将它用于数值还必须证明周期映射在相关坐标上单射。特别要检查终点 $i$ 的相容实现、权一的 Kummer 类，以及高权扩张在二进扩标量后的检测。参见[四次分圆路径的详细推导](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/cc9b6821c212ea89de4ff22d4ebe1f35feea5c0f/research/period_join_proof_round302.md)第 3 至 5 节及 [OpenAI 奇 ζ 手稿的整系数论证](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026/build/main.tex#L929-L1058)。本文第 4 节直接采用丙，避开了这一步换端点的论证。

## 7. 形式核验与文献范围

[PeriodJoin.lean](PeriodJoin.lean) 中的 `beta_eq` 用模 4 特征在偶数上为零这一事实，把整个级数改写为奇数项的和。`indices_injective` 证明两族索引组成的映射单射。最后核验两个蕴含。

| Lean 定理 | 显式假设 | 推论 |
| --- | --- | --- |
| `PeriodJoin.joint` | 一般 Dirichlet 族在域 $F$ 上独立，另一族在小域上独立且每项代数于 $F$ | 另一族与奇 ζ、偶 β 在小域上联合独立 |
| `PeriodJoin.betaOverAlgebraic` | 非平凡特征族在域 $F$ 上独立 | 偶 β 族在 $F$ 的相对代数闭包上独立 |

下载 [Lean 源文件](PeriodJoin.lean)和[输入生成脚本](prepare_lean.py)，放在同一目录。另准备包含上述固定提交的 openai/math 本地仓库。在已建好 [mathlib v4.33.1](https://github.com/leanprover-community/mathlib4/tree/0df444a360eaa60ab8c11dca51a86af692955474) 的 Lean 4.33.1 项目根目录运行下列命令，将两处路径替换为本机路径。

~~~sh
python /path/to/prepare_lean.py /path/to/openai-math
lake env lean .period-join/JointCheck.lean
~~~

脚本只提取上游的 `Index` 与 `TrivialIndex`，校验两份 Git 对象标识。为适配上游 Lean 4.34.1 与本地 4.33.1 的差异，合并模块头，调整可见性修饰，替换一处条件式重写。两项推论均已通过本地编译，`#print axioms` 仅列出 `propext`、`Classical.choice`、`Quot.sound`。甲、乙、丙、1-动机周期识别和 Γ 秩定理均不在本次形式核验范围内。

另附 [Python 校验程序](verify_periods.py)。无参数运行时，它还会在总权 0 至 10 的 139 个整数分拆上检查洗牌首项及系数。该计算与上述无限族定理的证明分开。

[Long 与 Le Blanc 的定理 9.2](https://hexagonmath.org/pdf/2612.01535v1#page=25)在其假设下已包括 Γ 值、素数对数与奇 ζ。四次分圆方向另见 [Dugongue 的笔记](https://github.com/Dugongue/MathProofs/blob/26084a4328270fcbdd93b76298d0399bbb9c437f/DecemberTheoremsAndApplications/Cyclotomic.md)及 [Ryan 的预印本](https://github.com/jackryan225/broadhurst-deligne-periods/tree/0f195538ceb45a68e566f08d4930be872397d34c)。本文着重说明共同系数域如何排除混合关系、结论对于哪些显式假设成立，以及如何核验无限族的特化。详见[来源对照](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/cc9b6821c212ea89de4ff22d4ebe1f35feea5c0f/research/period_join_sources_round302.md)。
