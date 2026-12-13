---
title: "从 Γ 的有理权到四行特殊值的联合代数无关性"
date: "2026-12-14"
abstract: "怎样排除一个同时含有 Γ(1/3)、log 2、ζ(3) 和 Catalan 常数的多项式关系？本文给出全分母选点的傅里叶分离证明，利用两个周期域分步合并四行变量，并提供 Lean 复核入口。"
---

# 从 Γ 的有理权到四行特殊值的联合代数无关性

设 $G=\beta(2)$ 是 Catalan 常数。为什么一个形如
$$
 A_1\bigl(\Gamma(1/3),\pi\bigr)\log 2\cdot\zeta(3)
   +A_2\bigl(\Gamma(1/5),\log 3\bigr)G
$$
的表达式不能等于零？这里 $A_1,A_2$ 是代数系数多项式，至少一个非零。即使分别知道每一行内部没有代数关系，也还得排除这类混合项。关键是指出，在接入下一行之前，哪些数已经可以放在系数域的代数闭包中。

## 1. 所要排除的关系

令 $k=\overline{\mathbb Q}\subset\mathbb C$，$B$ 是[前文第 2 节的全分母参数表](compatible-gamma-basis.md)。参数 $1/3,1/4,1/5,2/5,1/15$ 在表内，$1/12$ 不在表内。表由分子、分母和素数幂局部坐标确定。

**定理（已在 Lean 4.34.1 中验证）**　以下各行合在一起，在 $k$ 上代数无关。

$$
\begin{gathered}
 \pi,\quad (\log p)_{p\ {\rm prime}},\\
 \bigl(\Gamma(x)\bigr)_{x\in B},\\
 \bigl(\zeta(2n+3)\bigr)_{n\ge0},\\
 \bigl(\beta(2n+2)\bigr)_{n\ge0}.
\end{gathered}
$$

每个变量都有唯一的下标。对数是正实数的自然对数，$\beta(s)=\sum_{r\ge0}(-1)^r/(2r+1)^s$。无穷族的代数无关性指取任意有限多个下标，代入任何非零 $k$ 系数多项式，结果都不为零。变量个数与次数都没有统一的上界。

[直接查看总定理](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/FourRows.lean) · [查看三条结论和 13 项公理输出](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/verification.txt) · [复核步骤](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/README.md)

## 2. 分母之间的分离

首先考虑 $\pi$ 和所有选中的 $\Gamma(x)$。[Γ 与 π 的秩准则](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/FourRows/Gamma.lean)使用 [OpenAI/math 的 CM 标签](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Exponential/Fields/EPSpec.lean)。有限子族取一个公分母 $N$，将常数列与奇函数部分分开。问题化为下列有理列的线性无关性。
$$
 C_{a/d}(u)=\{ua/d\}-\tfrac12,\qquad u\in(\mathbb Z/N\mathbb Z)^\times .
$$
花括号表示小数部分。下面的证明直接在原表上进行。

假设存在非零有限关系。取非零项中最大的分母 $d$，再在这一层挑出单独位置最多的一项 $a/d$。单独位置指奇素数或 4 的局部坐标中专门保留、没有与负元配对的那个位置。第一步用导子恰为 $d$ 的本原奇特征投影。若分母 $e<d$ 的一列对该特征有非零投影，就迫使特征经由模 $e$ 的单位群分解，导致 $d\mid e$，矛盾。这一论证也包括 $e$ 不整除 $d$ 的情形。对同层各列，本原奇特征的公共因子由 [Dirichlet 函数在 0 处的非消失性](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/FourRows/Nonvanishing.lean)保证非零。

具体地，设 $U_N=(\mathbb Z/N\mathbb Z)^\times$。取模 $d$ 的本原奇特征 $\chi$，沿 $U_N\to U_d$ 拉回为 $\widetilde\chi$。采用逆特征归一化，得到[投影公式](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/FourRows/Projection.lean)
$$
 \frac{\displaystyle\sum_{u\in U_N}\widetilde\chi(u)^{-1} C_{a/e}(u)}
      {\displaystyle\sum_{u\in U_N}\widetilde\chi(u)^{-1} C_{1/d}(u)}
 =\begin{cases}\chi(a),&e=d,\\0,&e<d.\end{cases}
$$
这里 $a/e$ 已既约，且 $N$ 为关系中所有分母的公倍数。分子在 $e=d$ 时换元 $v=au\bmod d$ 即可算出。于是同层系数 $b_a$ 满足 $\sum_a b_a\chi(a)=0$，可把 $\chi$ 换成这些特征的任何复线性组合。

第二步按前文的取向规则，在 $a$ 和 $-a$ 中选取原始的有向代表，下文仍记作 $a$。改变符号只将奇函数的值乘以 $-1$。设 $q=p^v\parallel d$。把 $a$ 的局部坐标 $a_p$ 换到同一约化纤维中被删的位置 $c_p$。取
$$
 H_a(u)=\prod_{p\mid d}
    \bigl(\mathbf1_{u_p=a_p}-\mathbf1_{u_p=c_p}\bigr),
 \qquad f_a(u)=H_a(u)-H_a(-u).
$$
沿每个 $d\to d/p$ 的纤维求和都得到零，因此 $f_a$ 的傅里叶展开只需本原奇特征。若有成对位置，则 $f_a(a)=1$。若全是单独位置，选取规则保证位置数为奇数，此时 $f_a(a)=2$。对同层其他有向代表 $b$，$H_a(b)=0$，因为每个 $c_p$ 都是删去的位置。若 $H_a(-b)$ 非零，$a$ 的每个单独位置在 $b$ 中仍须是单独位置。若两者的单独位置完全相同，第一个成对位置的正侧约定将排除反射。全为单独位置时只有一个代表。所以若 $H_a(-b)$ 非零，$b$ 就有更多单独位置，按极大性，其系数为零。将 $f_a$ 作用于关系，最后只剩 $a/d$ 的非零系数乘以 $\pm1$ 或 $\pm2$，矛盾。

这一论证的 [Lean 证明](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/FourRows/Full.lean)不预设任何数值秩测试会通过。[π 与原表全体 Γ 值的独立性](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/FourRows/PiGamma.lean)可以单独复核。

## 3. 哪些数可以先当作系数

令 $P$ 为纯几何周期域，$F_1$ 为一动机周期域，$K=P\cap F_1$。下面三条信息各有不同用途。

| 证明环节 | 数学结论 | 在合并时的作用 |
| --- | --- | --- |
| [CM 周期的共同实现](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/FourRows/Periods.lean) | $\pi\in K$，对每个 $x\in\mathbb Q\setminus\mathbb Z$ 存在 $m>0$ 使 $\Gamma(x)^m\in K$ | π 和选中的 Γ 值在两个域上都是代数的 |
| [对数与纯周期域](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/FourRows/Logs.lean) | 所有素数对数在 $P$ 上代数无关 | 对数可在 π 与 Γ 之后接入 |
| [Kummer 与 Dirichlet 全族](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/FourRows/Dirichlet.lean) | $\log p\in F_1$，所用的奇 ζ 与偶 β 在 $F_1$ 上联合代数无关 | 最后两行可一起接入 |

第一条的关键是用同一组坐标表示 CM 特征周期。取万有向量扩张的一组代数 de Rham 基和有理周期标记，比较矩阵记作 $M$。周期向量由 $Mz$ 给出，其中 $z$ 为有理向量。代数线性形式 $\omega$ 在该向量上取值为 $\sum_{i,j}\omega(b_i)M_{ij}z_j$。同一实现既是纯的也属于一动机，所以矩阵元、进而这个特征周期，都在交域里。乘法类的有理线性组合清除分母，给出所需正整数次幂。

第二条先对任意有限个素数作带有理标记的乘法群实现。其分次部分为 Tate 型。利用几何比较和分次交定理，把素数对数的独立性提升到 $P$ 上。第三条在一般 Dirichlet 指标中分别使用导子 1 的平凡特征和导子 4 的本原奇特征。两种指标的像互不相交，[级数特化](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/research/PeriodJoin302.lean)也明确给出了符号和起始权。

## 4. 为何两次合并足够

代数无关性在系数域的代数扩张下保持。先把对数的系数域扩到 $P$ 在 $\mathbb C$ 内的相对代数闭包。这个域容纳 π 和所选 Γ 值。任何只涉及 π、Γ 和素数对数的非零多项式都可以按对数变量分组，至少有一个系数是关于 π 和 Γ 的非零多项式。由第 2 节，该系数代入后仍非零。于是对数的代数无关性排除了原关系。

再按奇 ζ 和偶 β 分组。上一步已经证明 π、Γ 与素数对数联合代数无关，而且它们都在 $F_1$ 的相对代数闭包内。同样的系数论证排除剩下的关系。[系数域合并引理](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/FourRows/Tower.lean)无须假设 $P\subseteq F_1$ 或 $F_1\subseteq P$。开头的例子正是这一步对两个一次单项式的应用。

## 5. 换一组 Γ 参数会怎样

证明还给出了一个必要且充分的条件。让 $(x_i)_{i\in I}$ 是任意一族非整数有理数，其他三行保持不变，包括 $\pi$。把第二行改成 $\bigl(\Gamma(x_i)\bigr)_{i\in I}$ 后，四行仍然联合代数无关，当且仅当对每个有限指标集 $J\subseteq I$，对这些分数的任意正公分母 $N$，下列有理矩阵都满列秩。
$$
 \left(\{u x_i\}-\tfrac12\right)_{
    u\in(\mathbb Z/N\mathbb Z)^\times,\ i\in J}.
$$
必要性只要取子族 $\pi,\bigl(\Gamma(x_i)\bigr)_{i\in I}$ 再用 Γ 权判据。充分性正是前面两次扩大系数域的论证。[一般等价定理与有限矩阵版本](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/FourRows/Joint.lean)分别在分圆 Galois 群和模 $N$ 的单位群上写出各列。后一版本对所有有限子族和所有正公分母全称量化。

例如，若同时加入 $1/3$ 与 $2/3$，这两列互为相反数。直接计算也有
$$
  \sqrt{3}\,\Gamma(1/3)\Gamma(2/3)-2\pi=0.
$$
这说明第二行的选取条件确实有必要。对于本文的表 $B$，第 2 节已经一次证明了所有有限矩阵的满秩性。

## 6. 复核范围

[工程入口](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/README.md)给出固定版本、安装和复核命令。总定理 `FourRows.joint_independence` 直接展开了数值族，没有额外的数学前提。`FourRows.no_polynomial_relation` 把这个结论写成对每个非零多项式的陈述。`FourRows.joint_iff_finite_matrices` 适用于第 5 节的一般选取。

[公理检查](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/verification.txt)中 13 条声明的依赖只有 `propext`、`Classical.choice` 与 `Quot.sound`。验证包括三个结论的类型核对。原表的指标 `CRT.Offered` 只用前文第 2 节的选取规则，没有要求先通过独立性测试。

本次工程从 OpenAI/math 固定版本导出所需的 4,054 个模块，其中 4,044 个与原始文件逐字节相同。为适应本机内存限制，另 10 个在隔离副本中做了[有记录的改动](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/c0ff2099d0bcc9695a9a403a27cfa99ce43cd60a/lean304/README.md#此次验证使用的上游源码)。两个文件共略去三条未引用引理，其他文件拆分证明或显式写出定义相等的转换。没有为略去的引理添加公理。此次核验针对本文的证明链，没有独立重放上游全库。

上游的几何、指数、周期与 Dirichlet 定理来自 [OpenAI/math 固定提交](https://github.com/openai/math/tree/0a7d702ba75db81ba09de7600adeefcd637588c1/lean)。这里的工作是给出相容参数表的跨分母分离证明，并把实际数值、域和指标合并在一个工程中。有关选点的已有研究见[前文来源核查](compatible-gamma-basis.md)。前文的整数还原和额外的数域次数结论另有书面证明，不计入此处的 Lean 审核范围。
