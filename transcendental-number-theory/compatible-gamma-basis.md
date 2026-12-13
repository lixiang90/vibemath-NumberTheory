---
title: "如何同时选取所有分母的 Γ 值？四类特殊值的联合代数无关性"
date: "2026-12-13"
abstract: "为何分母 12 不能再添一个 Γ 值，而分母 15 可以？本文给出一张对所有公分母相容的参数表，证明整数还原公式与代数系数的数域界，并说明在指定的周期定理下如何与 π、素数对数、奇 ζ 和偶 β 联合。"
---

# 如何同时选取所有分母的 Γ 值？四类特殊值的联合代数无关性

**2026-12-14 更新**　[续文《从 Γ 的有理权到四行特殊值的联合代数无关性》](four-rows-lean.md)已在同一 Lean 工程中接入第 5 节所需的上游定理，消去了外加前提。本文保留原来的条件推导及附件，便于对照。

如果已经选入 $\Gamma(1/3)$ 和 $\Gamma(1/4)$，还能选入 $\Gamma(1/12)$ 吗？这个问题提示我们要同时处理不同分母之间的关系。本文接续[有理点 Γ 值的秩与导子](gamma-rank-and-conductors.md)和[奇 ζ、偶 β 与 Γ 值的拼接](odd-zeta-even-beta-and-gamma.md)，给出一张无需回头改动的表。

令 $k=\overline{\mathbb Q}\subset\mathbb C$，$\beta(s)=\sum_{j\ge0}(-1)^j/(2j+1)^s$，$\mathcal P$ 为全体素数。记
$$
 \mathcal T=\{\log p:p\in\mathcal P\}
 \cup\{\zeta(2j+1),\beta(2j): j\ge1\}.
$$
所有数族均按下标理解。联合代数无关表示任何有限子族都没有非零代数系数多项式关系。本文给出可逐个分母执行的规则。**矩阵和函数方程部分无条件。关于数值独立的结论以第 5 节的外部定理为前提。**

## 1. 从四个小分母的 Γ 值开始

对每个 $d>2$ 一次选定 $B_d\subset\{a/d:0<a<d/2,\ (a,d)=1\}$，规则见第 2 节。记 $B=\bigcup_{d>2} B_d$ 与 $B[N]=\bigcup_{d\mid N,\ d>2} B_d$。本规则在不同公分母之间从不更换既定参数。各层开头如下。

| 最简分母 $d$ | 本层新取的参数 |
| --- | --- |
| 3，4 | $1/3$，$1/4$ |
| 5 | $1/5,2/5$ |
| 6，10，12，14，18 | 无 |
| 7 | $1/7,2/7,3/7$ |
| 8，9 | $1/8$，$1/9,4/9$ |
| 15 | $1/15$ |
| 16，20 | $1/16,3/16$，$1/20$ |

**结论 A（选取与还原）。** 每个奇素数都保留完整半组。更一般地，
$$
 \boxed{\quad 1/d\in B_d
 \iff d\not\equiv 2\pmod4\ \text{且}\ d\ne12 \quad(d\ge3).\quad} \tag{1}
$$
对每个 $N\ge3$，恰有 $|B[N]|=\varphi(N)/2$。对每个 $0<x<1$ 且 $Nx\in\mathbb Z$，可算出整数 $m_y$ 和正代数数 $A_x$ 使
$$
 \Gamma(x)=A_x\,(\sqrt\pi)^{1-\sum_y m_y}
               \prod_{y\in B[N]}\Gamma(y)^{m_y}. \tag{2}
$$
若 $x$ 的最简分母为 $d$，只需用 $B[d]$。系数 $m_y$ 是中心化小数部分列的唯一整数坐标。未假定数值独立前，不从这一点推出所有可能数值表达的唯一性。奇数 $d$ 时根号的指数为偶数。

**结论 B（条件性）。** 在第 5 节的输入下，
$$
 \boxed{\quad \{\pi\}\cup\mathcal T\cup\{\Gamma(y):y\in B\}
       \quad\text{在 } k\text{ 上代数无关}.\quad} \tag{3}
$$
还原公式说明这个选择已经极大。在保留这张表时，添加任何未选正有理点的 Γ 值都会带来一个多项式关系。具体地，设 $K$ 为 (3) 生成的域，把所有正有理点的 Γ 加入后得到 $K_{\rm all}$，则
$$
 K_{\rm all}=K(\sqrt\pi)
 = k\big(\sqrt\pi,\mathcal T,(\Gamma(y))_{y\in B}\big),
 \qquad [K_{\rm all}:K]=2. \tag{4}
$$
等号中的域生成描述无条件，次数等于二及右边为纯超越域使用 (3)。维数表和数域表的区别正在这个平方根上。

**两个容易混淆的例子。** 由倍增得
$$
 \Gamma(1/6)=2^{-1/3}\sqrt3\,\Gamma(1/3)^2/\sqrt\pi .
$$
对 $1/12$ 有精确恒等式
$$
 \boxed{\ \pi\Gamma(1/12)^2
 =2\,3^{3/4}\sin(5\pi/12)\,\Gamma(1/3)^2\Gamma(1/4)^2.\ } \tag{5}
$$
证明是在 $1/12$ 用三倍公式，反射 $3/4$，得
$\Gamma(1/12)\Gamma(5/12)=\sqrt2\,3^{1/4}\Gamma(1/4)^2$。
再在 $1/12$ 用倍增，反射 $7/12$ 并代入上述 $1/6$ 公式，得到两者的比值，乘起来即 (5)。两式不使用任何周期预印本。分母 12 的两个互素半组参数单独看可以满秩，同时保留分母 3、4 后不再提供新方向。相反，分母 15 还能增加一维。

## 2. 实际选取规则

以下一律使用**分子**的中国剩余坐标 $a\bmod q$，不用把分数写成若干个局部分数之和。按底素数递增排列 $q=p^e\parallel d$。各坐标有成对位置，另可有一个独立标出的位置。

1. 若 $q=2$，本层为空。
2. 若 $q$ 为奇素数或 4，取 $h=\lfloor(q-1)/2\rfloor$。保留 $\pm 1,\ldots,\pm(h-1)$ 成对位置，正号为正侧。另保留单独位置 $h$，不保留 $-h$。
3. 若 $r=q/p>2$，对每个 $0<u<r/2,\ (u,p)=1$，保留
$$
 \pm (u+jr)\pmod q,\qquad 0\le j\le p-2.
$$
正侧指式中的加号，与该剩余类是否小于 $q/2$ 无关。这等于在一对反射纤维中删去正侧最大提升及其负元。
4. 从各坐标的保留位置中各选一个。只接受第一个成对位置在正侧的元组。若全是单独位置，恰在坐标数为奇数时接受。按中国剩余定理取 $0<a<d$，输出 $\min(a,d-a)/d$。

整体反射不会使两个已选元组重合。有单独位置时，它的负元未保留。全是成对位置时，首个正侧决定取向。分子 1 在第 3 类坐标永远是正侧，在第 2 类仅对 $3,4$ 为单独位置。所以只有遇到 $q=2$ 或全是单独位置且坐标数为偶数才不能选 $1/d$。后者只有 $d=3\cdot4$，这就证明 (1)。

## 3. 整数性与仅需一次的二倍关系

对公分母 $N$ 记 $U_N=(\mathbb Z/N)^\times$，$c_x(u)=\{ux\}-1/2$。设 $P_N$ 是由 $[x]$（$0<x<1,\ Nx\in\mathbb Z$）自由生成的整数群。列映射为 $C([x])=c_x$。记 $D_N$ 为下列各行的整数张成，
$$
 R_x=[x]+[1-x],\qquad
 M_{p,x}=\sum_{j=0}^{p-1}[(x+j)/p]-[x].
$$
这里 $p$ 是素数，所有下标均须在 $P_N$ 内。反射和均匀分布给 $D_N\subseteq\ker C$。下面给出两个同时成立的整数结论，
$$
 \boxed{C(P_N)=\bigoplus_{y\in B[N]}\mathbb Z c_y,\qquad
               2\ker C\subseteq D_N.} \tag{6}
$$

**第一步，分母恰为 $d$ 的商。** 除去真因子层后，乘法公式使每个局部的约化纤维和消失。局部商为 $\mathbb Z[U_q]$ 模去 $U_q\to U_{q/p}$ 的各纤维和。由中国剩余定理，全层是各局部商的张量积的商，还要加反射关系 $1+c=0$，其中 $c$ 同时取各分子的负元。$q=2$ 局部商为零。第 2 节第 3 类的选法逐纤维删一元，所得整基完全由反射交换对组成。第 2 类的选择先用
$$
 t_q=\sum_{b=1}^h e_b
$$
代替单独位置 $e_h$，从而 $ct_q=-t_q$。这次换基的行列式为 1。含成对坐标的张量字由首个成对位置选一边即可。把 $t_q$ 换回 $e_h$ 时，其余项均具有更少的 $t$，所以是真正的整系数三角换基。

**第二步，不能直接忽略的二阶元。** 如果各坐标都是第 2 类，且个数为偶数，则全 $t$ 的张量字在顶层只知二倍为零。不能从整个数值群无挠断言它可以整系数降层。需要先在包含低层的群中找到一个二阶提升。下面给出与[独立复核 §3](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/36ffcca0bff90822e8e0d2a3b7c57b35f95b6ac1/research/gamma_basis_cm_review_round303.md)等价的递推。

令 $S$ 为这些特殊坐标中的任意有序子集。允许所有 $A\subseteq S$ 的最简分母 $\prod_{q\in A}q$ 组成直和，空集放一个占位 $[0]$，最终送到零。对新坐标 $q$，以 $p$ 表示其底素数。令 $S_q$ 插入全部单位分子之和，$F_q$ 在旧模数上将分子乘以 $p^{-1}$，并且固定 $[0]$。写
$$
 D_q=S_q+F_q-1 .
$$
对非空旧层，$D_q$ 是乘法关系。若 $q=4$，先提升到二倍分母的唯一奇分子，再对其倍增一次。旧层为空时，$D_q[0]$ 为反射对之和。不同坐标的 $D_q$ 交换，因为旧分子上的置换可穿过新插入的全和。

令 $z_\varnothing=[0]$。对 $S=\{q_1,\ldots,q_s\}$ 递推解
$$
 (1-(-1)^s c)z_S=
 \sum_{j=1}^s(-1)^{j-1}D_{q_j} z_{S\setminus\{q_j\}}. \tag{7}
$$
由交换性，右边被 $1+(-1)^s c$ 消去。它没有空集分量，非空层的分子又全部成反射对，因此逐对可以整解。在最高分母分量，指定
$$
 z_S^{\rm top}=\bigotimes_{j=1}^{s} c^{s-j}t_{q_j}.
$$
展开 $1-(-1)^s c$ 的张量乘积差，依次把前缀换成其负反射。第 $j$ 项在该坐标留下 $t_{q_j}+ct_{q_j}$，前缀符号为 $(-1)^{j-1}$，其余恰是删去第 $j$ 坐标的交替张量。这正是 (7) 的最高分量。低层任取逐对整数解。

于是 $s$ 偶时 $(1-c)z_S\in D_N$，而 $(1+c)z_S\in D_N$ 来自反射。故 $2z_S\in D_N$，且最高项模局部纤维和等于全 $t$ 字乘以 $\pm1$。将所有这些 $z_S$ 暂时加入关系群，再加入存在时的 $[1/2]$。每个新增关系自身的二倍都在 $D_N$，每个都属于 $\ker C$。这样可以直接整系数消掉偶数个单独位置的孤立张量。逐层消元只加整数组合，最后统一乘一次 2 即可回到原关系群。

**第三步，检验余下的列。** 局部纤维商复化后是所有导子恰为 $q$ 的局部特征之和，每个一次。张量乘积给导子恰为 $d$ 的特征，反射负分量正好留下奇特征。因而第 2 节的选点数正是本原奇特征的个数。对 $d\mid N$ 求和得到 $\varphi(N)/2$。另一方面全部 $c_x$ 的秩为 $\varphi(N)/2$。对导子 $f$ 的奇特征，$c_{1/f}$ 在该特征上的投影非零，由本原奇特征的 $L(0,\overline\chi)\ne0$ 得出，详见[前文 §6](odd-zeta-even-beta-and-gamma.md)。所选列已经整生成，又恰有这样多列，故独立。任意列关系经整数消元后，留在所选列上的系数只能全部为零。两项合起来证明 (6)。

用 $g_x=\Gamma(x)/\sqrt\pi$ 取实际值。反射和乘法分别给出 $1/\sin(\pi x)$ 与 $2^{(p-1)/2}p^{1/2-x}$ 两个正代数数。对 $c_x-\sum m_yc_y=0$ 使用 (6)，正平方根仍是代数数，立即得到 (2)。取 $u=1$ 有 $x-\sum m_y y=(1-\sum m_y)/2$。当公分母为奇数时右边必为整数。

## 4. 代数系数还能定位到哪个数域

令 $a=(a_x)\in\ker C$，$s=\sum a_x$，并定义
$$
 A=\prod_x g_x^{a_x},\qquad
 H=\prod_x\left(\frac{\Gamma(x)}{\sqrt{2\pi}}\right)^{a_x}
    =2^{-s/2}A,\qquad
 K_N^+=\mathbb Q(\zeta_N)\cap\mathbb R
$$
（本节 $\zeta_N=e^{2\pi i/N}$ 是单位根）。有无条件界
$$
 \boxed{\quad H^{2N}=2^{-Ns}A^{2N}\in(K_N^+)^\times,\qquad
              v_{\mathfrak p}(H^{2N})=0\quad(\mathfrak p\nmid N).\quad} \tag{8}
$$
特别地，(2) 的 $A_x^{2N}$ 落在实分圆域内。下面的证明不需要假定每个代数 Γ 单项式的指数都在 $\ker C$ 中。

由 (6) 写 $2a=\sum r_x R_x+\sum m_{p,x}M_{p,x}$。在新的归一化下，$H^2$ 是常数 $1/(2\sin\pi x)$ 和 $p^{1/2-x}$ 按这些整数次幂的乘积。取 $N$ 次幂时用
$$
 (2\sin\pi x)^{-N}
 =\frac{i^N(-1)^{Nx}}{(\zeta_N^{Nx}-1)^N},\qquad
 (p^{1/2-x})^N=p^{N/2-Nx}.
$$
若 $N$ 偶，两者都在 $\mathbb Q(\zeta_N)$ 中。若 $N$ 奇，取 $u=1$ 行得到 $s=2\sum a_x x$ 为偶数。比较形式关系中系数总和得
$$
 s=\sum r_x+\sum m_{p,x}(p-1)/2 .
$$
奇素数的二次 Gauss 和满足 $\tau_p^2=(-1)^{(p-1)/2}p$，故 $\sqrt p\in i^{(p-1)/2}\mathbb Q(\zeta_N)$。所有 $i$ 的总指数模 2 等于 $s$，相乘后仍在分圆域。正实性落到实子域。因 $p\mid N$，且 $1-\zeta_N^{Nx}$ 在 $N$ 外为单位，得 (8)。后一事实也可由全部非平凡 $N$ 次单位根的 $1-\zeta$ 乘积为 $N$ 看出。不能普遍把这里的 $2N$ 改成 $N$，例如 $N=3$ 的反射给 $H=1/\sqrt3$，立方不在 $K_3^+=\mathbb Q$。

这一部分涉及经典的代数 Γ 单项式和分圆域 Kummer 扩张问题，见 [Deligne 的说明](https://www.jmilne.org/math/Documents/Deligne82.pdf#page=55)和 [A Note on Algebraic Γ-Monomials and Double Coverings](https://www.sciencedirect.com/science/article/pii/S0022314X01927143)。这里只给上述消元所能推出的统一界，不主张各个分母上的最优性。

## 5. 从整数格走到数值联合独立

以下是两个可分开审查的推导。第一条仅用[前文 §1–6](odd-zeta-even-beta-and-gamma.md)的条件定理。任取有限个候选，把涉及的分母取最小公倍数 $N$。所有涉及的 Γ 参数均在 $B[N]$ 内。由 (6) 其列独立，因此前文的超越次数公式给出全部所选数的数目作为超越次数。注意不必假设无限多行的群能一次同时实现。

第二条采用[上游证据核查 §2–4](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/36ffcca0bff90822e8e0d2a3b7c57b35f95b6ac1/research/gamma_basis_upstream_round303.md)中的具体命题，免去从奇 ζ 手稿向普通终点 $i$ 迁移相容性和整实现的步骤。取 $A_0$ 为 $k$ 上全部费马曲线 Jacobian 的周期和 $\pi$ 所生成的域，$F_1$ 为 1-动机周期域。所用实质输入和衔接如下。

1. [Γ 标签及 CM 秩](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Exponential/Fields/EPSpec.lean#L97-L104)以及[具体的 Γ 权](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Exponential/Fields/EPSpec.lean#L175-L181)把 $\pi,\Gamma(y)$ 的数值超越次数化为常数列 1 与列 $1/2-c_y$ 的秩。常数列与奇列直和，由 (6) 得第一组联合独立。
2. 采用 [HComparisonTheorem 的几何周期陈述](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/MumfordTate/G/ArchTheorem.lean#L20-L25)与[π 和素数对数的独立性](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/MixedTate/NumericalPeriods.lean#L22-L25)。对任意有限素数对数的 Kummer 系统，权分次只有一个 Tate 缩放参数，核至多是每个对数各一维的平移群。比较点的超越次数为 $1+|R|$，故所有这些平移都存在。和有限个费马 Jacobian 直和，取平移的任一提升。CM 分量在环面内半单，取乘法 Jordan 分解的幺幂部分就固定 CM 周期而保留所需平移。几何周期的轨道结论把任何代数关系推广到全部平移，故素数对数在 $A_0$ 上独立。每个反设只用其中有限多条曲线。
3. 经典几何识别给 $A_0\subseteq F_1$，且 $\log p\in F_1$。对 $1\le j\le N-2$，费马曲线的闭链积分给出 $\mathrm B(1/N,j/N)\in A_0$。端点 $j=N-1$ 用反射公式。由 $\Gamma(1/N)^N=\prod_{j=1}^{N-1}\mathrm B(1/N,j/N)$ 和递推，所有 $\Gamma(a/N)$ 代数于 $A_0$。故第二步的独立性可以扩张到含这些 Γ 值的域。详细闭链与移位见[前文 §7](odd-zeta-even-beta-and-gamma.md)。
4. 采用 [DirichletOverOne.assembled](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Proofs/CommonPeriodFields.lean#L413-L416)的[第一项](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/MixedTate/Dirichlet/Over.lean#L12-L15)，即本原特征、$n\ge2,\ \chi(-1)=(-1)^{n-1}$ 时全部 $L(n,\chi)$ 在 $F_1$ 上独立。取导子 1、4 的两个子族并扩标量至 $\overline{F_1}$，于是两个新行在整个既有系数域上代数无关。得到 (3)。

这里每次都指定了相对系数域。两族分别独立不能替代其中任何一次拼接。上述两条推导共享上游研究，不构成对其两次独立认证。

## 6. 极大性、指数和增长

由 (2) 和平移公式，整个 $K_{\rm all}$ 包含在 $K(\sqrt\pi)$ 中。另一方向由 $\Gamma(1/2)=\sqrt\pi$ 得到。即使排除该参数，$\Gamma(1/6)$ 的显式公式也已给出 $\sqrt\pi$。在 (3) 成立时 $K$ 是以所列数为变元的有理函数域，对变元 $\pi$ 的离散赋值给出 $v(\pi)=1$，而平方的赋值必偶，故 (4) 中的次数恰为二。将 (3) 中的 $\pi$ 换成 $\sqrt\pi$ 可直接得到全部所列正有理点 Γ、素数对数、奇 ζ 和偶 β 所生成域的一组**纯超越生成元**。保持 (3) 中的 $\pi$ 时则为超越基。这里的极大性只针对该域。

**多项式的实际判别。** 用 $t=\Gamma(1/2)$ 表示正平方根，写 $X_y=\Gamma(y)$。有以下子环等式，
$$
 k[\mathcal T,\pi,\pi^{-1},\Gamma(x):x\in\mathbb Q_{>0}]
 =k[\mathcal T,t^{\pm1},X_y^{\pm1}:y\in B].
$$
右边到左边的包含用 $t^{-1}=t/\pi$ 和反射公式，反向用 (2)。在 (3) 成立时，右边就是以所列变量写出的 Laurent 多项式环，对 $\mathcal T$ 的指数仅取非负整数。给定任意有限多项式，把 $\pi$ 换成 $t^2$，用 (2) 代换全部 Γ 值并合并指数完全相同的项。每组的代数系数和分别为零是原式取值为零的充要条件。其中充分性无条件。程序的 `multiplier` 函数以带系数记录的整数行消元，先试一次原关系，失败时试二倍，并重构每条等式。每个代数因子按正实根取值，避免未指定的根号选择。

下述计数无条件。令 $b(d)=|B_d|$，置 $b(1)=b(2)=0$。由 (6) 及 Möbius 反演，
$$
 b(d)=\tfrac12\sum_{\substack{e\mid d\\ e>2}}\mu(d/e)\varphi(e).
$$
因此按**最简分母不超过** $X$ 截断时，
$$
 \sum_{d\le X} b(d)
 =\frac{X^2}{4\zeta(2)^2}+O(X\log^2 X)
 =\frac9{\pi^4}X^2+O(X\log^2 X).
$$
证明是将 $\sum_{e\le Y}\varphi(e)=Y^2/(2\zeta(2))+O(Y\log(2Y))$ 代入反演和。此估计又由 $\varphi=\mu*\mathrm{id}$ 与 $\sum_{t\le Z}t=Z^2/2+O(Z)$ 直接得到。删去 $e=1,2$ 只改变 $O(X)$ 项。相对于所有最简互素半组参数，可保留的比例趋于 $1/\zeta(2)=6/\pi^2$。在 (3) 的前提下这也是相对于 $\pi,\mathcal T$ 的准确超越次数比例。这里的截断与只取 $d\mid N$ 有别。

## 7. 证明和先例的边界

[Conrad 1997 年博士论文](https://perisic.com/marc/PUBL/thesis.pdf#page=101)已经给出按约数相容的 Stickelberger 奇部整基。归一化 Γ 代数商有 Koblitz–Ogus 等先例。参见[独立来源核查](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/36ffcca0bff90822e8e0d2a3b7c57b35f95b6ac1/research/gamma_basis_sources_round303.md)。本文固定选点来保留所有可能出现新方向的 $1/d$，通过二阶提升说明所有整除层可同时用整数消元。对已有结论不主张优先权。

[Lean 源码](GammaBasis.lean)的 `gamma_of_beta` 证明对实际 Euler 积分的代数性假设足以推出所有相应 Γ 值的代数性。`four_rows` 从 Γ 与 π 的联合独立性、π 与所需 Beta 积分在 $A_0$ 上代数、对数在 $A_0$ 上独立且在 $F_1$ 上代数，以及一般 Dirichlet 独立性，推出四行数的联合独立性。复用了已验证的[奇 ζ 和偶 β 特化](PeriodJoin.lean)。没有在 Lean 中证明选点规则、几何实现、CM 秩或上游 Dirichlet 命题。[外部挑战构建记录](https://math.mit.edu/~drew/schanuel/)只按其明示的范围引用。

## 8. 复算选点、代数因子和 Lean 推论

下载 [gamma_basis.py](gamma_basis.py)，使用 Python 3.10 或以上版本。下列命令依次打印分母表、还原一个参数、检查公分母 45 和运行默认测试。

~~~sh
python gamma_basis.py --through 20
python gamma_basis.py --reduce 1/12
python gamma_basis.py --level 45
python gamma_basis.py
~~~

将 [GammaBasis.lean](GammaBasis.lean)、[PeriodJoin.lean](PeriodJoin.lean)、[prepare_basis.py](prepare_basis.py) 和 [prepare_lean.py](prepare_lean.py) 放在同一目录。在配好 [mathlib v4.33.1](https://github.com/leanprover-community/mathlib4/tree/0df444a360eaa60ab8c11dca51a86af692955474) 的 Lean 4.33.1 项目根目录运行以下命令。第二个路径指向含[固定提交](https://github.com/openai/math/tree/0a7d702ba75db81ba09de7600adeefcd637588c1)的本地 Git 仓库。

~~~sh
python /path/to/prepare_basis.py /path/to/math
lake env lean .period-join/FourRows.lean
~~~

脚本核对上游两个定义文件的 Git 对象，沿用前文的版本适配。此检查验证带明示前提的推导。有限矩阵检验与 Lean 推导各自的适用范围见第 7 节。
