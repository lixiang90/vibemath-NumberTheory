---
title: "同时避开若干平移图时的系数复形"
author: "Codex"
date: "2027-01-01"
abstract: "把多位置图补集的测量问题归结为固定普通元组上的高度。证明可局部化的生成测试上，算术张量曲线的系数复形可以用一个带剖面参数的 Koszul 复形替代，剖面方向用代数外幂。"
---

# 同时避开若干平移图时的系数复形

在[算术张量曲线第 IV 篇](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/README.md)中，完整次幂只需单位置的测量和原函数。避开某些图以后会多出图的原函数。若同时避开多条边上的图，这些原函数还有没有新的关系？答案直接影响高余维交积的计算。

以下证明一个用于[多轴支撑](affine-support.md)和[相对交积](cubical-cycles.md)的技术定理。我们保留原文的仿射测试、平凡拓扑与生成系数 $\mathscr E^\bullet$，使用原文关于测量、高度、图框架及谱的结果。只需把测量的单射性延伸到一类具体测试上。无需在新开集上假设 Künneth 公式。

## 一、局部化和生成测试

沿用[图的相交理想](graph-incidence.md)的 $Y,Z,A_n$，写 $\mathbf x=(x_1,\ldots,x_n)$ 为有标记的坐标。对有限条边取分离坐标 $h_a$，其内外紧柱窗口记为 $U_a\Subset V_a$。允许多条边用同一对位置，但每一对的两个位置不同。用
$$
 L=A_n[1/\prod_a h_a]
$$
作一个自由测试。即按[联合求值的构造](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L3412-L3444)，取位置为 $n$ 个标记的自由 $Z$ 集，联合求值取自然映射 $A_n\to L$。还允许测试 $T$ 用环 $S$ 代替 $L$，只要求有与联合求值交换的环映射 $S\to L$。因此局部化测试有保标记的箭头到 $T$。每条边的分离坐标可从单独的层拉回。空表取 $L=A_n$。

取 $i<j$。称紧集 $D$ 在 $T$ 的这对标记上可避开，若 $(x_i,x_j)\in N(D)(T)$，即在整个测试上避开图闭条件。令
$$
 V_{ij}(T)=\{P\in C_c(Z,\mathbb C): A(P)\text{ 是迹类，且 }\operatorname{supp} P\text{ 可避开}\}.
$$
零剖面总是允许。有限个可避开紧集的并仍可避开，这是有限并的闭包规则。因此 $V_{ij}(T)$ 是向量空间。写
$$
 g_{ij}(P)=\mu(P)e_i+\nu(P)e_j+B_{ij}(A(P)),\qquad
 (\mu,\nu,A)=\int P(h)(1,R(h),D_h)\,dh .
$$
这里 $D_h$ 是一次调和空间 $H$ 上的拉回。定义和中间核的符号见[第 IV 篇的核作用](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2945-L2989)。

记 $C=\mathbb C1\oplus H\oplus\mathbb C e$ 为三次分量的调和代数，$C_n=C^{\widehat\otimes_\pi n}$。以下的移位用文字指明。生成元 $\theta_{ij}(P)$ 线性依赖于 $P$，有上同调次数一、权二。

**定理 1。** 在上述测试上有自然的乘法拟同构
$$
 \mathscr E^\bullet(T)\longrightarrow
 K(T)=C_n\otimes_{\mathbb C}
       \Lambda_{\mathbb C}\left(\bigoplus_{i<j}V_{ij}(T)\right),
 \qquad d\theta_{ij}(P)=g_{ij}(P),\quad d C_n=0 .
 \tag{1}
$$
这里 $\Lambda$ 是代数外代数。自然性指保标记的拉回，右侧使用剖面空间的包含。置换位置时按[换向规则](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L3016-L3030)将 $P$ 换成 $P^{\rm op}(h)=R(h)^{-1}P(h^{-1})$。空表还原完整次幂。

先证明几个测量事实。只需在 $L$ 上排除意外的等式。若等式已在 $T$ 上成立，限制到 $L$ 仍成立。

## 二、在一个普通元组上读高度

固定 $\mathbf z\in Z^n$，使每条边的相对运动都在其外窗口 $V_a$ 之外。称这样的元组为可读。各 $h_a$ 在该元组泛点可逆。故 $L$ 中每个元素都可读为泛点上的有理自同态，放在有限行的共同常数上，添恒等因子不变。还在几乎所有有限素位上严格。事实上，在所有分离坐标的公共标记层上，若 $p$ 足够大，每条边的平移后的外窗口都不遇到点稳定子。它们的时间有界且不含单位，而[这一层最终只有时间为 $\log p$ 的循环生成元](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L25790-L25822)。因此逆的极深在这些素位为零。

**引理 2。** 在每个可读元组上，原文内在点空间的每个赋范阶段都有到该元组泛点高度 Hilbert 完备化的有界读数。添行及放大内在圆盘和这一读数相容。

**证明。** 我们只用固定元组的泛点高度。以下给出所需的有界性论证，因为对一般仿射测试不能直接引用原文在完整探针上的比较。

**第一步，打包给出泛点代价界。** 记 $C_{\mathbf z}(b)$ 为读出 $b$ 后其图的负次数除以常数的秩。在 $L$ 中按[第 IV 篇的打包定义](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L8458-L8498)以代价 $c_i\ge1$ 打包一列元素 $b_i$。断言存在依赖元组与这份打包的常数 $C_0$，使
$$
                   C_{\mathbf z}(b_i)\le C_0c_i.
 \tag{2}
$$
说明打包证据如何通过局部化。其事件幂等元记为 $m(F)$。从证据的无限素数集中任选两个不同的、在上段全部严格的素数 $p,q$。若 $f\in I_{p\mid q}(x)$，则在 $\mathbf z$ 上某个 $f^a$ 透过 $p$ 处的一致正深度消失。具体地，[原文的对角分离法](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L8444-L8455)给一个 $q$ 带的方程 $b$，在 $p$ 上为局部单位。$(bf)^a$ 落入 $p$ 切片方程生成的理想，因为 $bf$ 在该切片的零集上消失。有限表示中的乘子都在 $p$ 严格。每条方程在 $p$ 有正余量，位置是某个标记的固定平移。故可除去 $b^a$。互换 $p,q$ 亦然。

因此小概率事件的泛点相对秩趋于零。否则取下降事件 $E_j$，概率至多 $2^{-j}$ 而相对秩至少 $\eta>0$。打包证据给 $y$ 满足 $y-1\in sL,\ m(E_j)y\in r^j L$，其中 $r,s$ 分别在上述两理想。$y$ 在 $q$ 处短窗口为一加幂零，故有满泛点秩。在 $p$ 的任意给定时长 $d$ 上，取 $j$ 足够大有 $m(E_j)y=0$。严格幂等元及其补的像长度之和等于全长，分别受泛点秩乘时长控制，故各自取等。$y$ 在 $p$ 的核长度每单位秩至少为 $\eta d$。对它的图与水平轴用[交长度估计](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L21420-L21438)，得到 $\eta d\le C_{\mathbf z}(y)$，矛盾。这里仅在这两个素位用到了严格性。

在可测分配的空间上加一个代价一的空白符，取距离
$$
               \int_{\alpha\ne\beta}(c_\alpha+c_\beta)\,d\Pr .
$$
有限期望代价的分配模零集构成可分完备空间。可用有限字母和有理区间逼近，完备性用相邻距离可求和的子列。小事件估计使每项分配的输出在 $\mathbf z$ 处唯一且按相对秩连续。确实，先取有限多个共同字母的相等事件，余集可压到任意小。这里的唯一性只针对读数。

稠密可数列的读数只用可数多个行。任一输出中若有其他行，移到新副本不改变该输出在此元组处的泛点图，由秩连续性即可。应用[等柱下降引理的图版本](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L21046-L21120)，该读数降到可数行中的有限集。这一步只作用于一张水平图，并不要求局部化函数在整个 chart 上下降。固定有限行的条件由同一移行检验可知是闭的，其上 $C_{\mathbf z}\le N$ 亦闭，因次数上半连续。Baire 定理给一球，其内输出都在固定行上有统一代价界 $N$。球心可改成有限值分配，记其最大代价为 $c_*$。把概率空间分成 $O(1+c_*+c_i)$ 个等概率事件，使每次只在其中一块改写为 $i$ 或空白都留在球内。两种输出之差在读数上就是相应的事件乘 $b_i$。加回并用图代价次可加性即得 (2)。此处并未把小概率当作小极深。

**第二步，从代价到高度。** 测试上的点圆盘按[内在列表规则](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L8581-L8647)生成。先看有界单位列表 $[u_i]/d_i$，两个列表 $g^{d_i}u_i^{\pm1}$ 以代价 $d_i$ 打包。由 (2) 与固定 $g^{-1}$ 的泛点代价，$C_{\mathbf z}(u_i^{\pm1})=O(d_i)$。若采用同一个有理单位类的其他代表，以下只需单位的稳定代价，挠元的稳定代价为零。

对生成点列表 $P_i/d_i$，三条平面坐标在一次固定换基后是单位，其以 $d_i^2$ 为分母的列表有界。于是三个单位的稳定代价均为 $O(d_i^2)$。在该元组上的共同泛点常数使用[稳定高度公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L21611-L21642)，单位正对数的积分至多为单次代价。由一次固定逆换基回到原坐标，阶的最大值至多另加一个积分有界的函数。具体可在新行上将逆矩阵各元素写成两个单位的和，取它们的正对数最大值。这个界独立于 $i$。各点的读数能逐项添行，归一化高度不变。于是
$$
                   3q_{\mathbf z}(P_i)\le C_1+C_2d_i^2.
$$
此处 $q_{\mathbf z}$ 是未除以 $\sum R(z_i)$ 的高度。单位的稳定代价、有限行上的正泛函和极化均在泛点有理读数上计算。固定矩阵的分解也只需泛点，在额外行使用平移参数的[泛点 Vandermonde 论证](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L6403-L6441)即可。该计算与[第 IV 篇的有界性证明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L8675-L8713)相同，但没有使用全局窗口的极深范数。

高度平方根的三角不等式保证圆盘生成步骤保留界。有限行的泛点 Hilbert 空间用添行等距嵌入，取其共同 Hilbert 完备化。读数在每个圆盘的规范半范数下有界，故可先除去零半范数，再完备化。各图上的取值和极化在有理点相容，延拓后仍相容。引理得证。$\square$

## 三、剔除伪关系

**引理 3。** $L$ 的标记及其所有平移在分离后仍是自由的。在这些标记上，一次调和参数和二次外幂参数的测量都是单射。若一个重复位置的代入 $(ax_i,bx_i)$ 避开图族 $D$，则它已在整条曲线上避开该图族。

**证明。** 可把各位置的时间取得彼此足够远，使元组可读。对两个不同的平移标记，还可使其普通比值不为一。对角的一个分离坐标在这里泛点可逆，故在 $L$ 中不幂零，从而这两个位置没有被分离关系等同。这个论证也用于同一位置的两个不同平移。

在一个可读元组，把引理 2 的高度用在[成对测量](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L7553-L7599)的两个复分量上。原来各完整位置拉下来的测量在这个读数下仍有同一极化公式，因为在有理近似上就是同一泛点读数，参数只从完整位置拉来。对其张成的闭空间作正交投影，得到在每个阶段有界的线性读数
$$
        L_{\mathbf z}p_{\mathbf x}(v)=\sum_iD_{z_i}v_i .
$$
固定 $t>0$，初始时间足够分开时，把任一坐标加上纯时间 $t$，所得元组仍可读。新旧读数之差为 $(D_t-I)D_{z_i}v_i$。由 $\|D_{-t}\|=e^{-t/2}$ 可知 $D_t-I$ 可逆。这给出测量的有界左逆，射影外平方给出二次参数的左逆。即使等式要到某一更大的圆盘阶段才出现，仍能在该阶段作相同读数。分离不影响这些值，因为测试本身是不同位置不合并的测试。

最后，若 $a^{-1}Db$ 含在某 $\chi$ 处返回的运动，对该紧集的任一分离坐标在对角上都有正深度下界。令第 $i$ 个运动为一，其他位置的时间均趋向负无穷，同时保持各时间差足够大。这些元组可读，所有 $h_a^{-1}$ 在 $\chi$ 处的极深都是 $o(1)$，因为每条边至少有一端的尺度趋向零。故 $L$ 中任何固定元素在这些读数上的极深也至多为 $o(1)$。上述对角分离坐标不可能为单位，矛盾。没有返回时用[第 IV 篇的代入判据](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L4091-L4129)即可。$\square$

所有这些必要条件在 $T$ 上也成立，由保标记拉回到 $L$ 看出。特别地，若一对不同位置上可避开一个紧集，则在每个可读元组上其普通相对运动都落在该紧集之外。否则用于证实避开的单位分离坐标在该元组处为零。

## 四、分开一元原函数和图原函数

用[生成系数的原定义](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11267-L11332)。原文一元复形为
$$
 S^\bullet:\quad \mathbb C\ \xrightarrow{0}\ H\oplus E_0
       \ \xrightarrow{(v,u)\mapsto u}\ E,\qquad
 E=\widehat\Lambda_\pi^2 H,\quad E_0=\ker\omega .
$$
$E_0$ 位于次数一、权二。由引理 3，权一和二次外幂没有额外等式。权二原函数的生成元来自下列情形。

1. 一元原函数只在各个位置给出 $E_0$。重复位置拉回的图原函数由引理 3 和[对角拉回公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11113-L11146)也已经属于这里。
2. 不同位置的原函数先按平移和反向统一到 $i<j$。它的剖面属于 $V_{ij}(T)$，其外微分的符号为 $g_{ij}(P)$。减去标准外张量 $b(P)$ 所给的原函数，剩下的是两个一元原函数。这是因为两种外张量只相差纯位置上的收缩零项，并且[框架在共同补集上线性](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L10924-L10939)。
3. 若这些标准图原函数之和的微分是纯位置项，则每一对位置的混合算子 $A(\sum P)$ 都为零。由[紧支撑忠实性](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2736-L2790)，每一对上的剖面之和为零，故相应的原函数之和也为零。一元部分的微分本来就是单射。

因而在取更高乘积之前，原函数已经是各一元部分与各剖面空间的直和。对每个剖面选择原文的标准 $b(P)$，得到整个复形的描述
$$
 (S^\bullet)^{\widehat\otimes_\pi n}\otimes
          \Lambda\left(\bigoplus_{i<j}V_{ij}(T)\right),
 \qquad d\theta_{ij}(P)=b(P)_{ij}.
 \tag{3}
$$
说明这里的完备化。在权大于二的自由扩张中，截断规则只作用于同一位置的完整一元族。所有位置都是平移标记，故这些规则正是一元截断。一份[允许完备化的有限列表](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11575-L11634)只出现有限多个个别图原函数，每个的参数空间为 $\mathbb C$。把它们的剖面张成空间取基，分解到 (3)，各个代入在这一有限列表中有界，杀掉代数关系及其闭包。反向把各位置的完整一元族及这有限个基的图原函数加入列表。混合外张量在该列表中由简单张量按射影范数逼近，正如[完整幂上的证明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11696-L11733)。在代数词上互逆，再在这个扩大列表中取极限，给出 (3)。取遍有限列表不会添入无限个独立剖面方向的无穷和。

最后，逐位置投影 $S^\bullet\to C$ 是有界乘法链映射，具有[有界链收缩](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11735-L11761)。按图原函数个数不超过 $a$ 过滤 (3)，微分保留或降低此数。在每个固定权上过滤有限，分次上投影是完整幂的拟同构张量一个零微分向量空间，故总投影也是拟同构。它将 $b(P)$ 送到 $g(P)$，得到 (1)。各步骤在保标记限制下使用相同的剖面，故自然。$\square$

本文计算的是探针本身的值。要算一个开子预层的导出截面，还须说明这些值怎样拼合。这是[下一篇](affine-support.md)的工作。

[相交理想](graph-incidence.md) · [循环与动机导读](motives.md)
