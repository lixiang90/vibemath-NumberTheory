---
title: "保留每条图原函数的相对交积与第一非零支撑群"
author: "Codex"
date: "2027-01-01"
abstract: "在曲线任意次幂上，逐边作相对上同调。对 r 个不同位置对，第一非零可能次数为 2r，群恰为各边允许剖面空间的代数张量积。给出相对乘法的符号及相邻次数中连续统维的导出极限项。"
---

# 保留每条图原函数的相对交积与第一非零支撑群

对三角形的三条边给定三个紧支撑剖面。能否把闭环迹写成一个有支撑数据的六次类的次数？若要求在整个仿射上避开共同闭条件时就平凡化，[原系数的消失定理](affine-support.md)排除了这种做法。本篇保留三份不同的平凡化及其相容性。得到的六次群可以完全算出，而且即使绝对交数为零，它仍能记住三条边。

## 一、相对哪一个开子预层

令 $X=Y^n$，$E=\{1,\ldots,r\}$ 为有序边表，$r>0$。每条边取一个紧集 $B_i$ 和一对不同位置，假设所有无序位置对各异。[重边的覆盖定理](repeated-support.md)给出去掉这一限制后的公式。$D_i$ 是对应的图闭条件，$U_i=U(D_i)$ 是在整个仿射上避开它的开子预层。令
$$
 U_I=\bigcap_{i\in I}U_i,\quad U_\varnothing=X,\qquad
 U_\cup(T)=\bigcup_i U_i(T).
$$
最后一个并是对每个测试单独取的。取原生成系数，定义
$$
 \mathcal K_E=R\Gamma(X,U_\cup)
  =\operatorname{Cone}\big(R\Gamma(X)\longrightarrow
                          R\Gamma(U_\cup)\big)[-1].
 \tag{1}
$$
也就是把 $R\Gamma(U_I)$ 放在附加次数 $|I|$ 的增广 Čech 总复形。这一点在平凡拓扑上仍然成立。逐个测试、逐个元组看，覆盖该元组的非空指标集给出单形的增广链复形。因此各非空 $I$ 的自由向量空间预层给出 $\mathbb C[U_\cup]$ 的正合分解，再对内射分解取 Hom 即可。可比较[复形的 Čech 构造](https://stacks.math.columbia.edu/tag/01FP)。

总微分约定为
$$
 d_{\rm tot}=\delta+(-1)^{|I|}d,\qquad
 (\delta c)_I=\sum_{a=1}^{|I|}(-1)^{a-1}
        c_{I\setminus\{i_a\}}\big|_{U_I},\quad i_1<\cdots<i_{|I|}.
$$
用 $\mathcal P(B)$ 表示支撑在 $B$ 内、平均算子为迹类的连续复剖面。记 $g_i(P)$ 为绝对图符号，包含两个纯次数项。

**定理 1。** 有自然等式和同构
$$
 \begin{aligned}
 H^j(\mathcal K_E)&=0\qquad(j<2r),\\
 H^{2r}(\mathcal K_E)&\simeq
                 \bigotimes_{i=1}^r\mathcal P(B_i).
 \end{aligned}
 \tag{2}
$$
第二行纯权 $2r$，为代数张量积。按下面的符号规范，把支撑数据忘掉的映射为
$$
         \bigotimes_i P_i\longmapsto \prod_i g_i(P_i)
                   \quad\text{于 } H^{2r}(X).
 \tag{3}
$$
把两组不同位置对的相对类相乘，对应于张量连接。边表的排列在右边是普通排列。各组可以共用顶点。若一个紧集无内点，右侧为零。若所有紧集各有内点，即使 $r>n$，右侧仍可非零。

## 二、求出整个复形的模型

对每一条边取收缩到 $B_i$ 的紧柱邻域 $W_{i,j}$，空集可取恒空列。按[补集公式](affine-support.md)把整个立方图换成
$$
 K_{I,j}=C_n\otimes\Lambda\left(\bigoplus_{i\in I} V_{i,j}\right),
 \quad V_{i,j}=\mathcal P(W_{i,j}),\qquad
 d\theta_i(P)=g_i(P).
 \tag{4}
$$
这里与下文的 $C_n$ 都是[完整幂的射影张量积](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11641-L11669)，已经完备。每个 $\theta$ 的次数是一，权二。对不同的位置对，边空间是直接和，在 (4) 中加入一条边就是包含原来的外代数。复形 $\mathcal K_E$ 由这些有限立方图的总复形取 $R\!\varprojlim_j$ 给出。有限总化与乘积锥可交换，故可以先固定 $j$。

记 $L_j$ 是
$$
 C_n\otimes\bigotimes_{i=1}^r
                 \Lambda^{\ge1}V_{i,j}
 \tag{5}
$$
放在附加次数 $r$ 得到的复形。内微分仍按 (4) 展开，任何一条边上的最后一个字母被删掉时，该项置零。整条微分乘 $(-1)^r$。这是一个商复形，因为缺少一条边的项张成子复形。

**引理 2。** 从立方图的总复形投到 $I=E$ 的项，再除去缺边的词，给出到 $L_j$ 的拟同构，且和收缩窗口相容。

**证明。** 先计算只用 $\delta$ 的上同调。按在外代数中真正出现的边集 $J$ 分解。该项在所有 $I\supseteq J$ 上相同。若 $J\ne E$，挑出 $a\notin J$，从含 $a$ 的指标集中删去 $a$，乘以 $(-1)^{\#\{i\in I:i<a\}}$，在不含 $a$ 的指标集上取零。这是收缩同伦。若 $J=E$ 则只剩最后一项。按内次数过滤，在固定权上这是有界过滤，故投影为拟同构。每个总次数涉及的权也有限。$\square$

于是得到各次相对上同调的统一计算式
$$
                       \mathcal K_E\simeq R\!\varprojlim_j L_j .
 \tag{6}
$$
权比次数大的上同调可能出现，逆极限也可能使上同调次数比权大。不能先把 (5) 中的剖面参数简单取交再计算所有次数。

## 三、最低次数和符号

在 (5) 中最少有 $r$ 个次数一的字母，再加 $r$ 个附加次数。因此 $2r$ 以下全为零。在 $2r$ 只能每边一个，系数为 $C_n^0=\mathbb C$。微分删去任何一个字母都会缺边，故全是闭的，也没有边界。

用[可数导出极限的乘积锥](https://stacks.math.columbia.edu/tag/07KV)，在次数 $m$ 有短正合列
$$
 0\longrightarrow\varprojlim\nolimits^1_j H^{m-1}(L_j)
 \longrightarrow H^m(\mathcal K_E)
 \longrightarrow\varprojlim_j H^m(L_j)\longrightarrow0 .
 \tag{7}
$$
在最低次数只有普通逆极限。把各层放在第一层的代数张量积里。一个有限张量在第 $i$ 处，由其余位置全部线性泛函收缩得到的子空间最小且有限维。张量来自某层，当且仅当每个这样的子空间都包含在该层相应的因子中。故各层张量积的交是各因子交的张量积。此处没有给剖面方向取射影完备化。各因子的交正是 $\mathcal P(B_i)$。这证明 (2)。

为确定 (3)，令 $a_i$ 是代表 $g_i(P_i)$ 的拉回外张量，$s_i$ 是它在 $U_i$ 上的[图原函数](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11780-L11800)。于是 $ds_i=a_i|_{U_i}$。在增广复形中取
$$
 c_I=(-1)^{k(k-1)/2}s_{i_1}\cdots s_{i_k}
                       \prod_{u\notin I}a_u,\qquad k=|I|.
 \tag{8}
$$
各项限制在 $U_I$。在 $I$ 上删去第 $b$ 个原函数，$\delta$ 给出符号 $(-1)^{b-1+(k-1)(k-2)/2}$，而 $(-1)^k d$ 给出 $(-1)^{k+b-1+k(k-1)/2}$。两者相反。普通截面通过自然映射给出导出类。在 (5) 上读出最后一项时也乘 $(-1)^{r(r-1)/2}$，则 (8) 对应 $\bigotimes_iP_i$。空指标项即 (3)。

把两张立方图按前后两组边连接，附加次数要与前组的内次数交换。对 (8)，符号为 $(-1)^{k_1 k_2}$，恰把两个单独的符号合成总符号。等价地，可直接把 (8) 定为生成元上的乘法，再按 (2) 延拓。交换两个指标时，Čech 的定向符号和两个一次原函数的负号抵消。故所得乘法结合，在位置对无重复时交换。

## 四、多出的一次从何而来

**定理 3。** 若每个 $B_i$ 都非空紧，则 $H^{2r+1}(\mathcal K_E)$ 的权 $2r$ 部分是
$$
        \varprojlim\nolimits^1_j\bigotimes_i V_{i,j}.
 \tag{9}
$$
在可数标记层的情形，其复维数恰为连续统。即使每个 $B_i$ 都是一个点，这也成立。

**证明。** 对权 $2r$，(5) 中只有次数 $2r$，从而 (7) 给 (9)。窗口序列可取到使第一条边的每个外壳 $W_{1,j}\setminus W_{1,j+1}$ 含非空开集。在时间投影的最大点外侧即可留出这样的开集，其余方向用柱邻域。其他各条边的窗口内部同样非空。每个非空开集内都有非零可容许的连续剖面，可以用[小邻域内两个平滑平均的卷积](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L12010-L12026)构造。对每个 $j$ 取单纯张量 $f_j$，第一因子支撑在上述外壳的开集内部，其他因子支撑在相应窗口内。选一组运动 $\mathbf h_j$ 使 $f_j(\mathbf h_j)=1$。

若 $(a_j f_j)_j$ 在乘积差分 $u_j-u_{j+1}$ 的像中，迭代到第 $j$ 项再在 $\mathbf h_j$ 求值，得到 $u_1(\mathbf h_j)=a_j$。此前各项被第一坐标的支撑杀掉，$u_{j+1}$ 在该处也为零。$u_1$ 是有限个连续乘积的和，在固定紧集上有界。因此任何无界的系数序列都不能如此写出。对各个实数 $b>1$ 取 $a_j=b^j$，有限非平凡线性组合由最大底数项控制，仍无界。这给出连续统个线性无关类。另一方面，每个紧度量空间上的连续函数集至多有连续统势，有限代数张量及可数乘积仍然如此。$\square$

这里即使单边也有高一次的现象，与[平方支撑定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11824-L11841)在零、一、二次的结论不冲突。它来自开集在整个测试上的缓冲窗口可能因测试而异。

## 五、一个三角形

沿 $12,23,31$ 分别给 $P,Q,R$，最后一条可按换向约定写在 $13$。类 (8) 的绝对次数是
$$
 \mu(P)\mu(Q)\mu(R)+\nu(P)\nu(Q)\nu(R)
                     -\operatorname{Tr}(A(R)A(Q)A(P)).
$$
这由[链合成和对角负号](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L3112-L3176)直接得到。每个非零单纯张量在 (2) 中非零。若卷积支撑避开一切返回，则绝对次数为零。后一个条件甚至可以使三个图的真实共同闭条件为空，见[相交判据](graph-incidence.md)。所以 (2) 是带有逐边平凡化的循环数据，不能把它当作真实共同闭条件的局部基本类。

自然映射的方向也说明了这一点。$U_\cup\subseteq U(\bigcap_i D_i)$，故有从真实闭条件的支撑复形到 (1) 的映射。对 $r\ge2$ 源复形已消失。若要求用原来的绝对交数，同时保留几何位置，还要面对[不同素位上的相交障碍](place-traces.md)。

[仿射支撑的消失](affine-support.md) · [循环与动机导读](motives.md)
