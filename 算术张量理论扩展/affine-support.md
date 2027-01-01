---
title: "仿射测试上的支撑为何会漏掉高余维交积"
author: "Codex"
date: "2027-01-01"
abstract: "对任意有限并交的平移图闭条件，证明在原有系数下带支撑复形只取决于其中包含的各个两位置图族。两个不同位置对的图相交时，全部带支撑上同调消失。给出补集的显式导出极限，同时辨明它与逐边相对复形的区别。"
---

# 仿射测试上的支撑为何会漏掉高余维交积

在三个位置上分别给 $12$、$23$ 两条边规定图族，闭条件记作 $D_1,D_2$。在一个仿射测试上可能出现以下情形。第一块满足 $D_1$ 而避开 $D_2$，第二块正好相反。两块的无交并避开了 $D_1\cap D_2$，却没有一条边在整个仿射上被避开。

在通常以局部覆盖作下降的理论中，这个差别可由覆盖消除。算术张量曲线原来的[测试拓扑是平凡的](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L3412-L3427)。本篇证明，对于原文的生成系数，这个差别能使一个支撑复形整体消失。

## 一、两位置部分

固定 $X=Y^n$，用[相交理想](graph-incidence.md)中的闭条件。令
$$
 D=\bigcup_{\ell=1}^q\bigcap_{a\in F_\ell}D_a .
 \tag{1}
$$
各 $F_\ell$ 有限非空，每个 $D_a$ 给不同位置上的一条边，取向先统一为 $i<j$。用 $e(a)$ 表示位置对。允许同一位置对反复出现。给每个位置对 $e$ 取
$$
 B_e^*=\bigcup_{\ell:\ e(a)=e\ {\rm for\ all}\ a\in F_\ell}
                     \bigcap_{a\in F_\ell} B_a,\qquad
 D_0=\bigcup_e [B_e^*]_{{\rm gr},e}.
 \tag{2}
$$
没有贡献的并取空集。空紧集不给出条件。$D_0$ 是包含于 $D$ 的所有单对图族的并。一个包含方向由闭包单调性得到。反过来，若某个运动 $h$ 不在 $B_e^*$，在自由轨道上令该对的比值为 $h$，其余时间远离这两点并相互远离，则 (1) 失败。此处取的是普通运动的交，两个不同运动仍可能在标记轨道处相遇。

令 $U(D)(T)$ 为闭条件 $D$ 在仿射测试 $T$ 的整个基上为空的元组。用第 IV 篇同一[生成系数和支撑约定](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11780-L11800)，置
$$
 R\Gamma_D(X)=\operatorname{Cone}
        \big(R\Gamma(X,\mathscr E^\bullet)\to
             R\Gamma(U(D),\mathscr E^\bullet)\big)[-1].
 \tag{3}
$$

**定理 1。** 限制与放大支撑分别给出拟同构
$$
 R\Gamma(U(D_0),\mathscr E^\bullet)\ \xrightarrow{\ \sim\ }\
 R\Gamma(U(D),\mathscr E^\bullet),\qquad
 R\Gamma_{D_0}(X)\ \xrightarrow{\ \sim\ }\ R\Gamma_D(X).
 \tag{4}
$$
它们逐权成立。特别地，若每一项 $F_\ell$ 都涉及至少两个不同的无序位置对，则 $R\Gamma_D(X)=0$。允许相邻边，也允许不交边。

例如，单条图的支撑二次类仍由[上游紧传播定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11824-L11841)给出。若两个重叠时间窗口在同一对位置上相交，则它们的共同剖面只能在普通窗口的交内取支撑。即使标记点还给出其他相遇，这些也不能增加 (3)。若放在两个不同的位置对上，则不论窗口多宽，连四次类也没有。

## 二、让仿射上的单位理想有一个生成测试

取 $A_n$ 为上游联合坐标环。对每一项 $a$ 选一列分离坐标 $h_{a,j}$，$j\ge1$，使
$$
 B_a\Subset U_{a,j}\Subset V_{a,j},\qquad
 V_{a,j+1}\Subset U_{a,j},
 \qquad \bigcap_j V_{a,j}=B_a .
$$
$U,V$ 是内外窗口，逆的极深系数趋于零，各次选择用新行。可令 $h_{a,j+1}$ 整除 $h_{a,j}$。更具体地说，任一固定 $f\in J_a$ 在所有充分大的 $j$ 都被 $h_{a,j}$ 整除。在[第 IV 篇的分离坐标除法](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L3812-L3864)中，只要新外窗口落在 $f$ 的消失邻域内，逆的系数小于 $f$ 的深度余量，且新行与 $f$ 的有限行分开，就可执行同一个除法。原文允许增加无关位置。递推时也可满足前一项的这三个要求。可数柱形基来自标记层的可数共尾性。

各处用独立变量，取仿射基环
$$
 S_j=A_n[(T_{a,\ell})_{\ell,\ a\in F_\ell}]
   \bigg/\left(
      \sum_{a\in F_\ell} h_{a,j}T_{a,\ell}-1
                       \ \ (1\le\ell\le q)\right).
 \tag{5}
$$
取联合求值 $A_n\to S_j$ 与自由标记，如[多位置探针](multi-probes.md)第一节。记此测试为 $P_j$，标记所生成的像预层为 $U_j$。即 $U_j(T)$ 包含所有通过某个 $T\to P_j$ 拉回的标记。$S_j$ 有到 $A_n[1/\prod_a h_{a,j}]$ 的映射，每个关系选一项取倒数即可。这个局部化有普通元组读数，故非零。特别是 (5) 满足多位置探针定理的条件。

**引理 2。** 在预层上 $U_1\subseteq U_2\subseteq\cdots$ 且 $U(D)=\bigcup_j U_j$。

**证明。** 由 $h_{a,j}=b_{a,j}h_{a,j+1}$，将下一层的变量送到 $b_{a,j}T_{a,\ell}$，得到 $S_{j+1}\to S_j$，故有包含。每个关系确保整张仿射避开该项的交。

反向在 $T$ 上给一个避开 $D$ 的元组，选位置的提升和联合求值代表 $\alpha:A_n\to S$。每个 $\ell$ 给出单位理想
$$
                \sum_{a\in F_\ell}S\alpha(J_a)=S.
$$
只需有限多个元素见证。由上面的除法，对所有充分大的 $j$，$\alpha(h_{a,j})$ 在每一项里已经生成单位理想。选系数即把 $\alpha$ 延伸到 $S_j\to S$，连同原来的联合求值比较给出保标记箭头。无须给所有元组一致选择系数。$\square$

这里若把和为一的条件换成要求某个固定系数是单位，就改变了开子预层。特别地，$F_\ell$ 只有一条边时 (5) 正好是对这个坐标作局部化。

## 三、在各层计算导出截面

**引理 3。** 设 $P$ 是一个由标记生成的测试，$U$ 是其标记的像预层。若系数复形有下界且各项水平，则
$$
        \Gamma(U,\mathscr E^\bullet)=\mathscr E^\bullet(P)
                 \ \xrightarrow{\ \sim\ }\ R\Gamma(U,\mathscr E^\bullet).
 \tag{6}
$$
这里水平指两条箭头在分离位置上给同一映射时，在系数上作用相同。

**证明。** 每个元组定义上都来自 $P$，两种拉回对全部位置相同，所以在普通截面上可在 $P$ 处求值。像预层的成员资格在二元无交并上逐块检验。确实，两块给出到同一个 $P$ 的箭头，它们由测试范畴中的[余积](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L4236-L4245)合成一个箭头。

为说明高次消失，按[完整幂的无高阶上同调证明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L4327-L4396)先限制到由标记生成的测试。任一带标记测试保留标记平移的全部代表后给到这一子范畴的反射箭头。保留位置的求值不变，反射后仍在 $U$ 内，因为原来到 $P$ 的箭头只使用这些位置。反射余积给生成测试间的余积。再取其中能覆盖 $U$ 全部元组的探针。对任意 $c$，$c+P$ 有此性质。出自 $c$ 的逗号范畴由加 $P$ 收缩，因有从恒等和常对象 $c\to c+P$ 到加 $P$ 的自然变换。全探针范畴本身也如此收缩。水平系数在该子范畴为常数，由求值给出识别。用所引证明的自由可表预层分解，即得各项无高阶上同调。$\square$

对引理 2 的并，有
$$
 R\Gamma(U(D),\mathscr E^\bullet)
           \simeq R\!\varprojlim_j\mathscr E^\bullet(P_j).
 \tag{7}
$$
可直接把自由向量空间预层 $\mathbb C[U(D)]$ 写成 $\mathbb C[U_j]$ 的递增并。两份 $\bigoplus_j\mathbb C[U_j]$ 之间用一减移位给出长为一的正合分解。对系数的内射分解取 Hom，直和变为直积，就得到右边的乘积锥。式 (6) 用普通截面的自然映射，可以同时用于所有层和开集包含。由[多位置探针定理](multi-probes.md)再把右边换成 $R\!\varprojlim K(P_j)$。各个替换都保留完整幂的限制映射。

## 四、只剩下单对图族

对任意紧集 $L\subset Z$，记 $\mathcal P(L)$ 为迹类可容许的连续剖面中支撑在 $L$ 内者。对边 $e$ 令
$$
 L_{e,j}^-=\bigcup_{\ell\ \text{只用}\ e}
                       \bigcap_{a\in F_\ell} U_{a,j},\qquad
 L_{e,j}^+=\bigcup_{\ell\ \text{只用}\ e}
                       \bigcap_{a\in F_\ell} V_{a,j}.
$$
则
$$
 \mathcal P(L_{e,j}^-)\ \subseteq\ V_e(P_j)\
                         \subseteq\mathcal P(L_{e,j}^+).
 \tag{8}
$$

左包含来自 (5)。对只用 $e$ 的一项，每个 $h_{a,j}$ 在其内窗口上满足消失余量。为避免边界问题，可从一开始在 $B_a$ 与分离坐标的实际内窗口之间再选一个严格较小的 $U_{a,j}$，并在上式用它。于是各 $h_{a,j}$ 均在该项内窗口之交的余量理想中。关系使得整个交可避开，再取有限并。

右包含用普通读数。设 $h\notin L_{e,j}^+$，把第 $e$ 对的比值定为 $h$，其余时间远离这两点且彼此远离。每个 $F_\ell$ 都至少有一条边的分离坐标泛点可逆。对含别的位置对的项，用时间分离保证这一点。对只用 $e$ 的项，用 $h$ 的选择。故在该元组的泛点读数环中 (5) 可解。具体地，对各项选一可逆的坐标，用其逆作系数，其他系数置零。原坐标在泛点读数下交换，所用的逆与它们也交换。若一个可避开紧集包含 $h$，其方程在此处全为零，却在 $S_j$ 中生成单位理想，矛盾。

两列窗口收缩到 $B_e^*$。若 $B_e^*$ 为空，外窗口最终为空。否则内窗口都是 $B_e^*$ 的邻域。由 (8)，剖面塔可由任何一列收缩到 $B_e^*$ 的紧邻域代替。这里说的是交错取子列，不能直接把导出极限换成普通交集。

为核实 (4) 中的自然映射，可在两塔中都使用相同的方向和剖面。$U(D)\subseteq U(D_0)$，且每个 $U_j$ 的标记迟早在后一塔的某个成员中，由引理 2 及拉回得到逐级包含。其限制映射在 $K$ 坐标中就是剖面的包含。反过来，由 (8) 可把后一塔中充分小的剖面空间包含到前一塔中任一级给定的剖面空间。来回复合恰是各自的过渡映射。交错抽取后得到同一个逆系统的两条共尾子列，其导出极限相同。例如在乘积锥中，删去两个保留项间的有限个坐标，只须逐个用相邻差分消元。因此第一条拟同构成立。取 (3) 即给第二条。$\square$

由此也得到便于复用的补集公式。对每个 $e$ 取一列收缩到 $B_e^*$ 的紧柱形邻域 $W_{e,j}$，空集用恒空列。则
$$
 R\Gamma(U(D),\mathscr E^\bullet)\simeq
 R\!\varprojlim_j
 \left(C_n\otimes\Lambda\left(\bigoplus_e\mathcal P(W_{e,j})\right),
                          \ d\theta_e(P)=g_e(P)\right).
 \tag{9}
$$
对若干个单边补集的所有有限交，可以预先对每条边固定分离坐标。式 (5) 只需把相应的坐标取逆。省略一部分条件的拉回就是插入剖面空间。窗口的夹逼在所有交上同时成立，故 (9) 也给出整个交换图的模型。

## 五、消失意味着什么

取三个位置，$P,Q$ 为非零非负光滑紧支撑剖面，紧方向可取常数。两条边 $12,23$ 的绝对乘积沿 $1,3$ 积分给 $\mu(P)\nu(Q)$，严格为正。相应的几何闭条件之交甚至有自由轨道上的位置，但 (3) 的四次支撑群为零。故没有把这个乘积提升到 (3) 且遗忘后仍为原乘积的办法。

这里没有推翻上游的平方支撑定理。第 IV 篇[在取环交数前先忘掉支撑](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L12571-L12581)。下一篇把每个避开图族的开子预层分别保留，求一个不同的相对群，并给出它到绝对上同调的映射。

[逐边相对交积](cubical-cycles.md) · [循环与动机导读](motives.md)
