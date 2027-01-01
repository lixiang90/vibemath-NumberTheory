---
title: "任意图支撑的相交理想与两种尺度的判据"
author: "Codex"
date: "2027-01-01"
abstract: "在算术张量曲线的原仿射测试上，用各条边的最小消失深度求出任意有限个图条件的理想和。由此判定所有有限并交之间的包含关系。只有公共轨道还不够，必须允许部分顶点在标记轨道、其余在自由轨道。"
---

# 任意图支撑的相交理想与两种尺度的判据

在三个位置上同时要求 $x_1$ 是 $x_2$ 的某个平移、$x_2$ 是 $x_3$ 的某个平移，得到的复合约束是[算术张量曲线第 I 篇的传递性](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L27716-L27833)。一般图还有另一种问题。若两组互不相连的条件各自要求一个素位，它们能同时成立吗？若它们要求同一个素位，能否据此对一个新位置也施加条件？

本文先求出相交的理想，再从理想给出判定闭集包含的充要条件。这里的闭集按上游原来的仿射测试定义。下一篇考察[在这种闭集上取支撑的上同调](affine-support.md)。

## 一、闭条件与判据

在未除以紧群的曲线 $Y$ 上用运动群 $Z=\mathbb R\times K$，时间 $t(z)$，倍率 $R(z)=e^{t(z)}$。固定有限个位置 $[n]$。一条边 $e=(i,j;B_e)$ 指 $i\ne j$ 和非空紧集 $B_e\subset Z$，记
$$
 D_e=\{(x_a): (x_i,x_j)\in [B_e]_{\rm gr}\}.
$$
右边取平移图的闭包。可以反向并把紧集换成逆集，允许重边。考虑由这些闭条件经有限交与有限并所得的表达式。把恒真、恒假也包括在内。包含是指在一切仿射测试上的闭子集包含。上游的[定义及下降](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L27487-L27542)和[图闭包定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L27634-L27712)把一次交对应到联合坐标环 $A_n$ 中相应理想之和的根基。

对任一有理地方 $v$，令 $X_v=Z/D_v$ 为[紧的标记轨道](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L25734-L25785)，$D_v$ 是一个点的稳定子。另用 $Z$ 自身的左移轨道。取以下数据。

* 任选 $S\subset[n]$ 和一个地方 $v$，把 $i\in S$ 的位置放在 $X_v$，其余位置放在 $Z$。允许 $S$ 为空或全部。
* 同在 $X_v$ 的两点用 $x_i\in B_e x_j$ 检验。同在 $Z$ 的两点用 $z_i z_j^{-1}\in B_e$ 检验。跨越两部分的边恒取假。

称此为两种尺度的检验。它是一条计算规则，下面不预设每一组混合数据都来自一个已有的域值点。

**定理 1。** 两个表达式 $D,D'$ 满足 $D\subseteq D'$，当且仅当每组上述数据使 $D$ 成立时都使 $D'$ 成立。特别地，一组边条件的交非空，当且仅当它们可以同时在一个共同的标记轨道上成立。

后一条只判定非空。对它，若混合数据满足所有边，跨部没有边，故把自由轨道上的位置一起投到同一 $X_v$ 即可。若 $S$ 为空可任取一个地方。反向使用上游的[标记域值测试](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L27472-L27485)，或直接用定理的包含判据。

若只在一个标记的 Lie 层工作，以上及下文均可使用该层的 $Z,X_v$ 和联合坐标环。以下采用上游的图坐标、窗口与秩估计为输入。

## 二、理想和中的最小深度

记 $L_p=\log p,\ L_\infty=1$。在一个运动元组 $\mathbf z$ 和位于 $v$ 的标记 $\chi$ 处，令
$$
 c_i=L_v R(z_i),\quad
 d_e(W)=
 \begin{cases}
 \infty & z_i z_j^{-1}\in W,\\
 \min(c_i,c_j)& z_i z_j^{-1}\notin W,\ z_i\chi\in W z_j\chi,\\
 0 & \text{其他}.
 \end{cases}
$$
省略的自变量是 $\mathbf z,\chi$。第一行称普通命中。若 $d_e>0$ 则标记轨道上的关系成立。写 $B\Subset W$ 表示 $B\subset\operatorname{int}W$，窗口取紧柱集。$v_\chi(f)$ 表示各局部读数下的消失深度下界，非负表示严格，$\ge b$ 表示透过时长 $b$ 消失。以下条件均对给出该 $\chi$ 的所有环境求值成立。参看[读数和深度规则](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L27215-L27336)、[单边窗口](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L3545-L3579)。

令 $J_e$ 为[单边余量理想](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L27521-L27569)在 $A_n$ 中的扩张。给非空有限边表 $E$，令 $J_E=\sum_{e\in E}J_e$。定义
$$
 m_E(\mathbf W)=\min_{e\in E}d_e(W_e).
$$

**定理 2。** 一个坐标 $f\in A_n$ 属于 $J_E$ 当且仅当存在逐边的 $B_e\Subset W_e$ 与一个 $\epsilon>0$，使得

1. 所有边普通命中 $\mathbf W$ 时 $f(\mathbf z)=0$。
2. 在其他元组和一切标记读数上 $v_\chi(f(\mathbf z))\ge\epsilon m_E(\mathbf W)$。

这里结论给出理想本身，尚未取根基。两个界的常数都与无关位置的取值无关。

**证明。** 正向直接对有限和取共同较小的窗口和下界。反向证明分两步。

**把一列方阵合成一个辅助方阵。** 给一组边 $F$ 和窗口 $B_e\Subset U_e\Subset V_e$。在每条边上取[分离方阵](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L3797-L3811)，在 $U_e$ 上有正余量，在 $V_e$ 之外有逆，逆的极深系数至多给定的 $a>0$。取各自的独立因子，补恒等到同一常数上，把这些映射叠成一列。用[同时保核的方阵化](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26749-L26769)压成一个辅助映射 $D_F$，允许增加独立常数因子。它的各个投影系数是严格的常数映射。在这里暂不指定这一整列的颜色。

在 $U_e$ 全部普通命中的区域 $D_F=0$，且消失余量至少是 $b_F m_F(\mathbf U)$，其中 $b_F>0$ 取各边系数的最小值。在 $V_e$ 没有全部普通命中时，它泛点可逆，且
$$
 v_\chi(D_F^{-1})\ge -a\,m_F(\mathbf V).
 \tag{1}
$$
事实上，取达到有限最小值的边，方阵化后的核在每个时长上都包含于该边映射的核。故逆所需的位移不大于该边的位移。这正是[原传递性证明中的窗口逆判定](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L27762-L27789)，一列可以有任意有限个分量。投影是固定常数，故原有的平移协变、秩一致连续性、图代价界和读数相容性均保留。

**二分归纳。** 单边时用上游的增添变量引理。一般时把 $E$ 分成非空的 $F_1,F_2$。对这两组作上面的构造，取 $V_e\Subset W_e$ 且 $a<\epsilon$。将所得两个方阵 $D_1,D_2$ 再合为
$$
 D=P_1D_1+P_2D_2
$$
并保持列核。于是 (1) 对整个 $E$ 成立。把 $f$ 与构造 $D$ 的常数放在独立因子上。写 $\eta=m_E(\mathbf V)$，令
$$
 b=f\otimes D^{-1}\quad(\eta<\infty),\qquad b=0\quad(\eta=\infty).
$$
此处分区仅用普通命中，与标记无关。则 $b$ 严格，在有限处 $v_\chi(b)\ge(\epsilon-a)\eta$。得到
$$
 f\otimes 1=b(1\otimes P_1D_1)+b(1\otimes P_2D_2).
 \tag{2}
$$
右边第 $i$ 项在 $F_i$ 的所有内窗口上普通命中时为零，并有 $b_{F_i}m_{F_i}(\mathbf U)$ 的深度界。

需证右边确实是两个坐标。以下把原来[两边分解中的换色步骤](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L27791-L27827)用到两个子表。逆的图由交换两因子得到，图代价有原界。取逆的秩距离由逆差公式保持，公共普通区域外侧还有 $f=0$ 的缓冲区，因而零延拓仍一致连续。水平性及共同右移协变由图运算给出。在留数读数上，$\eta>0$ 时 $b$ 为零。在尺度为 $s$ 的序列读数上，$\eta/s$ 趋向无穷时同样为零。这个条件在允许的换代表下不变。逐边看，两个位置均大时只需知道标记点的关系。一个大一个不大时，普通比值逃出紧窗口，有限深度不可能在 $s$ 的单位下趋向无穷。两个都不大时位置不变。最后对有限表取交。在余下读数上 (1) 使逆存在于读数环，故所有读数相容。

在新增的整个常数上，能作除法的读数只指定 $D^{-1}P_1D_1$ 这一个无辅助因子的算子，其他读数指定零。第一项在每个读数都是 $f$ 与此指定算子的张量，满足双交换子规则。第二项由相减同样成立。这样做无须两个非常数投影分量在原来的颜色上交换。两项现在各自可用归纳假设，分别属于 $J_{F_1},J_{F_2}$，得证。$\square$

## 三、两个尺度为何是必要的

把左式写为若干个交的并。只需考虑单个非空边表 $E$ 和
$$
 \bigcap_{e\in E}D_e\ \subseteq\
       \bigcup_{l=1}^q\ \bigcap_{f\in F_l}D_f .
 \tag{3}
$$
空并允许 $q=0$。右侧若有空交则恒真，左侧为空交时可把所有时间充分分开处理。式 (3) 等价于
$$
        \prod_{l=1}^q J_{F_l}\subseteq\sqrt{J_E}.
 \tag{4}
$$

若一组检验数据违反 (3)，对每个 $l$ 选出一条不成立的 $f_l$，并取 $h_l\in J_{f_l}$ 为分离方阵。若失败在同一部分内部，外窗口选到仍不成立，这可由紧性做到。令 $h=\prod_l h_l$。全在自由轨道时各因子在给定元组处泛点可逆，而 $J_E$ 中每个坐标在那里为零。故 $h$ 无正幂属于 $J_E$。

若存在标记部分，选共同基点 $\chi\in X_v$，把标记位置写成 $z_i\chi$。在每个这样的位置同时把 $z_i$ 换成 $z_i u_T$，其中 $u_T$ 在 $\chi$ 的稳定子内，时间趋于正无穷。在有限位可取周期的正整数倍，在无穷位可取任意正时间。自由部分的代表固定。

于是左侧每条边要么普通命中，要么两端的 $c_i$ 都趋向无穷且有标记命中。故对 $E$ 的任意给定窗口，$m_E$ 趋向无穷。另一方面，标记部分内部失败的边在 $\chi$ 处没有分支。自由部分内部失败的边，两端尺度固定。跨部边普通比值逃出窗口，较小端尺度固定。因此所有 $h_l$ 在这些元组上最终泛点可逆，在 $\chi$ 处逆的极深都有统一上界。若 $h^a\in J_E$，定理 2 使它最终为零，或在 $\chi$ 处透过任意给定的时长消失。乘上极深有界的逆，两种情形都矛盾。故 (4) 不成立。

## 四、没有第三种检验

设检验从不违反 (3)。给每个 $F_l$ 选一个 $g_l\in J_{F_l}$。按定理 2 选相应的外窗口 $\mathbf V_l$ 和系数 $\epsilon_l$。证明存在 $E$ 上的窗口 $\mathbf W$ 和常数 $c>0$，使
$$
 \max_l m_{F_l}(\mathbf V_l)\ \ge\ c\, m_E(\mathbf W).
 \tag{5}
$$
约定左侧空最大值为零。若右侧是无穷大，要求左侧也是无穷大。这样至少一个 $g_l$ 在相应普通元组上为零。右侧有限时，由严格性和最有利的一项可得乘积的统一下界。因此 (5) 实际给出 $\prod_l J_{F_l}\subseteq J_E$。空乘积用一。

反设 (5) 不可能。让 $\mathbf W$ 沿可数柱形邻域基收缩，取 $c=1/j$，逐次选反例。每个 $F_l$ 中取达到最小值的一条边，过子列后记为固定的 $f_l$。

先说明一个紧性事实。对有限个自由位置，若部分边的普通相对运动趋近指定紧集，则在这些边连成的每个分量上，选树并把根通过共同右移置为一。树边有收敛子列，故整个分量收敛。其余不同分量可以相互远移，使指定的有限多条跨分量边都不命中给定紧集。于是若所有 $E$ 边都是普通命中而每个 $f_l$ 不普通命中其外窗口，就能在极限使全部 $E$ 成立而所有 $f_l$ 失败。这里用到目标紧集位于外窗口的内部。这处理了 $m_E=\infty$ 沿子列发生的情形。

余下设 $0<\lambda_j=m_E(\mathbf W)<\infty$。再取子列使所有 $c_i/\lambda_j$ 都在扩充非负轴上收敛。把极限为零者放在自由部分，其余放在 $S$。

* 自由部分内部的 $E$ 边必为普通命中，因为有限的深度至多为一个小端的尺度。跨部不可能有 $E$ 边，因其比值逃出窗口。自由部分内部的 $f_l$ 不普通命中。用刚才的紧性事实处理这些顶点。
* $S$ 内全部 $E$ 边在标记轨道上成立到收缩窗口。$S$ 内的 $f_l$ 在其外窗口上连标记命中也没有，否则它的深度与 $\lambda_j$ 的比值有正下界。

若地方固定，$X_v$ 紧，取极限即可得到违反 (3) 的数据。若地方变动，过子列只须处理 $p_j\to\infty$。在 $S$ 内每条 $E$ 边上选实际传递两个标记点的运动，过子列使它们都收敛。沿任意固定闭路乘起来，得到时间有界的稳定子元素。其极限必为一。确实，在任意固定标记 Lie 层上，[除有限个素数外稳定子由一个时间为 $\log p$ 的元素生成](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L25790-L25822)，时间有界就只能投到一。各层分离点。

由此每个分量上选树可得到真正的自由轨道位置。内部 $f_l$ 的极限比值若落在它的目标紧集，则原来沿树的运动最终落在外窗口内，它确实传递那两个标记点，矛盾。把各分量以及原自由部分都相互远移，得到全自由反例。故 (5) 成立，完成定理 1。$\square$

## 五、两个应用

**闭路检验。** 对一个连通图，指定每条边的运动后，取根和生成树。树确定其余位置，非树边分别要求一个回路乘积固定根。必须在同一基点满足全部条件。若只检验每个乘积各自属于某个稳定子，会漏掉基点和地方之间的制约。允许紧集时在各边同时选择标签即可。

**混合检验不可略去。** 在实二次商 $\mathbb Q(\sqrt5)$ 上，取 $p=2$，$\sigma$ 为非平凡元素。令两个平行条件在 $1,2$ 上分别要求比值为单位和 $(\log 2,\sigma)$。二次整生成元的多项式 $X^2-X-1$ 在模二下不可约，所以第一返回投到 $\sigma$。由[有限商的返回和无穷位像](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26343-L26364)，两条件只能同时出现在 $2$ 处，在该轨道确能同时成立。另取新点 $3$，令 $D'$ 要求点 $1,3$ 的比值落在 $[0,\log 2]\times\{1,\sigma\}$。若三点全在同一标记轨道，这个结论恒成立。若三点全在自由轨道，前提从不成立。可是把 $1,2$ 放在 $2$ 处，点 $3$ 放在自由部分，就违反了包含。这里的混合尺度来自同一仿射坐标环内的深度估计。

[两种支撑的上同调](affine-support.md) · [各素位的闭环迹](place-traces.md) · [循环与动机导读](motives.md)
