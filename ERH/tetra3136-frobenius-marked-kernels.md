---
title: "判别式 3136 四次域的 Frobenius 负平面与两步 theta 提升的三列行列式"
date: "2026-11-30"
abstract: "在三个 13 进素位分别标记相对 Frobenius 的负平面，以完全分裂的 181 为对照。对 Axiom Math 提升框架中的新有限数据，求出秩一出口的特征矩阵分解，并用秩二出口在同一自守目标空间得到正交列。证明在共同本原化后，三个方向只要在至少两处变化，任何非零稳定整约化中的三列外积就是单位。一个范数 169 的子式和同列上的单位子式具体说明了这种差别。"
---

# 判别式 3136 四次域的 Frobenius 负平面与两步 theta 提升的三列行列式

在三个素位分别选对负平面，可以落实到两条 theta 提升的有限 Schwartz 函数上。对本文构造的带标记核，第二步保留整个负平面时，三个输出位于同一自守形式空间，且两两 Petersson 正交。它们或者全为零，或者具有同一个正范数。进一步，在任何稳定的 $13$ 进整格中消去这组列共有的整除量之后，只要三个方向在至少两处变化，三列外积就是本原的。这给出了此构造能够提供的余体积公式，也排除了按三个素位各加一阶的推断。[此前的迹核同源计算](tetra3136-two-marked-steps.md) · [上游两步提升的有限求值](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/UpperBound/Seesaw/EdgePairEvaluation.lean#L849-L871)

## 三个负平面进入同一份有限数据

令 $M$ 为四次多项式 $X^4-2X^3+2X^2+2$ 的分裂域，$T=\mathbb Q(\zeta_7)^+$，$\mathrm{Gal}(M/T)=V_4$。取 $r^3-r^2-2r+1=0$，从 $r_1=r$ 开始按 $r_{j+1}=2-r_j^2$ 排列三个根。三个特征方向 $e_j$ 的相对 Frobenius 符号是 $c_j=2r_j-1$ 的二次剩余符号。按同一顺序计算如下。[数域和三个二次特征](tetra3136-prime-bias.md)

| 有理素数 | $r$ 的剩余类 | 三条轴的符号 | 负平面 $W_v$ |
|---|---:|---|---|
| $13$ | $5$ | $(+,-,-)$ | $\langle e_2,e_3\rangle$ |
| $13$ | $3$ | $(-,-,+)$ | $\langle e_1,e_2\rangle$ |
| $13$ | $6$ | $(-,+,-)$ | $\langle e_3,e_1\rangle$ |
| $181$ | $81,138,144$ | 各为 $(+,+,+)$ | 各为 $0$ |

在辅助 CM 域 $E=T(i)$ 取模数 $\mathfrak m=(3+2i)\mathcal O_E$。它选出表中三处各自上方 $i\equiv5$ 的一支，$\mathcal O_E/\mathfrak m\simeq\mathbb F_{13}^3$，与共轭模数互素。对这两个有理素数，$(1-c_j^{90})/2$ 同时给出第 $j$ 轴的负空间投影的剩余值。在 $13$ 处 $90\equiv6\bmod12$，在 $181$ 处 $90=(181-1)/2$。这使三个不同的平面可以写成同一份模矩阵函数。$181$ 处无可标记的非零负方向，保留原真空，局部测试数据相对于对照的乘数为一。全局周期在 $181$ 处的赋值是另外的量。

以下取上游一般酉群 theta 核的相邻两条边 $S_0\to S_1\to S_2$，固定相容的无穷位联合调和向量。在分裂素位使用整坐标，在中间空间取三条坐标轴，有需要时可取在分次的定号部分。构造只要求有文中用到的坐标块。所有未标记素位的数据以及两条边的归一化都固定。`vacuumDatum` 接受指定剩余矩阵上任意函数，`IsEdge.isArrow` 允许把这些有限数据与固定的无穷位向量配对。这样给出修改后真正的 theta 算子。上游主不等式所用的 `pointDatumY` 在水平处指定包含矩阵，辅助域也另取 $F_\delta(\zeta_{q_1})$。本文没有将新数据识别为其原有的算术列族。[剩余矩阵函数的入口](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/Lib/Weil/DualPair/KernelLaws.lean#L69-L79) · [具有任意有限数据的提升](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/Lib/Weil/Lift.lean#L795-L819) · [原有点数据](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/UpperBound/Objects/Rows.lean#L714-L726) · [原有辅助域](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/Data/FieldsAndPlaces.lean#L1274-L1285)

记 $R_j$ 为第 $j$ 个空间上的有限右平移，$L_\Phi$ 为数据 $\Phi$ 的提升。上游的形式等变公式给出

$$
 L_{\omega(g,h)\Phi}=R_{j+1}(h)L_\Phi R_j(g)^{-1}.
 \tag{1}
$$

所以同时移动第一条边的终点和第二条边的起点时，两个中间平移严格相消，连复合算子本身都不变。在 `finEval` 层，相应的中间作用传到输出张量的两支，再在复合时相消。以下直接改变测试函数的支撑。[自守提升的等变公式](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/Lib/Weil/Lift.lean#L927-L946) · [两步有限核的等变公式](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/UpperBound/Seesaw/EdgePairEvaluation.lean#L1012-L1038)

## 第二步只读一个协向量时

先写一个素位，记 $q=13$、$W=W_v$。三个素位的测试函数取张量积。固定源坐标协向量 $\alpha$ 和终点坐标向量 $z$。对 $u\in W\setminus0$、$\ell\in W^\vee\setminus0$，把 $\ell$ 在正特征线上延拓为零。第一条边取剩余矩阵 $u\alpha$ 的点函数，第二条边取 $z\ell$ 的点函数，未指定的矩阵条目均取零。相应的复合算子记为 $D(\ell,u)$，定义在同一个源形式空间，取值于同一个目标形式空间。

任取 $g\in\mathrm{GL}(W)$。把它提升为当地整矩阵，在正特征线上以其行列式的逆作用，并在共轭素位取逆转置。这给出行列式严格为一的有限酉群元素。因此在两条边的 Weil 变换公式中，行列式特征均为一。式（1）给出 $D(\ell g^{-1},gu)=D(\ell,u)$。$\mathrm{GL}(W)$ 在每个 $\ell(u)=s$ 的非零向量与非零协向量对上可迁，包括 $s=0$。可用 $u$ 和 $\ker\ell$ 选基，$s=0$ 时再选一个 $\ell$ 读数为一的向量。于是复合算子只依赖 $s$；三处同时操作时，它只依赖三个读数的元组。[整点在剩余矩阵和无穷位向量上的作用](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/Lib/Weil/DualPair/KernelLaws.lean#L133-L161)

令 $\chi$ 为 $\mathbb F_{13}^{\times}$ 的奇特征，延拓 $\chi(0)=0$。将第一条边换成沿 $u$ 的带符号和 $\Phi_u^\chi=\sum_{t\ne0}\chi(t)^{-1}\delta_{tu\alpha}$，其系数是代数整数。对三处分别取 $\chi_v$，记 $\boldsymbol u=(u_v)$、$\boldsymbol\ell=(\ell_v)$。对 $s_v\ne0$ 作代换 $t_v\mapsto t_vs_v$；若某个 $s_v=0$，该处的特征和为零。这得到一个**自守算子恒等式**

$$
 L_{\Psi_{\boldsymbol\ell}}L_{\Phi^{\boldsymbol\chi}_{\boldsymbol u}}
 =\left(\prod_{v\mid13}\chi_v(\ell_v(u_v))\right)\mathcal P_{\boldsymbol\chi}.
 \tag{2}
$$

这里 $\mathcal P_{\boldsymbol\chi}$ 是三个读数全取一时的复合算子，包含数域、无穷位及所有周期信息。它可以为零。固定一个源形式和一份秩一的第二步数据后，变动输入方向所得的目标列全部共线。把许多不同的第二步数据排成方阵，可以得到非零子式；该方阵的行是不同的算子读数。

## 两阶整除出现在哪个行列式里

取 $\zeta=\zeta_{12}$，$\chi(2)=\zeta$，系数域 $F=\mathbb Q(\zeta)$。选系数素位 $\lambda\mid13$ 满足 $\zeta\equiv2$；它与标记负平面用的三个 $T$ 素位作用不同。每个 $W_v$ 用表中的有序基。对每条射影方向任选代表，局部矩阵为 $C_\chi=(\chi(\ell(u)))_{\ell,u\in\mathbb P^1(\mathbb F_{13})}$，行指标属于对偶射影直线。每列有 $13$ 个模长一的条目。两个不同方向的读数之比遍历 $\mathbb F_{13}^{\times}$ 各一次，故 $C_\chi^*C_\chi=13I_{14}$。

更一般地，若 $\chi(t)\equiv t^k\bmod\lambda$，矩阵约化为 $(\ell(u)^k)$。二项式展开和 Vandermonde 行列式给出秩 $k+1$。由于 $13C_\chi^{-1}=C_\chi^*$ 整，所有局部 Smith 指数都是零或一。

| $k$ | 1 | 3 | 5 | 7 | 9 | 11 |
|---|---:|---:|---:|---:|---:|---:|
| 单位不变量数 | 2 | 4 | 6 | 8 | 10 | 12 |
| 一阶不变量数 | 12 | 10 | 8 | 6 | 4 | 2 |

在三个素位上都取 $\chi$ 和同三列 $u_x=(1,x)$，$x=0,1,2$，先用三行 $\ell_y=(1,y)$，$y=0,1,2$。单个素位的三阶子式是 $\zeta^3+2\zeta^2-\zeta-1$，范数 $13$。三处同步取行后，每个条目变为 $\chi(1+xy)^3$，行列式为 $-2\zeta^3$，是 $13$ 进单位。若仍用原三列，在三个素位把行斜率依次改为 $(0,1,2),(0,5,3),(0,5,4)$，则得到

$$
 \det\begin{pmatrix}
 1&1&1\\1&\zeta^{11}&\zeta^6\\1&\zeta^3&\zeta^4
 \end{pmatrix}
 =4\zeta^3-\zeta^2-\zeta,\qquad
 N_{F/\mathbb Q}(4\zeta^3-\zeta^2-\zeta)=169.
 \tag{3}
$$

这个子式在 $\lambda$ 的赋值恰为二，在其余三个系数素位是单位。它的二阶子式 $\zeta^{11}-1$ 在 $\lambda$ 是单位。决定整列的是全部三阶子式。令 $a=(1,0),b=(0,1)$ 为协向量，把三行换成 $(a,a,a),(b,a,a),(b,b,a)$，**保持三个输入列不动**，子式变为 $\zeta^2-\zeta$，绝对范数为一。故这个完整读数矩阵的三列外积没有新增整除。对任何这样的三行三列，所有共轭条目模长至多一，Hadamard 不等式还给出非零子式的绝对范数至多 $3^6=729<13^3$。式（3）已达到这种单一子式可能具有的最高 $13$ 阶数。[四个子式、全部共轭和 Smith 指数的精确复算](verify_tetra3136_marked_kernels.py)

## 让两步的列留在同一自守空间

把第二条边改为固定的秩二剩余矩阵 $J_v$ 的点函数。$J_v$ 把 $W_v$ 同构到终点的一块二维坐标空间，在正特征线和其余坐标上为零。终点另留一条轴来补偿行列式。三个 $J_v$ 合作同一份第二步数据 $J$。对固定的源形式 $f$，定义目标形式 $Y_{\boldsymbol u}=L_J L_{\Phi^{\boldsymbol\chi}_{\boldsymbol u}} f$。每处用同一个 $g_v\in\mathrm{GL}(W_v)$ 在 $W_v$ 和 $J_vW_v$ 上作用，并在两端各自的补偿轴上取逆行列式，便有 $g'_v J_v g_v^{-1}=J_v$。结合（1）得到

$$
 R_2(g')Y_{\boldsymbol u}=Y_{g\boldsymbol u},\qquad
 Y_{(t_vu_v)_v}=\left(\prod_v\chi_v(t_v)\right)Y_{\boldsymbol u}.
 \tag{4}
$$

式中 $g'$ 表示各处的终点提升。不同的整提升只要模 $13$ 相同，就在这些列的张成空间上作用相同。这给出了三个有限一般线性群的作用。任意两个不同的射影方向元组，在一个素位有两条不同的线。当地取矩阵使第一条线乘 $2$，第二条线恒等。由于 $\chi_v(2)\ne1$，这两个向量在同一个酉算子下有不同特征值。Petersson 内积下它们正交。用群的可迁性，所有射影代表给出同一个范数 $\nu(f)$。因此对任意三个不同的方向元组，

$$
 \det\!\left(\langle Y_{\boldsymbol u_i},Y_{\boldsymbol u_j}\rangle_{\rm Pet}\right)^{1/2}
 =\nu(f)^3 .
 \tag{5}
$$

这里的三列经过了**同一份第二步核**。它们都取值于原来的单个目标形式空间。$\nu(f)$ 是一个真实的提升范数，有限群计数不能给出它的正下界。[有限平移保持 Petersson 内积](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/Lib/Adelic/AutomorphicForms/RealConvolution.lean#L430-L449)

源端也有一个可检验的条件。若源有一条补偿轴，取 $h_0(t)$ 在 $\alpha$ 所读的坐标上乘 $t$，补偿轴上乘 $t^{-1}$。式（1）给出 $L_{\Phi^\chi_u}R_0(h_0(t))=\chi(t)L_{\Phi^\chi_u}$。因而只要源形式在任一被标记处球形，取 $t=-1$ 就使整组输出为零。这涵盖测试素位在水平之外、输入在当地为标准紧子群不变的情形。欲使（5）为正，源必须带有相应的非平凡特征分量。

上游的算术提升链还要求，测试函数用到的有限平移在 $M_0\,\mathrm N Q$ 之外都为零，这里 $M_0$ 表示其主水平。若 $13\nmid M_0\,\mathrm N Q$，上述带符号剩余函数就需要把 $13$ 纳入水平，并在改变后的源格上重新核算指标和分母。剩余矩阵的系数为代数整数只解决了测试函数这一步。[平移的支撑和算术链数据的定义](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/UpperBound/Objects/Columns.lean#L961-L975)

## 任何非零整约化的三列秩

以下结论允许目标整格含有轨道张成的格以外的向量。设这些形式有一个含特征值的系数域，$\lambda$ 位于 $13$ 上，目标给定一个在上述有限群作用下稳定的当地整格。在该格中把非零轨道共有的均匀化子幂除去，使至少一列模 $\lambda$ 非零。由可迁性，各列的整除阶原本就相同。这是局部本原化，共有因子本身仍可能含有自守周期的算术信息。

**命题。** 若三个不同的射影方向元组在至少两个素位上发生变化，则本原化后的三列模 $\lambda$ 线性无关。它们在这个实际目标整格中的外积赋值为零。若只在一处变化，当该处 $k\ge2$ 时结论也成立。

**证明。** 写 $\kappa$ 为剩余域，$\chi_v(t)\bmod\lambda=t^{k_v}$。由（4），整约化中这些列的张成空间是以下 $\kappa$ 表示的非零商。每个素位取射影直线方向的符号 $[u]$，关系为 $[tu]=t^{k_v}[u]$，再对三处取张量积。其对偶由相应齐次函数组成。任一非零稳定对偶子空间都包含所有函数

$$
 (u_1,u_2,u_3)\longmapsto
 \ell_1(u_1)^{k_1}\ell_2(u_2)^{k_2}\ell_3(u_3)^{k_3}.
 \tag{6}
$$

具体验证如下。单处的上三角幺幂群在仿射图 $(x,1)$ 上平移，固定无穷远点。它的不变函数空间由 $y^{k_v}$ 和支于无穷远点的齐次点函数张成。三个幺幂群的生成元减去恒等后是可交换的幂零算子，故非零稳定子空间中有共同的不变向量。每处的 $\operatorname{diag}(2,1)$ 在上述两个函数上有不同的特征值 $1,2^{-k_v}$，可在三处分别投影，得到一个非零的基函数纯张量。无穷远点函数的轨道张成所有齐次点函数，因而可在每一处取得 $y^{k_v}$。再分别平移到任意非零协向量的 $k_v$ 次幂，就得（6）。这一论证直接作用于目标商的对偶，所以（6）是对**同一组三列**可用的模 $\lambda$ 线性读数。

单个方向在（6）中的读数向量是各处 Veronese 向量的纯张量。两列只要在至少两个因子中不成比例，它们的非平凡线性组合在按其中一因子展开时具有矩阵秩二，无法等于第三个纯张量。如果三个互异元组共变化至少两处，其中必有一对相差至少两处。若只在一处改变，次数 $k\ge2$ 的 Veronese 曲线的三个不同点线性无关，这可在仿射坐标用 Vandermonde 行列式验证，含无穷远点时先作射影换基。于是三列在商中仍线性无关。证毕。[三方向情形的有限域复核](verify_tetra3136_marked_kernels.py)

对完整的**系数**矩阵，还能算清最后的例外。若三个方向仅在一个 $k=1$ 的因子中改变，它们模 $\lambda$ 的秩是二。固定因子的列有单位条目，可用整左逆去掉。在 $F$ 的当地格中，用 $C_\chi^*C_\chi=13I$ 得到这三列的局部 Smith 指数恰为 $(0,0,1)$。这项精确的例外值只用于系数矩阵，命题对实际形式给出的是秩下界。

写 $b_\lambda(f)$ 为未本原化时**单列**在目标格中的整除阶，$Y_1,Y_2,Y_3$ 为至少在两处改变方向的三列。命题和（5）把同一批列的两个读数化成

$$
 v_\lambda(Y_1\wedge Y_2\wedge Y_3)=3b_\lambda(f),\qquad
 V_{\rm Pet}(Y_1,Y_2,Y_3)=\nu(f)^3 . \tag{7}
$$

两边都正好是单列贡献的三倍对数。这个构造没有额外的带标记外积整除项。要得到净增益，具体未决量是相容算术模型中 $b_\lambda(f)$ 和各共轭嵌入处 $\nu(f)$ 的比较，或须使用超出（4）的两步数据。上游的同列定理要求同一周期恒等式、源的指标控制和目标格上的估计同时成立。本文尚未得到满足这些条件且具有净增益的非零自守整列。判别式 $3136$ 四次域的全高度零点问题仍然开放。[上游同一算术列族的精确条件](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/MainInequality.lean#L177-L198)
