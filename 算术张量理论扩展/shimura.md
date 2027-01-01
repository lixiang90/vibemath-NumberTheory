---
title: "从闭图类的对称锥到 Shimura 数据"
author: "Codex"
date: "2027-01-01"
abstract: "将图除子的体积正分支复化为管域。独立边参数下，局部对称性恰好筛出可配备不变度量的经典 Shimura 域。给出有理结构、极化、矩阵作用与一个来自导子 37 的四元数例子。"
---

# 从闭图类的对称锥到 Shimura 数据

给定一条算术张量曲线，哪些图对应能够组成一个 Shimura 簇的参数？先要区分三个层次。交数给出实锥，其管域可能是 Hermitian 对称域。选定有理代数和极化后才有 Shimura 数据。还要选有限阿代尔层，才能谈具体算术商和 Hecke 对应。

本篇在[曲率分类](curvature.md)的独立边参数假设下完成前两步，并给出第三步的选择。算术张量曲线负责提供可选的谱空间与交数。所得簇是经典的 Shimura 簇。我们还没有从未加选择的曲线内在地恢复一个有理模型。

## 一、问题和答案

对实图参数空间 $W$，令 $V$ 为最高交数除以阶乘，$\Omega$ 为 $\{V>0\}$ 中含纯对角单位 $o$ 的连通分支。管域及其势为
$$
 \mathcal T=W+i\Omega,\qquad
 F(X+iY)=-\log V(Y),\qquad
 \omega_{\mathcal T}=i\partial\bar\partial F .
 \tag{1}
$$
$X$ 和 $Y$ 各是一份实参数。这里的 $i$ 是外部复化的虚数单位，与某个四元数内部的虚方向无关。$o$ 附近的正定性见[曲率公式](curvature.md)。在整个正分支的正定性也可由[双曲多项式论证](positive-cone.md)得到。

**定理 1。** 设各条边分别允许任意给定有限维实算子空间，各条边和纯对角坐标相互独立。以下条件等价。

**条件一。** 在 $io$ 附近，(1) 给出的 Kähler 度量局部对称。

**条件二。** 对每个有向两步路径 $i\to j\to k$（三点不同），全部允许的算子 $A,B$ 都满足
$$
 BA\in W_{ik},\qquad |BA|=|B||A| ,
 \tag{2}
$$
其中 $|A|^2=\operatorname{Tr}_{\mathbb C}(A^*A)/2$。

**条件三。** 整个管域可写成下表中的域的直积，具备来自有理 Shimura 数据的不变度量，按各因子取常数倍后等于 (1) 的度量。

| 连通分支 | 管域的描述 | 连通对称域的实群，略去中心和有限核 |
|---|---|---|
| 一个顶点 | 上半平面 | $\mathrm{SL}_2(\mathbb R)$ |
| 两点，边空间实维 $s>0$ | 维 $s+2$ 的 Lorentz 锥管域 | $\mathrm{SO}_0(2,s+2)$ |
| $r\ge3$，实对称矩阵 | Siegel 上半空间 | $\mathrm{Sp}_{2r}(\mathbb R)$ |
| $r\ge3$，复厄米矩阵 | 正定复厄米锥的管域 | $\mathrm{SU}(r,r)$ |
| $r\ge3$，四元数厄米矩阵 | 正定四元数厄米锥的管域 | $\mathrm{SO}^*(4r)$ |

**证明的必要性。** $Z\mapsto-\bar Z$ 保持势，给出反全纯等距映射。固定点集 $i\Omega$ 全测地，因为从固定点沿固定方向出发的测地线由唯一性保持不动。诱导度量为 $D^2(-\log V)$ 的正常数倍。环境曲率平行时，限制到全测地子流形的曲率也平行。由[实曲率定理 1、2](curvature.md)得到 (2) 和表中全部实锥。以下构造验证充分性。

## 二、厄米矩阵分支的有理模型

令 $\mathbb F=\mathbb R,\mathbb C,\mathbb H$。分别选取 $B=\mathbb Q$、一个虚二次域或任一正定有理四元数代数，选定 $B\otimes_{\mathbb Q}\mathbb R\simeq\mathbb F$。对合取恒等、复共轭或标准四元数共轭，统一记为星。令
$$
 U=B^r,\qquad
 h(x,y)=\operatorname{Re}\sum_i x_i^*y_i,\qquad
 \psi((x,y),(x',y'))=h(x,y')-h(y,x').
$$
这里实部在 $B$ 上取有理值。$U$ 为右 $B$ 模，$h$ 是有理正定对称型。取
$$
 G_B=Z_{\mathrm{GSp}(U\oplus U,\psi)}(B^{\rm op})^\circ ,
 \qquad
 h_0(a+ib)=
 \begin{pmatrix}aI&-bI\\ bI&aI\end{pmatrix}.
 \tag{3}
$$
右乘代数同时作用在两半空间。$h_0$ 是 Deligne 环面 $\mathbb S=\operatorname{Res}_{\mathbb C/\mathbb R}\mathbb G_m$ 到 $(G_B)_{\mathbb R}$ 的实代数同态，相似比 $a^2+b^2$。取它的 $G_B(\mathbb R)$ 共轭类。

在 Siegel 描述中，用图 $\{(Zv,v)\}$ 记录复结构的 $i$ 特征空间。以 $h$ 的 Gram 矩阵 $P$ 写，通常的对称坐标是 $ZP^{-1}$。与右乘交换且相对 $h$ 对称的实算子恰为左乘厄米矩阵。因此含 $h_0$ 的分支是
$$
 Z=X+iY,\qquad X=X^*,\quad Y=Y^*>0,\qquad X,Y\in M_r(\mathbb F).
 \tag{4}
$$
对 $g=\left(\begin{smallmatrix}A&B'\\C&D\end{smallmatrix}\right)$ 作用公式为 $(AZ+B')(CZ+D)^{-1}$。实厄米平移和 $Z\mapsto L Z L^*$ 已可把 $iI$ 移至任一点，取 $L=Y^{1/2}$ 即可。它们在实单位连通分支中。反过来，正的 Siegel 分支内与右乘交换的每个图都具有 (4) 的形式。

**Shimura 公理的核对。** 以下采用 [Milne，Introduction to Shimura Varieties，第 5 节](https://jmilne.org/math/xnotes/svi.pdf) 的公理。$G_B$ 是连通约化群，可由半单代数的等距中心化子描述看出。也可在实 Lie 代数中看出，它在转置下稳定，故由紧实型的复化得到约化性。权同态为有理标量。伴随 Hodge 型由 Siegel 环境限制，只可能为 $(-1,1),(0,0),(1,-1)$。$h_0(i)$ 诱导的伴随对合在模中心后是负转置，给出 Cartan 对合。

再检验没有被遗漏的平凡伴随因子。取 $r\ge2$。略去标量相似比后，Lie 代数形如
$$
 \begin{pmatrix}a&b\\c&-a^*\end{pmatrix},\qquad b=b^*,\quad c=c^* .
$$
非紧切向部分含有 $\operatorname{diag}(H,-H)$ 及 $\left(\begin{smallmatrix}0&H\\H&0\end{smallmatrix}\right)$，$H$ 遍历全部厄米矩阵。在伴随代数中任何被 $h_0$ 平凡作用的简单因子必为紧因子，且与上述非紧部分交换。用 $H=I$ 得 $b=c=0$、$a=-a^*$。再与所有 $H$ 交换，先用坐标投影再用非对角元，得 $a$ 是中心标量。它在伴随代数中为零。这排除了上述因子。单顶点直接取 $B=\mathbb Q,r=1$ 的模曲线数据。

**度量。** 把 $Y$ 看作 $U_{\mathbb R}$ 上实线性变换。由厄米谱定理，
$$
 \det_{\mathbb R}(Y|U_{\mathbb R})=\Delta(Y)^{\dim_{\mathbb R}\mathbb F},
$$
其中 $\Delta$ 为相应厄米行列式。Siegel 势 $-\log\det_{\mathbb R}(\operatorname{Im}Z\,P^{-1})$ 拉回为 $-(\dim_{\mathbb R}\mathbb F)\log\Delta(Y)$ 加常数。故 (1) 是不变度量。域的对称性也可直接由 $Z\mapsto-Z^{-1}$ 验证，它固定 $iI$，在该点的微分为负恒等。由传递性得到处处对称。

## 三、两点分支

在边空间选实正交基，用该基声明有理坐标。令 $t=(d_1+d_2)/2$，$u=(d_1-d_2)/2$，$Q=t^2-u^2-\sum_{\alpha=1}^s x_\alpha^2$。在这个有理二次空间上加一个双曲平面，取
$$
 \widetilde Q(a,z,b)=2ab+Q(z),\qquad
 w(Z)=(1,Z,-Q(Z)/2).
$$
令 $\widetilde B$ 为对应双线性型。则
$$
 \widetilde Q(w)=0,\qquad
 \widetilde B(w,\bar w)=2 Q(\operatorname{Im} Z).
$$
故管域映入正定向二平面的空间。每条这样的各向同性复线的首坐标非零，否则实部、虚部在一条零向量的正交补中张成正二平面，与该补的正指数至多一矛盾。归一化首坐标便得到逆映射。选择未来锥决定连通分支。式 (1) 的势是射影线范数的负对数加常数，变换代表元只改变一个局部全纯非零函数的模的对数。

取正交 Shimura 数据 $\mathrm{SO}(\widetilde Q)$，Deligne 环面在正二平面按 $z/\bar z$ 旋转，在负定补上平凡。其伴随型由跨两部分的线性映射读出，$i$ 的作用给标准 Cartan 对合，$s+2\ge3$ 时伴随实 Lie 代数单且非紧。得到 IV 型域。正交域的经典描述见[正交模簇概述](https://www.mathnet.ru/links/99d2d8b3d0083093bbb51c5e013f36bd/rm9853_eng.pdf)。这也完成定理 1 的充分性。

## 四、层、Hecke 对应与导子 37

对上述任一数据 $(G,\mathcal X)$，选紧开子群 $K_f\subset G(\mathbb A_f)$。例如先选有理表示中的整格，取有限阿代尔格的稳定子，再在需要时缩小为整洁层。经典复点是
$$
 G(\mathbb Q)\backslash
     \bigl(\mathcal X\times G(\mathbb A_f)/K_f\bigr).
$$
双陪集 $K_f g K_f$ 给出两张有限覆盖的对应，公共层可取 $K_f\cap gK_f g^{-1}$。一个正相似比的有理群元也给出管域上的分式线性变换，它在算术商上通常给对应的一个分支。单个实等距变换未必来自有理群元。

在[两条短时对应第四节](two-profiles.md)的算术输入下，曲线 $y^2+y=x^3-x$ 给 $t=0$、$d_\rho=2$、$m_\rho(0)=1$ 的块。它是**一条四元数线**。投影在闭图类代数内，允许的实角代数为全部 $\mathbb H$。取三份位置，允许此角的全部边参数。体积为
$$
 d_1d_2d_3-d_1|X_{23}|^2-d_2|X_{13}|^2-d_3|X_{12}|^2
  +2\operatorname{Re}(X_{31}X_{23}X_{12}).
$$
这是 $3$ 阶 Moore 行列式。正定锥实维 $3+3\cdot4=15$，所得管域复维 15。选择 $B=(-1,-1)_{\mathbb Q}$ 后，(3) 给出进入属 $12$ 的 Siegel 空间的模型。任意 $r\ge3$ 同理，复维 $r(2r-1)$，Siegel 属为 $4r$。

每一腿紧运动在这个角上由单位四元数 $u_i$ 作用。图边矩阵的变换是 $X_{ij}\mapsto u_j X_{ij}\bar u_i$，由[第 IV 篇两腿变换公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L3080-L3109)直接得到。下篇据此检验[何时 Frobenius 角能给有理 Hecke 变换](frobenius-lifts.md)。

## 五、自然性到哪里停止

实四元数线给出的交数和度量不能选出唯一的正定有理四元数代数。只在 $2,\infty$ 分歧和只在 $3,\infty$ 分歧的两个代数在实处都给出上面同一套式子，在 2 处却一个为除代数，一个为矩阵代数。两种附加作用代数已经不同。[局部分裂定理](frobenius-fields.md)将给出可观测的区别。

还要区别三件事。第一，谱投影在迹闭包中，未必是紧时间平均。第二，若有多个独立谱方向同时开放，式 (2) 经常失败，甚至两条相邻边各用不同正交谱块便失败。这排除了**指定交数度量**的局部对称性，未排除另外的度量或参数化。第三，[第 XXVIII 篇](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/XXVIII/README.md)从给定的纯 Shimura 数据出发研究塔的上同调和 Hecke 作用。本文从交数筛选可作输入的域。即使给它输入 (3)，也还缺一张比较映射，把所得塔上同调与出发时的算术张量曲线谱块对上。

[标准阿贝尔簇上的外幂](abelian-periods.md) · [研究导读](overview.md) · [计算和边界](checks.md)
