---
title: "周期猜想的三个比较群与本文的输入"
author: "Codex"
date: "2027-01-01"
abstract: "分开实际周期关系、连通二进单值群和 Nori 张量关系。说明相对问题中只需哪一个包含，并列出混合 Tate 实现、权及算术张量曲线的条件。"
---

# 周期猜想的三个比较群与本文的输入

以下各篇采用相同约定。令 $k=\overline{\mathbf Q}\subset\mathbf C$，$\tau=2\pi i$，$K=k(\tau)$。所有有限图在某个数域上定义，必要时扩大数域，Betti 标记固定。比较矩阵取

$$
P_M:\omega_{\rm dR}(M)_{\mathbf C}\longrightarrow \omega_B(M)_{\mathbf C}.
$$

在此方向 $\mathbf Q(-1)=H^1(\mathbf G_m)$ 的标准周期为 $\tau$。反方向矩阵给出同一个域。记 $\mathcal P(A)=K(P_M:M\in A)$，允许任意族，意为所有有限子族的域的并。在论及张量范畴时，约定加入 Tate 线并取满的、对子商封闭的刚性张量子范畴。它不扩大这个域。的确，子商矩阵由已知的两端基变换取块，张量、对偶、直和只涉及乘法、求逆和拼块。

## 1. 轨道假设 O

对每个实际使用的有限直和 $M$，在 Betti 坐标上取 $2$ 进 Galois 像的 Zariski 闭包的单位分支 $H_{M,2}$。有限扩域不改变它。使用以下输入。

* **O**　有 $\mathbf Q$ 群 $H_M$ 在这些坐标上给出 $H_{M,2}$。在 $P_M$ 消失的 $k$ 系数多项式在 $H_M(\mathbf C)P_M$ 上消失。

这正是所需方向。对有理函数关系先清分母。在可逆矩阵空间上也可直接使用行列式的逆。对两个直和的投影是群满射，因为代数群的像闭，满射把单位分支映满单位分支。故可同时讨论联合群及其两个投影。

设给定中性张量范畴 $\mathcal C$，两个纤维函子如上，$G_M$ 是 $M$ 生成的范畴的 Betti 群。假设 Galois 作用保持全部给定张量关系。比较张量同构的挠空间记为 $X_M$，实际点的 $k$ 闭包记为 $Z_M$。在 O 下

$$
H_{M,\mathbf C}P_M\ \subseteq\ (Z_M)_{\mathbf C}
 \ \subseteq\ (X_M)_{\mathbf C}=G_{M,\mathbf C}P_M.
\tag{1}
$$

在 $\operatorname{GL}$ 中看最后一个等式，需要 $M$ 张量生成该有限阶段，这里正如此选取。在 $k$ 上谈整个挠空间的格洛腾迪克周期猜想，记作 $\mathrm{GPC}_{\mathcal C}(M)$，意指 $Z_M=X_M$。这个表述要求处理分支。若在数域上带有非平凡 Artin 数据，单点至多在选定几何分支上稠密。下文的 Nori 版本均在 $k$ 上陈述，系统版本用选定分支或已连通化的阶段。

**逻辑限度。** (1) 的左包含给出了在已知关系中代换新数值的权利。即使只知道这个包含，也可以证明一些很强的相对代数独立结果。要把两端等同，必须另证群的比较。单独知道超越次数的下界，通常也不能指定固定哪些坐标。

## 2. 如何取得 O

本文把尚需独立核验的长篇预印本结论作为输入。引用位置按本地 OpenAI/math 的提交 `a2bbc6fd79ca59f967fa6599169d1e688ca75185` 固定。

* 直接途径是 [Monodromy and algebraic relations among periods，周期轨道定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L3210-L3223)。其[对象范围](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L3362-L3394)涉及光滑拟射影簇、带光滑除子的对、Tate 线以及在三种实现中相容的张量构造和子商。本文只用数域点的情形。同一个正式符号在几种实现中维数相等，尚不足以成为这种表示。
* 对一般有理 Nori 对象，可再输入 [Long–Le Blanc，Lemma 4.1](https://hexagonmath.org/pdf/2612.01663v1#page=7) 的光滑仿射生成结论及 Nori 实现的相容性。对子商的传递很直接。在源的 Betti 与 de Rham 空间分别选适配于两个子对象的基，对比较矩阵取相应块。源群保持两级旗，投影恰为目标的连通单值群。对一个有限图先对所有源取直和再投影。仅对每一项分别知道 O 不够。
* 另一途径是算术张量曲线 [XXIX 的同时实现定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/XXIX/paper.tex#L3072-L3100)、[对及有限图的输入](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/XXIX/paper.tex#L15122-L15129) 和[复比较点的泛性](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/XXIX/paper.tex#L21667-L21690)。在其系统范畴里，标量扩张后的纤维群由 Galois 像给出。对数域上的有限图，先在 $\mathbf Q$ 上取诱导图，保留所有共轭。限制到足够大正规扩域，Galois 作用逐块，取指定嵌入对应的块。Betti 投影由嵌入编号，de Rham 投影在 $k$ 上定义。此处取块不需要假定这些投影是 $\mathbf Q$ 上的动机箭头。由大图选定分支的泛性得小图的 O。

最后一条利用算术张量曲线的比较结论。其所给系统范畴与所有有理 Nori 动机之间的满性是另一问题。下文不会用前者的泛性替代后者的泛性。

## 3. 混合 Tate 输入 R

写 $\mathcal T$ 为数域上有理混合 Tate 动机随数域扩大所取的范畴，使用 [Deligne–Goncharov，§§1–2](https://arxiv.org/abs/math/0302267) 的权、扩张和标量扩张约定。有限图始终先在某个数域上处理。下文用 **R** 表示以下具体相容性。

1. 取有张量比较的 Betti、de Rham 和 $2$ 进实现。权分次为 Tate 线的和。$\operatorname{Ext}^1(\mathbf1,\mathbf Q(n))$ 的 $2$ 进实现是通常的 Kummer 或 étale 调节子，且与扩域相容。
2. 在应用 O 时，所需的 $\mathcal T$ 对象与所列几何对象有联合的相容表示。若改用 **O 本身**作为假设，直接要求它适用于这些联合图即可。
3. 只有在谈论 **Nori 范畴内**的交、生成和 GPC 时，才额外要求 **RN**，即有保持前述实现的正合张量函子 $\mathcal T\to\mathcal N(k)$。用路径对象时还应指明相对上同调的识别在哪个范畴里成立。

实现的具体依据包括 [OpenAI 奇 zeta 预印本的实现引理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026/build/main.tex#L579-L598)、[Goel 的混合 Tate 预印本，§§1、3](https://hexagonmath.org/2612.01575v1) 以及 [Harrer](https://arxiv.org/abs/1609.05516)、[Tubach](https://arxiv.org/abs/2309.11999) 的 Nori 实现工作。这里将相容性逐项列出，以便只接受其中一部分的读者也能使用相应结论。尤其，单有一个同伦范畴之间的函子不自动核验所有比较同构及其归一化。

[扩张检测引理](period-density.md) 将由 R 的第一项推出 $\mathcal T$ 的连通单值群已满。低权周期的几何实现另有两种输入，[多重对数生成](period-cube.md) 和[普通路径生成](period-suspension.md)。高权方向的下界不需要这两条生成结论，只需 O 适用且 R 的第一项成立。

## 4. 权的输入 W

对联合图，需要一个一参数群使每个对象 $A_i$ 的特征权落在指定区间 $[l_i,h_i]$，在 Tate 线上 $\mathbf Q(n)$ 的特征权为 $-2n$。这是 **W**。允许在代数闭扩域上构造。两种核查方法如下。

**Frobenius 方法。** 在同一好素点选几何 Frobenius，其各块特征值在复嵌入下绝对值为 $q^{w/2}$，整数 $w$ 属于相应权区间。取共同正幂进入连通闭包，取半单部。设该幂为 $e$，其特征值为 $\alpha_i$。在对角坐标中，循环群闭包由所有满足 $\prod\alpha_i^{m_i}=1$ 的特征标方程给出。取绝对值得 $\sum m_i w_i=0$，所以 $t\mapsto(t^{w_i})_i$ 落在该闭包内。它在各 Tate 线上的指数正确。比较群包含此一参数群，足以对 Lie 代数作分次。可以先在 $\overline{\mathbf Q}_2$ 做包含的证明，再把有定义域的子群包含降回去。

对于后文的带两组横截边界的对，这项核查只需光滑射影交层在好约化处的纯性及两个边界谱序列。对任意对则可使用特征零的分解和有限图的好约化。参见 [Deligne，Weil II](https://www.numdam.org/item/PMIHES_1980__52__137_0/) 关于权的理论。各个对象的区间分别计算。即使两个不同直和项有很远的权差，群仍保留该直和分解。

**张量分裂方法。** 如已知系统群就是连通单值群且权为正合张量过滤，可在代数闭域上分裂该过滤，取相应权余特征标。仅在更大的群内找到权余特征标时，不能将它直接用于较小群的投影。Frobenius 方法正好绕开这一点。

## 5. 与前几辑的关系

[上一辑](mixed.md)自行构造的正合范畴有独立的 Yoneda 扩张与实现核。本辑前半部继续计算它们。这里开始的周期问题用的是上述几何实现及算术张量曲线的系统。两处共同的问题是哪些张量关系能被给定实现检测。没有假设前一范畴嵌入 Nori 动机，也没有用形式相位的非零扩张推出某个复数超越。
