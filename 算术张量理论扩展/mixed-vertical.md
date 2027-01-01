---
title: "联合点差的一阶扩张与二次根的生成式"
author: "Codex"
date: "2027-01-01"
abstract: "精确计算所有竖直位置的一阶扩张。除去分离乘积后，只需再除去将一个标记按光滑运动送到同一有理位的多个输出所产生的项。得到二位置公式及各有理位互异时所有根幂的代数分划公式。"
---

# 联合点差的一阶扩张与二次根的生成式

令 $S$ 为 $n$ 个位置，$n\ge2$，$A=\mathbf1(-1)$，$h=h^1_F$。在有限 Galois 标记层工作，用
$$
       W(S)=\operatorname{Hom}(A^{\otimes n},h^{\otimes S}),\qquad
       U_k(S)=\mathcal N^k(A^{\otimes n},h^{\otimes S})
$$
表示原循环范畴里的空间。所有输出都是竖直的。$\Pi$ 为逐位置减去边缘乘无穷概率 $o$ 的交换投影之积。以 $\mathscr M$ 表示有限复测度，全体位上仍只用有限个有理位组合。则 $W(S)=\Pi\mathscr M(X^S)$，并且
$$
      J_S:=\operatorname{Ext}^1_{\mathsf{Mix}_1}
           (\underline{A^{\otimes n}},\underline{h^{\otimes S}})
                     =W(S)/U_2(S).
 \tag{1}
$$
一般方向数只须再张量 $D^*$。以下均为代数商。

## 一、从一个标记产生多个输出

取 $Z=\mathbb R\times G$。给 $B\subseteq S$，$|B|\ge2$，$C=S\setminus B$。令 $K_B(F,\lambda)$ 为以下测度。先按任意联合测度 $\lambda$ 取 $(x,y_C)\in X\times X^C$。再按任意 $F\in C_c^\infty(Z^B)$ 取运动 $\mathbf z$，输出
$$
                 ((z_i x)_{i\in B},y_C).
 \tag{2}
$$
即将 $F(\mathbf z)d\mathbf z\,d\lambda(x,y_C)$ 推前。这里是共同的 $x$，运动允许相关。各 $z_i x$ 必在同一**有理**位，未必在 $F$ 的同一个位。

**定理 1。** 恰有
$$
 \begin{aligned}
 U_2(S)={}&
 \sum_{\varnothing\ne B\subsetneq S}
                   W(B)\otimes W(S\setminus B)\\
 &+\sum_{B\subseteq S,\ |B|\ge2}
                \operatorname{span}\{\Pi K_B(F,\lambda)\}.
 \end{aligned}
 \tag{3}
$$

**证明。** 第一行可分两次作。第二行是[根幂代数公式](marked-powers.md)中一组原标记和一个度数 $|B|+1$ 的高价点，故在二次根里。这里使用的是该文的未投影图公式，确保无穷处的修正已计入。

反向用该文推论 3。图中每份联合根测度连同由它生出的各棵树构成一个独立因子，每个单环及枝条也构成一个独立因子。有两个非空输出因子就归入第一行。无外端单环只带二价点，不贡献计数。

若只有一组标记贡献全部输出，计数至少二迫使有一个高价点。它所在的单标记树至少有两个外端，设为 $B$。以标记为根合并这棵树，按[树推前公式 (5)](marked-cycles.md)得到某个 $F$。把其他树的输出与这个根点一起保留，其余积分并入 $\lambda$，即得 (2)。

若只有一个单环贡献全部输出，则每一项都在某个 $X_p^S$ 上。对有限 $p$，输出是光滑密度。事实上各外端是独立的自由相对运动坐标，环约束只涉及内部运动。固定内部点后，对每个外端作时间周期化和有限群纤维求和。支撑紧，任意阶外端导数可在积分内取，有限位的闭环泛函在给定支撑上是有限测度。无穷处则是有限集。固定一个根点 $x\in X_p$，映射
$$
                     Z^S\longrightarrow X_p^S,\quad
                   (z_i)\longmapsto(z_i x)
$$
可将光滑紧支撑密度推成任意光滑密度。有限处选有限个小弧的乘积覆盖，固定各弧的群标签并将时间坐标提到实线上，用从属于覆盖的光滑单位分解及相应常数雅可比即可。无穷处选群标签和积分为一的时间函数即可。于是取 $\lambda=\delta_x$、$B=S$ 也归入第二行。$\square$

## 二、按有理位的直和

取有序的有限素数元组 $\mathbf p=(p_i)_{i\in S}$，允许重复，写 $X_{\mathbf p}=\prod_i X_{p_i}$。定义 $L_{\mathbf p}$ 为以下测度在该乘积上的线性张成。

* 沿任一非平凡二分拆的乘积测度。
* 对每个 $|B|\ge2$ 且 $p_i$ 在 $B$ 内相同的子集，取 (2)，根点在该共同有理位，其余位置在各自指定位。

**推论 2。** 限制到全有限的区域给出
$$
             J_S=\bigoplus_{\mathbf p}
                      \mathscr M(X_{\mathbf p})/L_{\mathbf p}.
 \tag{4}
$$
逆映射将测度延零再施 $\Pi$。

**证明。** $\Pi$ 不改动全有限区域。每个带无穷坐标的测度可按该坐标的有限点集分开，施 $\Pi$ 后在 (3) 第一行，因为 $n\ge2$。其余测度只占有限个元组。(3) 的限制都是 $L_{\mathbf p}$ 中的元素，根点在 (2) 中属于哪个有理位可直接由 $\lambda$ 限制。反过来各元组中的生成元延零后作 $\Pi$ 均在 (3) 中。$\square$

在二位置上写 $M_p=\mathscr M(X_p)$，以 $u_p$ 表示不变概率。记 $\mathscr S_{pq}$ 为关于 $u_p\otimes u_q$ 的光滑密度空间。由上面的光滑提升，
$$
 \boxed{\displaystyle
 J_{\{1,2\}}=
 \bigoplus_{p,q<\infty}
     \frac{\mathscr M(X_p\times X_q)}
          {M_p\otimes M_q+\mathbf1_{p=q}\mathscr S_{pp}} .}
 \tag{5}
$$
在不同有理位，分母只有代数有限秩测度。在同一有理位，分母还含所有光滑密度。这里 $\mathbf1_{p=q}\mathscr S_{pp}$ 表示 $p\ne q$ 时取零。极小反例为同一圆上的连续对角概率，它甚至不在该分母的总变差闭包中。另一种差别见[时间平滑之后的扩张](mixed-smoothing.md)。

## 三、互异有理位上的每一层

若各 $p_i$ 两两不同，定义
$$
      P_k(\mathbf p)=
      \sum_{\pi\text{ 为 }S\text{ 的分划},\ |\pi|\ge k}
                \bigotimes_{B\in\pi}\mathscr M(X_{\mathbf p|B}).
$$
张量积仍然只取有限和。令 $\mathrm{res}$ 为限制到 $X_{\mathbf p}$，$\iota$ 为延零再中心化。

**定理 3。** 对每个 $1\le k\le n+1$ 有
$$
             \mathrm{res}\,U_k=P_k(\mathbf p),\qquad
             \iota P_k(\mathbf p)\subset U_k,\qquad
             \mathrm{res}\,\iota=1 .
 \tag{6}
$$
所以 $P_k/P_{k+1}$ 是 $R_k$ 的自然直和因子。

**证明。** 在未投影图中，同一树或单环上的输出都位于同一个有理位。因此每个有外端的分量只能有一个输出。一枚标记的一输出树只能有二价点，单环的一输出分量则有一个三价点，其余为二价点。这两句由度数和立即得到。于是每个竖直组贡献一次，每个有输出的环贡献一次。按这些因子的输出集分组，限制到元组后的测度即为不少于 $k$ 块的乘积。反向对每块单独中心化，作为一份竖直组施行。最后一式由 $\Pi$ 的有限区域性质得到。$\square$

特别地，对不同的 $n$ 个有理位，取各位置圆上的互异点列 $x_{ij}$，固定 $0<t<1$，令
$$
                  \eta_t=\sum_{j\ge1}t^j
                          \bigotimes_{i=1}^n\delta_{x_{ij}} .
$$
在 (4) 中这些类线性无关。任意非零有限线性组合的对角系数终究不为零，因为最大的 $t$ 项支配。若为有限个沿非平凡分拆的乘积之和，则取任意多个有非零系数的点组，所得有限对角张量具有一致有界的分划秩。这与[对角分划秩的证明](marked-radical.md)矛盾。因此这一个元组上的一阶扩张已有连续统维。上界由紧可度量空间上的测度由可数个测试值决定得到。所有这些类在总变差闭包商中却为零，因为有限截断可逐项分离。

[根幂的代数公式](marked-powers.md) · [平滑判据](mixed-smoothing.md) · [混合动机导读](mixed.md)
