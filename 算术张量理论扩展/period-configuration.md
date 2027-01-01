---
title: "从 Ceresa 扩张到一张光滑仿射曲面"
author: "Codex"
date: "2027-01-01"
abstract: "用七条曲线间的相对同调映射证明，两个互异有序点的配置曲面的二次上同调与整个 Abel 曲线补空间生成相同的有理 Nori 范畴。显式给出三倍因子和分裂。"
---

# 从 Ceresa 扩张到一张光滑仿射曲面

沿用[补空间记号](period-ceresa.md)。本篇的范畴等式不用轨道假设。工作在有理 Nori 动机中，用对的相对同调、长正合列、Künneth 和 Poincaré 对偶。令

$$
 A=F(C-\{p\},2)
   =\{(x,y)\in C^2:x\ne p,\ y\ne p,\ x\ne y\}.
$$

**定理 1。** 对亏格 $g\ge3$ 的带点非超椭圆曲线，

$$
 \left\langle H^2(A)(2)\right\rangle
 =\left\langle H^*(A)\right\rangle
 =\langle H,E\rangle
 =\left\langle H^*(J\setminus Z)\right\rangle .
 \tag{1}
$$

括号内均加入 Tate 线，取满的刚性张量子范畴并对直和和子商封闭。$A$ 是光滑仿射曲面。于是比较挠空间和周期域也相同。

这与 Harris–Pulte 定理、Gross–Schoen 循环及基本群的二阶扩张有关。可参见 [Hain–Matsumoto，定理 3 与导言](https://arxiv.org/pdf/math/0306037#page=4) 和 [Eskandari 对更高路径的研究](https://arxiv.org/abs/1511.08966)。下面直接用相对同调证明 (1)。不需要从 Hodge 或 $2$ 进扩张的等式反推出动机等式。

## 一、曲面的短列

写 $S=C^2$，$D=\Delta\cup(C\times p)\cup(p\times C)$，按此顺序排列三个分支，$A=S-D$。$C-p$ 仿射，从其平方去掉对角这个有效 Cartier 除子仍仿射，因该开浸入在目标上局部为主开浸入。设 $H=H_1(C)$，$q\in H^{\otimes2}(-1)$ 为对角基本类的中间 Künneth 分量。记

$$
 K_2=(H\otimes H)/\mathbf Q(1)q,\qquad B=H_2(S,D)=H^2(A)(2).
$$

这里 $\mathbf Q(1)q$ 表示由 $q$ 给出的 Tate 子线。三个基本类在 $H_2(S)$ 中的像依次为 $(1,q,1),(1,0,0),(0,0,1)$。在 $H_1$ 上的映射为 $(a,b,c)\mapsto(a+b,a+c)$。故长正合列给出

$$
             0\longrightarrow K_2\longrightarrow B
               \longrightarrow H\longrightarrow0,
 \tag{2}
$$

其中末项以 $a\mapsto(a,-a,-a)$ 识别。又 $H^1(A)=H^1(S)$，更高于二次的上同调为零，可由同一相对列和对偶读出。特别 $B$ 已给出 $H$，从而生成全部 $H^*(A)$。

令 $\beta$ 为 (2) 的类。经刚性伴随，把它写成

$$
 b\in\operatorname{Ext}^1(\mathbf1,K_2\otimes H(-1)).
$$

具体地，用极化把 $H^\vee$ 认成 $H(-1)$，选符号使余评价向量对应 $q$，将 (2) 张量 $H(-1)$ 再沿 $q$ 拉回。反向将该列张量 $H$，再沿评价推出即恢复 (2)。所以用 $H$ 及 $b$ 代替 $B$ 生成同一个范畴。

## 二、从修正对角线到曲面

对非空 $I\subseteq\{1,2,3\}$，令 $\Delta_I$ 为第 $I$ 组坐标同取 $x$、其余取 $p$ 的曲线。取

$$
 W=\bigcup_I\Delta_I,\qquad
 \Gamma=\sum_I(-1)^{3-|I|}\Delta_I .
$$

忘掉任一坐标后推前的循环为零。事实上，对剩余的每个非空指标集，含与不含忘掉的指标两项精确抵消，缩成点的曲线也推为零。由 Künneth 可知 $\Gamma$ 在 $C^3$ 上同调平凡，因为次数二的每一分量至多用两个坐标。

对光滑射影 $X$ 内支于曲线并 $W'$ 的同调平凡一循环 $T$，把

$$
 H_3(X,W')(-1)\longrightarrow H_2(W')(-1)
$$

沿 $1\mapsto[T]$ 拉回，记类为 $\epsilon_X(T)$，系数是 $H_3(X)(-1)$，因为 $H_3(W')=0$。允许在支集中加点。扩大支集不改扩张类，由相对列的自然性知此。对同一支集沿向量拉回是线性的，故此构造对循环可加，对适当的对映射满足 $f_*\epsilon_X(T)=\epsilon_Y(f_*T)$。下文的映射均为射影簇间的态射。

记 $d=\epsilon_{C^3}(\Gamma)$。因为 $W\subset D\times C$，有映射

$$
 H_3(C^3,W)(-1)
   \longrightarrow H_3(S\times C,D\times C)(-1)
   \longrightarrow B\otimes H(-1).
 \tag{3}
$$

第二箭头是相对 Künneth 投影。边界在 $H_1(D)\otimes H(-1)$ 中正是 $(q,-q,-q)$。只有 $\Delta_{123},\Delta_{13},\Delta_{23}$ 同时在前两坐标及末坐标移动，它们分别贡献这三项。于是 (3) 在拉回后落入表示 $b$ 的短列，单位商上是恒等。系数映射只用三重一次分量 $T_3=H^{\otimes3}(-1)$，在上面是

$$
   \rho:T_3\longrightarrow K_2\otimes H(-1),
$$

即商掉前两因子的 $q$。因为 $H_2(C)$ 所给的两个坐标轴已在 $D$ 中，其余 Künneth 分量没有贡献。设 $d_3$ 为 $d$ 在 $T_3$ 中的投影，得到 $b=\rho_*d_3$。

## 三、同一个类的三倍

$d$ 在 $T_3$ 以外的投影全部为零。这些分量都是两个坐标上的 $H_2\otimes H_1$ 或 $H_1\otimes H_2$，用上面忘掉一坐标的推前即知。$\Gamma$ 对坐标置换不变，而三重一次同调受几何置换时带有 Koszul 符号。所以 $d_3$ 落在通常张量的交替部分。

记 $L=(\Lambda^3H)(-1)$，$w:T_3\to L$ 为外积，$\iota:L\to T_3$ 为除以 $6$ 的交替和，$w\iota=1$。令 $f:C^3\to J$ 为三个 Abel 像相加。它在 $T_3$ 上诱导 $w$，因为阿贝尔簇同调的 Pontryagin 乘法是外积。因此

$$
 w_*d_3=\epsilon_J(Y),\qquad
 Y=[3]_*i(C)-3[2]_*i(C)+3i(C).
$$

$Y$ 同调平凡。记 $e=\epsilon_J(i(C)-(-i(C)))$，即[补空间短列](period-ceresa.md)的动机类。$[-1]$ 在三次同调上为 $-1$，而 $[n]$ 在其中为 $n^3$。故

$$
 \begin{aligned}
 2\epsilon_J(Y)
 &=\epsilon_J(Y-[-1]_*Y)\\
 &=(3^3-3\cdot2^3+3)e=6e .
 \end{aligned}
$$

这里先做反对称化，避免对单独一条同调非零的曲线写 Abel–Jacobi 类。综上

$$
               b=3j_* e,\qquad j=\rho\iota .
 \tag{4}
$$

## 四、显式收回全部方向

还须证明 (4) 没有损失收缩项。在辛基中写

$$
 q=\sum_i(a_i\otimes b_i-b_i\otimes a_i),\quad
 Q=\sum_i a_i\wedge b_i .
$$

取配对 $\psi(a_i,b_j)=\delta_{ij}$，则 $\psi(q)=2g$。用 $s\rho=1-q\psi_{12}/(2g)$ 定义 $\rho$ 的截面 $s$，这些公式中相应 Tate 扭转均按配对给出。设 $c$ 为三重外幂上的辛收缩。交替和的六项给出 $\psi_{12}\iota=c/3$。于是

$$
           wsj=1-\frac{Q\wedge c}{3g}.
 \tag{5}
$$

在 $\ker c$ 上这是恒等，在 $Q\wedge H$ 上是乘 $(2g+1)/(3g)$，因为 $c(Q\wedge a)=(g-1)a$。两个特征值都非零。由此 $(wsj)^{-1}ws$ 为动机左逆。对 (4) 推出再除以三，得到 $e$。所有推拉都可由张量运算、直和与子商完成。这证明 (1)。$\square$

**数值结论。** 对[专门化定理](period-specialize.md)的有理平面四次曲线，单个 $H^2(A)(2)$ 的秩为 $36-1+6=41$。在 O 下它满足 GPC，周期域超越次数为 $42$。这里秩与超越次数属于不同的量。无论原亏格多大，曲面维数始终为二。[原始部分](period-primitive.md)还说明，在相应非零性条件下曲线的一次上同调不能替代这张曲面。

[分开两个穿孔](period-endpoints.md) · [三个共轭穿孔的有理曲面](period-rational-surface.md) · [第四辑导读](periods.md)
