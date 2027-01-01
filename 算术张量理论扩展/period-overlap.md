---
title: "共同扩张如何决定混合 Tate 周期的交域"
author: "Codex"
date: "2027-01-01"
abstract: "用联合单值群的公共商刻画线性无交。给出非分裂阿贝尔扩张族的奇权判据，并区分仅用轨道包含的充分性和要求精确轨道的必要性。"
---

# 共同扩张如何决定混合 Tate 周期的交域

[关于非分裂阿贝尔扩张的公开问题 N-000276](https://notinq.org/notes/N-000276/)问，若辅助动机已有幺幂根，怎样判定其周期域与混合 Tate 周期域在 $\overline{\mathbf Q}(\pi)$ 上线性无交？本篇给出群论判据，并处理其中提出的 $H^1$ 被 Tate 线扩张的情形。所有数值结论都注明所需比较输入。

令 $k=\overline{\mathbf Q}$，$K=k(2\pi i)$。$A$ 表示有限个辅助系统的直和，$T$ 为有限混合 Tate 阶段，两边均加入 $\mathbf Q(1)$。沿用[输入约定](period-inputs.md)，假设 $H_T=G_T$，可由 [R 与扩张检测](period-density.md) 得到。

## 1. 公共商

记 $H\subset H_A\times G_T$ 为联合连通算术群。两投影满。置

$$
 N_A=\{a:(a,1)\in H\},\qquad N_T=\{t:(1,t)\in H\}.
$$

它们分别正规于相应的投影群。把 $(a,t)\in H$ 的两侧陪集配对，得代数群同构

$$
 D=H_A/N_A\simeq G_T/N_T,\qquad
 H=H_A\times_D G_T.
\tag{1}
$$

这是代数群的 Goursat 论证，亦可将 $H$ 同时除以两个投影核。由于 Tate 坐标已在两边同步，$N_T\subseteq U_T$。故 $D$ 是 $\mathbf G_m$ 被一个连通幺幂群扩张，后者的 Lie 代数只有正 Tate 指标。

对每个 $n\ge1$，把下列两个空间沿投影拉到 $\operatorname{Ext}^1_{\operatorname{Rep}H}(\mathbf1,\mathbf Q(n))$，取交

$$
 C_n(A,T)=
 \operatorname{Ext}^1_{\operatorname{Rep}H_A}(\mathbf1,\mathbf Q(n))
 \ \cap\
 \operatorname{Ext}^1_{\operatorname{Rep}G_T}(\mathbf1,\mathbf Q(n)).
$$

**引理。** $C_n(A,T)$ 正是 $\operatorname{Ext}^1_{\operatorname{Rep}D}(\mathbf1,\mathbf Q(n))$。因此 $D=\mathbf G_m$ 当且仅当所有 $C_n(A,T)$ 为零。

**证明。** 拉回沿满射全忠实，故扩张的拉回单射。交中的扩张有两个在 $H$ 上作为带端点短列同构的表示。其作用同时杀掉两个投影核，因而下降到 $D$。反向显然。若 $D$ 有非平凡幺幂根，幂零 Lie 代数的交换化非零，取一个齐次一维商即给出非零的一次扩张。$\square$

这里检查的是两个张量范畴生成的**全部**一级扩张。只看输入矩阵直接列出的相邻块可能漏掉张量运算和子商产生的扩张。

## 2. 线性无交及精确交域

**定理 1。** 在 O 下，若全部 $C_n(A,T)$ 消失，则

$$
\mathcal P(A)\otimes_K\mathcal P(T)\longrightarrow\mathbf C
\tag{2}
$$

单射。若对联合图有[精确轨道 $\mathrm O^{=}$](period-criterion.md)，则此条件也必要。更精确地，有共同子域 $E_D$，满足

$$
\begin{aligned}
\mathcal P(A)\cap\mathcal P(T)&=E_D,\\
\mathcal P(A)\otimes_{E_D}\mathcal P(T)&\hookrightarrow\mathbf C,\\
\operatorname{trdeg}_K E_D&=\dim D-1 .
\end{aligned}
\tag{3}
$$

**证明。** 若 $D=\mathbf G_m$，由 (1) 有 $N_T=U_T$。在固定 $A$ 及 Tate 坐标时仍可平移所有幺幂坐标，故由[清分母论证](period-window.md)得 (2)。这里只用 O。

在 $\mathrm O^{=}$ 下，从联合实际点的 $k$ 闭包取一个 $k$ 点作为原点 $(p_A^0,p_T^0)$。该闭包位于可逆矩阵空间，复扩标后是联合群的一条平移。因而

$$
 a=P_A(p_A^0)^{-1},\qquad t=P_T(p_T^0)^{-1}
$$

为 $H$ 的联合泛点。令 $d$ 为其共同 $D$ 坐标，$E_D=k(d)$，意指取任意忠实表示的矩阵域。换原点只作 $k$ 点的群平移，不改变域。$E_D$ 同时包含于两个域，含 $K$，且 $d$ 为 $D$ 的泛点。

取 $G_T$ 的 Levi 并在幺幂 Lie 代数上线性分裂到 $D$ 的商。利用 $\log,\exp$ 给出与商投影相容的簇同构

$$
 G_T\simeq D\times\mathbf A^{\dim N_T}.
$$

由 (1)，联合群相应为 $H_A\times\mathbf A^{\dim N_T}$。故 $\mathcal P(T)$ 在 $E_D$ 上的一组纯超越坐标在 $\mathcal P(A)$ 上仍代数独立，即得 (3)。若 $D\ne\mathbf G_m$，任一 $x\in E_D\setminus K$ 给出 (2) 核中的非零元素 $x\otimes1-1\otimes x$。$\square$

**动机版本。** 若另知联合连通算术群等于联合动机群，$D$ 是两边满张量子范畴交的群，$C_n$ 正是在两边同时出现的动机短列。若没有这种比较，(1)–(3) 使用的是实现层的公共商。反之，若已有一个非零的共同混合 Tate 动机短列，其非对角周期由混合 Tate 满群与 O 得知超越于 $K$，则不需强输入也能否定 (2)。

## 3. 非分裂阿贝尔扩张

取任意族

$$
 0\longrightarrow \mathbf Q(j_i)\longrightarrow M_i
 \longrightarrow H^1(A_i)\longrightarrow0,\qquad j_i\ge1 ,
\tag{4}
$$

其中 $A_i$ 为阿贝尔簇。允许加入任意具有半单联合算术表示的纯阿贝尔与 Tate 对象。每个有限图有 O、W 及上述混合 Tate 满群。则

$$
 \mathcal P((M_i)_i,\text{所加纯对象})\otimes_K L
       \hookrightarrow\mathbf C .
\tag{5}
$$

这里 $L$ 为全部混合 Tate 周期域，**无需知道 (4) 在动机或算术端是否分裂**。

**证明。** 先处理有限图。纯端点及所加对象的联合算术群约化，阿贝尔 $H^1$ 的半单性使用 [Faltings 的定理](https://doi.org/10.1007/BF01388432)。把 (4) 的端点也放入图。辅助群的幺幂根在全部纯端点上平凡。因此其 Lie 代数忠实嵌入

$$
 \bigoplus_i\operatorname{Hom}(H^1(A_i),\mathbf Q(j_i)).
$$

这些非对角作用两两复合为零。沿同一个权余特征标，每一块的权为 $-2j_i-1$，全是奇数。公共商 $D$ 的幺幂根是辅助群幺幂根的像，因为满射后的剩余商约化。它同时是 $U_T$ 的像，故只有负偶权。两者相容只可能为零。应用定理 1，再用任一关系只涉及有限个对象，即得 (5)。$\square$

完全相同的证明适用于任何辅助群，只要幺幂 Lie 代数**交换化**没有可映到 $\mathbf Q(n)$ 的简单商。幺幂根本身可以有非零的偶权中心。中心若由奇权括号生成，在映到只含偶权的群时也会消失。相反，一条独立 Kummer 扩张给出的偶权方向可能存活。

## 4. 如何避免逐个增大混合 Tate 阶段

对固定 $A$，定理 1 可以逐个 $T$ 使用。由于每个关系只用有限个坐标，这已给出判据。[最大 Tate 商](period-maximal.md)在有限分歧和扩张比较下进一步证明，可从 $H_A$ 本身一次求出与全部 $L$ 共享的群，并计算一动机的具体交域。它还说明仅用各指标共同一次扩张的维数，通常无法推算整个公共商的维数。
