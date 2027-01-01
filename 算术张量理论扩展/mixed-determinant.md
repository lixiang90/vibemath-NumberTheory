---
title: "局部连接映射的特征多项式与拟同构不变的阶数公式"
author: "Codex"
date: "2027-01-01"
abstract: "证明一条混合联络短正合列的 Tate 对偶 Euler 因子偏离乘法的全部误差，恰为局部单值化连接映射之像的特征多项式。由此为保留局部分裂的复形构造拟同构不变的交替乘积，并计算其零点阶数。"
---

# 局部连接映射的特征多项式与拟同构不变的阶数公式

[地方条件的反例](mixed-relaxation.md)给出一个正合三项复形，它的逐项 Tate 对偶部分函数仍有非零阶数。这个差异可以精确到每个地方的**整个多项式**。由此还能为[保留局部分裂的映射纤维](mixed-selmer.md)写出相应的交替阶数公式。

取固定标记集 $S\subseteq U$，联络及复形的各项均在算术张量曲线第 IX 篇的 $\mathcal C_{F,U}$ 中。以下所有系数都有限维。记 $M^!=M^\vee\otimes T$。地方行列式只需有限维线性代数，整体阶数部分另用上游的解析结果。

## 一、把单值化写成等变映射

在一个有限位 $v$，为避免与数域混淆，记算术 Frobenius 算子为 $\Phi$，剩余域大小为 $q$。设 $W=M^{I_v}$ 为 Weil 表示的惯性不变部分，$N$ 为实际的单值化算子。采用第 IX 篇的[正反 Frobenius 约定](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L577-L608)，几何算子为 $\Phi^{-1}$，满足[单值化关系](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L2849-L2856)。故
$$
                N:(W,\Phi)\longrightarrow(W,\Phi/q)
 \tag{1}
$$
是带算子空间之间的态射。记其核、余核为 $\mathsf P(M),\mathsf Q(M)$，保留各自继承的算子。$\mathsf P$ 用 $\Phi$，$\mathsf Q$ 用 $\Phi/q$。设 $D_t(Z)=\det(1-tF_Z\mid Z)$，其中 $F_Z$ 是 $Z$ 上指定的算子。

算术系数的惯性像有限，故取惯性不变量正合且与对偶交换。$M^!$ 的单值化为 $-N^{\mathsf t}$，几何 Frobenius 在相应的核上是 $\Phi^{\mathsf t}/q$。所以
$$
        L_v(s,M^!)=D_t(\mathsf Q(M))^{-1},\qquad t=q^{-s}.
 \tag{2}
$$
这里及以下的行列式等式允许先把 $t$ 当作独立变量。按[第 IX 篇插入后的半单性](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4738-L4749)，$\mathsf P,\mathsf Q$ 的特征值一部分分别为
$$
          P_v(M)=\ker(N:M[1]\to M[\nu]),\qquad
          Q_v(M)=M[\nu]/N M[1].
$$
这两项才是[局部上同调复形](mixed-selmer.md)中采用的空间。

## 二、短列的全部误差

给一条短正合列 $\xi:0\to A\to B\to C\to0$。将 (1) 施于三项，记蛇形引理中的连接态射及其像为
$$
       \Delta_v:\mathsf P(C)\longrightarrow\mathsf Q(A),
              \qquad R_v(\xi)=\operatorname{im}\Delta_v.
$$
若 $c$ 是 $C$ 中被 $N$ 杀掉的惯性不变向量，则取任一惯性不变提升 $b$，$\Delta_v(c)$ 即 $N b$ 在 $\mathsf Q(A)$ 中的类。换提升只增加 $N W_A$。由 (1) 知它与两端指定的算子交织。

**定理 1。** 每个有限地方均有
$$
 \boxed{\displaystyle
       \frac{L_v(s,B^!)}
            {L_v(s,A^!)L_v(s,C^!)}=D_{q^{-s}}(R_v(\xi)).}
 \tag{3}
$$
若各项的额外单值化均支撑于 $U$，则整体部分函数之比为 $v\in U\setminus S$ 上这些多项式的积。在 $s=0$ 处的阶数为
$$
                 \sum_{v\in U\setminus S}
                 \operatorname{rank}(P_v(C)\to Q_v(A)).
 \tag{4}
$$

**证明。** 蛇形长正合列为
$$
 0\to\mathsf P(A)\to\mathsf P(B)\to\mathsf P(C)
  \xrightarrow{\Delta_v}\mathsf Q(A)\to\mathsf Q(B)\to\mathsf Q(C)\to0.
$$
在连接处断开，取行列式的乘法性，得到
$$
 \begin{aligned}
   D_t(\mathsf Q(B))D_t(R_v)&=D_t(\mathsf Q(A))D_t(\mathsf Q(C)),\\
   D_t(\mathsf P(B))D_t(R_v)&=D_t(\mathsf P(A))D_t(\mathsf P(C)).
 \end{aligned}
 \tag{5}
$$
第一式结合 (2) 即给 (3)。在 $U$ 以外没有额外单值化。分次纯系数的一份分裂与当地的纯单值化相容，故 $\Delta_v=0$。先在 Euler 乘积收敛域相乘，存在亚纯延拓时等式随之延拓。$t=q^{-s}$ 在零点的一阶导数非零，因而 $D_{q^{-s}}$ 在零处的阶恰为特征值一的代数重数。按半单性，取一特征空间后连接映射的像就是相应特征部分，得到 (4)。$\square$

因此零点阶数相加只要求连接像不含特征值一，而整个局部乘法成立要求连接像为零。后一句由 (1) 的算子可逆，非零空间的行列式多项式必有正次数。局部乘法成立也不自动给出全局扩张分裂。

## 三、保留局部分裂时的行列式

仍固定辅助标记 $U$。定义
$$
       \widetilde L_{S,U}(M,s)=
                L^S(M^!,s)
                  \prod_{v\in U\setminus S}D_{q_v^{-s}}(\mathsf P_v(M)).
 \tag{6}
$$
注意乘回的是核上**算术** Frobenius 的行列式。由 (1) 的核与余核，在每个新增地方有
$$
    \frac{D_t(\mathsf P_v(M))}{D_t(\mathsf Q_v(M))}
            =\frac{\det(1-t\Phi\mid W)}{\det(1-t\Phi/q\mid W)} .
 \tag{7}
$$
这一步在整个有理函数层面消去了单值化的影响。由 (5) 也可直接看出 (6) 在每条短正合列上乘法成立。

对有限维有界复形 $D^\bullet$ 取
$$
          \widetilde{\mathcal L}_{S,U}(D^\bullet,s)=
                         \prod_j\widetilde L_{S,U}(D^j,s)^{(-1)^j}.
$$

**定理 2。** 此函数等于把 $D^j$ 全部换成 $H^j(D^\bullet)$ 所得的交替乘积，故在固定 $U$ 时对拟同构不变。在[上游混合阶数定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4664-L4679)的前提下，有
$$
 \boxed{\displaystyle
    \operatorname{ord}_{s=0}\widetilde{\mathcal L}_{S,U}(D^\bullet,s)
             =\sum_n(-1)^{n+1}\dim H^n(T^{\rm fr}_S(D^\bullet)).}
 \tag{8}
$$

**证明。** 将每一项沿余循环与余边界的两个短正合列分解。由乘法性，边界在相邻两次出现，指数相反，余下各次上同调。这给出第一句。对于第二句，令 $\chi$ 为有限维复形的通常 Euler 特征。由 (6) 和[逐项阶数公式](mixed-selmer.md)，左侧等于
$$
        -\chi(T_S)+\sum_{v\in U\setminus S}
                              \chi(P_v(D^\bullet)).
$$
局部比较长正合列给 $\chi(T_S)=\chi(T_S^{\rm fr})+\sum_v\chi(P_v(D^\bullet))$，代入即证。若复形不在非负次数，统一移位后两侧乘同一个符号。$\square$

固定 $U$ 是结论的一部分。扩大 $U$ 时，保留局部分裂的复形也增加要给出原像的地方，(6) 相应地再乘这些地方的核行列式。

## 四、回到 Kummer 短列

设 $K$ 是在 $p$ 有单位留数的 Kummer 扩张，$0\to T\to K\to\mathbf1\to0$。在 $p$ 处，$\mathsf P(\mathbf1)\to\mathsf Q(T)$ 是两条特征值一的直线间的同构。(3) 给出的误差精确为 $1-p^{-s}$。所以在[正合三项复形的例子](mixed-relaxation.md)中，未修正的交替乘积为 $(1-p^{-s})^{-1}$。把 (6) 中的局部核行列式作同样的交替相乘，恰好得到 $1-p^{-s}$。修正后整个函数为一，和局部映射纤维无上同调一致。

这里得到的是给定地方条件的行列式公式。它没有把所有全局扩张归结为局部连接像，也没有消去一般混合对象的算术信息。

[地方条件与长正合列](mixed-selmer.md) · [拟同构反例](mixed-relaxation.md) · [第三辑导读](mixed.md)
