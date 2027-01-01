---
title: "地方分裂条件、扩张长正合列与交替阶数"
author: "Codex"
date: "2027-01-01"
abstract: "对复系数联络的有限复形施加第 IX 篇的不带过滤的地方分裂条件，构造弱局部条件与保留局部分裂的两种复形。证明变更标记的长正合列及交替阶数等式，指出放宽条件不满的确切位置。"
---

# 地方分裂条件、扩张长正合列与交替阶数

本文只在有限维联络的有界非负复形 $D^\bullet$ 上使用整体阶数。这样的复形可以是[循环扩张的算术系数复形](mixed-coefficients.md)中的有限直和因子。取有限位集 $S\subseteq U$，$D^q$ 属于 $\mathcal C_{F,U}$，记其分次纯底层为 $V_q$，场为 $a_q$，复形微分记为 $d$。

## 一、地方障碍复形

以下地方输入来自算术张量曲线[第 IX 篇的混合阶数定理及证明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4621-L4739)。对 $v\in U$ 定义
$$
  Q_v(D^q)=V_q[\nu]/N_{v,q} V_q[1],\qquad
         N_{v,q}=N_{0,v,q}+\theta_q(y_v).
$$
方括号是局部 Weil 作用的平凡和 Tate 特征空间。分母用**整个**单值化算子。这个商测量在该地方忘去过滤后能否为单位的扩张选一个被单值化杀掉的提升。两项复形
$$
                  G_U(D^q)=[V_q^{H_F}\longrightarrow Z_U(V_q)]
$$
的第二项有映射 $\rho_v:Z_U(V_q)\to Q_v(D^q)$，取有限留数在指定位置的值再投商。第一项的像落在该映射的核中。$d$ 与 $\rho_v$ 交换，任一有限组地方的这些映射合起来仍然满射。这分别使用[局部求值](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L2693-L2709)和[逐权剥离与同时指定](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4699-L4717)。

算术次数置前，写
$$
          T_U^n=G_U^0(D^n)\oplus G_U^1(D^{n-1}),\qquad
             \partial(x,b)=(dx,a_n x-db).
$$
对一个复形 $Q^\bullet$ 记 $Q[-1]^n=Q^{n-1}$，微分为 $-d$。定义
$$
      T_S(D^\bullet)=
      \ker\left(T_U(D^\bullet)\xrightarrow{(x,b)\mapsto(\rho_v b)}
           \bigoplus_{v\in U\setminus S} Q_v(D^\bullet)[-1]\right).
 \tag{1}
$$
称其上同调为 $H_S^n(D^\bullet)$。这是一种逐项的地方条件。若 $S$ 已包含各项全部额外单值化的支撑，则它就是较小标记下的总复形。若没有包含，$D^\bullet$ 仍在大标记范畴中，不强行把它降到小标记。

**定理 1。** (1) 不依赖于再扩大辅助集 $U$。对 $S\subseteq S'\subseteq U$ 有自然长正合列
$$
 \begin{aligned}
 \cdots\ \longrightarrow H_S^n(D^\bullet)
    &\longrightarrow H_{S'}^n(D^\bullet)
      \xrightarrow{\ \rho\ }
        \bigoplus_{v\in S'\setminus S} H^{n-1}Q_v(D^\bullet)\\
    &\xrightarrow{\ \partial_{\rm loc}\ } H_S^{n+1}(D^\bullet)
                        \longrightarrow\cdots .
 \end{aligned}
 \tag{2}
$$
特别地 $H_S^1$ 是 $H_{S'}^1$ 的子空间。若 $D^\bullet$ 集中在零次，(2) 退化为第 IX 篇的一次扩张短正合列。

**证明。** 在原 $U$ 以外，各项的 $N_v=N_{0,v}$，故由[支撑外的识别](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4719-L4734)，新地方的条件恰要求新增有限留数为零。各项随标记补零，因此整个核复形不变。对 $S,S'$，(1) 中逐项同时满射允许将 $S'\setminus S$ 的任何值与 $U\setminus S'$ 的零值一起提升。得短正合列
$$
  0\to T_S\to T_{S'}\to
           \bigoplus_{v\in S'\setminus S}Q_v(D^\bullet)[-1]\to0 .
$$
取上同调即得 (2)。非负性给出一次的单射。只有零次系数时 $H_S^2=0$，且 (1) 正是单位扩张的局部条件。$\square$

对一般 $D^\bullet$，$\partial_{\rm loc}$ 可以非零。给局部余循环取任意联络列提升 $b$，其像由 $(0,-db)$ 表示。这是全局上一层无法同时配合地方数据的障碍，见[两素数的计算](mixed-relaxation.md)。

## 二、交替阶数

记 $M^!=M^\vee\otimes T$。在上游所用的几何 Frobenius 约定和解析前提下，取有限乘积
$$
        \mathcal L_S(D^\bullet,s)=
                  \prod_{q\ge0} L^S((D^q)^!,s)^{(-1)^q}.
$$
这里各个有限因子须用实际的 $N_v$。只取分次纯底层通常会改变答案。

**定理 2。** 假设第 IX 篇的[混合联络阶数公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4653-L4679)对各项成立，则
$$
     \boxed{\displaystyle
       \operatorname{ord}_{s=0}\mathcal L_S(D^\bullet,s)
                    =\sum_n(-1)^{n+1}\dim H_S^n(D^\bullet).}
 \tag{3}
$$
将 $S$ 扩大到 $S'$，左侧的变化为
$$
                   \sum_{v\in S'\setminus S}\sum_q(-1)^q
                                      \dim H^q Q_v(D^\bullet).
 \tag{4}
$$

**证明。** (1) 的各行取算术上同调先得到 $\operatorname{Hom}(\mathbf1,D^q)$ 与 $\operatorname{Ext}^1_S(\mathbf1,D^q)$。后者是第 IX 篇在全部联络中施加地方条件的群。各行有限维，行数有限，故总上同调交替和等于逐行交替和再乘 $(-1)^q$ 求和。取行内一次维数减零次维数，用所引公式即得 (3)。再由 (2) 的交替和得 (4)。$\square$

$Q_v$ 一般不是正合函子。因此本文未把 $\mathcal L_S$ 宣称为对任意拟同构不变的量。[末篇的短正合列例子](mixed-relaxation.md)会精确显示问题。若 $U=S$ 则 (4) 没有局部修正，此时 (3) 右边由[扩张群比较](mixed-coefficients.md)计算。若只取有限维直和因子，等式也只针对该因子。

## 三、保留局部分裂

还有更强的选择。定义两列的局部总复形
$$
             K_v=\operatorname{Tot}
                \left[V_\bullet[1]\xrightarrow{\,N_v\,}V_\bullet[\nu]\right].
$$
此处 $[1]$ 在 $V$ 之后表示平凡特征空间，不是移位。零列用全局不变量到局部不变量的包含，一列用有限留数求值而不投商，得到 $\ell_v:T_U\to K_v$。这是复形映射，因为纯底层单值化杀掉全局不变量，额外部分正是[生成元在有限位的求值](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4308-L4325)。令
$$
      T_S^{\rm fr}=\operatorname{Fib}
               \left(T_U\to\bigoplus_{v\in U\setminus S}K_v\right).
$$
此节固定 $U$。约定纤维的第 $n$ 项为 $(z,h)$，$h$ 在目标第 $n-1$ 项，微分为 $(\partial z,\ell z-\partial h)$。因此一次余循环还指定每处的零次原像，使联络列与循环列同时在局部成为边界。在取同调时还要除去全局提升的改变。

**命题 3。** 设 $P_v^\bullet=\ker(N_v:V_\bullet[1]\to V_\bullet[\nu])$，则有自然长正合列
$$
    \cdots\to H^n(T_S^{\rm fr})\to H_S^n(D^\bullet)
       \to\bigoplus_{v\in U\setminus S} H^n(P_v^\bullet)
       \to H^{n+1}(T_S^{\rm fr})\to\cdots .
 \tag{5}
$$

**证明。** $K_v\to Q_v[-1]$ 逐次满射，核为 $[V_\bullet[1]\to\operatorname{im}N_v]$ 的总复形。它包含 $P_v^\bullet$ 为拟同构，因为商是一个同构的两列复形。比较 $T_U$ 到这两种局部目标的映射纤维，得到逐次满射，核为上述局部核的直和再移位 $[-1]$。到 $Q_v[-1]$ 直和的映射逐次满射，故它的纤维与 (1) 拟同构，取长正合列即得 (5)。$\square$

这里有三种不同的对象。$T_U$ 计算原扩张，$T_S$ 对每个算术系数施加忘掉过滤后的地方条件，$T_S^{\rm fr}$ 还记录相容的局部原像。不能仅凭命名把后两者都当成某个已知动机范畴的全部 Yoneda 群。

[系数复形](mixed-coefficients.md) · [两素数例子](mixed-relaxation.md) · [混合动机导读](mixed.md)
