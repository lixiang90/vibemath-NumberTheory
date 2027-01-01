---
title: "独立算术方向的总复形、外积与上同调维数"
author: "Codex"
date: "2027-01-01"
abstract: "将多个独立的联络范畴与循环混合动机共同取值，计算任意混合对象间的扩张总复形和符号。对外积端点证明 Künneth 同构，并给出任意阶非零类和零标记下保留的方向。"
---

# 独立算术方向的总复形、外积与上同调维数

[一个算术方向](mixed-arithmetic.md)指一个标记联络范畴的全部箭头。这与向循环作用加入一个交换变量含义不同。前者在同一方向内允许任意路径，但该方向只贡献零、一次上同调。本篇把不同数域或同一数域的多份**独立**算术系数放在一起。

## 一、定义和对称性

取 $m$ 份数据 $(F_s,S_s)$，记简单系数集为 $\mathscr I_s$，箭头的对偶空间为
$$
        B^s_{ij}=Z_{S_s}(i^\vee\otimes j),\qquad
                   \mathcal C_s=\mathcal C_{F_s,S_s}.
$$
从 $\mathcal E=\mathsf{Mix}_D(\mathcal M)$ 出发依次作 $m$ 次[带系数的箭图构造](mixed-quiver.md)，得到 $\mathcal G$。它与构造顺序无关，具体如下。

* 每个顶点 $\mathbf i=(i_1,\ldots,i_m)$ 放一个 $\mathcal E$ 中的对象，只有有限支撑。
* 每次只改变一个坐标 $s$，箭头是在 $\mathcal E$ 中的态射，系数为 $B^s_{i_s j_s}$。同一坐标内没有关系，不同坐标的每个方块交换。
* 态射为逐顶点交织映射。逐顶点可容许短列定义正合性。张量用各个纯系数的张量分解，箭头分别插入相加。

后一种描述直接由逐次要求“在上一范畴中为态射”得到。因而任意排列给出正合对称张量等价。每个算术权和循环权都单独过滤，取总和即得总权。即使所有 $F_s,S_s$ 相同，也未将不同坐标的箭头识别。

## 二、任意端点

设 $r=\dim D\le2$。记 $C^\bullet$ 为循环[作用复形](mixed-modules.md)。选坐标次序 $1,\ldots,m$ 排在循环之前。对 $I\subseteq\{1,\ldots,m\}$，按升序记
$$
  B^I_{\mathbf i\mathbf j}=
        \bigotimes_{s\in I}B^s_{i_s j_s}
           \otimes\bigotimes_{s\notin I}
                         \operatorname{Hom}_{\mathcal P_{F_s}}(i_s,j_s).
$$
简单对象已取代表，所以未选的坐标必须相等。定义
$$
 T^n(M,N)=\bigoplus_{I,\mathbf i,\mathbf j}
             B^I_{\mathbf i\mathbf j}\otimes
                      C^{n-|I|}(M_{\mathbf i},N_{\mathbf j}).
 \tag{1}
$$
一个分量可以沿 $I$ 中每个坐标选一支箭头求值。沿 $s\notin I$ 添加一支箭头的差算子 $\delta_s$ 是终点的 $N$ 箭头后合成，减起点的 $M$ 箭头预合成，其余坐标保持，在两个相应的面上读原余链。在 $I$ 分量上取
$$
     \partial=(-1)^{|I|} d_C+
       \sum_{s\notin I}(-1)^{|\{i\in I:i<s\}|}\delta_s .
 \tag{2}
$$
两个不同坐标的差算子交换，并且都与 $d_C$ 交换，所以 $\partial^2=0$。

**定理 1。** (1) 的上同调自然为 $\operatorname{Ext}^n_{\mathcal G}(M,N)$。乘法按如下规则进行。先作的分量用 $I$，后作的分量用 $J$，后作分量的循环次数为 $b$。若 $I\cap J\ne\varnothing$ 则乘积为零。否则从源顶点先走 $I$ 再走 $J$，在此中间顶点用循环乘积，把算术因子按升序排列，符号为
$$
              (-1)^{b|I|+|\{(j,i)\in J\times I:j>i\}|}.
 \tag{3}
$$
最后对同一输出分量的各个不交分拆求和。

**证明。** 将最小坐标作为最后一次箭图构造，其箭头余链放在最左。由[总复形定理 2](mixed-quiver.md)，未含此坐标的项保留原微分，已含它的项带负的原微分，再加该坐标的差。归纳得 (1)、(2)。该证明的消去步骤在每次迭代都成立，因为新复形在可容许短列上仍逐次分裂，分裂只需在全部顶点的纯底层同时选择。连接映射仍由短列余循环左乘给出。乘积时，每个方向只出现一次，循环的 $b$ 次形式越过 $|I|$ 个箭头产生第一项，算术坐标从先列 $J$ 再列 $I$ 排成升序产生第二项。即 (3)。$\square$

## 三、外积端点与维数

取 $M_s,N_s\in\mathcal C_s$ 及 $X,Y\in\mathcal E$，它们都可混合。外积 $M=\boxtimes_s M_s\boxtimes X$ 在每个顶点把各算术重数张量起来，作为 $X$ 的重数，箭头只在相应因子作用。$N$ 同理。

**定理 2。** 有与带符号乘积相容的自然同构
$$
 \operatorname{Ext}^n_{\mathcal G}(M,N)\simeq
 \bigoplus_{p+\sum_s e_s=n}
      \bigotimes_s\operatorname{Ext}^{e_s}_{\mathcal C_s}(M_s,N_s)
                       \otimes\operatorname{Ext}^p_{\mathcal E}(X,Y),
 \qquad e_s\in\{0,1\}.
 \tag{4}
$$
若各算术方向至少有一支非零箭头，循环侧取[基本稿](mixed-foundations.md)的三个模型之一，则 Yoneda 维数恰为 $m+r$。

**证明。** 将外积的重数代入 (1)，有限维向量空间的 Hom 可提出，得到 $m$ 个算术两项复形与循环复形的普通张量总复形。(2) 与 (3) 恰是其微分和乘法。域上的复形可分为上同调及可缩二项复形的直和，故自然的上同调外积为同构，不要求循环侧有限维。上界由 (1)，下界在各个方向取非零最高次类，再在 (4) 取外积。$\square$

例如每个方向取 $\mathbb Q$，每份标记包含一个 $p_s$，取同一个 $\kappa_{p_s}$ 或取不同素数的 Tate 留数均可。若 $r=2$，再取[两个循环位置的非零二次类](mixed-two.md)。即得任意 $m+2$ 阶的非零乘积。交换两个算术的一次方向会改变符号，在一个算术方向内相继拼接两次则为零。

固定 $F$ 而不标有限位时，第 IX 篇的[平稳类公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L230-L254)仍允许权差一的调和类，以及权差至少二的无穷留数。特别地，有至少两个无穷位时，$Z_\varnothing(T)$ 非零。维数下界用到的是存在非零箭头，不要求每个方向都由某个有限素数提供。

## 四、外积对一般对象的意义

外积对象包含每个单顶点对象。有限支撑表示取一个不再发出非零箭头的顶点，将该顶点子对象剥离，剩余支撑变小。由此所有对象都由这些单顶点对象反复扩张得到。若只知道 (4)，仍不能把一个混合端点随意替换成其权次商的直和。一般情形要使用 (2) 的箭头差。它们在[带地方条件的算术系数复形](mixed-coefficients.md)中可以直接读为联络作用。

[共同范畴](mixed-arithmetic.md) · [箭图计算](mixed-quiver.md) · [混合动机导读](mixed.md)
