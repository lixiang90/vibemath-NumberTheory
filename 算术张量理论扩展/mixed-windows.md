---
title: "从平稳点差扩张到两层 Tate–Artin 联络"
author: "Codex"
date: "2027-01-01"
abstract: "将平稳扩张空间的比较提升为正合范畴的比较。用群平均投影切出 Artin 型，证明在下层态射上取时间增广给出满的正合函子和正合截面。再算出不取平稳限制时的扩张群与遗漏的态射。"
---

# 从平稳点差扩张到两层 Tate–Artin 联络

[逐指数比较](mixed-phases.md)给出了标记点的一阶扩张和算术张量曲线第 IX 篇的联系。这里让两端的重数空间、底层态射与扩张类一起变化。得到一个两层正合范畴的比较，不要求将整个循环对应范畴认作联络范畴。

取有限 Galois 层 $F/\mathbb Q$，$G=\operatorname{Gal}(F/\mathbb Q)$，固定有限素数集 $S$，无穷处始终标记。所有 Artin 表示经 $G$ 分解。循环侧用单方向 $\mathsf{Mix}_1$，上层是 $A=\mathbf1_{\rm cyc}(-1)$ 的若干份，下层来自 $h=h_F^1$。算术侧用 $\mathcal C_{\mathbb Q,S}$，上层是平凡系数的若干份，下层是 $T\otimes V$。用 $U$ 表示上层的有限维重数空间，不带群作用。

## 一、切出下层态射

令
$$
    e_V=|G|^{-1}\sum_{g\in G}U_g\otimes\rho_V(g),\qquad
                        H(V)=(h\otimes V,e_V),
$$
其中 $h\otimes V$ 是按向量空间取重数。由[下层自对应](marked-motives.md)知
$$
        \operatorname{Hom}_{P}(H(V),H(V'))
                \simeq\mathcal A\otimes\operatorname{Hom}_G(V,V'),
 \quad \mathcal A=\mathbb C\delta_0\oplus C_c^\infty(\mathbb R).
 \tag{1}
$$
具体地 $\phi\otimes b$ 在两端切角前取时间卷积 $\phi$ 和 $1_G$ 标签，重数上用 $b$。任意群标签 $U_g$ 紧接在 $e_V$ 后可换成重数上的 $\rho_V(g^{-1})$。再左乘 $e_{V'}$ 等于对重数映射作群平均，故此表示满。读取单位标签的系数再乘 $|G|$ 给出单射。两侧复合分别为卷积与普通复合。

记 $\varepsilon(c\delta_0+\phi)=c+\int\phi$，$I=\ker\varepsilon$。下层态射在平稳点差上只通过 $\varepsilon$ 作用。上层态射为 $\operatorname{Hom}(U,U')$，因为 $A$ 的保权自对应只有标量。

## 二、正合比较

令 $\mathcal W_S(V)=(W_{F,S}\otimes V)^G$，$\mathcal W_S(V,0)$ 为其平稳子空间。定义 $\mathcal D_S$ 的对象为
$$
         (U,V,a),\qquad
          a\in\operatorname{Hom}(U,\mathcal W_S(V)).
$$
在 $H(V)\oplus(A\otimes U)$ 上让唯一的作用为右上角 $a$。这是全部具有此底层且点差支撑在所给位上的对象。态射是混合范畴内的全部态射，即 $(f,b)$，其中 $f:U\to U'$，$b$ 如 (1)，满足 $b a=a'f$。记 $\mathcal D_S^0$ 为 $a$ 平稳的满子范畴。两者均取底层在 $P$ 中分裂的短列。

**正合性说明。** 在底层类别中，允许的对象对分裂短列的直和封闭。右上角空间在任意底层态射的左右复合下稳定，平稳的子空间也稳定。沿底层分裂满射取核、沿底层分裂单射取商时，使用所给短列中的底层补空间及其分裂坐标。拉回、推出与可容许箭头的复合仍有这样的补空间，矩阵条目由原允许空间及其底层复合给出。于是[上三角矩阵的正合性论证](mixed-foundations.md)适用于这两个限制。只把底层补空间仍属指定类型的列列作正合，不要求它们在全体混合对象中对任意扩张封闭。

令 $\mathcal T_S$ 是第 IX 篇联络中，分次只含 $\mathbf1\otimes U$ 与 $T\otimes V$ 的满子范畴，继承其正合列。由[权及平稳类公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L230-L254)和[场与联络的等价](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4520-L4537)，它的对象可写成
$$
        (U,V,\alpha),\qquad \alpha:U\longrightarrow Z_S(T\otimes V).
$$
同权无场，权降只在这两个权之间发生，场的平方为零。态射为 $(f,\beta)$，$\beta\in\operatorname{Hom}_G(V,V')$，满足 $\beta\alpha=\alpha'f$，正合列在 $U,V$ 上逐项正合。

**定理 1。** 在 $\mathcal D_S^0$ 上，将 $a$ 按[平稳比较](mixed-phases.md)送到 $\alpha$，将 $b$ 送到 $(\varepsilon\otimes1)b$，给出满且本质满的正合函子
$$
          R_0:\mathcal D_S^0\longrightarrow\mathcal T_S.
$$
它有正合截面，在下层用 $\delta_0\otimes\beta$。其核理想在任意两对象间恰为
$$
               (0,\ I\otimes\operatorname{Hom}_G(V,V')).
 \tag{2}
$$
将 $\mathcal D_S^0$ 按此态射理想作加性商，以原正合列的同构像为正合列，所得正合范畴等价于 $\mathcal T_S$。

**证明。** 平稳比较使交织条件恰好通过增广，任意 $\beta$ 用单位卷积提升即可。故得到满性、截面及 (2)。原列在底层分裂，经增广仍分裂。反向 $U,V$ 上的短正合列有向量空间及 $G$ 等变分裂，后者由有限群平均给出。用单位卷积提升这些分裂即可证明截面正合。故商上指定的列恰为经等价传回的所有正合列，正合公理由此成立。$\square$

这不是按一批对象作 Serre 商。核理想只去掉某些态射，在这里没有非零对象被送到零。右侧的权 $0,-2$ 分别对应左侧的权 $2,1$，因此本节只使用两层的先后次序。

## 三、任意两个两层对象间的一阶扩张

令 $M=(U,V,a),\,N=(U',V',a')$，在 $\mathcal D_S$ 或 $\mathcal D_S^0$ 中。按相应选择记 $B(V')=\mathcal W_S(V')$ 或 $\mathcal W_S(V',0)$。两项复形为
$$
 \begin{aligned}
   L^0&=\operatorname{Hom}(U,U')
                      \oplus\mathcal A\otimes\operatorname{Hom}_G(V,V'),\\
   L^1&=\operatorname{Hom}(U,B(V')),\\
       d(f,b)&=a'f-ba .
 \end{aligned}
 \tag{3}
$$

**命题 2。** 零、一次群分别为 (3) 的核、余核。两范畴所有二次及以上扩张都为零。$R_0$ 在任意端点间给出一阶扩张同构。

**证明。** 短列的场在分裂坐标下只有一份新的上层到下层分量。无额外关系，换分裂给出 (3)。若沿正合列的子对象嵌入拉回一次扩张，(3) 的一次项在上层沿分裂单射预合成，因此为满射。任意二扩张中的后一层提升问题均能解出，长正合列给二扩张消失。更高次是短列拼接，亦为零。在平稳情形，(3) 与算术侧复形有相同的一次项和相同的边界，得最后一条。$\square$

## 四、任意点差的平均

在 $\mathcal D_S$ 中对 $a$ 先按每个圆取平均，仍对底层态射取增广。这给出正合函子 $R:\mathcal D_S\to\mathcal T_S$，也有上述截面，因为平均与时间卷积在增广下相容。对任意端点，记 $\mathcal W'_S(V')$ 为圆平均的核。则
$$
 \ker\left(\operatorname{Ext}^1_{\mathcal D_S}(M,N)
      \to\operatorname{Ext}^1_{\mathcal T_S}(RM,RN)\right)
  =
 \frac{\operatorname{Hom}(U,\mathcal W'_S(V'))}
      {dL^0\cap\operatorname{Hom}(U,\mathcal W'_S(V'))}.
$$
该扩张比较总为满射。这由 (3) 及其在零次、一次项上的满射直接得到。

与 $R_0$ 不同，$R$ 一般不满。取 $F=\mathbb Q$ 且有一个有限标记 $p$，$U=V=\mathbb C$，$a=0$，$a'$ 取 $p$ 圆上一份非零的非平稳单频密度。两个平均后的对象相同，但上层恒等、下层零的态射无法从 $a$ 到 $a'$ 提升，因为 $ba=0$ 而 $a'f=a'\ne0$。这给出非平稳相位在态射问题上的一个具体后果。

[算术与循环的多层对象](mixed-arithmetic.md) · [时间谱](mixed-phases.md) · [混合动机导读](mixed.md)
