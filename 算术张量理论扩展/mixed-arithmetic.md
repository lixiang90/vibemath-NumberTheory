---
title: "算术联络与循环混合动机的共同正合范畴"
author: "Codex"
date: "2027-01-01"
abstract: "用算术张量曲线第 IX 篇的平稳扩张作为算术箭头，以循环混合动机作为重数对象。构造同时具有算术权、循环权和总权的正合张量范畴，给出两种嵌入、兼容条件及纯端点的扩张分解。"
---

# 算术联络与循环混合动机的共同正合范畴

[两层比较](mixed-windows.md)把平稳点差和 Tate–Artin 联络对应起来。若要处理任意权及相继扩张，可以保留两种运算各自的来源。本篇选择让算术箭头与循环作用彼此交织。这个选择将产生额外的二次群，下面会说明它对“等价于联络范畴”的设想有什么限制。

## 一、算术输入

固定数域 $F$ 和有限位的有限集合 $S$，无穷位一并标记。使用算术张量曲线第 IX 篇中的以下结果，它们在本篇作为输入。记 $\mathcal P_F$ 为其纯系数的有限直和范畴，$\mathcal C_{F,S}$ 为标记联络范畴。

[纯系数群](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L614-L634) $H_F$ 在复数上为 proreductive，$\mathcal P_F$ 半单。选简单对象代表集 $\mathscr I$，记其权为 $w_i$。

对两个简单系数定义
$$
           B_{ij}=Z_S(i^\vee\otimes j).
 \tag{1}
$$
由[平稳类计算](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L230-L254)，它有限维，且只在 $w_j<w_i$ 时可能非零。权差为一时取紧调和部分，权差至少二时取总留数的核。其作为扩张空间的识别见[一阶扩张定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4239-L4269)。

记 $L_S$ 为[生成元的拓扑向量空间](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4032-L4062)，则
$$
 B_{ij}\simeq\operatorname{Hom}_{H_F}^{\rm cont}(L_S\otimes i,j).
 \tag{2}
$$
[自由作用及联络的构造](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4008-L4030)和[场的张量等价](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4520-L4537)说明，给定纯分次纤维后，这些生成元的作用可任意指定。连续性只要求有限维系数中的每份映射经有限商给出。两个生成元相继作用没有交换关系。

于是 $\mathcal C_{F,S}$ 作为线性范畴有以下描述。取有限支撑的有限维向量空间族 $V_i$，再对每一对指标给
$$
                 a_{ij}\in B_{ij}\otimes\operatorname{Hom}(V_i,V_j).
 \tag{3}
$$
态射是逐点交织映射。确实，原纤维为 $\bigoplus i\otimes V_i$，将生成元作用按 (2) 分块即为 (3)。反向用自由性延拓。选 $B_{ij}$ 的基就得到从 $i$ 到 $j$ 的 $\dim B_{ij}$ 支箭头，每一支给一个映射。箭头的线性参数空间为 $B_{ij}^*$，故 (3) 不依赖基。沿任一路径权严格下降。张量积上的作用为在两个因子中分别插入再相加。这也解释了为何仅仅知道每个一阶群的维数还不足以指定张量结构。

## 二、用循环对象作为重数

固定[基本构造](mixed-foundations.md)中的 $\mathcal E=\mathsf{Mix}_D(\mathcal M)$，以及它的正合列。循环模型若有数域标签，可另外指定，以下不要求它等于 $F$。

**定义。** 记 $\mathcal B_{F,S}(\mathcal E)$ 为如下范畴。取 $M_i\in\mathcal E$，只有有限多个非零，以及
$$
              a^M_{ij}\in B_{ij}\otimes\operatorname{Hom}_{\mathcal E}(M_i,M_j).
 \tag{4}
$$
态射 $f:M\to N$ 逐点给出 $f_i$，要求
$$
               a^N_{ij} f_i=f_j a^M_{ij}.
 \tag{5}
$$
一列正合，指在每个 $i$ 上是 $\mathcal E$ 的可容许短正合列。这是本文的**同时带算术联络和循环作用的混合动机**。使用 $\mathcal B_{F,S}$ 时与[换层过滤](mixed-descent.md)的上标 $\mathcal B_F^k$ 区别开。

若 $M_i=(X_i,A_i)$，每一条从 $i$ 到 $j$ 的算术箭头 $a$ 是保循环权的对应，并满足
$$
                 A_j(u)a=aA_i(u)\quad (u\in D)
                       \quad\text{于 }J(X_i,X_j).
 \tag{6}
$$
这条约束来自我们选择让算术箭头成为循环混合动机的态射。算术箭头之间仍不增加关系。循环作用之间的交换性仍只在 $K$ 中要求。记 $i\boxtimes X$ 为仅在 $i$ 上放 $X$、没有算术箭头的对象。

**定理 1。** 该范畴幂等完备，具有逐变量正合的对称张量积。算术权、循环权及它们的和给出三份函子性、严格、有限且正合的权过滤。两个单独范畴均有全忠实正合张量嵌入
$$
        \mathcal C_{F,S}\longrightarrow\mathcal B_{F,S}(\mathcal E)
                         \longleftarrow\mathcal E .
 \tag{7}
$$
两份像均对扩张封闭。

**证明。** 选箭头基来检查正合性。逐点的核、余核、拉回、推出自动得到箭头，因为相关方块交换而构造有普遍性质。可容许箭头的复合及正合公理由此逐点成立。逐点分裂幂等，交织性使各箭头保持像。消去选基只是在各箭头族间作可逆线性组合。

记 $C^k_{ij}=\operatorname{Hom}_{\mathcal P_F}(k,i\otimes j)$，张量底层的第 $k$ 项为
$$
                \bigoplus_{i,j} C^k_{ij}\otimes(M_i\otimes N_j).
$$
外面的有限维空间只表重数。对 (4) 的每一项，用 (2) 将其算术部分写成 $L_S\otimes i\to i'$，与 $j$ 上恒等张量，再按上述重数空间投影和包含。在循环部分用 $a\otimes1$。将另一因子同样处理后相加。因每条对应都满足 (6)，插入后仍是混合态射。有限支撑和纯系数张量分解给有限和。结合律来自在三个因子各插入一次的同一个和，交换约束来自两种插入互换，单位为 $\mathbf1\boxtimes\mathbf1_{\rm cyc}$。由循环侧张量正合及有限直和得逐变量正合。

算术权只截取 $w_i\le k$ 的点，循环权逐点截取，总权在第 $i$ 项截取 $W_{k-w_i}M_i$。箭头降低算术权、保持循环权，因此都给稳定子对象。底层态射同时按两个权分块，严格性的含义与[循环权过滤](mixed-foundations.md)相同。总权次商的两种作用均为零，张量时两种权分别卷积。

左嵌入将 $V_i$ 换为循环单位的相应份数，右嵌入只放于算术单位。循环单位的自对应为标量，同权之间无循环一阶箭头，且算术单位上无自箭头。于是两嵌入全忠实，扩张也不会离开各自的像。$\square$

这里可对任一复线性、幂等完备的正合对称张量范畴作 (4) 的构造。涉及循环根、严格双权和两份全忠实嵌入的具体结论则使用上述输入。

## 三、纯端点的一次与二次群

给 $X,Y\in\mathcal E$，允许有循环作用。设 $E^q(X,Y)=\operatorname{Ext}^q_{\mathcal E}(X,Y)$，负次取零。由下一篇的[箭图长正合列和外积](mixed-quiver.md)，对任意 $n$ 有
$$
 \operatorname{Ext}^n_{\mathcal B}(i\boxtimes X,j\boxtimes Y)
    \simeq
 \operatorname{Hom}_{\mathcal P_F}(i,j)\otimes E^n(X,Y)
        \ \oplus\ B_{ij}\otimes E^{n-1}(X,Y).
 \tag{8}
$$
因此 $r=\dim D\le2$ 时，若 $X,Y$ 为零作用对象，把 $R_q=R_q(X,Y)$ 写在对应格内，取
$R_q\otimes\Lambda^qD^*=0$ 当 $q<0$ 或 $q>r$，得到

| 两个算术简单对象 | 第 $n$ 次扩张 |
|---|---|
| $i=j$ | $R_n\otimes\Lambda^nD^*$ |
| $i\ne j$ | $B_{ij}\otimes R_{n-1}\otimes\Lambda^{n-1}D^*$ |

特别，即使只有一个循环方向，两种类型的非零一次类也能给非零二次类。取 $F=\mathbb Q$、$p\in S$、$i=\mathbf1,j=T$。在 $B_{ij}$ 取[平稳 Tate 留数](mixed-kummer.md) $\kappa_p=(1,-1)$，未写出的位取零。在逐地方循环侧取 $w_q:A\to h$ 的一次类。经过 $\mathbf1\boxtimes h$ 的两个一次类给
$$
            \kappa_p\otimes w_q\in
       \operatorname{Ext}^2_{\mathcal B}
                 (\mathbf1\boxtimes\underline A,T\boxtimes\underline h).
$$
交换两个次序，改走 $T\boxtimes\underline A$，得到相反数。$p=q$ 也不使该乘积消失。即使[两层比较](mixed-windows.md)把两种扩张的某些数值对应起来，(4) 仍把它们作为两种独立作用。若要再将两种作用识别，需要另给约束。

## 四、与实现问题的界线

在单一算术侧，无关系的算术箭头使二次群为零。第 XIII 篇在其自身前提下还给出[几何表示范畴的上同调维数一](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/XIII/paper.tex#L1521-L1543)。因此任何从本篇范畴到那类维数一范畴的正合函子都会消去刚才的非零二次乘积，不能在这对端点的二次群上单射。这也排除正合等价。它不排除在态射上忠实的实现。

本篇只用第 IX 篇的复系数联络描述，不使用[第 XXIX 篇带额外前提的同时实现](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/XXIX/paper.tex#L3072-L3092)。有关几何 Galois 类、经典混合动机或有理系数结构的比较都需另作证明。

[全部端点的计算](mixed-quiver.md) · [多重算术方向](mixed-grid.md) · [混合动机导读](mixed.md)
