---
title: "将两种作用的扩张写成算术系数复形"
author: "Codex"
date: "2027-01-01"
abstract: "把循环扩张复形的每一次项组织成第 IX 篇的联络，证明混合端点总复形即逐项计算算术不变量所得的两列复形。给出任意端点的两步过滤，并构造真正来自点差的有限维直和因子。"
---

# 将两种作用的扩张写成算术系数复形

取[共同正合范畴](mixed-arithmetic.md) $\mathcal B_{F,U}(\mathcal E)$，其中 $U$ 是有限个有限位，循环侧是 $r\le2$ 个方向的 $\mathcal E=\mathsf{Mix}_D(\mathcal M)$。记第 IX 篇的标记联络范畴为 $\mathcal C_U$。我们要对循环扩张复形的每一项使用算术上的地方条件。因此先给这些项**本身**赋予联络，避免对无限维循环对象直接使用有限维的阶数公式。

## 一、算术系数

给两个任意共同对象 $M,N$。写 $M_i,N_j$ 为各简单算术系数上的循环重数对象，$a^M,a^N$ 为算术箭头。记循环的[余链复形](mixed-modules.md)为 $C^\bullet$。定义
$$
     V^q=\bigoplus_{i,j}(i^\vee\otimes j)\otimes C^q(M_i,N_j).
 \tag{1}
$$
最后的向量空间只作为重数，算术纯系数在前。令 $\mathscr L$ 为[第 IX 篇的生成元空间](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4032-L4062)。对 $l\in\mathscr L$，使其在 (1) 上按
$$
              \theta(l)c=a^N(l)c-c\,a^M(l)
 \tag{2}
$$
作用。这里将 $i^\vee\otimes j$ 视作 $\operatorname{Hom}(i,j)$，每边同时作系数和循环对应的复合。算术箭头的循环次数为零，故右侧第二项没有依赖 $q$ 的符号。以 $\mathscr V^q$ 表示带此作用的对象，微分 $d$ 取 (1) 中的循环微分。

**命题 1。** $\mathscr V^\bullet$ 是有限长复形，其每一项是 $\mathcal C_U$ 中有限维对象的滤过并。每个有限集的余链都包含在某个有限维子复形中，且此子复形在算术作用下稳定。

**证明。** (2) 是 $H_F$ 等变的生成元作用，使用的算术系数、算术箭头及方向数有限，故生成元只经有限维商起作用。每一步严格降低 $j$ 的权或严格升高源标签 $i$ 的权，两者都严格降低 $w_j-w_i$。只有有限多个标签，故迭代长度有界。由[自由生成性质](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4008-L4017)不需另证生成元间的交换关系。对有限个元素先包含其全部纯系数分量和有限个重数向量，再施加上述有限步中的各个箭头分量，仍在有限维空间内。每条算术箭头与循环作用交织，故 $d$ 与 (2) 交换。再加入微分的像即可。$\square$

对有限维联络 $Z=(V,a)$ 定义两项复形
$$
            G_U(Z)=\left[V^{H_F}
                      \xrightarrow{\ x\mapsto a x\ } Z_U(V)\right],
                  \quad\text{次数 }0,1 .
 \tag{3}
$$
$Z_U(V)$ 是平稳类的常用记号，右侧 $V$ 指分次纯底层。两项函子在正合列上都正合，因为忘去联络后纯系数半单。零、一次上同调分别为 $\operatorname{Hom}_{\mathcal C_U}(\mathbf1,Z)$ 和 $\operatorname{Ext}^1_{\mathcal C_U}(\mathbf1,Z)$，见[上游的列公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4719-L4734)。对滤过并按逐项取并定义，以下记 $G_U^a$ 为两项，$H^aG_U$ 为上同调。

## 二、全部端点的两步过滤

**定理 2。** 有自然复形同构
$$
             T^\bullet(M,N)\simeq
                         \operatorname{Tot}G_U(\mathscr V^\bullet).
 \tag{4}
$$
左侧是[箭图总复形](mixed-quiver.md)。算术次数排在前面。因而对所有 $n$ 有短正合列
$$
 \begin{aligned}
 0&\to H^1G_U(H^{n-1}\mathscr V^\bullet)
       \longrightarrow\operatorname{Ext}^n_{\mathcal B}(M,N)\\
   &\longrightarrow H^0G_U(H^n\mathscr V^\bullet)\to0 .
 \end{aligned}
 \tag{5}
$$
其中 $H^q\mathscr V^\bullet$ 在算术纯底层就是将 (1) 的 $C^q$ 换成循环扩张群 $E^q(M_i,N_j)$，作用由 (2) 诱导。

**证明。** (1) 的不变量只在 $i=j$ 出现，且简单系数自同态为标量，因此 $G_U^0$ 是箭图的顶点列。平稳类中 $Z_U(i^\vee\otimes j)=B_{ij}$，所以 $G_U^1$ 是箭头列。(2) 正是箭头差，第二列的循环微分取负，得到 (4)。沿循环方向先取上同调，因为 (3) 两项都正合，得到对 $H^q\mathscr V^\bullet$ 作 (3) 的结果。两列之间只有一个微分，其核、余核给 (5)。等价地，直接在[箭图长正合列](mixed-quiver.md)中识别 (1) 的上同调即可。没有自然选定分裂。$\square$

## 三、能单独计算的有限维部分

给出一族真正从循环范畴得到的有限维直和因子。取光滑逐地方模型、一个循环方向、$A=\mathbf1_{\rm cyc}(-1)$、$h=h^1$。令 $V,W$ 为任意两个有限维算术联络，取有限个算术联络态射
$$
                        f_q:V\to W,\qquad q\in P_0 ,
$$
其中 $P_0$ 是有限有理素数集。源 $M=\mathbf1\boxtimes\underline A$。靶 $N$ 以 $V\boxtimes\underline A$ 和 $W\boxtimes\underline h$ 的底层直和为底层，保留各自的算术作用，再加唯一的循环右上角
$$
                    \sum_{q\in P_0} f_q\otimes w_q :
                 V\boxtimes A\longrightarrow W\boxtimes h .
$$
这里 $w_q=d_q-d_\infty$ 被读作一次对应，箭头表示场的分量。态射 $f_q$ 与算术作用交织正好保证这是共同对象。由 $P(A,A)=\mathbb C$、$P(A,h)=J(A,A)=0$、$J(A,h)=\bigoplus_{q\text{ 素}}\mathbb C w_q$，(1) 恰为
$$
       \mathscr V^\bullet=
         \left[V\xrightarrow{\ (f_q)_q\ }\bigoplus_{q\in P_0}W\right]
                 \ \oplus\
                  \bigoplus_{q\notin P_0}[0\longrightarrow W].
 \tag{6}
$$
因此任意两项有限维联络复形 $[V\xrightarrow f W]$ 都可在一个指定的点差位置上出现为直和因子。取 $P_0$ 只有一个素数即可。这个因子随给定的位置选择而定，不能把其维数直接当成整个无穷维扩张群的维数。

接下来在这样的有限维复形上恢复部分地方因子，构造[带局部条件的群及其阶数公式](mixed-selmer.md)。[二素数实例](mixed-relaxation.md)将给出一次比较不满且二阶障碍非零的情形。

[共同范畴](mixed-arithmetic.md) · [混合动机导读](mixed.md)
