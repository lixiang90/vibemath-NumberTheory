---
title: "两个素数间的提升冲突与局部条件的拟同构反例"
author: "Codex"
date: "2027-01-01"
abstract: "以两个 Kummer 留数构造一份真实循环扩张复形的有限维因子。证明放宽一个地方的映射可在一次群上完全漏掉非零局部空间，并计算其二阶连接像。再给出正合三项复形上的反例与保留局部分裂的修正。"
---

# 两个素数间的提升冲突与局部条件的拟同构反例

取 $F=\mathbb Q$，标记 $U=\{p,q\}$，$p\ne q$。用[两层 Tate–Artin 模型](mixed-windows.md)的平凡群情形。对象由上层向量空间 $L$、下层 $T\otimes B$ 和两个映射 $A_p,A_q:L\to B$ 给出。无穷留数总取 $-A_p-A_q$。在有限位 $v$ 的地方商为 $B/A_vL$，见[上游的局部障碍公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4626-L4651)。这些公式只用两个有限坐标。以 $H_S^n$ 表示[逐项地方条件](mixed-selmer.md)的群。

## 一、一个地方能解，两个地方不能同时解

记 $u,v$ 为二维空间 $B$ 的一组基。取
$$
    V=T,\qquad
    W=(L=\mathbb C,\ B=\mathbb C u\oplus\mathbb C v,\
                         A_p(1)=u,\ A_q(1)=v).
$$
令 $f:V\to W$ 为底层的包含 $1_T\mapsto u$。这是联络态射。取复形 $D^\bullet=[V\xrightarrow f W]$ 放在次数 $0,1$。由[单个点差位置的实现](mixed-coefficients.md)，它是共同混合动机的一份系数直和因子。实现时所选的循环素数 $\ell$ 不必等于 $p$ 或 $q$。

完整标记下总复形只有两项，
$$
     T_U^1=\mathbb C^3,\qquad T_U^2=B\oplus B,\qquad
     \partial(x,b_p,b_q)=((x-b_p)u,\ xv-b_q u).
 \tag{1}
$$
这里 $x$ 是 $W$ 上层的向量，$b_p,b_q$ 是 $V$ 的两个有限留数。微分的核为零，余核由第一份 $B$ 中的 $v$ 生成。所以 $H_U^1=0$、$H_U^2\simeq\mathbb C$。

现在取 $S=\{q\}$。在 $p$ 的障碍复形为
$$
     Q_p(D^\bullet)=
                  [\mathbb C\xrightarrow{\ 0\ } B/\mathbb C u] .
$$
因此局部零次群等于 $\mathbb C$。若试图提升其生成元 $b_p=1$，第一处相容条件要求 $x=1$，第二处要求 $xv=b_q u$，从而 $x=0$。这准确解释了为何
$$
      H_U^1\longrightarrow H^0Q_p(D^\bullet)
$$
的像为零。单独对 $V$ 或 $W$ 施加局部条件时，放宽映射到地方商是满的，见[第 IX 篇的变标记定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4664-L4679)。冲突来自同一个 $x$ 必须适用于两个地方。

在 $T_S$ 中，(1) 的源取 $b_p=0$，靶的第一份 $B$ 缩为 $\mathbb C u$。故 $H_S^1=0$，$H_S^2$ 为一维，由 $(-u,0)$ 的类生成。该生成元是 $(0,1,0)$ 取微分的结果，正是局部生成元的连接像。它不可能在 $T_S$ 内为边界，因为第二个分量为零迫使 $x=b_q=0$。变标记长正合列的非零部分因而是
$$
        0\to\mathbb C\xrightarrow{\ \sim\ }\mathbb C
            \xrightarrow{\ 0\ }\mathbb C
                  \xrightarrow{\ \sim\ }\mathbb C\to0 ,
$$
依次为 $H^0Q_p,H_S^2,H_U^2,H^1Q_p$。这也给出**二次比较既不单射也不满射**的例子。这里比较的是带地方条件的群，和[换 Galois 层时的下降](mixed-descent.md)无关。

按[交替阶数公式](mixed-selmer.md)的前提，在 $U$ 下两行阶数是 $2,3$，在 $S$ 下是 $1,2$。差都为 $-1$。所以只给出标记前后的阶数，无法判断上述连接映射是否为零。把 $u,v$ 同时替换成维数 $m$ 的两个独立坐标块，取 $m$ 份直和，连接映射的秩就是 $m$。

## 二、只投地方商的代价

令 $K$ 为 $p$ 处单位留数的非平凡 Kummer 扩张。取三项复形
$$
            D'^\bullet=[T\longrightarrow K\longrightarrow\mathbf1]
                       \quad\text{放在次数 }0,1,2 .
$$
映射为给定短正合列的包含和投影，故这是正合复形。算术复形 $G_U$ 的两项在短正合列上分别正合，所以 $T_U(D'^\bullet)$ 无上同调。可是
$$
                  Q_p(D'^\bullet)=[\mathbb C\to0\to0],
$$
因为在 $K$ 上单值化从平凡线满射到 Tate 线。由变标记长正合列，
$$
       H_S^2(D'^\bullet)\simeq\mathbb C,\qquad
                   H_S^n(D'^\bullet)=0\quad(n\ne2).
 \tag{2}
$$
所以逐项施加局部商条件所得群不对任意拟同构不变。它们适用于一个**给定的系数复形**。在阶数公式的相同前提下，对该正合复形得到的交替阶数也是 $-1$。不能将它只写成普通上同调对象的函数。

## 三、保留局部分裂时的修正

沿用[局部总复形与映射纤维](mixed-selmer.md) $K_v,T_S^{\rm fr}$。对固定 $U,S$，$T_S^{\rm fr}$ 把有限维有界联络复形间的拟同构送到拟同构。

**证明。** 局部 Weil 作用在分次系数上给出，取平凡与 Tate 特征部分在正合列上都是正合的。事实上忘掉场后短列在纯系数上分裂，可限制到各地方再取特征空间。故对正合复形，这两列分别正合，局部总复形无上同调。全局 $T_U$ 也一样。两者之间映射的纤维因而无上同调。所有构造与有限直和、移位及映射锥相容，对拟同构的锥应用刚才的结论即可。$\square$

尤其对 $D'^\bullet$，这个纤维的上同调全为零。在 (2) 的例子中，差异来自 $P_p^\bullet=\ker N_p$ 在平凡特征部分上的复形，它只在次数二有一维上同调。由[局部比较的长正合列](mixed-selmer.md)，计算出弱条件和保留局部分裂的条件之间恰好多了这一维。

上述三项反例在联络复形范畴内成立。第一节的两项例子另有循环位置给出的直和因子实现，二者用到的实现范围不同。

[连接像的行列式修正](mixed-determinant.md) · [局部条件与阶数](mixed-selmer.md) · [混合动机导读](mixed.md)
