---
title: "双方向的全部 Yoneda 扩张与三层拼接"
author: "Codex"
date: "2027-01-01"
abstract: "给出双方向混合动机的一份显式消去扩张。由此把任意端点间所有 Yoneda 群识别为三项复形的上同调，证明正合维数恰二。计算两个点差在独立位置上的真实二次障碍及三层对象的分类。"
---

# 双方向的全部 Yoneda 扩张与三层拼接

[混合对象](mixed-foundations.md)有一个或两个作用方向时，所有扩张都能用有限长度复形计算。要证明这件事，需要在原正合范畴里消掉二次类。只在分次模中取一份投射分解，还不能保证中间对象有循环来源。

## 一、主定理

令 $M=(X,S_X,T_X)$，$L=(Y,S_Y,T_Y)$ 为 $\mathsf{Mix}_2(\mathcal M)$ 的对象，即在 $J=\mathcal N/\mathcal N^2$ 中给出两个作用，它们的乘积在 $K=\mathcal N^2/\mathcal N^3$ 内交换。固定两个方向的顺序。写
$$
      C(M,L)=
      \left[P(X,Y)\xrightarrow{\partial_0}
                     J(X,Y)^{\oplus2}\xrightarrow{\partial_1}K(X,Y)\right],
 \tag{1}
$$
其中 $P=\mathcal M/\mathcal N$，首项在零次，
$$
 \begin{aligned}
   \partial_0 f&=(S_Y f-fS_X,\ T_Y f-fT_X),\\
   \partial_1(a,b)&=S_Y b-T_Y a+aT_X-bS_X .
 \end{aligned}
 \tag{2}
$$

**定理 1。** 对任意端点及所有 $p\ge0$，有自然同构
$$
                \operatorname{Ext}^p_{\mathsf{Mix}_2}(M,L)
                           \simeq H^p C(M,L).
 \tag{3}
$$
乘法是系数复合及方向的外积。单方向时只用 $P(X,Y)\to J(X,Y)$，$f\mapsto S_Yf-fS_X$，结论相同。对[基础稿中的三种模型](mixed-foundations.md)，单方向的 Yoneda 维数等于一，双方向等于二。

纯端点的结果为
$$
 \begin{array}{c|cccc}
         &\operatorname{Hom}&\operatorname{Ext}^1&\operatorname{Ext}^2&
                                              \operatorname{Ext}^{p>2}\\ \hline
   \mathsf{Mix}_1 &P&J&0&0\\
   \mathsf{Mix}_2 &P&J\oplus J&K&0.
 \end{array}
$$
表中表示在给定两个零作用对象上取值。若不选方向基，第二行的一次项为 $J\otimes D^*$，二次项为 $K\otimes\Lambda^2D^*$。

## 二、显式消去二次类

先固定 $M=\underline X$，允许 $L$ 混合。取 $\eta\in K(X,Y)$。可以写
$$
          \eta=a b,\qquad b\in J(X,U),\qquad a\in J(U,Y)
$$
对某个 $U\in P$ 成立。把所需有限多个中间对象取直和，将箭头写成列和行即可。缩写 $S=S_Y,T=T_Y$。

**引理 2。** 存在可容许单射 $L\to L^+$，使 $\eta$ 在 $H^2 C(\underline X,L^+)$ 中的像为零。底层只需添 $U$ 和 $Y$ 各一份。

**证明。** 按 $Y,U,Y$ 的顺序，在 $L^+$ 上取
$$
        S^+=
        \begin{pmatrix}
          S&a&T\\0&0&0\\0&0&0
        \end{pmatrix},\qquad
        T^+=
        \begin{pmatrix}
          T&0&0\\0&0&0\\0&a&T
        \end{pmatrix}.
 \tag{4}
$$
两个乘积只有第一行可能非零，分别为 $(ST,Ta,T^2)$ 和 $(TS,Ta,T^2)$。故它们在 $K$ 中相等。第一份 $Y$ 即为所需子对象。取 $c=(0,b,0)^{\rm t}$，(2) 给
$$
                \partial_1(0,c)=S^+c=(ab,0,0)^{\rm t}.
$$
正好是 $\eta$ 推入后的代表。$\square$

若只把 $a$ 放到 $S^+$ 的一个非对角项而不给第三份坐标，就会要求 $Ta=0$。式 (4) 中第三份坐标的用途是让这个额外限制消失。源上两作用为零也用在最后一步，下面再去掉这一假设。

## 三、比较所有扩张

**证明定理 1。** 从[分次模嵌入及其复形](mixed-modules.md)得到 Yoneda 群到 (1) 上同调的自然比较。两边都有短正合列的长正合列，比较保持连接映射。一边用 Yoneda 拼接，另一边也可将可容许列送到分次模的正合列后计算。每个可容许列底层分裂，所以 (1) 对任一变量逐项正合。

当第一变量固定为 $\underline X$ 时，对第二变量，右侧的每个正次数元素都可以沿某个可容许单射消去。一次类由短正合列给出，沿它自身的子对象嵌入推出就分裂。二次用引理 2，高次右侧已零。左侧的每个正次数元素也能消去，沿代表列最左边的子对象嵌入即可。

逐次归纳说明这给比较同构。零次显然。给定第 $p$ 次右侧的类，取消去它的单射 $L\to L'$，余核记为 $Q$。该类来自 $Q$ 的一个第 $p-1$ 次类。用归纳同构和连接映射得到左侧原像。反向，若第 $p$ 次左侧的类比较后为零，取左侧消去它的单射，写它为 $Q$ 上一个第 $p-1$ 次类的边界。这个低次类在右侧来自 $L'$，由低次的同构，它在左侧也来自 $L'$。所以原边界为零。

任意第一变量有有限权过滤。对第一变量使用长正合列，由各权商为零作用及五引理，按过滤长度归纳即可。单方向时无二次项，上述一次消去对所有端点已经够用。乘法由模比较保持，公式见[扩张复形 (5)](mixed-modules.md)。最后一节给维数下界。$\square$

该证明只用 $K$ 中每个元素可经有限直和分解为两个 $J$ 的复合，并未使用 $J$ 恰好降一个权，更不要求 $P$ 半单。

## 四、两份相邻扩张何时能接成三层对象

给混合对象 $L,M,N$ 和两列
$$
         0\to L\to U\to M\to0,\qquad
         0\to M\to V\to N\to0 .
$$
选底层分裂，令 $a=(a_1,a_2)$ 和 $b=(b_1,b_2)$ 为相应一次余循环。要求一份三步过滤，其下两层是给定 $U$，去掉最下层是给定 $V$，且保留这两份识别。此时必须选择从 $N$ 到 $L$ 的右上角 $c=(c_1,c_2)$。把作用写成三阶上三角矩阵，交换条件只余
$$
                 \partial_1 c=-(a_1b_2-a_2b_1).
 \tag{5}
$$
右侧类的相反数正是两列的 Yoneda 乘积。因此存在的充要条件是这个乘积为零。若有解，保留两份识别的同构只能由一个从 $N$ 到 $L$ 的底层箭头改变右上角，所以同构类是 $\operatorname{Ext}^1(N,L)$ 的主齐性空间。每一份对象保留这些识别的自同构群是 $\operatorname{Hom}(N,L)$ 的加法群。这里的三层问题与[曲线指南中带指定相邻列的拼接](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/guide/guide.tex#L1689-L1700)形式相近，所取正合范畴和二阶障碍不同。

## 五、两个位置的非零 Yoneda 乘积

记 $A=\mathbf1(-1)$，在 $\mathcal M_{\rm pl}$ 中取 $w_p:A\to h$ 和 $w_q:A\to h$。用零作用对象，考虑
$$
       A\otimes A\xrightarrow{\ b\ } h\otimes A
                         \xrightarrow{\ a\ } h\otimes h ,
$$
箭头这里表示扩张，令 $b=(0,w_p\otimes1)$，$a=(1\otimes w_q,0)$。于是
$$
                   a b=w_p\otimes w_q\in K(A^{\otimes2},h^{\otimes2}).
$$
右侧是按位置排序的张量。由[分块唯一性](compact-motives.md)非零，降幅为二使三次理想在这对端点上消失。即使 $p=q$ 也成立。两个相邻扩张因此不能接成上述三层对象。若把它们都放在同一方向，(5) 的障碍为零，且这里 $J(A^{\otimes2},h^{\otimes2})=0$，拼接在保留识别下唯一到同构。

在标记层取两个单点差的外积，仍为非零的联合测度。在连续层取有限支撑点差，计算也不变。因每个模型已有非零 $w_p$，证明了定理 1 的全部下界。相反，把单个点差自对应 $1_{\rm in}w_{p,{\rm out}}$ 在**同一**曲线位置上复合两次，结果为零。这清楚区分了独立位置、作用方向和复合所起的作用。

[高方向乘积](mixed-products.md) · [点差扩张的时间谱](mixed-phases.md) · [第三辑导读](mixed.md)
