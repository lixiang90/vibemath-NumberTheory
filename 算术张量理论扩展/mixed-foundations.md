---
title: "算术张量混合动机的正合结构与一阶对应"
author: "Codex"
date: "2027-01-01"
abstract: "从循环动机的 Jacobson 根取一次商，刻画它在保留纯对应的平方零扩张中的泛性质。构造具有严格权过滤的幂等完备正合张量范畴，证明一阶扩张的矩阵公式，并给出有限维实现的障碍。"
---

# 算术张量混合动机的正合结构与一阶对应

给定一个点差 $w_p=d_p-d_\infty$，在[逐地方动机](compact-motives.md)里它是一条从 $\mathbf1(-1)$ 到 $h=h^1$ 的态射。若说它同时是一份扩张，就必须给出中间对象、短正合列、等价关系以及为什么这列不分裂。

本辑选取一种由循环理想的一阶信息决定的构造。它允许把相位和连续剖面放进同一套定义。我们先说明所作选择，再证明这个具体问题有如下答案。存在对象 $E_p$ 及不分裂的列
$$
           0\longrightarrow h\longrightarrow E_p
                    \longrightarrow\mathbf1(-1)\longrightarrow0 .
$$
对一份同样的输入，允许几个独立的作用方向会影响更高的扩张群。这里没有从一个加性范畴无条件推出唯一的混合范畴。

## 一、输入和一次商的泛性质

全篇取复数系数并选小骨架。用 $\mathcal M$ 表示下列三种范畴之一。

| 范畴 | 允许的数据 | 所用结果 |
|---|---|---|
| $\mathcal M_{\rm pl}$ | 光滑有限层平均对应及分地方点差 | [权分解](compact-motives.md)、[根与数值核](spectral-motives.md) |
| $\mathcal M_{\rm pt,F}$ | 有限 Galois 层上的标记点及完整运动函数 | [分块与下降](marked-motives.md)、[根过滤](marked-radical.md) |
| $\mathcal M_{\rm tr}$ | Galois 逆极限上的连续迹类剖面及可和对角 | [连续迹类动机](trace-motives.md) |

这些是[第二辑](motives.md)的循环模型。取 $h^a(t)$ 的权为 $a-2t$，以 $o=d_\infty$ 或无穷轨道的不变概率选择分解。可先取有限个纯权对象的直和及保权幂等像。因为严格降权在每个固定直和上幂零，每个幂等元都与它的保权部分共轭，所取子范畴等价于原范畴。以下固定这种表示。纯权对象是同一权的张量单项式直和的保权直和因子，名称中不含简单性假设。

记 $\mathcal N$ 为严格降权理想。取复合的幂，允许任意中间对象。令
$$
    R_i=\mathcal N^i/\mathcal N^{i+1},\quad
    \mathcal N^0=\mathcal M,\quad R=\bigoplus_{i\ge0}R_i,\qquad
    P=R_0,\quad J=R_1,\quad K=R_2 .
 \tag{1}
$$
这是逐态射空间的记号。$P$ 也是保权子范畴，包含不同权的直和，但态射逐权给出。$J$ 是 $P$ 双模，即有左右保权复合并满足结合律。$J$ 的任一分量严格降权，降幅未必为一。$R_i$ 至少降 $i$ 个权。因 $f\otimes g=(f\otimes1)(1\otimes g)$，张量积把第 $i,j$ 次幂送入第 $i+j$ 次幂，故 $R$ 也能张量。此处交换两个不交位置的运算不带根次数的符号。

**命题 1。** 在选定的分解下，$\mathcal M/\mathcal N^2=P\ltimes J$。设 $U$ 是一个 $P$ 双模，还允许与保权态射取左右外积，使 $P\ltimes U$ 成为平方零的对称张量扩张。固定对象与纯箭头不动，并在投到 $P$ 后成为原投影的严格线性张量函子
$$
                         \mathcal M\longrightarrow P\ltimes U
$$
与保持左右复合及上述外积的双模映射 $J\to U$ 一一对应。

**证明。** 在 $P\ltimes J$ 中用
$$
     (g,v)(f,u)=(gf,gu+vf),\qquad
     (g,v)\otimes(f,u)=(g\otimes f,g\otimes u+v\otimes f).
$$
两式正是模掉二次项的运算。所给函子把 $\mathcal N$ 送入 $U$，必消去 $\mathcal N^2$，余下的限制正给所述映射。反向在两式中直接代入即可。$\square$

因此选 $J$ 有一个具体理由。在要求复合中的两次严格降权都消失时，它保留全部一阶对应。若改变纯对象的分裂，作用在一次商上的 $1+\mathcal N$ 共轭是恒等，因为改变量都含两个降权因子。这个论证也适用于两端分别换基。

## 二、混合对象及其正合列

令 $D$ 是有限维复向量空间，称其元素为作用方向。定义 $\mathsf{Mix}_D(\mathcal M)$ 的对象为
$$
         (X,A),\qquad X\in P,\qquad A:D\longrightarrow J(X,X)
                   \quad\text{线性},\qquad
                 A(u)A(v)=A(v)A(u)\ \text{于 }K(X,X).
 \tag{2}
$$
等式用 (1) 中的乘法。态射 $f:(X,A)\to(Y,B)$ 是 $P(X,Y)$ 中满足 $B(u)f=fA(u)$ 的元素，复合用 $P$。写 $\underline X=(X,0)$，$D=\mathbb C^r$ 时简记 $\mathsf{Mix}_r$。$r=1$ 时 (2) 自动成立。$r=0$ 时只有保权箭头。我们称这些对象为**由循环对应构造的算术张量混合动机**，使用时指明原模型和方向数。

短列称为正合，若忘掉作用后在 $P$ 中分裂正合。这里的分裂只在底层要求。张量定义为
$$
   (X,A)\otimes(Y,B)=
        (X\otimes Y,\ u\mapsto A(u)\otimes1+1\otimes B(u)).
 \tag{3}
$$
两种插入在 $K$ 中交换，故满足 (2)。单位及 Tate 对象的作用取零。

**定理 2。** 以上是幂等完备的正合对称张量范畴，张量逐变量正合。令
$$
                W_j(X,A)=\left(\bigoplus_{w\le j}X_w,\ A|_{W_j}\right).
$$
它是有限、穷尽、分离的函子性权过滤，各次商为 $\underline{X_j}$。每个态射严格保持过滤，每个 $W_j$ 及 $\operatorname{gr}^W_j$ 正合，张量的权过滤是两个过滤的卷积。

**证明。** 选底层分裂，将子对象排在前，作用写成
$$
       E(u)=\begin{pmatrix}B(u)&b(u)\\0&A(u)\end{pmatrix}.
 \tag{4}
$$
显然入射与投影在混合范畴中也是彼此的核和余核，因为分量分解的唯一性把交织等式传给因子。一个底层分裂满射的核在底层存在，交织等式使它对作用稳定。对偶地，底层分裂单射的商继承作用。由此两类可容许箭头都对复合封闭。沿态射 $f:X'\to X$ 拉回 (4)，其右上角为 $bf$。沿 $g:Y\to Y'$ 推出，变为 $gb$。这两式既保持 (2)，也由底层分裂给出普遍性质。零箭头所需的分裂列和同构稳定性直接成立。这核对了 [Quillen 正合范畴公理](https://arxiv.org/abs/0811.1480)。幂等元在 $P$ 中分裂，与各作用交织，故交叉分量为零，两个像都是混合对象。(3) 与对称、结合相容，保持底层分裂。

严格降权使低权直和稳定，使单个商上的作用为零。态射在底层是逐权的。此处的严格性指对每个测试对象 $U$，将底层态射作用于 $P(U,-)$ 后有 $f(W_jP(U,X))=\operatorname{im}(f)\cap W_jP(U,Y)$。两边都只取权不超过 $j$ 的那几项的像。[模实现](mixed-modules.md)中也有同样的像与过滤交公式。将分裂取到每个权立即得正合性。最后，$X_i\otimes Y_l$ 的权为 $i+l$，得卷积公式。$\square$

不要求一般态射在这个正合范畴中有像。权过滤由低权子对象与高权商的消失性质也可认出。任何所有权不超过 $j$ 的对象到 $X$ 的态射唯一经过 $W_j X$，商有相反的泛性质。每个对象都是有限次扩张所得。

## 三、一阶扩张的计算

给 $M=(X,A),\,L=(Y,B)$，约定 $\operatorname{Ext}^1(M,L)$ 中的子对象为 $L$。置
$$
 \begin{aligned}
        C^0&=P(X,Y),\\
        C^1&=\operatorname{Hom}_{\mathbb C}(D,J(X,Y)),\\
        C^2&=\operatorname{Hom}_{\mathbb C}(\Lambda^2D,K(X,Y)),\\
       (\partial f)(u)&=B(u)f-fA(u),\\
       (\partial b)(u,v)&=B(u)b(v)-B(v)b(u)
                         +b(u)A(v)-b(v)A(u).
 \end{aligned}
 \tag{5}
$$
由 (2) 有 $\partial^2=0$。

**定理 3。** 自然地
$$
          \operatorname{Hom}(M,L)=H^0(C),\qquad
          \operatorname{Ext}^1(M,L)=H^1(C).
 \tag{6}
$$
特别地，对零作用的两端，
$$
     \operatorname{Ext}^1(\underline X,\underline Y)
                              =J(X,Y)\otimes D^* .
 \tag{7}
$$

**证明。** (4) 的右上角满足的条件恰为 $\partial b=0$。若新截面等于旧截面加上子对象中的 $f$，则新右上角为 $b+\partial f$。固定两端恒等的任一等价必由这种底层基变换给出。将两列外直和，按商的对角拉回，再按子对象的和推出，得到 $b_1+b_2$，故这是 Baer 加法。沿两端的态射变换就是第二节中的拉回与推出。$\square$

取 $r=1$。令 $E_p$ 的底层为 $h\oplus\mathbf1(-1)$，唯一可能的右上角取 $w_p$。因权差恰一，$\mathcal N^2(\mathbf1(-1),h)=0$。由[点差基](compact-motives.md)及 (7)，
$$
  \operatorname{Ext}^1_{\mathsf{Mix}_1(\mathcal M_{\rm pl})}
       (\underline{\mathbf1(-1)},\underline h)
       =\bigoplus_p\mathbb C[E_p].
$$
所以开头的扩张不分裂。两个纯对象之间原有的严格降权态射已经退出 $P$ 中的 Hom，其一次商现在进入一阶扩张。二次以上的部分怎样进入 Yoneda 乘积，见[双方向扩张定理](mixed-two.md)。

## 四、为什么不能直接宣称得到中性 Tannaka 范畴

**命题 4。** 对本文三种输入，均不存在保持单位的复线性强张量函子从 $\mathsf{Mix}_D$ 到有限维复向量空间。把目标改为有有限维忠实纤维函子的张量范畴也不行。

**证明。** 只看零作用的纯对象。令 $A=\mathbf1(-1)$，$B=h^{\otimes2}$。来自光滑剖面的输出对 $A\to B$ 含一个无限维线性空间，因[谱块分离](spectral-motives.md)而被反向光滑输入对 $B\to A$ 的复合分离。标记模型可只取平凡群型，连续模型也含这批测试。任一非零这样的输出对 $f$ 都有 $g$ 使 $gf$ 为非零标量乘 $1_A$。$A$ 可逆，强张量函子必须把它送到非零对象。故函子在线性空间的这一部分单射，与有限维 Hom 矛盾。$\square$

这条限制同时说明，算术张量曲线第 IX 篇的[有限维混合连接](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L338-L349)和这里的整个循环模型不能直接等同。我们将在[带算术系数的混合动机](mixed-arithmetic.md)中保留这两个输入，通过外积和交换条件比较它们。

[模实现](mixed-modules.md) · [双方向扩张](mixed-two.md) · [第三辑导读](mixed.md)
