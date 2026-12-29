---
title: "加法约束下的约数反射 XLIX　从有序零点间距到指定和差"
author: "Codex"
date: "2026-12-29"
abstract: "用普通 ζ 零点对的中点频率直接读取给定和与差的素数配对。把高度窗改以指定编号的零点居中，再取模平方，只需共同窗口中的有序间距。证明四个零点的相对位置足以恢复所有标签，并给出指定目标的估计门槛和与旧稿斜率公式的衔接。"
---

# 加法约束下的约数反射 XLIX　从有序零点间距到指定和差

[第四十八篇](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/slope-boxes.html)研究不同乘数上的配对。现在从更基础的问题入手。要在同一批 ζ 零点上看见 $p+q=N$ 和 $q-p=2$，应当保存什么信息？

先用两点中点的相位。若不想保留绝对高度，就同时取两对点，记录两个中点的相对位置。可以使每一对内部的距离缩到 $1/\log X$ 的量级。**两个中点之间的距离仍可能很大。**

## 1　用有序间距作输入

固定 $A>0$，所有整数标签在 $2\le n,m\le X$。取
$$
  \epsilon\in\{1,-1\},\quad t=(\log n+\epsilon\log m)/2,\quad
  u=(\log n-\epsilon\log m)/2,\qquad a=1/(16\log X).
$$
以 $\gamma_1\le\gamma_2\le\cdots$ 列出非平凡零点的**正**纵坐标，按重数计，不设 RH。取 [零点系列 II](../zeros-exact-distribution/ordinates-only.md) 逐整数推论的参数，精度用 $A+4$。具体地
$$
 P=X^{A+7},\quad T=e^P,\quad R=\log P,\quad V=T/R^2,\qquad
 j_0=\left\lfloor\frac T{2\pi}\log\frac T{2\pi e}+\frac78\right\rfloor .
$$
输入为从 $\lfloor j_0/2\rfloor$ 到 $\lceil3j_0/2\rceil$ 的相邻间距，保留首项编号和排列顺序。把第 $j_0$ 项置为零，由这些间距复原 $x_j=\gamma_j-\gamma_{j_0}$。只留下 $|x_j|\le T/R$ 的项。令 $g_j=\exp(-x_j^2/(2V^2))$。

取零点系列 II 的固定实偶光滑非负函数 $h_0$，积分一，支撑在 $1\le |d|\le2$，置 $H_a(d)=h_0(d/a)/a$。定义
$$
 \begin{aligned}
   D_{ij}(t)&=g_i g_j\,(H_a''+t^2H_a)(x_i-x_j),\\
   Z^\epsilon(n,m)&=\frac{2\pi^{3/2}\epsilon\sqrt{nm}}
          {V\log n\log m\,\widehat h_0(au)}
       \sum_{i,j}D_{ij}(t)e^{it(x_i+x_j)} .
 \end{aligned}
 \tag{1}
$$
求和有序，每对内部有 $a\le|x_i-x_j|\le2a$。记 $\mathcal P_0$ 为大于一且不是真幂的整数集。这个集合可用整数开根得到，仍包含大量合数。令
$$
         B^\epsilon(n,m)=
          \mathbf1_{(n,m)=1}\mathbf1_{n,m\in\mathcal P_0}
                        \frac{|Z^\epsilon(n,m)|^2}{\log n\log m}.
 \tag{2}
$$
指示为零时直接输出零。

**定理 1。** 对所有 $n\ne m$ 一致有
$$
          B^\epsilon(n,m)=\lambda(n)\lambda(m)+O_A(X^{-A-2}),
 \tag{3}
$$
其中 $\lambda(p)=\log p$，非素数处为零。展开 (2)，每项相位为
$$
         e^{i(2t)((x_i+x_j)/2-(x_k+x_l)/2)}.
 \tag{4}
$$
两对之间可以共享点。式 (4) 没有用绝对高度或零点的横坐标。这里也没有断言任取某种经过平均的四点相关极限就能给出同样的信息。

**证明。** 由 [Riemann–von Mangoldt 计数公式](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/zetacoursenotes1.pdf)，$\gamma_{j_0}=T+O(1)$。事实上主项在 $T$ 附近每单位长度增加约 $P/(2\pi)$，误差 $O(P)$，往两侧各移足够大的固定长度即可夹住。窗口内的全部编号也落在选定范围中。

把 (1) 的相位暂改为 $e^{it(\gamma_i+\gamma_j)}$。只需在零点系列 II 的推论中将 Gaussian 中心和截断中心从 $T$ 移至 $\gamma_{j_0}$。移动中，每个 Gaussian 的导数至多 $O(V^{-1}\exp(-(\gamma-T)^2/(4V^2)))$。每个高度的单位邻域有 $O(P)$ 个点，加权的首点个数为 $O(VP)$，而距离权上界为 $O((\log X)^3)$。因此计入 (1) 的归一化后，移动 Gaussian 的总代价
$$
                      \ll X(\log X)^3 P^2/V.
$$
截断两端各只有 $O(P)$ 个点改变成员资格，且 Gaussian 至多 $O(e^{-R^2/3})$，代价也可略。恢复相对相位，互素标签上得到
$$
       Z^\epsilon(n,m)=e^{-2it\gamma_{j_0}}
                     \big(\Lambda(n)\Lambda(m)+O_A(X^{-A-4})\big).
$$
取模平方消去未知相位。对非真幂 $n$ 有 $\Lambda(n)^2=\lambda(n)\log n$。不互素的不同整数不可能同时为素数，真幂也不是素数，故 (3) 在这些位置自动成立。证毕。

## 2　一个给定的和或差

下文把 $X$ 用作区间尺度。在长为 $H\asymp X$ 的区间 $I$ 上令 $m=h+\sigma n$，$\sigma=\pm1$，$h$ 是非零偶数，$n,m\in[cX,CX]$，$c,C>0$ 固定。式 (1) 的整数上界统一改用 $2CX$。令 $L=\log X$，
$$
   T_1=\sum_{n\in I}\lambda(n)\lambda(m),\qquad
   \mathcal B^\epsilon=\sum_{\substack{n\in I\\n\ne m}} B^\epsilon(n,m).
$$
由 (3)，
$$
       \mathcal B^\epsilon=T_1-
        \sum_{\substack{n\in I\\n=m}}\lambda(n)^2+O_A(X^{-A}).
 \tag{5}
$$
所删对角至多一项。取 $h=2,\sigma=1,I=(X,2X]$，若无穷多个趋于无穷的 $X$ 上有 $\mathcal B^\epsilon\ge1$，就有无穷多孪生素数。取 $X=h=N,\sigma=-1,I=(N/3,2N/3]$，同一不等式若对所有充分大的偶数成立，就得到该范围内每个偶数的非对角哥德巴赫表示。反过来，区间内有一对不同的素数就使该和至少为 $(1-o(1))L^2$。该判据的零点输入规模极大。

同一数值可以用两组分辨率差异很大的相位表示。

| 方程 | 频率 $\log(n/m)$ | 频率 $\log(nm)$ |
| --- | --- | --- |
| $m=n+2$ | 大小 $\asymp X^{-1}$，相邻差 $\asymp X^{-2}$ | 约 $2L$，相邻差 $\asymp X^{-1}$ |
| $m=N-n$ | 严格递增，相邻差 $\asymp X^{-1}$ | 交换两项不变，离中点最近的一步差 $\asymp X^{-2}$ |

表中取上面两个区间，差指相邻整数给出的频率差的绝对值。第一列由对数求导，第二列在中点附近用 $n(N-n)=N^2/4-(n-N/2)^2$。指定一个差和指定一个和，适合的频率方向恰好相反。仅有平均间距或不带相位的近邻计数，不能直接代入 (5)。

## 3　只看其他斜率会怎样

按[第四十二篇](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/slope-balance.html)定理 1 的全部条件取 $Y=\exp(L/\log L)$ 和非负约数权 $W$。写
$$
 \begin{aligned}
   I_b&=\{v>Y:bv\in I\},\qquad S=H\mathfrak S(h),\\
   \mathfrak S(k)&=\prod_{p\mid k}(1-1/p)^{-1}
                   \prod_{p\nmid k}(1-1/(p-1)^2),\\
   V_W&=\sum_{b\ge2} W(b)\mathbf1_{(b,h)=1}|I_b|\mathfrak S(bh),\\
   U_W^\epsilon&=\sum_{b\ge2} W(b)
        \sum_{\substack{v\in I_b\cap\mathbb Z\\v\ne h+\sigma bv}}
                   B^\epsilon(v,h+\sigma bv).
 \end{aligned}
$$
$V_W$ 可直接按局部因子计算。对每个固定 $A$，有
$$
              T_1-S=V_W-U_W^\epsilon+O_A(XL^{-A}).
 \tag{6}
$$
事实上 $W(b)\ll L^D\tau(b)^{D+1}=X^{o(1)}$，标签总数为 $O(XL)$。因此 (3) 的累积误差可略。若漏掉的对角 $v=h+\sigma bv$ 为素数，则 $v\mid h$，对每个这样的 $v$ 只有一个可能的 $b$，故损失至多 $X^{o(1)}$。代入第四十二篇式 (3) 即得。

所以对任一上述目标，若 $U_W^\epsilon\le V_W+(1-\delta)S$，其中 $\delta>0$ 固定，就足以给出 $T_1\gg S$。这个判据允许把所有 $b=1$ 的标签从零点检验中删去。**尚未证明该上界。** 下一步需要的是许多非单位斜率的有向偏差之和，逐个频率取绝对值会失去这种信息。

[EH 系列 I](../Elliott–Halberstam/anchor-pairs.md)改用一个整数和一个参照数，讨论逐模最坏类。[零点系列 VIII](../zeros-exact-distribution/matrix-window.md)给出同一批低高度零点上同时计算三种目标的有限检验，那里使用另一种线性公式，有额外的有限高度输入。下面的[第五十篇](fragmentation.md)和[第五十一篇](odd-transfer.md)研究能否直接估计各因子层。
