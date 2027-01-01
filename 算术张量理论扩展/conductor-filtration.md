---
title: "分地方闭环的精确值域与导子过滤"
author: "Codex"
date: "2027-01-01"
abstract: "在全部有限 Galois 层的逆极限上，确定 m 个连续迹类剖面卷积后各有限地方迹的联合值域。它是一个严格递减的带权序列空间列。给出同时实现全部系数的显式剖面，并比较代数卷积与迹范数极限。"
---

# 分地方闭环的精确值域与导子过滤

一个固定有限层上的紧支撑剖面只遇到有限多个素数。若连续剖面允许同时依赖无限多个有限商，时间仍然很短，在零时间却可以有无穷多个分歧项。它们能有多大？闭环有几条边会改变答案吗？

本文使用 $G=\operatorname{Gal}(\overline{\mathbb Q}/\mathbb Q)$，$Z=\mathbb R\times G$，也就是只取有限 Galois 标记的整个逆极限。剖面为 $P\in C_c(Z)$，要求调和平均 $A(P)$ 为迹类，记这些剖面的空间为 $\mathcal A_c$。可将它们从这个商拉到全标记塔。这里不加入具有正维紧连通分量的新群型。记 $L_p=\log p$，$\mu(P)=\int P,\ \nu(P)=\int e^t P$。记双零质量部分为 $\mathcal A_0$。

## 一、结果

对 $m\ge1$ 定义复序列空间
$$
 \Lambda_m=\left\{x=(x_p)_p:
           s_m(x)=\sum_p L_p^{1-1/m}|x_p|^{1/m}<\infty\right\}.
 \tag{1}
$$
$\Lambda_1=\ell^1$。对 $m>1$ 使用次可加的量 $s_m$，不将它当作范数。$x$ 只记录有限地方。无穷位用总迹减去有限位之和。

**定理 1。** [分地方迹](place-traces.md)在每个固定时间带上有唯一连续延拓
$$
             \mathcal T_f:\mathcal A_c\longrightarrow\ell^1,\qquad
                        P\longmapsto(\tau_p(P))_p
$$
其中使用迹范数。每个 $m\ge1$ 都有精确的集合等式
$$
 \boxed{\displaystyle
     \{\mathcal T_f(P_1*\cdots*P_m):P_i\in\mathcal A_c\}
                                  =\Lambda_m .}
 \tag{2}
$$
右侧的每个序列可用**一份**这样的乘积实现。可要求所有因子都在 $\mathcal A_0$，且时间支撑都在任意预给的零点邻域内。$m=1$ 可选有界线性右逆。对 $m\ge2$，有固定带上的估计
$$
   s_m\big(\mathcal T_f(P_1*\cdots*P_m)\big)
                     \ \le\ C_{T,m}\prod_i\|A(P_i)\|_1^{1/m}
                  \quad(\operatorname{supp}_t P_i\subset[-T,T]).
 \tag{3}
$$
各次包含 $\Lambda_{m+1}\subsetneq\Lambda_m$ 都严格，而这些空间在 $\ell^1$ 中均稠密。

## 二、地方读数与权

每个不可约酉表示 $\rho$ 都通过某个有限商，写 $d=d_\rho$，$a_p(\rho)$ 为其 Artin 导子指数。置
$$
       c_{p,\rho}=\frac{a_p(\rho)L_p}{d},\qquad
       C_\rho=\sum_p c_{p,\rho}=\frac{\log q_\rho}{d}.
 \tag{4}
$$
这里 $q_\rho$ 是全局导子。这个 $C_\rho$ 恰是[显式公式的零时间常数](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L17870-L17894)。写
$$
  M_\rho(t)=\int e^{(1/2+it)x}P(x,g)\rho(g)^{-1}\,dx\,dg,\qquad
  D_\rho(P)=d_\rho(1+C_\rho)\int\|M_\rho(t)\|_1\,\frac{dt}{2\pi}.
$$
由[统一采样定理](trace-localization.md)及其权的非负分解，
$$
            \sum_\rho D_\rho(P)\ll_T\|A(P)\|_1,\qquad
     \sup_t\|M_\rho(t)\|_1\ll_T\int\|M_\rho(t)\|_1\,dt .
 \tag{5}
$$
第二式由时间带上的光滑再生核立刻得到。在此逆极限上也可以直接用 $1+C_\rho+\log(2+|t|)$ 作等价权。确实无穷处为正负两个宇称的加权平均，$v_\rho(y)$ 在 $e^{-y}$ 和一之间，故与标量情形的积分差有统一界。

有限层上，零时间对 $\tau_p(P)$ 的贡献为
$$
        z_p(P)=-\sum_\rho d_\rho c_{p,\rho}
                     \int\operatorname{Tr} M_\rho(t)\,\frac{dt}{2\pi}.
 \tag{6}
$$
为核对符号，对每个 $I^u$ 的 Haar 概率作共轭平均。它在 $\rho$ 上给出 $\dim V_\rho^{I^u}/d$ 倍恒等。减去单位值给负的余维除以 $d$，再对 $u\in(-1,\infty)$ 积分并乘 $L_p$，就是 $-c_{p,\rho}$。这里用[有限层位移公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L24826-L24838)、[点接触的识别](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26238-L26249)与[导子的上编号表达](local-recovery.md)。特别地，
$$
            c_{p,\rho}>0\quad\Longrightarrow\quad
                      d_\rho c_{p,\rho}\ge L_p .
 \tag{7}
$$
只用 $-1<u<0$ 上惯性不变空间至少少一维就够了。

由 (5)，(6) 对全部剖面绝对收敛，且 $\sum_p|z_p(P)|\le\sum_\rho D_\rho(P)$。非零时间部分只涉及 $0<|j|L_p\le T$，由一致范数控制。它可以在逆极限群上的惯性陪集概率上直接作积分。因此 $\mathcal T_f$ 连续。光滑有限层剖面通过紧群有限商平均和时间平滑可在稍宽的固定带内逼近，故延拓唯一。若要求每一步不扩大给定的 $[-T,T]$，可先把中心化时间函数微缩到内部。连续带权 Fourier 范数中 $t\mapsto r t$ 在 $r$ 接近一时一致有界且强连续，由上述等价权及有限型紧频率函数的稠密性可知。再作平滑即可。$T=0$ 时只有零剖面。

## 三、卷积为何加强可和性

非零时间部分对 (3) 只给一个固定有限集上的估计。用 $\|P_i\|_\infty\ll_T\|A(P_i)\|_1$ 和支撑体积即得。因此计算零时间。固定 $\rho$，令 $D_{\rho,i}=D_\rho(P_i)$。有序卷积在 Fourier 端成为逆序矩阵乘积。对其中一个矩阵积分，其他矩阵取上确界，用 (5) 得
$$
 \left|z_p(P_1*\cdots*P_m)\right|
 \ \le\ C_{T,m}\sum_\rho
       \frac{d_\rho c_{p,\rho}}{d_\rho^m(1+C_\rho)^m}
                                  \prod_i D_{\rho,i}.
 \tag{8}
$$
取 $1/m$ 次幂后以各项的相同幂之和作界。由 (7)，
$$
 \sum_p\frac{L_p^{1-1/m}(d_\rho c_{p,\rho})^{1/m}}
                     {d_\rho(1+C_\rho)}
      \ \le\ \frac{\sum_p c_{p,\rho}}{1+C_\rho}\le1.
$$
再对 $\rho$ 用 Hölder 不等式，
$$
             \sum_\rho\prod_i D_{\rho,i}^{1/m}
                   \le\prod_i\left(\sum_\rho D_{\rho,i}\right)^{1/m}.
$$
这就证明了 (3) 及 (2) 的一个方向。

## 四、一个同时实现全部素数的构造

对每个奇素数 $p$ 取一个模 $p$ 的非平凡特征，对 $2$ 取模 $4$ 的非平凡特征，分别记相应的圆分 Galois 特征为 $\chi_p$。它们互异且非平凡，导子 $q_p$ 分别为 $p,4$。这也直接来自[本原特征的定义](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf#page=3)。记 $b_p=\log q_p$，于是 $L_p\le b_p\le 2L_p$。

在给定零点邻域中取更小的对称时间区间，使其 $m$ 重和在 $(-\log 2,\log 2)$ 内。取支撑其中的非负光滑函数 $f$，在零附近严格正，令 $\kappa=f^{*m}(0)>0$。对 $x\in\Lambda_m$，选择复数 $u_{i,p}$ 使
$$
       \prod_i u_{i,p}=-\frac{x_p}{\kappa b_p},
       \qquad |u_{i,p}|=\left|\frac{x_p}{\kappa b_p}\right|^{1/m}.
$$
零项全取零。令
$$
         P_i(t,g)=e^{-t/2}f(t)\sum_p u_{i,p}\chi_p(g).
 \tag{9}
$$
对每个 $i$ 都有
$$
             \sum_p(1+b_p)|u_{i,p}|\ll_{f,m} s_m(x).
$$
因此级数一致收敛，给连续函数。由第二节的等价权和 $\widehat f$ 的快速衰减，每项的迹范数也可求和。各 $\chi_p$ 的 Haar 平均为零，故两项质量均为零。

紧群上不同特征卷积为零，同一特征与自身卷积仍为该特征。于是 (9) 的卷积只在同一 $p$ 的系数之间相乘，中心化后的时间值在零为 $\kappa$。在 $p$ 处只有 $\chi_p$ 自己贡献导子，且无非零时间贡献。代入 (6)，所得正是 $x_p$。$m=1$ 时 $u_{1,p}=-x_p/(\kappa b_p)$，这给有界线性右逆。

最后写 $s_m(x)=\sum_p L_p(|x_p|/L_p)^{1/m}$，可见包含关系。为证严格性，递推选互异素数 $p_j$ 使 $L_{p_j}\ge2^{jm}$，只在这些位置令
$$
                  x_{p_j}=2^{-jm}L_{p_j}^{1-m}.
$$
则第 $m$ 个和为 $\sum_j2^{-j}$，第 $m+1$ 个和的每项至少为一。有限支撑序列属于所有这些空间，给出稠密性。$\square$

## 五、一个范数读法

在给定的对称时间带内，对实现 $x$ 的一份 $m$ 重卷积，考虑代价 $\prod_i\|A(P_i)\|_1$。只要带有正宽度，这个代价的下确界就与 $s_m(x)^m$ 双向可比，常数仅依赖带和 $m$。下界为 (3)，上界为 (9)。将 $x$ 写成有限多个这样读数的和也不会扩大 (2) 的值域，因为 $\Lambda_m$ 对有限加法封闭。

特别地，允许无穷多个群型以后，长度一的对角限制和长度二的配对闭环已经不同。这会改变[三位置生成与动机根理想](trace-motives.md)之间的关系。光滑有限层上每个有限支撑向量都可由任意固定长度的闭环给出，因此在那里无法观察到这个区别。

[迹类剖面的局部化](trace-localization.md) · [循环与动机导读](motives.md)
