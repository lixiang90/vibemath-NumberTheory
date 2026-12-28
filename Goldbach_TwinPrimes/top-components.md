---
title: "加法约束下的约数反射 XXXIX　原配对误差集中在哪些素因子交互项"
author: "Codex"
date: "2026-12-29"
abstract: "在 Hughes 带标记估计的前提下，将平移数拆成数目随尺度增长的素因子坐标和一个余因子。证明原配对与局部主项的差只需保留最高的固定几阶正交分量。另给出按块中心化的单个交互项公式及混合差分表示。"
---

# 加法约束下的约数反射 XXXIX　原配对误差集中在哪些素因子交互项

把 $m+\nu$ 的许多不同素因子当成独立坐标。若对几个坐标平均，能否读出原来第一端和第二端的关联？本篇给出的结论有两个方向。只要完全平均掉固定个数的坐标，第二端的中心化权就几乎消失。可是一旦把同一个位置的两端相乘，所有坐标同时变化的部分仍然留下。

以下计数沿用[第三十七篇](common-factor.md)，$m=h+\sigma n$，$h$ 为非零偶数，$H=|I|\asymp X$。写
$$
 T_{\rm pair}=\sum_{n\in I}\lambda(n)\lambda(m),\qquad
 S=H\mathfrak S(h),\qquad \Delta=\lambda-\Lambda_w.
$$
固定 $w=\exp(L^\gamma)$，$0<\gamma<1$。第三十七篇式 (5) 已给出
$$
      T_{\rm pair}-S=\sum_{n\in I}\Delta(n)\Delta(m)+O_A(XL^{-A}).
 \tag{1}
$$
本篇用 [Hughes 预印本式 (2.2) 第二个估计](https://arxiv.org/pdf/2612.15815#page=8)，简称 H，参数与[第三十八篇](large-factor.md)相同。下述解析结论均以 H 成立为条件。正交分解本身是有限恒等式。

## 1　结论

任给固定 $A>0$，有固定 $\eta>0$ 和正整数 $k_0$。令
$$
               d=\lfloor\eta\log\log X\rfloor .
$$
第 2 节将原直线上的两个函数写成一族 $f,g$，每个函数有 $d$ 个素因子坐标和一个余因子参数。对任意坐标子集 $U$，用 $P_U$ 表示恰在这些坐标上中心化、在其余坐标上平均的正交投影。记 $\langle\ ,\ \rangle$ 为第 2 节定义的未归一化内积，求和时包括所有平移和选带。

**定理 1（依赖 H）。** 对所有允许的 $h,I,\sigma$ 一致有
$$
 \boxed{\displaystyle
 T_{\rm pair}-S=
       \sum_{j=d-k_0+1}^{d}\ \sum_{|U|=j}
                    \langle P_U f,P_U g\rangle+O_A(XL^{-A}).}
 \tag{2}
$$
把带按大小排序后统一编号为 $1,\ldots,d$。$d$ 趋于无穷，只有最高的 $k_0$ 阶需要保留。$k_0$ 不随 $X$ 变化，可能很大。此处没有关于这些阶上各内积正负的假设。

还可将坐标分成互不相交的块 $B_1,\ldots,B_b$，每块至少 $k_0$ 个，可取 $b=\lfloor d/k_0\rfloor$，将零头并入最后一块。$E_B$ 表示一次平均掉整块。设
$$
         P=\prod_{i=1}^b(1-E_{B_i}).
$$
则有另一个公式
$$
               T_{\rm pair}-S=\langle P f,P g\rangle+O_A(XL^{-A}).
 \tag{3}
$$
$P$ 只要求每块至少有一个坐标参与，不等同于 (2) 的投影。任意采用上述大小的分块都可以。

## 2　拆开坐标，同时保留原来的整数权

用[第三十八篇引理 2](large-factor.md)的带 $\mathcal P_i$、固定平移集 $\mathcal V$，将那里的例外指数取成 $A+6$。以 $\nu_*(m)$ 表示使 $m+\nu$ 至少占据 $d$ 条带的第一个平移。若不存在则不选。对于每个 $\nu\in\mathcal V$ 及每个由 $d$ 条带组成的指标集 $T$，写
$$
             r=t\prod_{i\in T}p_i,\qquad p_i\in\mathcal P_i,\qquad
             m=r-\nu,\qquad n=\sigma(m-h).
$$
余因子 $t$ 在 $1\le t\le (C+2)X$ 上取遍整数。$T^-$ 表示序号小于 $\max T$ 且不在 $T$ 中的所有带。令 $\omega_i(t)$ 为第 $i$ 带中整除 $t$ 的不同素数个数，取
$$
 \rho_T(t)=\prod_{i\in T}\frac1{1+\omega_i(t)}
                   \prod_{j\in T^-}\mathbf1_{\omega_j(t)=0}.
$$
这是 [Hughes 引理 14](https://arxiv.org/pdf/2612.15815#page=7)的去重权。给每个元组的质量为
$$
                \mu(\nu,T,t,(p_i))=\frac{X\rho_T(t)}{t}\prod_{i\in T}\frac1{p_i}.
 \tag{4}
$$
定义实函数
$$
 \begin{aligned}
 f&=\mathbf1_{m\in J}\mathbf1_{\nu=\nu_*(m)}\Delta(n),\\
 g&=\frac rX\,\mathbf1_{m\in J}\Delta(m).
 \end{aligned}
 \tag{5}
$$
支撑外取零，内积为对全体元组求 $\sum\mu f g$。**平移选择只放在第一端**，第二端不依赖首个平移的判断。$r/X$ 与 (4) 抵消，还原整数上的权重。

对一个确实入选的 $m$，非零项只能取最早的 $d$ 条占据带。若带中没有 $p^2\mid r$，每带的 $\omega_i(r)$ 种取法与分母正好相消。即使有平方因子，总权也至多一，因为 $1+\omega_i(t)\ge\omega_i(r)$。有这种平方的整数至多 $O(X\exp(-L^\delta))$，其中 $\delta$ 为起始带参数。无可用平移的例外至多 $O(XL^{-A-6})$。两端函数均为 $O(L)$，故
$$
                     T_{\rm pair}-S=\langle f,g\rangle+O_A(XL^{-A}).
 \tag{6}
$$
这一论证允许 $d$ 增长。若直接用所有标记分解的最大个数，会在这里浪费过大的因子。

## 3　关键估计允许固定其余全部坐标

在给定 $\nu,T,t$ 后，(4) 在各坐标上是直积。$E_i$ 将第 $i$ 坐标按概率 $(1/p_i)/\sum_{s\in\mathcal P_i}(1/s)$ 平均掉，$E_V=\prod_{i\in V}E_i$。这些算子交换、自伴、幂等，在 $L^1(\mu)$ 上为压缩。对任意 $|V|=k_0$，证明
$$
                     \|E_V g\|_{L^1(\mu)}\ll_A X L^{-A-10}.
 \tag{7}
$$
这里对所有 $\nu,T$ 的质量都已相加。取 H 的精度 $A+20$，令 $k_0$ 为相应标记数，充分大时 $d\ge k_0$。

固定 $\nu,T$，按对偶性，用模长不超过一的任意函数 $F(t,(p_i)_{i\notin V})$ 测试 $g$。$V$ 及其补集在本段指 $T$ 中相应的带。令
$$
                  a=\prod_{i\in V}p_i,\qquad
                  u=t\prod_{i\in T\setminus V}p_i.
$$
抵消 $r/X$ 后测试和正好为
$$
 \sum_u \Gamma(u)
         \sum_{\substack{a\in\mathcal A_V\\au-\nu\in J}}
                          \Delta(au-\nu),\qquad
 \Gamma(u)=
   \sum_{t\prod_{i\notin V}p_i=u}\rho_T(t)F(t,(p_i)_{i\notin V}).
 \tag{8}
$$
尽管外面还固定了 $d-k_0$ 个素因子，仍有 $|\Gamma(u)|\le1$。若有可用分解，则每个未平均的带至多有 $\omega_i(u)$ 种取法，每种的 $1+\omega_i(t)\ge\omega_i(u)$。乘起来直接抵消，其余权重至多一。因而可以使用第三十八篇式 (5)，在该式取 $M=1$。选带数至多 $2^{b_0}\ll L$，平移数固定，(7) 成立。

这里所用的是对每个余因子取绝对值后再求和的估计。仅有全部位置上的一个总平均时，(8) 中的 $F$ 不能任意指定。

## 4　为何只剩最高几阶

在每个直积上令
$$
        P_U=\prod_{i\in U}(1-E_i)\prod_{i\notin U} E_i.
$$
展开 $\prod_i((1-E_i)+E_i)$ 得 $\sum_U P_U=1$。不同 $U$ 的乘积含同一坐标上的 $(1-E_i)E_i=0$，故两两正交。若 $d-|U|\ge k_0$，在补集中取 $k_0$ 个坐标用 (7)，再用 $\|1-E_i\|_{1\to1}\le2$，得
$$
   |\langle P_U f,P_U g\rangle|
       =|\langle f,P_U g\rangle|
       \le \|f\|_\infty\,2^{|U|}\,O_A(XL^{-A-10}).
$$
$\sum_U2^{|U|}=3^d\ll L$，这里可在引理 2 中缩小 $\eta$。低阶合计可吸收于 (6)，即得 (2)。对 (3)，展开 $1-P$，每项至少平均掉一个完整块，用同样的界及 $2^b\le2^d$ 即得。也可以只在一部分坐标上按块作此操作。

## 5　可直接复算的交互项

固定 $\nu,T,t$，从每块的概率分布各独立取两份 $z_i,z_i'$。对 $U\subseteq\{1,\ldots,b\}$，将 $U$ 中的块换成第二份，所得元组记为 $z^U$。定义
$$
            D f=\sum_U(-1)^{|U|}f(z^U).
$$
在该直积上的概率内积满足
$$
                    \langle P f,P g\rangle_{\rm prob}
                         =2^{-b}\mathbb E[D f\,D g].
 \tag{9}
$$
展开右侧，同一块两次取样来源相同时贡献恒等算子，来源不同时贡献负的整块平均。两种各出现两次，得到 $P$。再乘回 (4) 在该直积上的总质量并求和，便恢复 (3)。[第四十一篇](factor-trials.md)给出有理数检验。

若能独立证明这个加权差分内积大于 $-(1-\epsilon)S$，其中 $\epsilon>0$ 固定，则得到原配对的正比例下界。Cauchy 不等式只能给出 $-\|Pf\|_2\|Pg\|_2$，没有理由自动满足该要求。[下一篇](matched-models.md)给出一张对所有位置共用的随机整数表，检验这一缺口能否仅靠加强单端测试消除。
