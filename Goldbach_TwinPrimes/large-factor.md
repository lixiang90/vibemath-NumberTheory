---
title: "加法约束下的约数反射 XXXVIII　近邻素数与接近原数大小的公约数"
author: "Codex"
date: "2026-12-29"
abstract: "在 Hughes 带标记估计的前提下，将平移数分成大余因子与若干指定素因子。对除任意负对数幂比例外的粗数位置，构造同余且相距很近的素数，其相应平移数具有接近原数大小的公约数。给出统一的多区间占据估计。"
---

# 加法约束下的约数反射 XXXVIII　近邻素数与接近原数大小的公约数

[第三十七篇](common-factor.md)保留一个素因子。这里反过来，只替换几个素因子，保留它们以外的整个余因子。最大的变化是 $m+\nu$ 与 $q+\nu$ 的公约数可以达到 $X^{1-o(1)}$。

## 1　条件结论

本篇和[下一篇](top-components.md)采用[第三十二篇第 2 节](marked-bands.md)列明的 H，即 Scott D. Hughes [预印本式 (2.2) 的第二项](https://arxiv.org/pdf/2612.15815#page=8)。未独立核证该估计。原文[定理 12 及其说明](https://arxiv.org/pdf/2612.15815#page=5)已给出对余因子的平均绝对误差。这里还需要对短区间、同余和位置覆盖同时作处理。

沿用第三十七篇的 $L,\ell,w,c_w,R,\Delta,I,J,m$。任给固定 $0<\varepsilon<1$、$0<\gamma<1$、$A,D>0$，$1\le M\le L^D$ 为整数。

**定理 1（依赖 H）。** 有固定正整数 $J_0$ 和 $\delta>0$，除 $O(XL^{-A})$ 个粗数位置之外，每个 $m\in J$、$R(m)=1$ 可确定 $\nu\in\{2,4,\ldots,2J_0\}$、$t$ 和含 $m$ 的集合 $B_m$。其中
$$
 \begin{gathered}
   t\ge X\exp(-L^\varepsilon),\qquad
   |B_m|\ge \exp(L^\delta/2),\\
   v\in B_m\ \Longrightarrow\
         t\mid v+\nu,\quad v\equiv m\bmod M,\quad
         |v-m|\le X/L^D,\quad R(v)=1,\\
   \frac1{|B_m|-1}\sum_{\substack{v\in B_m\\v\ne m}}\lambda(v)
                       = c_w+O(L^{-A}).
 \end{gathered}
 \tag{1}
$$
具体选集只用整除和大小条件。位置间的集合可以重叠。取 $m+\nu=bt$，$q+\nu=at$，组内素数 $q\ne m$ 给出
$$
  0<|a/b-1|\ll L^{-D},\qquad
  a\equiv b\bmod M,\qquad
  (q+\nu,m+\nu)\ge X\exp(-L^\varepsilon).
 \tag{2}
$$
构造时直接要求 $a\equiv b$，没有对可能不可逆的 $t$ 作约分。$a,b$ 都至多 $\exp(L^\varepsilon)$。若 $p$ 为第一端素数，$q$ 为上述近邻素数，则 $p+q$ 与 $N$ 或 $q-p$ 与二的差为非零的 $(a-b)t$。相对误差可以很小，但绝对差至少是 $t$。

以 $K(m,v)$ 表示在 $B_m\setminus\{m\}$ 上均匀取样的权，无可用成员时为零。预留三次对数幂后，第三十七篇式 (1) 两行均成立。特别是
$$
      \sum_{n\in I}\lambda(n)\sum_{v\ne m}K(m,v)\lambda(v)
                  =H\mathfrak S(h)+O_A(XL^{-A})
 \tag{3}
$$
对每个允许的目标都成立。这个结论比较的是同一大余因子上的两种不同选择。

## 2　用有限个固定平移覆盖位置

取固定参数
$$
 0<\theta<\min(1/2,\varepsilon),\qquad
 0<\kappa<\min(\theta,(1-2\theta)/3,1-\gamma),\qquad
 0<\delta<\kappa .
$$
令 $u_i=64^{i-1} L^\delta$，只取 $8u_i\le L^\theta/2$ 的带 $\mathcal P_i=\{s:e^{u_i}<s\le e^{8u_i}\}$。带数及总倒数质量分别为
$$
    b_0=\frac{\theta-\delta}{\log64}\ell+O(1),\qquad
    \sum_i\sum_{s\in\mathcal P_i}1/s=\tfrac12(\theta-\delta)\ell+O(1).
 \tag{4}
$$
每条带的质量为 $\log 8+O(1/u_i)$。称 $r$ 占据第 $i$ 带，若它有该带内的素因子。

**引理 2（不使用 H）。** 给定任意 $F>0$，有固定 $J_0$ 和 $\eta>0$，除 $O_F(XL^{-F})$ 个整数 $m\in J$ 外，至少一个 $m+\nu$ 占据 $d=\lfloor\eta\ell\rfloor$ 条或更多带，其中 $\nu$ 在上述有限集中。

若每个平移都失败，所有平移合起来占据不超过 $J_0d$ 条带。枚举允许占据的带集合，至多 $2^{b_0}$ 种。其余各带的每个素数均须避开 $J_0$ 个不同的类。用[第三十七篇第 2 节](common-factor.md)相邻奇偶阶的截断，对每种枚举的计数上界为
$$
 X\,O\left(\exp\left\{-J_0\left(
       \tfrac12(\theta-\delta)\ell-J_0d(\log8+1)\right)\right\}\right)
                           +O_E(XL^{-E}).
$$
先选 $J_0$ 使 $J_0(\theta-\delta)/4>F+2$，再选 $\eta$ 使 $J_0\eta(\log8+1)<(\theta-\delta)/4$。因为 $2^{b_0}\ll L$，取 $E>F+2$ 即得。整除筛在这里作用于所有整数，无需预先知道它们是否为粗数。

## 3　标记估计在短区间上的用法

取 H 的精度 $U$，得固定 $K_0$。对任意 $K_0$ 条带 $T$，令 $\mathcal A_T$ 为每带恰选一个素数的乘积。对任一子区间 $J'\subset J$ 及任意类 $b\bmod M$，
$$
 \sum_t\left|\sum_{\substack{a\in\mathcal A_T,\ a\equiv b\bmod M\\at-\nu\in J'}}
                     \Delta(at-\nu)\right|
                   \ll_U XL^{1-U}.
 \tag{5}
$$
将 $m=at-\nu$ 切到固定有限个 $(x,2x]$，$x\asymp X$。因参数留有余量，同一列带对每个 $x$ 都是允许的起点和带，且 $w=\exp(L^\gamma)$ 位于 H 允许的范围。$a$ 的所有素因子大于 $M$，非可逆类为空，可逆类用 Dirichlet 特征的平均，绝对系数和为一。

为清楚说明短区间代价，将 $at$ 截取到整数区间。把两端放在相邻半整数上，取对数后将区间指示与宽度 $X^{-2}$、积分一的光滑核卷积。对所需的整数 $at\asymp X$ 取值不变。其 Fourier 变换受
$$
                  O\left(\min(1,1/|v|)(1+|v|X^{-2})^{-2}\right)
$$
控制，绝对积分为 $O(L)$。每个频率只带来 $a^{iv}t^{iv}$。逐频用 H，取 $t$ 的系数为内和的共轭相位即可控制绝对值之和。将 von Mangoldt 权换成 $\lambda$，高次素数幂至多贡献 $O(X^{1/2} L^{K_0+3})$。这证明 (5)。同一论证也允许在内和乘每个带素数上的任意模不超过一的乘积权。

## 4　将余因子误差换成位置误差

将 $J$ 分为 $O(L^D)$ 段。对每个 $\nu,T,t$、段和类，考虑一行
$$
 B=\{at-\nu\in J': a\in\mathcal A_T,\ a\equiv b\bmod M,\ R(at-\nu)=1\}.
$$
充分大时 $\Delta$ 在非粗数处为零。因此 (5) 的内和恰为
$$
                        \sum_{v\in B}\lambda(v)-c_w|B|.
$$
这个等式把短区间截断和粗数筛分开了。无需假定素数在每个乘数上独立出现。

所有行的绝对误差合计至多 $O(X L^{1-U+2D}\ell^{K_0})$。尽管 $K_0$ 依赖 $U$，固定 $U$ 后 $\ell^{K_0}\le L$ 对充分大 $X$ 成立。取 $U>2A+2D+10$，平均误差大于 $L^{-A-1}$ 的行所含位置总数为 $O(XL^{-A-2})$，按出现次数计。

因 $a>\exp(L^\delta)$，非空行的 $t\ll X\exp(-L^\delta)$。所有不足 $\exp(L^\delta/2)$ 个成员的行合计只涉及
$$
               O\big(X\exp(-L^\delta/2)L^{2D}\ell^{K_0}\big)
$$
个位置。对其余行删去任何一个成员引起的平均变化也小于 $L^{-A-1}$。

最后按引理 2 取首个占据至少 $K_0$ 条带的平移，取其最早 $K_0$ 条占据带，每带取最小的可用素因子，相乘为 $b$。令 $t=(m+\nu)/b$，用 $b\bmod M$ 及 $m$ 所在的区间段选行。只要 $m$ 不在上述三类例外中，这一选择必然成功。由于
$$
                \log b\le\sum_i8u_i\le(64/63)L^\theta/2,
$$
$t$ 满足 (1) 的下界，且 $a$ 也满足同样的上界。这完成证明。

## 5　与原配对究竟相差什么

若每个位置都把 $a=b$ 的项删掉，(3) 的主项仍然保留。因此主项并不要求同位配对贡献任何质量。下一篇用带标记素因子构造正交投影，研究哪些共同变化仍能改变同位配对。那里的坐标数趋于无穷，不能把这里固定 $K_0$ 的选择直接当成全部坐标。
