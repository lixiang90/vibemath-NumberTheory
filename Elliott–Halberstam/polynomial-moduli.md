---
title: "从素数分布到因子分拆 X　怎样分辨素数配对的对数次项"
author: "Codex"
date: "2026-12-29"
abstract: "对多项式加权的 Möbius 反演，定量区分零端的消失阶与一端的导数。先无条件分离小素数模型、短余因子和指定类误差。再在明确的带标记假设下给出稀疏模数判据，可将余项压低到首个模型次项以下。"
---

# 从素数分布到因子分拆 X　怎样分辨素数配对的对数次项

[加性系列 LVI](../Goldbach_TwinPrimes/endpoint-polynomials.md)计算的是模型。下面明确写出模型与真实素数相差什么，也说明为什么在加性问题里，只有 $o(X)$ 精度的分布信息有时还不够。

## 1　一般多项式的无条件分解

沿用[第三篇](end-remainder.md)的 $I,\lambda,\rho_w,A_w,m=h+\sigma n,H,S,L,\ell,\chi$。取 $U=L^\beta,\ 0<\beta<1,\ Q=CX e^{-U/2}$，$w=L^B$，$B$ 是充分大的固定常数。令
$$
 f(x)=\sum_{j=r}^d f_j x^j,\quad 1\le r\le d,\qquad
 \mathcal L_f(n)=\sum_{q\mid n}\mu(q)J_n f(\log(n/q)/J_n),\quad J_x=\log x.
$$
多项式固定。用加性系列 LVI 式 (2) 的 $c_j,\Sigma_w$ 写
$$
     P_f=\Sigma_w\int_I\sum_{j=1}^d\frac{c_j f^{(j)}(1)}{J_x^{j-1}}\,dx.
$$
令 $v=\log(x/q)$。以下 $G_q(x)$ 在 $v<0$ 处取零。在 $v\ge0$ 定义
$$
 \begin{aligned}
 G_q(x)&=J_x f(v/J_x)(1-\chi(v/U)),\\
 R_{q,f}&=\sum_{\substack{n\in I\\q\mid n}}\lambda(m)G_q(n)
                    -\frac1{\varphi(q)}\int_I G_q(x)\,dx\qquad((q,h)=1),\\
 D_f(n)&=\sum_{e\mid n}\mu(n/e)J_n f(\log e/J_n)\chi(\log e/U).
 \end{aligned}
$$

**定理 1。** 任给固定 $A>0$，取 $B>A+10$，有
$$
 \begin{aligned}
 \sum_{n\in I}\lambda(m)\mathcal L_f(n)-P_f
   &=\sum_{\substack{q\le Q\\(q,h)=1}}\mu(q)R_{q,f}
               +\sum_{n\in I} A_w(m) D_f(n)+O_{A,f}(XL^{-A}),\\
 |R_{q,f}|&\ll_f L^{1-r}(1+\log(CX/q))^r E_q(h),\\
 \sum_{n\in I}|A_w(m) D_f(n)|&\ll_{f,B} S(1+\ell)(U/L)^{r-1}.
 \end{aligned}
 \tag{1}
$$
这里和下文常数可依赖固定尺度参数。第一行的模数和可删去 $q\le Q_0=\sqrt X/L^{B_1}$，代价 $O(XL^{-A})$，$B_1$ 取充分大。

**证明。** 在模型上用加性系列 LVI 定理 1。在 $A_w$ 上用 $1=(1-\chi)+\chi$。对长端，$G_q$ 在区间上最大值加总变差为
$O_f(L^{1-r}(1+\log(CX/q))^r)$。逐项对 $J_x^{1-j}v^j$ 求导即知，落在截断上的导数由 $v\asymp U$ 支付。用第三篇第 2 节的 (7) 和非互素模数处理，可在任意模数子集上将模型和换成积分，取 $B$ 如上。由分部求和得第二行和小模数结论。短端每一项都是[第二篇引理 2](marked-selberg.md) 中的 $D_{j,F}$ 乘 $f_j J_n^{1-j}$，$F(x)=x^j\chi(x)$。用该引理的两行和 $\rho_w\ll_B1+\ell$ 即得第三行。

## 2　固定差下只看稀少模数

取 $X<m\le2X,\ n=m+\nu$，$\nu$ 固定、非零且为偶数。用[第四篇](thin-moduli.md)的带和标记规则，取
$$
       0<\beta<\gamma<\theta<1/2,\qquad
       Q=3X e^{-L^\beta/2}.
$$
所需的假设比第四篇写明的部分多允许一个因子。为免混淆，单列为 **H′**。在该篇 (H) 中，对每个所选带 $\mathcal P_i$ 允许任意 $|\xi_i(p)|\le1$，在 $a=\prod_{i\in T}p_i$ 处将被加项再乘 $\prod_{i\in T}\xi_i(p_i)$。精度 $200$ 可按需换成任意充分大的固定 $A_0$，相应的 $K,B$ 可随 $A_0$ 变化。这是 Hughes 预印本 [Theorem 12 的第二项](https://arxiv.org/pdf/2612.15815#page=5) 所陈述的范围，各带互不相交，故每个素数可以独立指定系数。**本文将它按假设使用。**

仍取
$$
 \mathcal Q=\{Q_0<q\le Q:(q,\nu)=1,\ \mu^2(q)=1,\ q\in\mathcal B\},
$$
其中 $\mathcal B$ 指不能按第四篇规则选出 $K$ 个带的整数。该篇式 (2) 给出各块内的比例上界 $O((1+\ell)^{2K}L^{\gamma-\theta})$。

**定理 2（假定 H′）。** 对充分大的固定 $A_0,B,B_1$ 和相应的 $K$ 有
$$
 \boxed{\begin{aligned}
 \sum_{n\in I}\lambda(m)\mathcal L_f(n)-P_f
      &=\sum_{q\in\mathcal Q}\mu(q)R_{q,f}\\
      &\quad+O_f\left(X(1+\ell)^{2K+1}
                         L^{\gamma-\theta}(U/L)^{r-1}\right).
 \end{aligned}}
 \tag{2}
$$
若
$$
             (r-1)\beta+\gamma<\theta ,
 \tag{3}
$$
则余项为 $o(X/L^{r-1})$。只要 $r\beta<1/2$，就能在 $\beta<\gamma<\theta<1/2$ 内作这样的选择。此时证明
$$
        \sum_{q\in\mathcal Q}(1+\log(3X/q))^r E_q(-\nu)=o(X)
 \tag{4}
$$
就可以把模型公式以 $o(X/L^{r-1})$ 的精度搬到真实素数。对相应的带符号和直接取得精度也够。**式 (4) 尚未证明。**

## 3　为什么标记后仍能保留对数精度

取 $A=10d+30$。按第四篇分两次处理。先看短端的 $n\in\mathcal B$。避开除至多 $2K-2$ 个带以外的带内素数，套用第二篇式 (6)。第四篇第 4 节的 Mertens 乘积计算给
$$
 \sum_{n\in I\cap\mathcal B}|A_w(m)D_f(n)|
     \ll X(1+\ell)^{2K+1} L^{\gamma-\theta}(U/L)^{r-1}.
$$
这是短端估计中唯一需要保留的部分。

对可标记的 $n$，短端的 $e\le e^U$ 比任何被标记素数都小。写 $n=ab$，在去掉带内素数的平方后，每个单项除 $J_n^{1-j}$ 外的余因子权为
$$
    (-1)^K W_T(b)\sum_{e\mid b}
          \mu(b/e)(\log e)^j\chi(\log e/U).
 \tag{5}
$$
再对长端中可标记的 $q$，按 (1) 的证明先换回 $A_w$。用 $q=ad',\ d'\mid b,\ n=ab$，每个单项除 $J_n^{1-j}$ 外的权为
$$
   (-1)^K\sum_{d'\mid b}
      W_T(d')\mu(d')(\log(b/d'))^j
                    (1-\chi(\log(b/d')/U)).
 \tag{6}
$$
这里先对所有可标记模数求和，**没有**预先限制 $q>Q_0$。否则后一条件将重新依赖 $a$。上下两式的 $W_T$ 都用第四篇 (4)。

剩下的 $J_n^{1-j}$ 也能分离。令 $M_0=3A$，在 $n\in I$ 上对
$$
           J_n^{1-j}=L^{1-j}\big(1+\log(n/X)/L\big)^{1-j}
$$
取 $M_0$ 次 Taylor 多项式，误差 $O_{d,A}(L^{1-j-M_0-1})$。将多项式中的
$$
        \frac{\log(n/X)}L
              =\frac{\log(b/X)}L+\sum_{i\in T}\frac{\log p_i}L
$$
作多项展开。每项中的 $p_i$ 权为 $(\log p_i/L)^{a_i}$，均在 $[0,1]$，其余全是 $b$ 的函数。在 $ab\in I$ 的支撑上 $|\log(b/X)|/L\le2$，故可将超出此界的 $b$ 权置零。展开项数依赖固定 $K,A$，与 $X$ 无关。

给出误差余量的核对。含 $f_j L^{1-j}$ 的每个余因子权至多 $O_{f,K,A}(L\tau(b))$。对固定 $n$，可选的 $a$ 至多 $\tau(n)$ 个，且 $a$ 决定 $T$。因此 Taylor 余项总损失至多
$$
       \ll L^{2-M_0-1}\sum_{n\le3X}\tau(n)^2\ll XL^{4-M_0}.
$$
带内平方的删除与补回以及 $\Lambda(m)$ 改为 $\lambda(m)$ 用第四篇第 3 节的 Cauchy 估计，对任意固定精度都可略。删去 $\tau(b)>L^{2A}$ 的损失
$$
          \ll L^{2-2A}\sum_{n\le3X}\tau(n)^3\ll XL^{9-2A}.
$$
余下以 $O_{f,K,A}(L^{2A+1})$ 归一化后用 H′，例如取 $A_0=5A$，再求和 $O_K((1+\ell)^K)$ 组。两次可标记部分都是 $O(XL^{-A})$。只有现在才从不可标记模数中删去小模数。得 (2)。

## 4　两个检验

取 $r=1,\ f(x)=x$ 时，模型主项为 $H\Sigma_w$，补回大素数因子并去掉高次幂后恢复第四篇的固定差结论。

取 $r=2,\ f(x)=3x^2-2x^3$。由[加性系列 LI](../Goldbach_TwinPrimes/odd-transfer.md)，
$\mathcal L_f(n)=\Lambda(n)-W_0(n)$，其中 $W_0=2\Lambda^{*3}/\log^2$。取 $\beta=0.15,\gamma=0.20,\theta=0.45$，(3) 成立，(2) 的误差为 $O(X(1+\ell)^{2K+1}L^{-1.10})$。所以在 H′ 和 (4) 下，
$$
   T_1-\sum_{n\in I}\lambda(m)W_0(n)
       =6\Sigma_w c_w\int_I\frac{dx}{\log x}+o(X/L).
 \tag{7}
$$
这里 $c_w$ 是[加性系列 LV](../Goldbach_TwinPrimes/local-pole.md)的正系数，$h=-\nu$ 固定时第二项为 $O(X/L^2)$。普通 EH 只给每个固定 $X^{1-\varepsilon}$ 水平，不能直接推出 (4)。而且在这个例子中，(4) 连同 H′ 已足以对第一层用第四篇求主项，(7) 增加的信息是两层间的**次项差**。

对 $h=N,\ \sigma=-1,\ I=(N/3,2N/3],\ X=N$，定理 1 直接成立。若另有以 $\Lambda(N-ab)-\rho_w(N-ab)$ 为对象、常数一致于 $N$ 的 H′，定理 2 的证明也适用，界中 $X$ 可保守换成 $X\mathfrak S(N)$，相应精度按该尺度理解。固定平移的预印本没有自动给出这个输入。[第五篇](one-zero.md)可在给定的稀少模数集上，把 (4) 换成带标签零点的区间读数问题。该替换的误差任意小，读数本身的相消仍待证明。
