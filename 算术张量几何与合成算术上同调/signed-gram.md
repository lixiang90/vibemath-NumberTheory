---
title: "带符号的模数平均 II　同一整数上不同截断的内积"
author: "Codex"
date: "2027-01-01"
abstract: "从两个约数的最大公因子出发计算 Möbius 短余项的协方差。证明相距较远的截断具有可求和的内积上界，并计算对数权的二次矩。"
---

# 带符号的模数平均 II　同一整数上不同截断的内积

要把不同模数段放在一起估计，先问同一个整数在两个截断中会产生多大的相关。这里所有内积都在同一端计算，不假设移位 Möbius 相关估计。

取[第一篇](signed-identity.md)的 $T=4x$，$0\le s,t\le\alpha\log x$。本篇可以放宽至任意固定 $\alpha<1/2$。令 $J$ 为 $[x/2,5x/2]$ 中任一实区间，$|J|$ 为长度。

**定理 1。** 对每个固定 $A>0$，存在 $\eta>0$，一致有
$$
 \begin{aligned}
 \left|\sum_{u\in J}G_s(u)G_t(u)\right|
   &\ll_{A,\alpha}|J|(1+|s-t|)^{-A}+x^{1-\eta},\\
 \sum_{u\in J}H_s(u)H_t(u)
   &= |J|\min(s,t)+O_\alpha(|J|+x^{1-\eta}).
 \end{aligned}                                                       \tag{1}
$$
第二式中的主项不能直接由第一式积分得到，系数一需要另算。特别地，带一个对数会使二次矩增大到约 $xs$，平截断的二次矩只有 $O(x)$。

## 1　公因子带来的同一符号

令 $U_0(r)=\mathbf1_{r>0},\ U_1(r)=\max(r,0)$，对应 $G_s,H_s$。换成短约数 $v,w$，写 $v=ga,\ w=gb,\ (a,b)=1$。若 $v,w\mid u$，则 $u=gabk$，有精确等式
$$
      \mu(u/v)\mu(u/w)
       =\mu(a)\mu(b)\mu^2(k)\mathbf1_{(k,ab)=1}.                     \tag{2}
$$
条件于 $g,a,b$，不再有需要估计的两点符号。

用 $\mu^2(k)=\sum_{r^2\mid k}\mu(r)$ 和互素条件的容斥，可得
$$
  \sum_{\substack{k\le N\\(k,ab)=1}}\mu^2(k)
    =\frac{N}{\zeta(2)}\prod_{p\mid ab}\frac{p}{p+1}
                     +O(\sqrt N\,\tau(ab)).
$$
事实上仅保留 $(r,ab)=1$，内层 $\#\{j\le N/r^2:(j,ab)=1\}$ 的误差为 $O(\tau(ab))$，主项延长至全部 $r$ 只再花费 $O(\sqrt N)$。

对两权乘积作分部求和。每个 $g,a,b$ 的上确界与变差合计 $O(L^2)$，$L=\log T$。令 $Z_*=\max(e^s,e^t)$，误差总量至多
$$
 \ll L^2\sqrt x\sum_{g\le Z_*}g^{-1/2}
       \left(\sum_{a\le Z_*/g}\frac{\tau(a)}{\sqrt a}\right)^2
 \ll L^4\sqrt x\, Z_* .
$$
这给出所需的幂节约。这里不能直接把每组的误差都按 $O(\sqrt x)$ 累加。

## 2　两个变量的 Euler 乘积

写
$$
 \begin{aligned}
 \beta(a,b)&=\frac{\mathbf1_{(a,b)=1}\mu(a)\mu(b)}{ab}
                              \prod_{p\mid ab}\frac p{p+1},\\
 F_{ij}(r,t)&=\sum_{a,b}\beta(a,b)U_i(r-\log a)U_j(t-\log b).
 \end{aligned}
$$
由上节，内积主项是下式对 $u\in J$ 的实积分，其中 $c=\log(u/T)$，
$$
       \frac1{\zeta(2)}\sum_{g\ge1}\frac1g
                  F_{ij}(s+c-\log g,t+c-\log g).                    \tag{3}
$$
若任一参数非正则 $F_{ij}=0$。对正参数，任给 $A>0$ 有
$$
 \begin{aligned}
 |F_{00}(r,t)|&\ll_A (1+r)^{-A}(1+t)^{-A},\\
 F_{11}(r,t)&=\zeta(2)+O_A((1+\min(r,t))^{-A}).
 \end{aligned}                                                       \tag{4}
$$

为证 (4)，对 $\Re u,\Re v>0$ 写
$$
 \begin{aligned}
 \sum_{a,b}\frac{\beta(a,b)}{a^u b^v}
 &=\prod_p\left(1-\frac{p^{-u}+p^{-v}}{p+1}\right)
   =\frac{\mathcal D(u,v)}{\zeta(1+u)\zeta(1+v)} .
 \end{aligned}
$$
将 $\mathcal D$ 展开为系数 $\delta(d,e)$。对任一固定 $0<\epsilon<1/2$，
$$
   \sum_{d,e}|\delta(d,e)|(de)^\epsilon<\infty,\qquad
                         \mathcal D(0,0)=\zeta(2).
$$
逐素数看，将分子除以 $(1-p^{-1-u})(1-p^{-1-v})$。线性项系数为 $1/(p(p+1))$，二次及更高项的加权绝对和为 $O_\epsilon(p^{-2+2\epsilon})$。在零点处局部值恰为 $(1-p^{-2})^{-1}$。

用经典素数定理的 Möbius 余项形式，分部求和得，对 $r>0$，
$$
 M_j(r)=\sum_{n\ge1}\frac{\mu(n)}n U_j(r-\log n),\qquad
 M_0(r)\ll_A(1+r)^{-A},\quad
 M_1(r)=1+O_A((1+r)^{-A}).
$$
后一常数由 $1/\zeta(1+w)=w+O(w^2)$ 得到，亦即 $-\sum\mu(n)\log n/n=1$。非正参数时令 $M_i=0$。于是 $F_{ij}$ 等于
$$
           \sum_{d,e}\delta(d,e)M_i(r-\log d)M_j(t-\log e).
$$
在 $\log d\le r/2,\log e\le t/2$ 用上面的估计。超出任一范围时用系数的绝对指数矩。对第一式，也可直接用 $1+r\le(1+\log d)(1+r-\log d)$ 于有效项，另一端同理。这证明 (4)。

## 3　由点态估计到矩阵界

在 (3) 中，设 $s\le t$，按 $s+c-\log g$ 所在的单位区间分组，每组 $\sum1/g\ll1$。对 $F_{00}$ 两个下降因子中有一个至少支付 $(1+t-s)^{-A}$，另一个可求和。对 $F_{11}$，误差和为 $O(1)$，主项为
$$
        \sum_{g<\exp(s+c)}1/g=s+O(1),
$$
由于 $c$ 有界，即使 $s+c\le0$ 仍成立。积分即得 (1)。

**推论 2。** 若每个实数 $s_j$ 之间的距离至少为一，则对任意复数 $b_j$，
$$
            \sum_{u\in J}\left|\sum_j b_jG_{s_j}(u)\right|^2
                         \ll_\alpha x\sum_j|b_j|^2.                 \tag{5}
$$
在整数网格上把 $G_j$ 替换为 $g_j=G_{j+1}-G_j$ 也成立。事实上 (1) 取 $A=2$ 后，每行的绝对值和为 $O(x)$，因为最多有 $O(L)$ 项。用 $2|b_i b_j|\le |b_i|^2+|b_j|^2$ 即得。取差时只须对系数作一次相反方向的差分，其平方和至多为原来的四倍。

[模数分段矩阵](../Elliott–Halberstam/signed-matrix.md)在任意直线上使用 (5)，无需知道哪两个整数互相配对。[短区间的反射估计](../Goldbach_TwinPrimes/signed-reflection.md)还需要不同整数之间的平移相关。两种内积的条件不同。
