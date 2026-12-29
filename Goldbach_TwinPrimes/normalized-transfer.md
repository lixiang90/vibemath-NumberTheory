---
title: "加法约束下的约数反射 LXXIX　补入局部因子后共同常数的刚性"
author: "Codex"
date: "2026-12-29"
abstract: "对一个连续大段检验及真正大素因子的对数长度，证明修正后的共同常数只能趋于一。给出与固定商 Möbius 消去的等价条件，并分清还须另证的原始素数配对比较。"
---

# 加法约束下的约数反射 LXXIX　补入局部因子后共同常数的刚性

[第七十八篇](degree-variation.md)表明，直接要求各个对数次数的读数相同会导致矛盾。现在补入[第六十五篇](harmonic-filter.md)的 $C_h(s)$。允许读数除以这个因子后有一个未知的共同常数。下文证明，在奇异级数有界时，连这个自由度也会消失。关键在于把“每个指定素数至少出现一次”变成“每个指定素数恰好出现一次”。

## 1　两个能独立算出无符号均值的检验

用前篇的 $X,h,H,Y_X,V,U_{X,d},B_{X,d}$。以下可任选一种 $V$，并使用相应的 $P$。

**大因子的对数长度。** 取 $V(n)=M(n)\mathbf1_{M(n)>1/2}$，$M(n)=\log P^+(n)/\log n$。此时 $P=1/2$，只记录真正超过平方根的素因子。
**连续分拆检验。** 取连续函数 $f(t)=\min(t/2,(t-1/4)_+)$，令
$$
         V(n)=\sum_{p\mid n}\nu_p(n) f(\log p/\log n),
                  \qquad P=\frac12-\frac{\log 2}4 .
$$
这里 $\nu_p(n)$ 为指数。$F(x)=\sum_i f(x_i)$ 对一范数是 $1$-Lipschitz。也可在每个有序分解上使用 $F$，结果只差 $o(1)$。确实，重复素因子所占对数总长度的均值是 $o(1)$，用第六十二篇第 4 节对高次幂的估计即可，$\lfloor sL\rfloor$ 次的总权对固定 $s>0$ 有界。

令 $\kappa_h(d)=\mathbf1_{(d,h)=1}/\varphi(d)$。**无条件地**，对每个固定整数 $d\ge1$，
$$
             U_{X,d}=P\kappa_h(d)+o(1).
 \tag{1}
$$
若 $(d,h)>1$ 则为零。否则用[第六十二篇](large-share.md)的 $a=d,z=1$。在 $d\mid n$ 的素数权上，对数长度不超过一半的不同素因子按对数长度加权，其均值测度趋于 $[0,1/2]$ 上的 Lebesgue 测度。该篇式 (4) 第一式直接给第一种 $V$ 的结论。对第二种，从总长的一半扣除 $\sum\nu_p(n)(t_p/2-f(t_p))$，此处 $t_p=\log p/\log n$。被减函数在 $t\ge1/2$ 时为零，均值就是 $\int_0^{1/2}(t/2-f(t))\,dt/t$。因此余下
$P=\int_0^1 f(t)\,dt/t$ 如上。两种常数都与均匀切棒模型相符。

## 2　共同常数的唯一性

令 $\mathfrak S(h)\le S_0$，包括任意固定非零偶差。取任一在 $(0,\infty)$ 内有聚点的集合 $E\subset(0,\infty)$。将
$$
   C_h(s)=\frac1s\prod_{p\nmid h}
                  \left(1-\frac{p^{-s}}{p-1}\right)
$$
用于所有 $s>0$。给定任意有界实数列 $c_X$，允许它随目标变化。

**定理 1。** 下列两项等价。

**一、尺度比较。** 对各固定 $s\in E$ 有
$$
                    \frac{Y_X(s)}{P C_h(s)}=c_X+o(1).
 \tag{2}
$$
**二、商上的消去。** 有 $c_X=1+o(1)$，且对每个固定 $d\ge1$，
$$
        \boxed{\displaystyle
          \frac1H\sum_{\substack{v\ge1\\dv\in I}}
               \lambda(h+\sigma dv)V(dv)\mu(v)=o(1).}
 \tag{3}
$$

第二项还给出第一项在任意正紧区间的一致形式。在 (2) 中完全不要求 $c_X$ 有极限，公共性只指同一个 $X$ 上采用同一个数。

**证明。** 对正实紧区间 $C_h(s)$ 一致上下有界且远离零。展开 Euler 乘积，
$$
                s C_h(s)=\sum_{d\ge1}\mu(d)\kappa_h(d)d^{-s}.
$$
这些系数满足前篇引理 2 的绝对尾要求。由该引理及 (1)，(2) 等价于每个固定 $d$ 上
$$
            B_{X,d}=(1-c_X)P\mu(d)\kappa_h(d)+o(1).
 \tag{4}
$$
只需证明 $1-c_X\to0$。这里不能预设任何平移 Möbius 消去。

给定 $T\ge3$，置 $\mathcal P=\{p\le T:p\nmid h\}$，$D=\prod_{p\in\mathcal P}p$。先固定 $T$，尽管 $h$ 移动，可能的集合也只有有限个。考虑
$$
             B^*_{X,D}
             =\sum_{\substack{e\ge1\\p\mid e\Rightarrow p\in\mathcal P}}
                                    B_{X,De}.
$$
对固定 $T$，超过任意大固定截断的绝对尾可一致忽略。对 $De\le\sqrt X$ 用 Brun–Titchmarsh 及 $\sum_e 1/\varphi(De)<\infty$，这里 $e$ 仅由有限素数构成。对更大者用整数计数，代价 $\ll L\sum_{De>\sqrt X}1/(De)\ll_T L X^{-1/4}$，末步由同样的有限 Euler 乘积。故用 (4) 后只剩 $e=1$，因为 $e>1$ 时 $De$ 不平方自由。得到
$$
           B^*_{X,D}
                  =(1-c_X)P\,\mu(D)/\varphi(D)+o_T(1).
 \tag{5}
$$

反过来，若 $D\mid n$，写 $n=D\prod_{p\in\mathcal P} p^{a_p} b$，$(b,D)=1$。交换求和后，内和为
$$
       \sum_{e\mid n/D,\ P^+(e)\le T,\ (e,h)=1}\mu(n/(De))
              =\mu(b)\prod_{p\in\mathcal P}\sum_{j=0}^{a_p}\mu(p^j).
$$
仅当所有 $a_p=0$ 时才可能非零。故 $|B^*_{X,D}|$ 至多是所有 $p\in\mathcal P$ 均恰好一次整除 $n$ 的素数权，已除以 $H$。这里用 $0\le V\le1$。由固定模数素数定理及中国剩余定理，此上界为
$$
     \prod_{p\in\mathcal P}\left(\frac1{\varphi(p)}
                         -\frac1{\varphi(p^2)}\right)+o_T(1)
                             =\frac1D+o_T(1).
$$
与 (5) 合并，
$$
     P|1-c_X|\le\frac{\varphi(D)}D+o_T(1)
                 \ll \frac{\mathfrak S(h)}{\log T}+o_T(1).
 \tag{6}
$$
最后一步用 Mertens 乘积，并用 $p/(p-1)\le(p-1)/(p-2)$ 处理整除 $h$ 的奇素数。先令 $X\to\infty$，再令 $T\to\infty$，得到公共常数只能趋向一。代回 (4) 得 (3)，逆向也由 (4) 即得。证毕。

## 3　对原来转移目标的含义

若专取 $c_X=T_1/(H\mathfrak S(h))$，它由上界筛有界。于是对任一上述检验，(2) 精确等价于两个条件同时成立，
$$
           T_1=(1+o(1))H\mathfrak S(h)
                 \qquad\text{以及每个固定商上的 (3)。}
$$
所以一旦在一段对数次数上都证明这个带原始计数的修正比较，就已经包含了完整的一阶渐近式。仅证明修正读数彼此接近，只能给出公共值为一及 (3)，并没有把它和 $T_1$ 联系起来。

这个区别也可用[第七十一篇](parity-profile.md)的模型理解。改动只在没有小素因子的稀疏集合上进行，固定的正 $s$ 所见变化趋于零，而原始常数可改变。本篇的唯一性使用了全部固定除数，不能由有限次测量直接替代。对于 $\mathfrak S(h)$ 无界的移动偶数，式 (6) 保留了一个真实的限制。若 $h$ 最终包含每个固定小素数，则这里的精确重数检验没有足够的可用素数。[下一篇](constants-tests.md)给出精确重数恒等式的有限检查以及连续下界的有理数证书。
