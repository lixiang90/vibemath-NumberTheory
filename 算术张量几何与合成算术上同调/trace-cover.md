---
title: "素数图的条件配对 XIII　带符号的筛下界怎样再加同余限制"
author: "Codex"
date: "2026-12-30"
abstract: "给出一个逐点非负的分段容斥上界与显式误差。在只有带符号下界权的短区间中，可先用上界作测试，再用真素数的稀疏性扣除误差。另给出线性筛和换筛同时附加小素数条件所需的水平及重数控制。"
---

# 素数图的条件配对 XIII　带符号的筛下界怎样再加同余限制

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

两个筛下界不能随意相乘。即使已知 $\omega\le\lambda$，若 $\omega$ 可以为负，把另一个指标换成下界就未必保留方向。我们使用下列简单关系。设 $S\ge0$，$\omega\le S$，$0\le I\le A$，$0\le A-I\le E$，则
$$
                        SI\ge\omega A-S E .                         \tag{1}
$$
有两个可分开的任务。带符号的信息只用来计算非负上界 $A$ 的总量。误差 $E$ 则要在真质量 $S$ 上估计。下面给一个便于同时应用于两类问题的初等构造。它沿用 Brun 筛的分段截断思想，背景可参看 [Tao，基本筛引理](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)。

## 1　分段多项式

每个 $p\le Z$ 上指定至多 $h$ 个不许出现的类 $\Omega_p$，$h$ 固定，$\#\Omega_p<p$。允许有空集。记
$$
       I(n)=\prod_{p\le Z}\mathbf1_{n\bmod p\notin\Omega_p}.
$$
把素数按 $(Z^{2^{-j-1}},Z^{2^{-j}}]$ 分块，$j=0,1,\ldots$，至上端小于二为止。$k_j=k_j(n)$ 记在此块中违反条件的次数。取正整数 $U$，令 $l_j=2(U+j)$，定义
$$
 \begin{aligned}
 A_j&=\sum_{i=0}^{l_j}(-1)^i\binom{k_j}i,\qquad
 E_j=\binom{k_j}{l_j+1},\\
 A&=\prod_j A_j,\qquad E=\sum_j E_j\prod_{i\ne j} A_i .
 \end{aligned}                                                     \tag{2}
$$
Bonferroni 不等式给 $0\le A_j-\mathbf1_{k_j=0}\le E_j$。故 $A,E$ 非负，$0\le A-I\le E$。

将 (2) 展开为平方自由模数 $d$ 上的类，每个 $d$ 选择的素数唯一，所用模数满足
$$
        d\le Z^{\sum_{j\ge0}2^{-j}(2U+2j+1)}=Z^{4U+6}.             \tag{3}
$$
每个 $d$ 的类及系数绝对值总和至多为 $h^{\omega(d)}$，此处约定 $h\ge1$。在 $E$ 里恰有一个块达到 $l_j+1$，故也无额外的块数重数。

## 2　两种概率空间

各素数的变量独立。可以在全部剩余类上均匀取值，也可以先在每个 $p$ 删去至多 $h$ 个类后再均匀取值。设在现用空间里，每个素数还有至少一个合法取值。令 $\xi_p$ 为违反条件的概率，$V=\prod_{p\le Z}(1-\xi_p)$。对任意 $\varepsilon>0$，可取 $U=U(h,\varepsilon)$，使
$$
         V\le\mathbb E A\le(1+\varepsilon)V,\qquad
                  0\le\mathbb E E\le\varepsilon V .                \tag{4}
$$
常数与 $Z$、类和实际省略的素数无关。

事实上 $p>2h$ 时 $\xi_p\le h/(p-h)$，每块的 $\sum\xi_p$ 由 Mertens 估计至多为 $C_h$。其中 $p\le 3h$ 的因子单独考虑，每个非零通过概率至少为 $1/p$，所以每块通过概率至少是某个 $c_h>0$。而 $\mathbb E E_j\le C_h^{l_j+1}/(l_j+1)!$。把相对误差在各块上求和，其和随 $U$ 增大趋零，乘积误差亦然。独立性和 (2) 即给 (4)。

## 3　短区间中再加一批小素数条件

以下是 (1) 的一个直接用途。设 $X^\delta\le Y\le X$，$J\subset[1,X]$ 为长度 $\asymp Y$ 的区间，$L=\log X$。令 $R=L^B$，$B>K>0$ 固定，$q\le L^K$，$(a,q)=1$。在 $p\le R,\ p\nmid q$ 处规定禁类 $\Omega_p$，其中包含零，至多 $h$ 个，少于 $p$ 个。在 $p\mid q$ 处已给定合法单位类 $a$。

假定对任意充分大的固定 $D$，可在 $J$ 上取实权 $\omega\le\lambda$，支撑在没有 $\le R$ 素因子的整数上，并有常数 $c_\omega\ge c_0>0$，对 $d\le L^D$ 的每个单位类 $b$ 均有
$$
                  \sum_{n\in J,\ n\equiv b\bmod d}\omega(n)
       =\frac{c_\omega |J|}{\varphi(d)}+O_D(YL^{-D}).             \tag{5}
$$
$\lambda$ 仍为真素数对数权。只需按参数选一次足够大的 $D$，不要求改变 $D$ 时权不变。则
$$
 \boxed{\displaystyle
    \sum_{n\in J,\ n\equiv a\bmod q}\lambda(n) I(n)
      \gg_{h,\delta,c_0,B,K}
       \frac{Y}{\varphi(q)}
         \prod_{\substack{p\le R\\p\nmid q}}
                      \frac{p-|\Omega_p|}{p-1}.}                  \tag{6}
$$
$I$ 只包含 $p\nmid q$ 处的条件。这个结论不要求真素数在 $J$ 上具有带主项的等分布。

**证明。** 在 $Z=R$ 取第一节的 $A,E$，暂不固定 $U$。对 $\omega A$ 用 (5)。因 $\omega$ 的支撑条件，所有非单位类都可按零处理。由 (3)，所需模数不超过 $qR^{4U+6}$，展开规模也至多是一个固定对数幂。故先选 $U$ 再取充分大的 $D$，误差和可压到 $O(Y L^{-K-h-10})$。按单位类上的 (4)，主项至少是 $c_\omega |J|/\varphi(q)$ 乘 (6) 中的积。该积 $\gg_h(\log(2R))^{-O_h(1)}$。

为估计 $\lambda E$，取 $Z_1=Y^\kappa$，其 $\kappa>0$ 足够小且固定。在 $R<p\le Z_1$ 上对零类用 (2) 的上界 $A'$，其参数 $U'$ 先取为使 (4) 相对误差至多一的绝对常数。选 $\kappa(4U'+6)<1/4$。在 $n>Z_1$ 时，$\lambda(n)\le L A'(n)$。小于等于 $Z_1$ 的部分用 (2) 展开项数至多是固定对数幂，可忽略。于是求和 $LA'E$ 时可用普通整数计数，按模数和类每项误差至多一。$A'$ 每个模数只有一个类，全部取整误差为 $O(Y^{1/4} L^{O_{B,U,h}(1)})$。

两组素数互不相交，且都与 $q$ 互素。由全部类上的 (4)，主项至多
$$
       \frac{2L |J|}q\,
       \prod_{R<p\le Z_1}(1-1/p)\,
       \varepsilon\prod_{\substack{p\le R\\p\nmid q}}
                                 (1-|\Omega_p|/p).
$$
用 Mertens 估计及 $p\mid q\Rightarrow p\le R$，这是 (6) 右侧量级乘 $O_{\delta,\kappa}(\varepsilon)$。先取 $U'$ 和 $\kappa$，再取 $\varepsilon$ 足够小，依次选 $U,D$，应用 (1) 得证。

## 4　筛水平为固定幂时如何支付重数

当 (2) 要与另一个线性筛相乘，而 $Z=X^\kappa$ 时，不能只按展开项数支付误差。设算术余项 $R_d$ 满足
$$
    \sum_{d\le D}|R_d|\ll_C X L^{-C},\qquad
       |R_d|\ll (X/d)L^{C_0}\qquad(D\le X).
$$
则对固定 $b\ge1$，
$$
 \sum_{d\le D} b^{\omega(d)}|R_d|
 \ll \left(\sum_{d\le D}|R_d|\right)^{1/2}
       \left(XL^{C_0}\sum_{d\le D}\frac{b^{2\omega(d)}}d\right)^{1/2}
 \ll_b X L^{(C_0+b^2-C)/2}.                                      \tag{7}
$$
最后用 Euler 乘积上界。只要 $C$ 可以预先调大，就能容纳 (3) 的类重数。采用线性筛时，(2) 中的素数与后段线性筛所用素数必须分开，两个水平之积应落在可用分布范围里。应用见[附加条件下的陈氏表示](../Goldbach_TwinPrimes/trace-decorated.md)和[一端较短的和式](../Goldbach_TwinPrimes/trace-bands.md)。
