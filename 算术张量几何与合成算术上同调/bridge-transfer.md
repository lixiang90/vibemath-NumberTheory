---
title: "奇偶偏差与联合交数 II　按模数的大素因子部分传递误差"
author: "Codex"
date: "2027-01-01"
abstract: "把 Möbius 截断中的每个约数与筛模数按素因子大小唯一合并。以普通整数上的同一截断作比较，得到带 Dickman 尾积分的误差界。按固定段与无界尾段分别处理，避免在增长的筛参数上误用定性极限。"
---

# 奇偶偏差与联合交数 II　按模数的大素因子部分传递误差

本篇证明[第一篇式 (8)](bridge-decomposition.md)所需的单向估计。保留 $R\ge4$、$T=4x,\ L=\log T,\ \ell=(\log X)^a,\ z=e^\ell$，其中 $0<a<1$。所有数值结论均在固定 $R,a$ 后令 $X$ 趋于无穷。

## 1　模数只出现一次

先固定右端 $m$ 的非负权 $K$，它支撑在 $R_z$ 上，$K\ll L^{O(1)}$，$b_K=L\sum_{I'} K/x=O(1)$。设 $K$ 已包含区间限制，写
$$
 \Delta_q(K)=\sum_{m\equiv h\bmod q}K(m)
                -\frac1{\varphi(q)}\sum_{(m,q)=1}K(m).
$$
对平方自由模数 $q$ 分解
$$
    q=d(q)l(q),\quad d(q)=\prod_{\substack{p\mid q\\p\ge z}}p,\quad
    l(q)=\prod_{\substack{p\mid q\\p<z}}p,\qquad w_d=\log(T/d)/L .
$$
令
$$
 \mathcal R_R(K)=
 \sum_{\substack{q\le T/z,\ (q,h)=1,\ \mu^2(q)=1\\
                      d(q)\le T/z^R}}
           w_{d(q)}\,|\Delta_q(K)| .                                 \tag{1}
$$
固定左端时把 $I'$ 换为 $I$，剩余类改为 $-\sigma h$。在两种方向中，记 $\langle F,K\rangle$ 为在活动端读 $F$、固定端读 $K$ 的归一化配对。右端固定时它等于 $\Phi(F,K)$，左端固定时等于 $\Phi(K,F)$。

**定理 1。** 若 $\mathcal R_R(K)=o(\mathcal U)$，则
$$
 \left|\langle \mathbb P-D_R,K\rangle-b_K\right|
          \le b_K E_R+o(1),\qquad
 E_R=\frac{2R e^{-\gamma}}{R-1}\int_{R-2}^{\infty}\rho(v)\,dv .       \tag{2}
$$
其中 $\rho$ 是 Dickman 函数，$\rho(v)=1$ 于 $[0,1]$，$v\rho'(v)=-\rho(v-1)$ 于 $v>1$。实用的上界为
$$
        E_R\le\frac{2R}{(R-2)(R-2)!}.                               \tag{3}
$$
因为 $v\rho(v)=\int_{v-1}^v\rho(u)du$，故 $\rho(v)\le1/\lfloor v\rfloor!$。从 $j=R-2$ 开始的阶乘倒数和至多为 $(j+1)/(j\,j!)$。

## 2　与普通整数比较

考虑活动端 $n$，另一个方向完全相同。记 $M=\sum K$，
$$
  S_d(K)=\sum_{\substack{n\in I\\d\mid n}}R_z(n)K(m),
  \qquad S_d(1)=\sum_{\substack{n\in I\\d\mid n}}R_z(n).
$$
只取平方自由、$R_z(d)=1$ 且 $d\le T/z^R$ 的 $d$。设
$$
     s_d=\frac{\log(T/d)}{\ell},\qquad
     H_d=\frac{T}{zd}=z^{s_d-1},\qquad s_d\ge R .
$$
当 $(d,h)=1$ 时，要求 $dl\mid n$，其中 $l\mid\prod_{p<z,\ p\nmid h}p$，恰要求 $m\equiv h\bmod dl$。若 $p<z$ 整除 $h$，$p\mid n$ 将迫使 $p\mid m$，在 $K$ 上已不可能。因此对 $K$ 的筛以 $M/\varphi(d)$ 为名义总质量，局部密度为 $1/(p-1)$ 于 $p\nmid h$，其余筛素数略去。对 $S_d(1)$ 则以 $x/d$ 为总质量，局部密度为 $1/p$ 于所有 $p<z$。

两处均可取筛水平 $H_d$。$K$ 的误差为
$$
 \Delta_{dl}(K)-\frac1{\varphi(dl)}
                      \sum_{(m,dl)>1}K(m).
$$
每项乘 $w_d$ 后对 $d,l$ 求和。第一项的绝对值和至多为 (1)，因为 $l$ 只含小于 $z$ 的素数，$d$ 只含其余素数，合并后同一模数的分解唯一。第二项绝对值和为 $o(\mathcal U)$，因为对固定的 $m$ 只有 $O(L/\ell)$ 个不小于 $z$ 的素因子，且
$$
         \sum_{\substack{q\le T/z\\p\mid q}}\frac1{\varphi(q)}
                          \ll \frac{L}{p-1}.
$$
对照组每个模数的区间误差为 $O(1)$，全部合计 $O(T/z)$。比较时它还要乘上 $M\mathfrak S(h)/x$。

若 $(d,h)>1$，我们在两个总和中都直接删除这些项。此时 $n$ 必被 $h$ 的某个 $\ge z$ 的素因子整除。即使计入约数重数 $\tau(n)$，由 Cauchy 不等式及 $\sum_{n\le T}\tau(n)^2\ll TL^3$，总损失也小于 $x$ 除以任意固定对数幂。下文所用筛余项均为固定常数乘上述绝对值和。

两套局部乘积分别为
$$
 \begin{aligned}
 V_K(z)&=\prod_{\substack{p<z\\p\nmid h}}\left(1-\frac1{p-1}\right),\\
 V_0(z)&=\prod_{p<z}(1-1/p),\\
 V_K(z)&=\mathfrak S(h)V_0(z)(1+O(L/z)).
 \end{aligned}
$$
最后一行按素数直接相除得到。还可用 $1/\varphi(d)=d^{-1}(1+O(L/z))$。由于 $\sum_{d\le T}1/d\ll L$，这些相对误差在所需总和中都可以丢掉。两套主项因此可在同一个尺度上比较。

## 3　固定段用线性筛的间距

记 $f,F$ 为[旧稿归一化的线性筛函数](degree-parity.md)，已吸收因子 $e^{-\gamma}$。有
$$
             F(v)-f(v)=2\rho(v-1)/v .
$$
使用经典线性筛的绝对余项形式，可参见 Friedlander 与 Iwaniec《Opera de Cribro》定理 11.12 及[筛函数的说明](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)。一维乘积比上界由 Mertens 公式给出，去掉整除 $h$ 的素数保留该上界。先固定一个实数 $J>R$，只看 $R\le s_d\le J$。实际读数与对照读数 $M\mathfrak S(h) S_d(1)/x$ 落在同一对主项界内，上下界的间距为
$$
           \frac{M\mathfrak S(h)}{d\ell}
             \left\{\frac{2\rho(s_d-2)}{s_d-1}+o_J(1)\right\}.        \tag{4}
$$
两侧另加第 2 节的余项。这里用 $H_d=z^{s_d-1}$。可先对 $s_d$ 固定分格，把水平降到每格左端，再由连续性令格宽趋零。这样不要求线性筛的定性误差对无界 $s_d$ 一致。

用到的倒数测度极限为
$$
 \sum_{\substack{R_z(d)=1,\ \mu^2(d)=1\\
                 s_d\in [R,J]}}\frac{\psi(s_d)}d
         \longrightarrow e^{-\gamma}\int_R^J\psi(s)ds .              \tag{5}
$$
对固定子段用筛法基本引理计数，再分部求和即可。其整数下端至少为 $T/z^J=T^{1-o(1)}$，筛水平可取该下端的三分之一次幂，故计数的相对误差一致趋零。平方因子用 $\sum_{p\ge z}p^{-2}$ 和区间端点误差处理。对分段连续 $\psi$ 由固定阶梯函数逼近。

将 (4) 乘 $w_d=s_d\ell/L$，除以 $\mathcal U$ 后求和，得到
$$
       2b_K e^{-\gamma}\int_R^J\frac{s\rho(s-2)}{s-1}\,ds+o_J(1).     \tag{6}
$$
这里取了绝对值，并未借助不同 $\mu(d)$ 的相消。

## 4　尾段用基本引理

在 $s_d>J$ 的区域对两边用[筛法基本引理，推论 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)。相对各自的乘积主项，误差为 $O(e^{-(s_d-1)})$，另加相同类型的绝对余项。对任意一段 $j\le s_d<j+1$ 有
$$
                 \sum_{R_z(d)=1,\ j\le s_d<j+1}1/d\ll1 .
$$
事实上每段的端点比至多为 $z$，$d\ge z^3$ 时用基本引理的上界 $\#\{d\le y:R_z(d)=1\}\ll y/\ell$ 及分部求和，$d\le z^3$ 则用素数倒数和的有限乘积并包括 $d=1$。于是归一化尾部至多为
$$
              O\left(b_K\sum_{j\ge\lfloor J\rfloor}
                              (j+1)e^{1-j}\right)+o(1).
$$
令 $J$ 趋于无穷，再在 (6) 中用 $s/(s-1)\le R/(R-1)$，即得
$$
  \left|\langle B_R,K\rangle-
              \frac{M\mathfrak S(h)}{x\mathcal U}\sum_{n\in I}B_R(n)\right|
                \le b_K E_R+o(1).                                   \tag{7}
$$
尾段对照时使用的是两个局部乘积的精确比。若分别换成只有定性相对误差的 Mertens 渐近式再作差，累积损失可能过大。

## 5　归一化

对 $d=1$ 的无标记筛，使用 (1) 即得[第一篇 (3)](bridge-decomposition.md)的上界。由第一篇 (2)、(4) 及素数定理，普通整数上 $\sum_{n\in I} B_R(n)=(1+o(1))x/L$，这里 $R_z$ 的计数为 $O(x/\ell)$。因此 (7) 就是 (2)。证毕。

上述证明还表明，若仅沿某一目标序列有 (1) 的小量条件，结论沿该序列成立。若 $K=K_1-K_2$，分别应用定理后，误差系数用 $b_{K_1}+b_{K_2}$。下一步是估计[双端合数权相关](bridge-correlation.md)。关于 (1) 已有的范围及尚缺的模数，见[分布篇](../Elliott–Halberstam/bridge-level.md)。
