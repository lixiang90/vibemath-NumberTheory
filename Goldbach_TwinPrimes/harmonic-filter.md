---
title: "加法约束下的约数反射 LXV　两个 ζ 函数商与大因子的主项"
author: "Codex"
date: "2026-12-29"
abstract: "把大因子配对的一维连续主项化成两个互逆的 Dirichlet 级数。证明带移动局部因子的调和和界，算出次数增长时的修正常数及最大素因子的分布函数。"
---

# 加法约束下的约数反射 LXV　两个 ζ 函数商与大因子的主项

[第六十四篇](rough-sign.md)给出了一个只用单侧符号偏差的下界。现在要确定常数。若一个素数 $q$ 大于 $\sqrt n$，写 $n=dq$。当 $q$ 在可逆剩余类内按素数定理的主项计算时，剩下一个带权的 $d$ 的调和和。这里**只计算这个连续主项**。[下一篇](growing-degree.md)说明何时可以在真实整数上使用它。

## 1　两个系数和一组局部因子

仍取 $0<|h|\ll X$ 为偶数，$L=\log X,\ \ell=\log L$。对 $0<s\le2$，记 $b_p=p^{-s}$，用[第六十一篇](cycle-cover.md)的
$$
       G_s(p^j)=1-b_p,\qquad F_s(p^j)=-(1-b_p)b_p^{j-1},\qquad j\ge1.
$$
两函数均按乘性延拓。若 $q\nmid d$ 为素数，则
$$
        G_s(dq)-F_s(dq)=(1-q^{-s})(G_s(d)+F_s(d)).
 \tag{1}
$$
$G_s\ge |F_s|$，故右边非负。为反映 $m=h+\sigma dq$ 的同余限制，置
$$
 \begin{aligned}
 A_h(d)&=\mathbf1_{(d,h)=1}
                \prod_{\substack{p\mid d\\p>2}}\frac{p-1}{p-2},\\
 \alpha_p&=\begin{cases}
          -1,&p\mid h,\\
          1/(p-2),&p\nmid h,
          \end{cases}\\
 K_h(s)&=\prod_p\left(1+\alpha_p\frac{1-b_p}{p-b_p}\right),\\
 M&=1+s\ell,\quad B(s)=1/\zeta(1+s),\qquad
 C_h(s)=\mathfrak S(h)\frac{B(s)}s K_h(s).
 \end{aligned}
$$
这里 $\mathfrak S(h)$ 及 $\mathfrak S_z(h)$ 的定义见[第六十三篇](repeated-mass.md)。允许 $1\le z<2$ 时截断乘积为空。

**定理 1（无条件）。** 一致于 $D\ge1$ 及以上参数，
$$
 \begin{aligned}
  \sum_{d\le D}\frac{A_h(d)G_s(d)}d
       &=B(s)K_h(s)\log D+O(M^2),\\
  \left|\sum_{d\le D}\frac{A_h(d)F_s(d)}d\right|&\ll M .
 \end{aligned}
 \tag{2}
$$
并且
$$
 \begin{gathered}
  M^{-1}\ll K_h(s)\ll1,\qquad
  C_h(s)\asymp\mathfrak S_{\exp(1/s)}(h),\qquad
     \left|s\frac{d}{ds}\log C_h(s)\right|\ll1.
 \tag{3}
 \end{gathered}
$$
当 $s\ell=o(1)$ 时 $C_h(s)\sim\mathfrak S(h)$ 一致成立。对固定 $h$ 只需 $s=o(1)$。

## 2　先不加局部修正

以 $\mathbf1(n)=1$，$\iota_s(n)=n^{-s}$，由 Euler 乘积或逐素数比较，
$$
       G_s=\mathbf1*(\mu\iota_s),\qquad F_s=\mu*\iota_s .
$$
这里 $\mu\iota_s$ 为逐点乘积，星号为 Dirichlet 卷积。用[经典素数定理的 Möbius 形式](https://kskedlaya.org/ant/chapter-8.html)，
$\sum_{a\le T}\mu(a)\ll_j T(1+\log T)^{-j}$ 对任意固定 $j$ 成立。于是
$$
  \sum_{d\le D}\frac{G_s(d)}d
    =\sum_{a\le D}\frac{\mu(a)}{a^{1+s}}
                   (\log(D/a)+\gamma+O(a/D))
    =B(s)\log D+O(1).
$$
$\gamma$ 是 Euler 常数。最后一步中调和数误差的总和有界。带一个对数的级数也一致有界，且把不带对数的级数补齐所产生的尾部乘 $\log D$ 仍有界，均由上述估计分部求和得出。另一方面，
$$
  \left|\sum_{d\le D}\frac{F_s(d)}d\right|
       \ll\sum_{a\le D}\frac1{a^{1+s}(1+\log(D/a))^2}\ll1 .
$$
第二个有界性来自 $\sum_{b\le T}\mu(b)/b\ll(1+\log T)^{-2}$。把 $F_s$ 的每项改取绝对值会损失这里的结论。

## 3　移动目标的代价

定义乘性函数 $k_+,k_-$，使
$$
           A_hG_s=G_s*k_+,\qquad A_hF_s=F_s*k_- .
$$
逐点相乘的局部系数 $A_h(p^j)=1+\alpha_p$ 与 $j\ge1$ 无关。两项局部级数相除，得
$$
    k_+(p^j)=\alpha_p(1-b_p)b_p^{j-1},\qquad
    k_-(p^j)=-\alpha_p(1-b_p),\qquad j\ge1 .
$$
从而 $\sum k_+(d)/d=K_h(s)$。我们使用
$$
      \sum_d\frac{|k_\pm(d)|}{d}\ll M,\qquad
      \sum_d\frac{|k_\pm(d)|\log d}{d}\ll M(1+\ell).
 \tag{4}
$$
第一式中 $p\nmid h$ 的局部增量为 $O(1/p^2)$。其余局部增量至多 $(1-p^{-s})/p+O(1/p^2)$。对 $p\le e^{1/s}$ 用 $1-p^{-s}\le s\log p$，对 $e^{1/s}<p\le L$ 用 Mertens 估计，对 $p>L,\ p\mid h$ 用 $\sum_{p\mid h}\log p\le\log |h|$。故总增量之和至多 $\log(1+s\ell)+O(1)$。插入 $\log d$ 时，可逐素数增加局部第一矩，增量的和 $\ll1+\sum_{p\mid h}\log p/p\ll1+\ell$。同样对 $K_h(s)$ 取对数得 $K_h(s)\gg1/M$，在 $p\mid h$ 处局部因子均至少为 $1-1/p$。

把第 2 节的两式与 $k_\pm$ 卷积即得 (2)。第一式中将 $\log(D/d)$ 换成 $\log D$ 及延长至全部 $d$ 的误差合计至多
$$
           B(s)\sum_d\frac{|k_+(d)|\log d}{d}
                        \ll sM(1+\ell)\ll M^2 .
$$

最后注意
$$
 \log K_h(s)=-\sum_{p\mid h}\frac{1-p^{-s}}p+O(1)
             =-\sum_{\substack{p\mid h\\p>e^{1/s}}}1/p+O(1).
$$
尾部所用 $\sum_{p>e^{1/s}}p^{-1-s}\ll1$ 可按对数倍增区间求和。又 $B(s)\asymp s$，这给出 (3) 中的比较。对数求导时，$s$ 乘局部导数后总和 $\ll s\sum_p(\log p)/p^{1+s}\ll1$。$B(s)/s$ 在零点处有可去奇点且极限为一。若 $s\ell=o(1)$，直接在原乘积中用 $1-p^{-s}\le s\log p$ 得 $\log K_h(s)=O(s(1+\ell))$。固定 $h$ 时右边可换为 $O_h(s)$。定理 1 得证。

## 4　取出唯一的大素因子

设 $1/2\le\alpha\le1-\delta$，$\delta>0$ 固定，$Q=(CX)^\alpha$，$n\in I\subset[cX,CX]$，$H=|I|\asymp X$。定义
$$
 \mathcal J(s,\alpha)=\mathfrak S(h)
   \sum_{d<CX/Q} A_h(d)(G_s(d)+F_s(d))
     \int_{\substack{t>Q\\dt\in I}}
                   (1-t^{-s})\,\frac{dt}{\log t}.
$$
积分下标中的 $dt\in I$ 表示整数 $d$ 与实变量 $t$ 的乘积落在 $I$。假定 $sL\to\infty$，则
$$
  \boxed{\displaystyle
       \mathcal J(s,\alpha)
           =(1+o(1))\, H s C_h(s)\log(1/\alpha).}
 \tag{5}
$$

**证明。** 被积的非负性和 $t^{-s}\le Q^{-s}=o(1)$ 允许删掉 $t^{-s}$，相对误差为 $o(1)$。令 $x=dt$，固定 $x$ 后求
$$
         \sum_{d<x/Q}\frac{A_h(d)(G_s(d)+F_s(d))}
                                {d\log(x/d)} .
$$
用 (2) 作分部求和，端点及总变差为 $O_\delta(1/L)$。所得结果为
$$
 \begin{aligned}
     B(s)K_h(s)\int_1^{x/Q}\frac{dy}{y\log(x/y)}+O_\delta(M^2/L)
       &=B(s)K_h(s)\log\frac{\log x}{\log Q}+O_\delta(M^2/L).
 \end{aligned}
$$
可忽略积分中测度为零的整数端点。相对误差 $\ll_\delta M^3/(sL)=o(1)$，因为它至多为常数乘 $1/(sL)+\ell^3/L$。对 $I$ 积分即得 (5)。

在 $\alpha=1/2$ 时出现 $\log2$。这里的推导不需要先固定 $r=sL$ 再取极限。即使 $s$ 固定、$h$ 含有许多小素因子，$C_h(s)$ 仍保留了这个尺度的局部修正。
