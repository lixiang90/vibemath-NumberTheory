---
title: "从素数分布到因子分拆 III　把大模数误差和短余因子分开"
author: "Codex"
date: "2026-12-29"
abstract: "对每个给定的和或差，把素数配对偏差写成两项。一项只取可逆类上带 Möbius 符号的分布误差，另一项只取短余因子的反演。引入一个可逐项核算的小素数模型，使两个误差共用同一个中心，并区分普通 EH 与随尺度增长的水平。"
---

# 从素数分布到因子分拆 III　把大模数误差和短余因子分开

对 $\Lambda_2$，[第二篇](marked-selberg.md)的短余因子界相对主项可以很小。对 $\Lambda$ 少了一个对数，同一上界只给 $O(S)$，正好是整个素数配对的预期大小。本篇保留这部分的符号，并给两端选取同一个可计算的参照序列。

## 1　一条带可调参数的公式

用[第二篇式 (1)](marked-selberg.md)的区间和记号。特别是 $n\in I$，$m=h+\sigma n$，$S=H\mathfrak S(h)$，$h$ 非零且为偶数。令
$$
 T_1=\sum_{n\in I}\lambda(n)\lambda(m),\quad
 P(w)=\prod_{s\le w}s,\quad
 \rho_w(m)=\frac{P(w)}{\varphi(P(w))}\mathbf1_{(m,P(w))=1},\qquad
 A_w(m)=\lambda(m)-\rho_w(m),
$$
$s$ 遍历素数。固定 $0<\alpha<1$，设
$$
 L^\alpha\le U\le L/100,\qquad Y=e^U,\quad Q=CX e^{-U/2}.
$$
取固定的光滑函数 $0\le\chi\le1$，支撑于 $[-2,1]$，在 $[0,1/2]$ 恒为一。对 $v\ge0$ 写
$$
       f_U(v)=v(1-\chi(v/U)),\qquad
       D_U(n)=\sum_{e\mid n}\mu(n/e)\log e\ \chi(\log e/U).
 \tag{1}
$$
$f_U$ 在负轴补零。$D_U(n)$ 只用 $e\le Y$，若 $n>Y$ 是素数则等于零。令
$$
 \begin{aligned}
 R_q(U)&=\sum_{\substack{n\in I\\q\mid n}}\lambda(m) f_U(\log(n/q))
            -\frac1{\varphi(q)}\int_I f_U(\log(t/q))\,dt
                                       \quad((q,h)=1),\\
 \mathcal R(U)&=\sum_{\substack{q\le Q\\(q,h)=1}}\mu(q)R_q(U),\\
 \mathcal D(U)&=\sum_{n\in I} A_w(m) D_U(n).
 \end{aligned}
 \tag{2}
$$
在 $R_q$ 中的同余条件等价于 $m\equiv h\bmod q$。

**定理 1（无条件）。** 给定固定精度 $A>0$，取 $w=L^B$，$B>A+10$ 固定。对允许的全部 $h,I,U$ 一致有
$$
           \boxed{T_1-S=\mathcal R(U)+\mathcal D(U)+O_A(XL^{-A}).}
 \tag{3}
$$
而且对任意一组 $|c_q|\le1$，有
$$
 \sum_{q\le Q} c_q\!\!\sum_{\substack{n\in I\\q\mid n}}
         A_w(m) f_U(\log(n/q))
       =\sum_{\substack{q\le Q\\(q,h)=1}}c_q R_q(U)+O_A(XL^{-A}).
 \tag{4}
$$
常数可依赖 $\alpha,B,\chi$ 和固定区间参数。分部求和给出
$$
       |R_q(U)|\ll (1+\log(CX/q)) E_q(h).
 \tag{5}
$$
在 (2) 中可无条件删除 $q\le\sqrt X/L^{B_1(A)}$，误差仍为 $O_A(XL^{-A})$。对指定 $A$ 要取相应的 $B_1$。

**读法。** 若用普通 EH，令 $U=\delta L$，$0<\delta<1/100$ 固定，(5) 使 $\mathcal R(U)$ 可忽略。这时要控制 $\mathcal D(U)$ 的余因子可到 $X^\delta$。若只能控制 $U=L^\beta$，$\beta<1$，则需要处理大得多的 $q$。这两个不同顺序的极限是本文保留 $U$ 的原因。

## 2　只用小素数建立共同的参照

先证两条估计。第一条是
$$
                    \sum_{n\in I}\Lambda(n)\rho_w(m)
                               =S+O_A(XL^{-A}).
 \tag{6}
$$
换成 $\lambda(n)$ 只损失 $O(\sqrt X L^2(1+\ell))$。用容斥的相邻奇偶截断夹住 $\mathbf1_{(m,P(w))=1}$，截断阶数取 $2\lceil\ell\rceil$ 和再多一阶。出现的模数 $d$ 均为平方自由数，$d\le\exp(O_B(\ell^2))$。若 $(d,h)>1$，对应素数 $n$ 必须等于某个不超过 $w$ 的素数，无贡献。其余模数每个给出一个可逆剩余类。由 [Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chapter-19.html)求出总主项，误差可小于任意指定的负对数幂乘 $X$。容斥的主项尾部也有此精度，因为
$$
       \sum_{s\le w,\ s\nmid h}1/(s-1)=O_B(1+\log\ell)
$$
且第 $k$ 阶基本对称和至多是该和的 $k$ 次幂除以 $k!$。两处均可支付 $P(w)/\varphi(P(w))\ll_B1+\ell$。主项就是
$$
 H\prod_{\substack{s\le w\\s\mid h}}(1-1/s)^{-1}
     \prod_{\substack{s\le w\\s\nmid h}}(1-1/(s-1)^2).
$$
遗漏的因子带来的相对误差为 $O(L/w)$，用 $|h|\ll X$ 及 $\sum_{s>w}s^{-2}\ll1/w$ 即可。结合 $\Sigma\ll1+\ell$ 得 (6)。

第二条是把 (4) 中的 $\rho_w$ 项逐模换成积分。若 $(q,h)=1$，写 $n=qj$。每个 $s\le w,\ s\nmid q$ 禁掉 $j$ 的一类，$s\mid q$ 处无须筛。对同样的两个截断作整数计数，乘回归一化因子。对每个 $I'\subset I$，
$$
 \begin{aligned}
  \sum_{\substack{n\in I'\\q\mid n}}\rho_w(m)
    &= \frac{|I'|}{q}\prod_{s\le w,\ s\mid q}(1-1/s)^{-1}\\
    &\quad+O_F\big((X/q)L^{-F}+\exp(O_B(\ell^2))\big).
 \end{aligned}
 \tag{7}
$$
$F$ 任意固定。整数取整的总误差由容斥项数给出，式中允许 $I'$ 很短。把乘积补到 $q/\varphi(q)$ 的相对误差为 $O(L/w)$。用 (5) 同样的总变差估计支付 $O(L)$，再求和。由 $\sum_{q\le X}1/q\ll L$ 和 $Q\exp(O_B(\ell^2))\ll_{B,F,\alpha} XL^{-F}$，总误差合格。

若 $(q,h)>1$，$\lambda(m)$ 部分为零。$\rho_w(m)$ 非零时必有 $s>w$ 同时整除 $q,h$。这类 $q$ 的全部代价至多
$$
       \ll_B X L^2(1+\ell)\sum_{s\mid h,\ s>w}1/s
       \ll_B X L^3(1+\ell)/w.
$$
于是得到 (4)，并且可以在任意子集上单独使用。

## 3　反演与两端的交换

完全恒等式
$$
       \Lambda(n)=D_U(n)+\sum_{q\mid n}\mu(q) f_U(\log(n/q))
$$
来自 $\Lambda=\mu*\log$。右端第二项只有 $q\le Q$。乘 $A_w(m)$，在 $I$ 上求和，使用 (6) 和 (4)。$\Lambda(n)\lambda(m)$ 中高次幂的总权重 $O(\sqrt X L^3)$ 可略去，这就证明了 (3)。删除小模数的说法由 (5) 与第二篇第 5 节得到。

任取 $U_1<U_2$，在同一个模型下相减，得到
$$
    \mathcal R(U_1)-\mathcal R(U_2)
            =\mathcal D(U_2)-\mathcal D(U_1)+O_A(XL^{-A}).
 \tag{8}
$$
左边只含 $cX e^{-U_2}\le q\le CX e^{-U_1/2}$，右边只含 $e^{U_1/2}\le e\le e^{U_2}$。因此可以分别在多个对数尺度上研究两种表达式，最后再求和。若只是对每段给 $o(X)$ 而段数增长，仍须证明误差可加。

[加性系列 LII](../Goldbach_TwinPrimes/multiplicative-end.md)只对 $\mathcal D$ 作一次乘性函数估计。[第四篇](thin-moduli.md)还将 $\mathcal R$ 缩到一组稀少的平方自由模数。这两种处理都明确列出额外输入。关于把普通素数分布与平移后的 Möbius 函数结合，可对照 [Murty 与 Vatwani](https://mrammurty-ai.github.io/TwinPrimes-Parity.pdf)。这里不逐模要求短余因子上的 Möbius 分布。
