---
title: "加法约束下的约数反射 XXXVII　保留平移数公约数的近邻素数"
author: "Codex"
date: "2026-12-29"
abstract: "用经典素数分布估计，将粗数分到按平移数的首个素因子确定的等差数列中。在每个目标上计算同列异位配对的加权主项。给出适用于原方程的双端中心化恒等式，指出单端估计留下的相关项。"
---

# 加法约束下的约数反射 XXXVII　保留平移数公约数的近邻素数

[第三十五篇](marked-dilations.md)将 $m+2$ 乘以整数 $a$，会把第二端推得很远。这里把 $m+\nu$ 分成 $bt$，保留 $t$，只把 $b$ 换成附近的 $a$。若 $q=at-\nu$ 是素数，则
$$
 q-m=(a-b)t,\qquad t\mid(m+\nu,q+\nu).
$$
可以同时限制相对位移、同余和公约数。本文只用经典估计。[下一篇](large-factor.md)在额外假设下把公约数提高到接近 $X$。

## 1　单个目标和单个位置

记 $L=\log X,\ell=\log L$。取固定 $0<c<C$，$I$ 为长度 $H\asymp X$ 的区间，$m=h+\sigma n$，$\sigma=\pm1$，$h$ 为非零偶数，$n,m\in[cX,CX]$。令 $J=h+\sigma I$，取与 $I$ 对应的端点约定。差二取 $h=2,\sigma=1$，偶数分拆取 $h=N,\sigma=-1$。定义
$$
 \begin{aligned}
 \lambda(v)&=\mathbf1_{v\ {\rm prime}}\log v,\quad
 w=\exp(L^\gamma),\quad 0<\gamma<1,\\
 P(w)&=\prod_{s\le w}s,\quad
 c_w=\prod_{s\le w}(1-1/s)^{-1},\quad
 R(v)=\mathbf1_{(v,P(w))=1},\\
 \Lambda_w(v)&=c_w R(v),\qquad \Delta(v)=\lambda(v)-\Lambda_w(v).
 \end{aligned}
$$
乘积中的 $s$ 均为素数。称 $R(v)=1$ 的位置为粗数位置。$c_w\asymp L^\gamma$。沿用[第三十二篇式 (1)](marked-bands.md)的 $\mathfrak S(h)$。

**定理 1。** 给定 $A,D>0$ 和 $\gamma<\beta<\theta<1$。任给整数 $1\le M\le L^D$，可用一个固定有限集 $\mathcal V=\{2,4,\ldots,2J_0\}$ 及整数的整除条件，将 $J$ 内的粗数位置分组，允许少量位置无组。除 $O(XL^{-A})$ 个粗数位置外，每个 $m$ 所在组 $B$ 都满足

- $|B|\ge \exp(L^\beta)$。每个 $v\in B$ 有 $|v-m|\le X/L^D$，$v\equiv m\bmod M$。
- 有同一个 $\nu\in\mathcal V$ 和同一个素数 $t\in(\exp(L^\beta),\exp(L^\theta)]$，使 $t\mid v+\nu$ 对全组成立。
- 删去 $m$ 本身后，组内素数的对数权平均为 $c_w+O(L^{-A})$。

因此每个这样的 $m$ 都有 $\gg |B|L^{\gamma-1}$ 个不同于自身的近邻素数，且它们和 $m$ 的相应平移数有公共大因子。例外界对每个区间和每个给定的 $M$ 一致，例外位置可随它们改变。有限集大小可依赖所需精度。若只用 $\nu=2$，下文另给出未分组数目的界。

定义 $K(m,v)$ 在 $m$ 有组且组中另有位置时为对其他成员的均匀概率，其余取零。具体分组不用素性表。记
$$
 T=\sum_{n\in I}\lambda(n)\lambda(m),\qquad
 B_*=\sum_{n\in I}\lambda(n)\sum_v K(m,v)\lambda(v).
$$
**定理 2。** 分组构造中预留足够精度，则对每个上述目标
$$
 \begin{aligned}
 B_*&=H\mathfrak S(h)+O_A(XL^{-A}),\\
 T-B_*&=\sum_{n\in I}\Delta(n)\Delta(m)+O_A(XL^{-A}).
 \end{aligned}
 \tag{1}
$$
这是对 $a\ne b$ 的配对数作规定的行归一化。原问题要求 $a=b$，两行之间的差仍须控制。

## 2　按首次整除分组

将 $J$ 切成长度至多 $X/L^D$ 的 $O(L^D)$ 段。令 $\mathcal S$ 为定理中的素数范围。按递增次序，找到第一个整除某个 $m+\nu$ 的 $t\in\mathcal S$。因 $t>2J_0$，对应的 $\nu$ 唯一。按区间段、$m\bmod M$、$t$、$\nu$ 分组，组内只收粗数。

先不限制粗数。没有命中的整数至多
$$
           \ll X\prod_{s\in\mathcal S}(1-J_0/s)+O_E(XL^{-E})
              \ll X L^{-J_0(\theta-\beta)}+O_E(XL^{-E}).
 \tag{2}
$$
这里和下文 $E$ 可任取固定大数。将排除条件用 Bonferroni 上下界截断到相邻奇偶阶 $\lfloor\ell^2\rfloor$ 和下一阶。每个交集的模数至多 $\exp(O(\ell^2 L^\theta))=X^{o(1)}$。每个模数至多对应 $J_0^{O(\ell^2)}$ 个类，故整数取整误差合计 $X^{o(1)}$。主项第 $j$ 阶的系数至多 $(O_{J_0}(\ell))^j/j!$，两阶之间的差小于任意负对数幂。最后用 Mertens 倒数和公式。取 $J_0$ 足够大可把 (2) 降到所需精度。若只用平移二，未命中比例为 $O(L^{-(\theta-\beta)})$。

## 3　逐组素数质量的绝对误差

证明对已分好的各组有
$$
           \sum_B\left|\sum_{v\in B}\Delta(v)\right|
                                \ll_E XL^{-E}.
 \tag{3}
$$
区间段长度记为 $U$，模 $M$ 的类记为 $b$，只需考虑 $(b,M)=1$。令 $\mathcal S_t=\{s\in\mathcal S:s<t\}$。素数端因大于 $w$ 自动粗。分组素数质量与 $c_w|B|$ 各自的主项为
$$
 \begin{aligned}
 M_1&=\frac{U}{\varphi(M)(t-1)}
               \prod_{s\in\mathcal S_t}(1-J_0/(s-1)),\\
 M_0&=\frac{U}{\varphi(M)t}
               \prod_{s\in\mathcal S_t}(1-J_0/s).
 \end{aligned}
 \tag{4}
$$
第二行由整数计数得到。模 $M$ 已自动避开其素因子，其余小素数的因子与 $c_w$ 抵消。因 $w<\min\mathcal S$，筛粗数和排除早先的命中可以一起用第 2 节的截断，哪怕再对所有段、类、$t$ 求和，取整误差也只有 $X^{o(1)}$。

第一行要使素数定理的误差在取绝对值后仍可相加。按早先命中的素数集合展开，对每个选择，模数为 $r=Mtd$，$d$ 平方自由，素因子都在 $\mathcal S_t$。每个指定类均可逆。$t$ 是 $r/M$ 的最大素因子，故由模数可恢复。对固定段和 $b,\nu$，同一模数至多花 $J_0^{\omega(d)}$ 倍最大误差。

写 $E_r$ 为该段上所有可逆类中素数对数权计数减 $U/\varphi(r)$ 的最大绝对误差。所有模数均在 $X^{o(1)}$ 内。由 [Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chapter-19.html)对两个端点分别应用，并扣除高次素数幂，$\sum E_r\ll_F XL^{-F}$ 对任意固定 $F$ 成立。又 $E_r\ll XL/r$，故
$$
 \begin{aligned}
 \sum_r J_0^{\omega(r)}E_r
 &\le(\sum_r E_r)^{1/2}
       \left(O(XL)\sum_{r\le X}J_0^{2\omega(r)}/r\right)^{1/2},\\
 \sum_{r\le X}J_0^{2\omega(r)}/r
 &\le \prod_{s\le X}(1+J_0^2/(s-1))\ll L^{J_0^2}.
 \end{aligned}
$$
这只用掉固定的对数幂，可支付所有段和类。截断主项的尾差如第 2 节，相加时至多再损失 $O(\ell)$ 倍。两行主项之比与一的差为 $O(1/t+\sum_{s\in\mathcal S}s^{-2})$，小于任意固定负对数幂。得到 (3)。

组数至多 $X^{o(1)}$，小于 $\exp(L^\beta)$ 的组共含 $X^{o(1)}$ 个位置。对其余组，删去本身改变对数权平均至多 $O(L/|B|)$。用 (3) 对组均值作 Markov 估计，再用 (2) 即证定理 1。

## 4　双端中心化

以下三项只用经典的单端估计。任给 $E>0$，
$$
 \sum_{n\in I}\lambda(n)\Lambda_w(m),\quad
 \sum_{n\in I}\Lambda_w(n)\lambda(m),\quad
 \sum_{n\in I}\Lambda_w(n)\Lambda_w(m)
      \quad\text{各为}\quad H\mathfrak S(h)+O_E(XL^{-E}).
 \tag{5}
$$
前两项中 $s\mid h$ 时无需再删可逆类，否则删一个。最后一项中 $s\mid h$ 时删一个类，否则删两个。乘上归一化因子后均得 $\mathfrak S_w(h)$。仍截断到 $\ell^2$ 附近，模数至多 $\exp(O(\ell^2 L^\gamma))=X^{o(1)}$，素数端用前述平均定理，整数端直接计数。$\sum_{s>w,\,s\mid h}1/s\ll L/w$ 且 $\sum_{s>w}s^{-2}\ll1/w$，故可补齐乘积。非零 $h$ 在这里很重要。

由定理 1 把 $K\lambda$ 替换成 $\Lambda_w$。在例外位置直接用 $O(L)$ 上界，精度预留三次对数幂即可。由 (5) 得 (1) 第一行，展开 $\Delta(n)\Delta(m)$ 得第二行。特别地，(5) 对所有 $0<\gamma<1$ 成立，不需要先指定分组。后文将使 $\gamma$ 尽量接近一，以缩小仍需研究的支撑。
