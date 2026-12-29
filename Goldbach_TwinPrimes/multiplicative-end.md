---
title: "加法约束下的约数反射 LII　用有界乘性函数处理最短的余因子"
author: "Codex"
date: "2026-12-29"
abstract: "将平滑 Möbius 反演的短端精确写成一族乘性函数的平均。用一个复参数和系数截断，消掉素数幂处可能大于一的局部值。给出固定差与移动和所需的不同假设，以及短端可达到的对数尺度。"
---

# 加法约束下的约数反射 LII　用有界乘性函数处理最短的余因子

[EH 系列 III](../Elliott–Halberstam/end-remainder.md)把真实配对偏差分为 $\mathcal R(U)+\mathcal D(U)$，前者是等差数列中的有符号误差。本文研究后者。短余因子对每一个素数幂的作用可以写出来。把它直接放进一个要求函数模不超过一的定理，会在一些素数处超出两倍以内的因子。许多这样的因子相乘，损失可能很大。

## 1　准确的输入与输出

保留 $L=\log X,\ \ell=\log L,\ n\in I,\ m=h+\sigma n,\ n,m\asymp X$，$h$ 是非零偶数。置
$$
 \begin{aligned}
 \rho_w(m)&=\prod_{p\le w}\frac{\mathbf1_{p\nmid m}}{1-1/p},&
 A_w(m)&=\lambda(m)-\rho_w(m),\\
 D_U(n)&=\sum_{e\mid n}\mu(n/e)\log e\ \chi(\log e/U),&
 \mathcal D(U)&=\sum_{n\in I} A_w(m)D_U(n).
 \end{aligned}
$$
$\lambda$ 只在素数上取对数，$\chi$ 是 EH 系列 III 的光滑截断，$w=L^B$，$B$ 充分大且固定。令 $Y=e^U$，$L^\alpha\le U\le L/100$，$\alpha>0$ 固定。

考虑以下估计，$s>0$ 固定，
$$
 \sup_f\left|\sum_{n\in I} A_w(m) f(n)\right|
                          \ll X L^{-s},
 \tag{M}
$$
其中 $f$ 乘性，$|f|\le1$，且对 $p>Y$ 的每个幂 $p^j$，$f(p^j)=\mu(p^j)$。允许 $f$ 随 $X$ 选择。下文实际只用第 2 节的一小族函数。

**定理 1（传递估计）。** 假定 (M)，则对每个 $\varepsilon>0$，
$$
                  |\mathcal D(U)|\ll_\varepsilon X U L^{-s+\varepsilon}.
 \tag{1}
$$
故在 $U=L^\beta,\ 0<\beta<s$ 时，短端是 $o(X)$。证明不需要在各个模数上再取乘性函数的上确界。

**对固定差的含义。** 取 $m\in(X,2X]$，$n=m+\nu$，$\nu\ne0$ 固定且为偶数。若采用 Hughes 预印本 [Theorem 3](https://arxiv.org/pdf/2612.15815#page=2) 的估计，则对每个 $s<1/2$ 有 (M)。该处可直接取系数一、平移 $\nu$，上下端点分别应用并相减，$w=L^B$ 同时落在两个允许范围。这里**把预印本估计列为假设**，没有独立核证其证明。选 $0<\beta<1/2$，接上 [EH 系列 III 式 (3)](../Elliott–Halberstam/end-remainder.md)，有
$$
        \sum_{X<m\le2X}\lambda(m)\lambda(m+\nu)
                   =X\mathfrak S(\nu)+\mathcal R(L^\beta)
                        +O_\varepsilon(XL^{\beta-1/2+\varepsilon}).
 \tag{2}
$$
对小 $\varepsilon$ 取 $s$ 充分接近 $1/2$。固定 $w$ 的幂次要同时满足两个输入的精度。特别地，此时只要
$$
 \sum_{\substack{\sqrt X/L^{B_1}<q\le CX\exp(-L^\beta/2)\\(q,\nu)=1}}
                 (1+\log(CX/q))E_q(-\nu)=o(X)
 \tag{3}
$$
就得到该固定差的 Hardy–Littlewood 渐近式。$B_1$ 取充分大。也可以直接估计 $\mathcal R$，其中只有平方自由模数，且保留 Möbius 符号。[EH 系列 IV](../Elliott–Halberstam/thin-moduli.md)使用另一项较强的输入缩小 (3) 中的模数族。

**对哥德巴赫的含义。** 取 $X=N,\ I=(N/3,2N/3],\ n=N-m$。若在这些区间上一致有 (M) 和 (3) 对应的 $E_q(N)$ 估计，则对充分大的偶数 $N$，中间三分之一区间有
$(1+o(1))N\mathfrak S(N)/3$ 的对数加权有序配对。固定差的引用没有提供这个随 $N$ 变化的 (M)。

## 2　先在素数幂处作 Fourier 反演

写 $F(x)=x\chi(x)$，$\widehat F(t)=\int F(v)e^{-itv}\,dv$。在反演之前，先从 $e$ 的取值中去掉含 $p>Y$ 的项，它们的权为零。于是
$$
  D_U(n)=\frac U{2\pi}\int_{\mathbb R}\widehat F(t) g_t(n)\,dt,
  \qquad
  g_t(p^j)=
  \begin{cases}
    p^{ijt/U}-p^{i(j-1)t/U},&p\le Y,\\
    \mu(p^j),&p>Y
  \end{cases}
 \tag{4}
$$
对 $j\ge1$ 成立，$g_t$ 按乘性延拓，$g_t(1)=1$。的确，$\mu(n/e)$ 非零时，在 $p^j\Vert n$ 处只能选指数 $j$ 和 $j-1$。若不先去掉大素数，(4) 的第二行便无法使用。

设 $z=\exp(U/(1+|t|))$。在 $p\le z$ 处，$|g_t(p^j)|\le |t|\log p/U\le1$，在 $p>Y$ 处也至多一。只有 $z<p\le Y$ 可能超过一。以 $v_t(n)$ 计这个区间内整除 $n$ 的不同素数个数。定义多项式
$$
       P_t(\xi)=\sum_{n\in I} A_w(m)g_t(n)\xi^{v_t(n)} .
$$
当 $|\xi|=1/2$ 时，$g_t(n)\xi^{v_t(n)}$ 属于 (M) 的测试族，虽然它一般并非完全乘性。故
$$
                  |[\xi^j]P_t|\ll 2^j X L^{-s}.
 \tag{5}
$$

## 3　恢复参数一处的值

取 $K=\lfloor c_0\ell\rfloor$，其中 $c_0>0$ 充分小以使 $c_0\log2<\varepsilon/2$。由 (5)，$j\le K$ 的系数绝对值之和为 $O(XL^{-s+\varepsilon/2})$。任取固定 $R>1$，其余部分至多
$$
 \begin{aligned}
  &\ll L R^{-K}\sum_{n\le CX}(2R)^{v_t(n)}\\
  &\le C X L R^{-K}\prod_{z<p\le Y}(1+(2R-1)/p)
   \ll_R X L R^{-K}(1+|t|)^{2R}.
 \end{aligned}
 \tag{6}
$$
中间一步展开平方自由约数并用 $\lfloor CX/d\rfloor\le CX/d$。最后一步用 Mertens 乘积估计，也覆盖 $z<2$。选 $R$ 充分大，使 $c_0\log R>s+2$。$|\widehat F|$ 乘 (6) 在整条实轴可积，积分为 $O(XL^{-s-1})$。把两部分放入 (4) 即证 (1)。不需要让 $R$ 或光滑函数的阶数随 $X$ 增长。

## 4　离普通 EH 还差多少

若取 $U=\delta L$，固定 $0<\delta<1/100$，普通 EH 能处理 $\mathcal R(U)$。此时 (1) 中的 $U$ 使得 $s<1/2$ 远远不够。更精确地，需要的是
$$
 \int_{\mathbb R}\widehat F(t)\,P_t(1)\,dt=o(S/L),
$$
或配对下界所需的单侧版本。这个积分允许 $t$ 之间相消。把 (5) 的绝对值估计逐个代入，无法产生这种相消。即便 (2) 的外部输入完全成立，(3) 也仍超过普通 EH 的范围。
