---
title: "条件配对与素数 VI　几乎每组短偏移上的多素数下界"
author: "Codex"
date: "2026-12-30"
abstract: "在 X 的九分之一次幂以上，对任意固定个数的独立短偏移和任意预定符号，给出几乎每个偏移组的素数配置下界。所有长素数都在 X 的中央区间。可同时施加对数幂模数的任意可逆起点条件。四个基本目标因此可共用几乎每个偏移素数。"
---

# 条件配对与素数 VI　几乎每组短偏移上的多素数下界

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

[第二篇](trace-sums.md)在较短的窗口中允许分别选择偏移。本篇把窗口放宽，要求同一个偏移标号可以服务多个方程，并且允许同一大素数同时参加多次表示。主要输入是 [Grimmelt 的短区间筛权](https://arxiv.org/pdf/1910.05187#page=13)，具体使用的两条引理、权的支撑和 Fourier 范数见[理论 XI](../算术张量几何与合成算术上同调/trace-forms.md)。

## 1　逐组的结论

固定 $s\ge1,\ 0<\epsilon<1/4,\ K>0$ 和 $A>0$。$X$ 为充分大的整数，$L=\log X$，
$$
          X^{1/9+\epsilon}\le H\le X/100,\quad
          I=[2X/5,3X/5],\quad T=[H/2,H]\cap\mathbb Z.
$$
考虑
$$
       v_j(x,\mathbf t)=\sigma_j x+c_j+b_j t_j,
       \quad \sigma_j=\pm1,\quad 1\le|b_j|\le L^K,\quad j\le s .    \tag{1}
$$
截距可以随 $X$ 改变，要求 $x\in I,\ \mathbf t\in T^s$ 时全部值在 $(X/3,2X/3]$。每个变量 $t_j$ 在这组式子里只用一次。

对固定 $\mathbf t$，令 $\rho_p(\mathbf t)$ 为 $x\prod_j v_j(x,\mathbf t)\equiv0\bmod p$ 的根数。若 $\rho_p<p$ 对每个素数成立，称这组式子局部可解。只需检查 $p\le s+1$。对于 $q\le L^K$，要求 $a\prod_j v_j(a,\mathbf t)$ 与 $q$ 互素。

**定理 1。** 除 $O_{s,\epsilon,K,A}(H^s L^{-A})$ 个整数偏移组 $\mathbf t\in T^s$，对所有局部可解的余下各组，同时对上述每个 $q,a$ 有
$$
 \boxed{\displaystyle
   \#\{x\in I:x\equiv a\bmod q,\ x,v_1,\ldots,v_s\text{ 均为素数}\}
       \gg_{s,\epsilon,K,A}
         \frac{X}{\varphi(q)L^{s+1}}
                    \left(\frac q{\varphi(q)}\right)^s .}           \tag{2}
$$
可要求这些素数两两不同。也可要求结论同时覆盖预先指定的至多 $L^K$ 组不同的 (1)，通过提高精度再取并集即可。

这个结论的例外数按**所有整数**偏移组计算。因 $\log H\asymp L$，限制所有 $t_j$ 为素数，或者在固定可逆类中取素数，仍可保留任意负对数幂的相对例外上界。

## 2　把模型在长变量上算完

取 $Y=X/3$，固定 $\eta<\epsilon/3$，在[理论 XI 定理 1](../算术张量几何与合成算术上同调/trace-forms.md)取 $r=1$，图为一行 $s$ 列。选 $R=(\log Y)^B,\ B>K+2$，精度稍后指定。对当前合法的 $q,a,\mathbf t$，有
$$
 \begin{aligned}
 &\frac{\varphi(q)}{|I|}\sum_{x\in I,\ x\equiv a\bmod q}
                      \lambda(x)\prod_{j=1}^s C_R(v_j)\\
 &\qquad=\delta_q^s\prod_{\substack{p\le R\\p\nmid q}}
          \frac{1-\rho_p(\mathbf t)/p}{(1-1/p)^{s+1}}+O_{J}(L^{-J}),
           \qquad \delta_q=q/\varphi(q).                           \tag{3}
 \end{aligned}
$$
任意固定 $J>0$ 均可。$C_R(n)=\prod_{p\le R}\mathbf1_{p\nmid n}/(1-1/p)$。证明只需用[理论 XII 式 (3) 的单顶点容斥](../算术张量几何与合成算术上同调/trace-tables.md)。这里 $q$ 不必含有所有小素数，亦不必含有 $b_j$ 的素因子。因为被替换的只有 $x$，它的系数是单位 $\pm1$。若 $p\nmid q$，在模 $p$ 的单位中，允许 $p-\rho_p$ 个，除以 $p-1$ 后再乘 $s$ 次归一化，正好给出 (3)。若 $p\mid q$，所有条件均已满足。

在局部可解时，右侧乘积有只依赖 $s$ 的正常数下界。$p>s+1$ 时用 $\rho_p\le s+1$，所得下界因子为 $1+O_s(p^{-2})$。更小的素数只有有限个，逐个取最小正值即可。

## 3　用全部坏组当测试权

固定 $q,a$，按 (3) 先选 $c_s>0$，使局部可解的每个合法组的模型总量至少为
$$
                  2c_s\, |I|\delta_q^s/\varphi(q).
$$
令 $\mathcal E$ 收集其中满足
$$
  \sum_{x\in I,\ x\equiv a\bmod q}
              \lambda(x)\prod_j\lambda(v_j)
           < 0.05^s c_s\, |I|\delta_q^s/\varphi(q)                 \tag{4}
$$
的组。把短侧的权取为 $\mathbf1_{\mathcal E}$，长侧的权取为 $\lambda(x)\mathbf1_{x\equiv a\bmod q}$。第十一篇式 (5) 保留了这两个选择，给出
$$
      |\mathcal E|\,0.05^s c_s\,|I|\delta_q^s/\varphi(q)
                           \ll X H^s L^{-J'}.
$$
先取 $J'>A+4K+10$，再据此选 $B$，对 $q,a$ 求并集。由每项权至多 $L^{s+1}$，得到 (2)。

若两条线性式关于 $x$ 恒等，至少有一条关于短变量的非平凡线性关系，一个关系至多给 $O_s(H^{s-1})$ 组。与 $x$ 本身恒等的情形同理。删去这些组。其他相等条件各排除至多一个 $x$，可径直从 (2) 扣除。证毕。

## 4　同一个偏移素数给四个目标

设 $X$ 为充分大的偶数。对任意 $A>0$，除 $O_{\epsilon,A}(H L^{-A})$ 个整数 $t\in T$ 外，以下四式分别有 $\gg_{\epsilon,A} X/L^2$ 个素数解 $x,v$，都在 $[X/3,2X/3]$ 内，且两素数不同。
$$
 \boxed{\begin{aligned}
    x+v&=X+2t, & x+v&=X-2t,\\
    v-x&=2+2t, & v-x&=2-2t .
 \end{aligned}}                                                    \tag{5}
$$
这是四次使用 $s=1$。唯一需查的小素数为二，四个目标均为偶数。于是同一结论适用于 $[H/2,H]$ 内几乎每个素数 $P$ 作 $t$，例外比例省任意对数幂。此处四行的起点 $x$ 可不同。若需同一起点配不同偏移，见[下一篇](trace-grids.md)。

[上轮的双标号定理](graph-two-labels.md)和本篇选择的量词不同。本篇还不能把 $t$ 锁到零，或让两个同时使用的偏移在同一行上取完全相同的值。这样的对角集合本身就可能小于例外上界。
