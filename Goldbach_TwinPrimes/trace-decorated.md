---
title: "条件配对与素数 X　陈氏换筛中保留任意一批小素数条件"
author: "Codex"
date: "2026-12-30"
abstract: "在给定小模数的一条允许列内，指定每个小素数上至多固定个禁类。证明两种陈氏表示仍有带局部乘积的正比例下界。可以把筛限取到一个随禁类数而定的固定正幂，同时保留十分之一次幂的粗糙度和两个素因子的相对大小。"
---

# 条件配对与素数 X　陈氏换筛中保留任意一批小素数条件

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

[第五篇](trace-rough.md)的下界不自动给出再筛后的下界。若某批表示恰好全挤在新增的禁类中，正密度并不能确保它们会留下。以下重新检查四项陈氏筛估计。重点是换筛前后的天然零类不同，必须计算同一个允许集合在两种单位空间中的质量。

## 1　带局部乘积的下界

设 $X$ 充分大，$L=\log X$。取非零偶数 $h$，$\sigma=\pm1$，$m=h+\sigma p$。设 $I$ 是长度 $Y\asymp X$ 的区间，且对 $p\in I$，有 $cX\le p,m\le(1-c)X$，其中 $c>0$ 固定。两个主要例子为
$$
                 (h,\sigma)=(2,1),\ (X,-1),\qquad
                       I=(2X/5,3X/5],
$$
第二例取偶数 $X$。要求 $p$ 为素数，$m$ 为素数或满足
$$
              m=rt,\qquad X^{1/10}\le r<t,\qquad
              r,t\text{ 为素数},\qquad r\le t^{23/25}.             \tag{1}
$$
这种 $p$ 的集合记为 $\mathcal C$。

对每个素数 $\ell$，令 $B_\ell$ 为 $n(h+\sigma n)\equiv0\bmod\ell$ 的根集，
$$
          b_\ell=|B_\ell|=1+\mathbf1_{\ell\nmid h},\qquad
          V_0(q)=\prod_{\ell\mid q}(1-b_\ell/\ell).
$$
记 $\mathfrak S(h)=\prod_\ell(1-b_\ell/\ell)/(1-1/\ell)^2$，与第五篇一致。固定 $k\ge2,\ K>0$。取 $q\le L^K$，$a\bmod q$ 在每个 $\ell\mid q$ 处均不在 $B_\ell$。对 $\ell\le W,\ \ell\nmid q$ 另指定任意
$$
     B_\ell\subseteq\Omega_\ell,\qquad
         \rho_\ell=|\Omega_\ell|\le k,\quad \rho_\ell<\ell .
$$

**定理 1。** 有 $\kappa=\kappa(k)>0$，使得 $L^{K+1}\le W\le X^\kappa$ 时，满足 $p\equiv a\bmod q$ 以及 $p\bmod\ell\notin\Omega_\ell$ 的 $p\in\mathcal C$ 至少有
$$
 \boxed{\displaystyle
        0.01\ \mathcal U,\qquad
 \mathcal U=\frac{Y\mathfrak S(h)}{qV_0(q)L^2}
           \prod_{\substack{\ell\le W\\\ell\nmid q}}
                    \frac{\ell-\rho_\ell}{\ell-b_\ell}.}            \tag{2}
$$
参数可以随 $X$ 变化，只需满足以上约束。没有规定 $W$ 必须包含所有对数幂，小至一个足够的固定对数幂就可以使用。

由此还可要求任意固定个附加线性式避开所有 $\ell\le X^\kappa$ 的素因子，只要每个素数处的根数符合上述约束。$\kappa$ 的取值以证明简便为主。关于 $p,p+2,p+6$ 的更精细因子数界，见 [Heath-Brown 与 Li 的专门工作](https://arxiv.org/abs/1504.00533)。本篇侧重可任意指定的禁类及其在两次筛法中的共同归一化。

## 2　把小素数与主筛区间分开

沿用第五篇的 $z=X^{1/10}$，$y=X^{1/3}$，$\beta=23/25$。以下各项都保留 $q,a$。在 $\ell\le W,\ \ell\nmid q$ 处取[理论 XIII 式 (2)](../算术张量几何与合成算术上同调/trace-cover.md)的非负权 $A,E$，把 $I_{\rm sm}$ 记为这些禁类的通过指标。选
$$
 \varepsilon=10^{-8},\qquad \chi=10^{-8},\qquad
 \theta_0=1/2-\chi,\quad D=X^{\theta_0},\quad
       \kappa=\frac{\chi}{2(4U+6)}.                               \tag{3}
$$
这里 $U$ 按理论 XIII 式 (4) 的相对精度 $\varepsilon$ 选定，禁类数上界为 $k$。故 $W<z$，且对任意预先指定的固定 $C$，
$$
                 q W^{4U+6}D\le\sqrt X L^{-C}
$$
在充分大的 $X$ 时成立。这个余量用于同时支付小素数条件和后段线性筛的模数。

在第五篇式 (3) 的四项 $S,S_r,T,U$ 中插入 $I_{\rm sm}$，为免与截断阶数混淆，将最后一项记为 $U_2$。第一项和第二项仍只在 $p$ 为素数时读取，筛掉 $m$ 的素因子 $<z$，第二项另要求 $r\mid m,\ z\le r<y$。在插入 $I_{\rm sm}$ 后，后段只需筛 $W<\ell<z,\ \ell\nmid h$。因为 $\ell\le W$ 的零类都已禁去，且 $p\mid h$ 的位置可以删去。$T$ 是 $m=rst,\ z\le r<y\le s\le t$ 的换筛项，$U_2$ 是 $m=rt,\ t^\beta<r\le t$ 的换筛项。它们的因子均为素数。$m$ 含有大素数平方以及 $p\mid h$ 的原始损失为 $O(X/z+\sqrt X+L)=o(\mathcal U)$，因为 (2) 的乘积 $\gg_k(\log(2W))^{-O_k(1)}$。

在第一项用 $I_{\rm sm}\ge A-E$，在另三项的上界中用 $I_{\rm sm}\le A$。替换之后第一项的 $A$ 部分用下筛，$E$ 部分和其余三项用上筛。所有送入线性筛的序列均非负。对 $S$ 可先在原始 $I_{\rm sm}$ 下保留所有 $p$，仅对 $\ell\nmid h$ 的后段素数筛选，最后在原始指标层扣除至多 $O(L)$ 个 $p\mid h$ 的点。因此不需要在这些点上估计容斥多项式的大小。

## 3　关键的两种条件概率

在 $S,S_r$ 中，$p\bmod\ell$ 模型为单位均匀分布。可用的 $\ell-\rho_\ell$ 个类全部是单位。在换筛的 $T,U_2$ 中先不要求 $p$ 是素数。因为 $m$ 的各素因子都超过 $W$，现在 $m\bmod\ell$ 模型为单位均匀分布。映射 $p\mapsto h+\sigma p$ 把原来的 $\ell-\rho_\ell$ 个类双射到同样多的单位类。故两种模型下通过概率均为
$$
                  v_\ell=\frac{\ell-\rho_\ell}{\ell-1}.
$$
更具体地，违反指标在两种模型中都是概率 $(\rho_\ell-1)/(\ell-1)$ 的 Bernoulli 变量。不同素数独立，所以 $A,E$ 的期望在两种模型下也相同。令 $V=\prod_{\ell\le W,\ell\nmid q}v_\ell$，则
$$
          V\le\mathbb E A\le(1+\varepsilon)V,\qquad
                           \mathbb E E\le\varepsilon V .           \tag{4}
$$
在模 $q$ 处，$p$ 和 $h+\sigma p$ 被指定的类都为单位，两种模型均给因子 $1/\varphi(q)$。

对 $Z>W$，新增局部因子可以从天然根集的乘积中分离，具体为
$$
 \begin{aligned}
 &\frac{V}{\varphi(q)}
          \prod_{\substack{W<\ell<Z\\\ell\nmid h}}
                                   (1-1/(\ell-1))\\
 &=\frac1{q V_0(q)}
     \prod_{\substack{\ell<Z\\\ell\nmid h}}(1-1/(\ell-1))
     \prod_{\substack{\ell\le W\\\ell\nmid q}}
                         \frac{\ell-\rho_\ell}{\ell-b_\ell}.
 \end{aligned}                                                     \tag{5}
$$
逐素数检查即可。特别在 $\ell\mid q$ 处，$(1-1/\ell)^{-1}$ 来自选单位类，还要除掉原有的 $(\ell-b_\ell)/(\ell-1)$。这正是 $V_0(q)^{-1}$。由第五篇式 (4)，当 $Z$ 是 $X$ 的固定正幂时，中间一项为 $(1+o(1))e^{-\gamma}\mathfrak S(h)/\log Z$。

## 4　余项的统一核查

仍用[线性筛和陈氏换筛](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)以及[卷积型 Bombieri–Vinogradov 定理 16](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)。后段筛密度是 $\ell\nmid h$ 处的 $1/(\ell-1)$。省去某些素数只使所需线性筛维数上界变小。下面说明，把 $A$ 或 $E$ 吸收进非负序列，余项仍可在任意预定的对数精度下求和。

* 在 $S,S_r$ 中，对后段的每个整除模数 $d$ 展开 $A,E$。所用的小素数模数 $d_0\le W^{4U+6}$。总模数为 $qd_0d$ 或 $qd_0rd$，各部分两两互素。前一项取 $d\le D$，后一项取 $d\le D/r$。$r\mid h$ 且 $p\nmid h$ 时无贡献，故只需核对 $r\nmid h$。$p$ 为大素数，$d_0$ 上的非单位类自动没有贡献。其余均为可逆类，按素数平均定理取主项 $\int_I dt/\log t$ 除以总模数的 Euler 函数。
* 在 $T,U_2$ 中，按第五篇第 3 节以几何网格从外面覆盖。先数素数乘积 $m\in h+\sigma I$，再对 $p=\sigma(m-h)$ 筛 $W<\ell<D^{1/2},\ \ell\nmid h$，水平为 $D$。总模数是 $qd_0d$。$m$ 的各素因子至少为 $z/2$，在 $qd_0$ 处非单位类无贡献。将 $p$ 的类改写为 $m$ 的类，所有其余类可用卷积均值定理。几何盒两边长度参数都超过 $X^{1/10}/3$，对额外互素条件的处理与第五篇相同。未筛总量和覆盖误差按第五篇式 (6) 计算。
* 固定总模数时，小素数部分和后段部分由范围区分，$r$ 若出现则只有有界个选择。每个小模数的类重数至多 $k^{\omega(d_0)}$。余项有平凡界 $O(XL^{C_1}/d_{\rm tot})$，因为素数计数序列的系数至多一，换筛盒内的乘积重数至多六，且 $d_{\rm tot}/\varphi(d_{\rm tot})\ll L$。按[理论 XIII 式 (7)](../算术张量几何与合成算术上同调/trace-cover.md)用 Cauchy 吸收类重数。盒数和线性筛固定精度所需的对数幂预先支付。

换筛主项中的互素总数换为全部总数时，每个乘积 $m$ 所付的误差至多是
$$
       \ll\sum_{\ell\mid m}
           \sum_{\substack{d_{\rm tot}\le\sqrt X\\\ell\mid d_{\rm tot}}}
           \frac{(2k)^{\omega(d_{\rm tot})}}{\varphi(d_{\rm tot})}
       \ll_k X^{-1/10}L^{O_k(1)} .
$$
这里 $\ell\gg X^{1/10}$，把这一素数幂分离后用 Euler 乘积上界。合计可忽略。

因此在所有四项中，后段整除密度乘上同一个小素数质量 $\mathbb E A$ 或 $\mathbb E E$。这个结论来自对非负序列的余项估计，不曾把带符号的模数系数逐项送入不同方向的线性筛。

## 5　保留多少正余量

记 $a_0=1/10$，$f,F$ 为上下线性筛函数中的下函数、上函数，$I_3$ 如第五篇式 (6)。以 (2) 的 $\mathcal U$ 为单位。由 (4)、(5) 和四项估计，下极限至少为
$$
 \begin{aligned}
 &\frac{e^{-\gamma}}{a_0}
        \left(f(\theta_0/a_0)-\varepsilon F(\theta_0/a_0)\right)\\
 &\quad -(1+\varepsilon)
      \left(\frac{e^{-\gamma}}{2a_0}
          \int_{a_0}^{1/3}F((\theta_0-u)/a_0)\frac{du}u
        +\frac{2}{\theta_0}
                    \left(\frac{I_3}{2}+\log(25/23)\right)\right).
 \end{aligned}                                                     \tag{6}
$$
换筛系数 $2/\theta_0$ 用的是 $F(2)=e^\gamma$。所有筛参数都在 $1$ 右侧固定紧区间内。线性筛的辅助精度参数可先固定，再送到极限。

在 $\theta_0=1/2,\ \varepsilon=0$ 时，[有理数复算](trace_chen_bound.py)给出 (6) 至少为 $0.01086225706746$。在 $1.6\le t\le5$ 上，$0\le f,F\le4$，两者均为 $8$-Lipschitz。由初值 $F(t)=2e^\gamma/t$ 在 $1\le t\le3$，$f(t)=0$ 在 $t\le2$，以及 $(tf)'=F(t-1),\ (tF)'=f(t-1)$ 在各自后续范围，逐段即得。利用 $\log(10/3)<2,\ I_3<1$，将 (6) 的变化粗估为 $10^4(\chi+\varepsilon)$ 以下。代入 (3)，仍大于 $0.01$。定理得证。

[下一篇](trace-chen-stars.md)把小素数上的禁类选成多个偏移式的零点，从而能要求同一个陈氏表示再参加多次真素数表示。
