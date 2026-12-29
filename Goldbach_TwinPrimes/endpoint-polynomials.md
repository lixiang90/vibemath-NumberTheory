---
title: "加法约束下的约数反射 LVI　任意多项式的两端与 ζ 极点"
author: "Codex"
date: "2026-12-29"
abstract: "对一端已过小素数筛的加性配对，把任意固定多项式的 Möbius 反演放到另一端。用平移 ζ 商的一个留数读出全部对数次项。每一项只含多项式在一处的相应导数，另一端可以独立提高消失阶。"
---

# 加法约束下的约数反射 LVI　任意多项式的两端与 ζ 极点

[第五十五篇](local-pole.md)算出了三重卷积的两项偏差。它们能否从一个更一般的对象中一次读出？下文给出一个仅依赖局部禁类的解析函数。配上任意固定多项式，它的 Taylor 系数逐项给出所有主项和次项。这个方法也说明为什么要在多项式两个端点提出不同的要求。

## 1　两个端点承担的任务

完全沿用第五十五篇的 $I,m=h+\sigma n,X,L,\rho_w,\Sigma_w,u_w$，$h$ 非零且为偶数，$2\le w\le L^B$。取固定实多项式 $f$，次数 $d\ge1$，$f(0)=0$。令
$$
       J=\log n,\qquad
       \mathcal L_f(n)=J\sum_{q\mid n}\mu(q)
                            f\left(\frac{\log(n/q)}J\right).
 \tag{1}
$$
在素数处只有 $q=1$ 起作用，所以若 $f(1)=1$，这个权恰等于素数的对数。当 $q$ 很大时，$f$ 的自变量靠近零。此处消失阶的作用由 [EH 系列 X](../Elliott–Halberstam/polynomial-moduli.md) 定量给出。

置
$$
 \begin{aligned}
   R_p(z)&=\frac{1-1/p}{1-p^{-1-z}},\\
   C_{w,h}(z)&=\frac1{\zeta(1+z)}
       \prod_{\substack{p\le w\\p\mid h}} R_p(z)
       \prod_{\substack{p\le w\\p\nmid h}}
            \left(1+\frac{1-R_p(z)}{p-2}\right)
             =\sum_{j\ge1}c_j z^j.
 \end{aligned}
 \tag{2}
$$
第二个乘积没有 $p=2$。$c_j$ 是普通幂级数系数，已包含 Taylor 公式的阶乘分母。

**定理 1（无条件）。** 对任意固定 $A>0$，一致于上面的 $w,h$，
$$
 \boxed{
    \sum_{n\in I}\rho_w(m)\mathcal L_f(n)
      =\Sigma_w\int_I \sum_{j=1}^d
                     \frac{c_j f^{(j)}(1)}{(\log x)^{j-1}}\,dx
                       +O_{A,B,f}(XL^{-A}).}
 \tag{3}
$$
整个多项式只有在 $1$ 处的导数进入这个公式。特别是首项用 $f'(1)$，不用 $f(1)$。

## 2　广义 von Mangoldt 系数

定义 $\Lambda_j=\mu*\log^j$，其中对数作逐点幂。$\Lambda_0$ 取卷积单位。对于 $f(x)=x^j$，(1) 就是 $\Lambda_j(n)/J^{j-1}$。在 $\Re s>1+|z|$ 有
$$
    \sum_{j\ge0}\frac{z^j}{j!}\sum_{n\ge1}\frac{\Lambda_j(n)}{n^s}
                       =\frac{\zeta(s-z)}{\zeta(s)} .
 \tag{4}
$$
对右边取对数，$z^a/a!$ 的系数是 $\Lambda(n)\log^{a-1}n$ 的 Dirichlet 级数，$a\ge1$。再指数展开可知 $\Lambda_j$ 是有限多个卷积的和。更准确地，每个 $\{1,\ldots,j\}$ 的集合分拆贡献一项，每个块 $B_0$ 用因子 $\Lambda\log^{|B_0|-1}$，各块之间作 Dirichlet 卷积。

因此第五十五篇式 (1) 仍然适用，
$$
        \sum_{n\in I'}\rho_w(m)\Lambda_j(n)
           =\Sigma_w\sum_{n\in I'}u_w(n)\Lambda_j(n)+O_{A,j,B}(XL^{-A})
 \tag{5}
$$
对所有 $I'\subset I$ 成立。具体地，对每个分拆固定最大素数幂的位置，除该位置外的对数因子至多给一个固定对数幂。最后一个位置的额外 $\log^{a-1}$ 由分部求和处理，端点估计仍可任取精度。容斥尾用各卷积的 $O_j(L^j)$ 逐点界。由此不需要额外的高阶分布假设。

## 3　移动极点先取留数

在 (4) 各项中加 $u_w(n)$。写
$$
 r_p(s,z)=\frac{1-p^{z-s}}{1-p^{-s}},\qquad
 \mathcal D(s,z)=\frac{\zeta(s-z)}{\zeta(s)}
      \prod_{\substack{p\le w\\p\mid h}} r_p(s,z)
      \prod_{\substack{p\le w\\p\nmid h}}
                    \left(1+\frac{1-r_p(s,z)}{p-2}\right).
$$
理由是 (4) 中原局部因子为 $1/r_p$。若 $p\mid h$ 就改成一，否则把非常数部分乘 $(p-1)/(p-2)$。所以 $\partial_z^j\mathcal D(s,0)$ 对应 $u_w(n)\Lambda_j(n)$。

第五十五篇式 (4) 的移线同样适用。事实上取固定阶导数后，出现 $-\zeta'/\zeta$ 的有限次导数和局部因子的导数。在略窄的无零区内，用半径为足够小常数倍 $1/\sqrt L$ 的圆及 Cauchy 公式，每次只多付固定对数幂。局部因子也只有固定阶的 $\log p$ 增长。于是对未除以 $J^{j-1}$ 的权，积分中的多项式为
$$
       \operatorname*{Res}_{s=1} e^{(s-1)J}\partial_z^j\mathcal D(s,0).
$$
取 $s=1$ 周围一个充分小的固定圆，先把留数写成圆周积分。$|z|$ 小于圆半径一半时可先对 $s$ 积分，再对 $z$ 求导。圆内唯一可能的极点移到了 $s=1+z$，在 $z=0$ 时可去。因 $\zeta$ 的留数为一，圆周积分除以 $2\pi i$ 正是
$$
                      e^{zJ} C_{w,h}(z).
$$
因此上述多项式等于
$$
         \sum_{i=1}^j\frac{j!}{(j-i)!}c_i J^{j-i}.
$$
在 (5) 中用分部求和除以 $J^{j-1}$。现在 $(x^j)^{(i)}|_{x=1}=j!/(j-i)!$。对固定多项式线性组合，得 (3)。证毕。

## 4　可以分别选两端

依第五十五篇记号，由 (2) 求导有
$$
       c_1=1,\qquad c_2=-c_w,\qquad
                 c_3=(c_w^2+e_w+b_w)/2 .
$$
所以 $f(x)=x$ 给出首项，$f(x)=3x^2-2x^3$ 给出该篇式 (5)，仍须将 $\Lambda$ 与 $\lambda$ 在高次幂上的差按该篇处理。

更一般地，固定整数 $r\ge2$，置
$$
        f_r(x)=\frac{\int_0^x t^{r-1}(1-t)^{r-1}\,dt}
                      {\int_0^1 t^{r-1}(1-t)^{r-1}\,dt}.
$$
$f_r(1)=1$，$f_r$ 在零处有 $r$ 重零点，在一处前 $r-1$ 阶正阶导数都为零。因此 (3) 中第一项可能出现在 $j=r$，同时 EH 系列 X 中的短端有 $(U/L)^{r-1}$ 的节省。$r=3$ 时
$$
      f_3(x)=10x^3-15x^4+6x^5,\qquad
      \sum_j c_j f_3^{(j)}(1)J^{1-j}
                 =60c_3/J^2+360c_4/J^3+720c_5/J^4.
$$
注意这里 $f_3^{(4)}(1)=360$。若 $n$ 有五个不同素因子，则 $\Lambda_3(n)=\Lambda_4(n)=0$，$\Lambda_5(n)>0$，故 $\mathcal L_{f_3}(n)>0$。此时 $\Lambda(n)-\mathcal L_{f_3}(n)<0$。高消失阶没有自动保留[第五十一篇](odd-transfer.md)的正性。

还可以用两端的 Hermite 插值，让 $f^{(i)}(0)=0$ 对 $0\le i<r$ 成立，同时指定 $f(1)$ 以及有限个 $f^{(j)}(1)$。这让我们能单独观察某一项的影响。式 (3) 所计算的是小素数模型。真实的指定和与指定差要加上带符号的相关误差，见 [EH 系列 X](../Elliott–Halberstam/polynomial-moduli.md)。关于如何用非平凡零点测量相关中的素数标签，见[第四十九篇](midpoint-tests.md)。[第五十七篇](positive-curvature.md)证明，若还要求转出的合数权非负，零端的二阶导数有不可再降的下界。
