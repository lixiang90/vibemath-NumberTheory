---
title: "加法约束下的约数反射 LV　用 ζ 的极点计算三重卷积的两项偏差"
author: "Codex"
date: "2026-12-29"
abstract: "在加性约束的一端只筛小素数，另一端放任意固定阶 von Mangoldt 卷积。无条件求出局部权及全部对数多项式。三重卷积与素数之间的差恰有两项，第一项系数一致为正。给出移动偶数、有限算例和有待控制的中心化相关。"
---

# 加法约束下的约数反射 LV　用 ζ 的极点计算三重卷积的两项偏差

[第五十三篇](splitting-tests.md)有一个数值现象。在 $X=2^{22},\ m=3X-n$ 的实验里，素数配对的归一化总量接近一，第三层只有约 $0.505$。只把 $m$ 改成过小素数筛就能再现差距的大部分。本篇解释这件事。**在小素数模型中，偏差连符号都能统一确定。** 对真实素数仍须估计一项相关。

用 [EH 系列 III](../Elliott–Halberstam/end-remainder.md) 的记号。$I$ 长 $H\asymp X$，$n\in I$ 时 $n,m=h+\sigma n\in[cX,CX]$，$\sigma=\pm1$，$h$ 为非零偶数，允许随 $X$ 变化。取 $L=\log X,\ \ell=\log L$，固定 $B>0$，允许
$$
          2\le w\le L^B,\qquad
          P=\prod_{p\le w}p,\qquad
          \rho_w(m)=\frac P{\varphi(P)}\mathbf1_{(m,P)=1}.
$$
$p$ 始终指素数。用 $\Lambda$ 包含素数幂，$\lambda$ 只取素数上的对数。记
$$
 \Sigma_w=\prod_{\substack{p\le w\\p\mid h}}\frac p{p-1}
       \prod_{\substack{p\le w\\p\nmid h}}\left(1-\frac1{(p-1)^2}\right),
 \quad
 u_w(n)=\mathbf1_{(n,(P,h))=1}
           \prod_{\substack{p\mid n,\ p\le w\\p\nmid h}}\frac{p-1}{p-2}.
$$

## 1　从另一端的小素数筛转到本端的局部权

**定理 1。** 对固定 $k\ge1,\ A>0$ 和任意子区间 $I'\subset I$，有
$$
   \sum_{n\in I'}\rho_w(m)\Lambda^{*k}(n)
       =\Sigma_w\sum_{n\in I'} u_w(n)\Lambda^{*k}(n)
                  +O_{k,A,B}(XL^{-A}).
 \tag{1}
$$
这里 $*$ 是 Dirichlet 卷积。隐常数可依赖固定区间比较常数。右端对 $\sigma$ 已无依赖。以下只用经典分布估计。

**证明。** 对平方自由 $d\mid P$ 置
$$
       g=(h,d),\qquad
       \nu_d(n)=\frac{\mathbf1_{(n,d)=g}}{\varphi(d/g)}.
$$
这是在模 $d$ 对 $n$ 乘一个均匀可逆元后，满足 $d\mid h+\sigma n$ 的概率。对于 $d\le D=\exp(5(B+1)\ell^2)$，可以在所有这些模数的和中把 $\mathbf1_{d\mid m}$ 换成 $\nu_d(n)$。更准确地，
$$
 \sum_{\substack{d\mid P\\d\le D}}
    \left|\sum_{n\in I'}\Lambda^{*k}(n)
                 (\mathbf1_{d\mid m}-\nu_d(n))\right|
                                  \ll_{A,k,B}XL^{-A}.
 \tag{2}
$$

展开为 $k$ 个有序素数幂，指定最大的一个 $v$，并列时按最先出现区分。其余因子乘积记为 $b$，空积为一。于是 $v\gg X^{1/k}$，固定其余因子后，$v$ 落在 $[1,CX/b]$ 的某个区间中。若 $v$ 为高次幂，按每模平凡界，全部损失至多
$$
       \ll_k D L^{k+2}\sum_{b\ll X^{1-1/k}}\sqrt{X/b}
                                      \ll X^{1-1/(2k)+o(1)} .
$$
这里对固定 $b$ 的其余权之和用 $\Lambda^{*j}(b)\le(\log b)^j$（$j\ge1$），由 $\sum_{d\mid b}\Lambda(d)=\log b$ 归纳即得。$k=1$ 时只取 $b=1$。

其余 $v$ 是大于 $D$ 的素数。只有 $(b,d)=g$ 才有贡献，此时 $d\mid m$ 对 $v$ 给出模 $r=d/g$ 的一个可逆类，而 $\nu_d(bv)=1/\varphi(r)$。一个 $r$ 的重数可能很大，故先说明重复求和的代价。对固定 $g\mid(h,P)$ 有 $g\mid b$。在每个 $b$ 上用 [Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chapter-19.html)，对 $r\le D$ 的误差求和，任给 $F>0$ 至多
$$
                           \ll_{F,k,B} (X/b)L^{-F}.
$$
因为 $X/b\gg X^{1/k}$，$D=X^{o(1)}$。该式可取所有端点的上确界，主项用同一区间全部素数权除以 $\varphi(r)$，由素数定理及 $\sum_{r\le D}1/\varphi(r)\ll1+\log D$ 支付替换。小端点处若区间并不全由大于 $D$ 的数构成，先与最大因子给出的下界相交。按其余因子求和只需
$$
 L^{k-1}\sum_{g\mid(h,P)}\sum_{\substack{b\ll X\\g\mid b}}1/b
       \ll L^k\prod_{p\le w}(1+1/p)\ll_B L^k(1+\ell).
$$
这就证明 (2)。若对每个 $b$ 都直接乘以 $\tau(h)$，会损失所需的一致性。

最后用相邻奇偶阶 $2\lceil\ell\rceil,\ 2\lceil\ell\rceil+1$ 的 Bonferroni 截断夹住筛权，涉及的 $d$ 全部小于 $D$。两边都能用 (2)。参考侧的完整容斥可逐素数相乘，
$$
       \frac P{\varphi(P)}\sum_{d\mid P}\mu(d)\nu_d(n)=\Sigma_w u_w(n).
$$
截断尾用 $\sum_{n\le CX}\nu_d(n)\le CX/(g\varphi(d/g))\le CX/\varphi(d)$ 和 $\Lambda^{*k}\ll L^k$。第 $j$ 阶的倒数权总量至多 $(\sum_{p\le w}1/(p-1))^j/j!$，括号内为 $O_B(1+\log\ell)$。尾和即使乘任意固定的对数幂也趋于零。定理得证。

## 2　一个极点给出所有固定层的多项式

记 $a_p(s)=\log p/(p^s-1),\ A(s)=-\zeta'(s)/\zeta(s)$，引入形式参数 $z$，
$$
 \begin{aligned}
 \mathcal F(s,z)&=\exp(zA(s))
        \prod_{\substack{p\le w\\p\mid h}}e^{-z a_p(s)}
        \prod_{\substack{p\le w\\p\nmid h}}
             \left(1+\frac{1-e^{-z a_p(s)}}{p-2}\right),\\
        F_k(s)&=\partial_z^k\mathcal F(s,0),\quad
        P_k(J)=\operatorname*{Res}_{s=1} e^{(s-1)J} F_k(s).
 \end{aligned}
 \tag{3}
$$
式中 $P_k$ 是次数 $k-1$ 的多项式，首项为 $J^{k-1}/(k-1)!$。有
$$
       \sum_{n\in I'}u_w(n)\Lambda^{*k}(n)
                 =\int_{I'} P_k(\log x)\,dx+O_{A,k,B}(XL^{-A}).
 \tag{4}
$$

**证明。** 在 $\Re s>1$，$e^{zA(s)}$ 对应 $\sum_{j\ge0}z^j\Lambda^{*j}/j!$，零次项取卷积单位。乘 $u_w$ 时，若 $p\mid h$ 且 $p\le w$，须把该素数的局部因子改为一。若 $p\nmid h$ 且 $p\le w$，则把非常数部分乘 $(p-1)/(p-2)$。把这两个修正写成原局部因子的倍数，恰为 (3)。因此 $F_k$ 是 (4) 中序列的 Dirichlet 级数。

补充误差的一致性。用[经典 ζ 无零区及对数导数估计](https://kskedlaya.org/ant/chapter-8.html)，在截断 Perron 公式里取 $T=\exp(\sqrt L)$，将实部由 $1+1/L$ 左移到 $1-c_0/\sqrt L$，$c_0>0$ 充分小。矩形内只过 $s=1$。在新竖边和横边上 $A(s)\ll L^{O(1)}$，且对 $p\le w$ 有 $|a_p(s)|\ll\log p/p$。所以 (3) 的每个固定阶导数在 $z=0$ 处都至多为固定对数幂。此处可直接将有限乘积对 $z$ 展开到第 $k$ 阶。

由 $u_w(n)\ll_B(1+\ell)^{O(1)}$，对于半整数端点 $x\asymp X$，截断误差为 $O(XL^{O_k(1)}/T)$。具体地，在 $x/2<n<2x$ 用 $\min(1,CX/(T|n-x|))$ 求和，远处用 $F_k(1+1/L)\ll L^{O_k(1)}$。端点调至半整数对连续主项只损失对数幂。新边上的积分 $\ll XL^{O_{k,B}(1)}e^{-c_1\sqrt L}$，$c_1>0$。两端点的留数之差正是 (4) 的积分。这里 $P_k$ 的系数在取端点差时保持固定。证毕。

## 3　第三层的符号

记 $\gamma_{\rm E}$ 为 Euler 常数，$\gamma_1$ 按 $\zeta(1+v)=1/v+\gamma_{\rm E}-\gamma_1v+O(v^2)$ 定义。置
$$
 \begin{aligned}
 D(s)&= A(s)-\sum_{\substack{p\le w\\p\mid h}}a_p(s)
                    +\sum_{\substack{p\le w\\p\nmid h}}\frac{a_p(s)}{p-2},\\
 D(1+v)&=\frac1v-c_w+e_w v+O_{w,h}(v^2),\\
 c_w&=\gamma_{\rm E}+\sum_{\substack{p\le w\\p\mid h}}\frac{\log p}{p-1}
                -\sum_{\substack{p\le w\\p\nmid h}}\frac{\log p}{(p-1)(p-2)},\\
 b_w&=-\sum_{\substack{p\le w\\p\nmid h}}
                  \frac{(p-1)a_p(1)^2}{(p-2)^2}.
 \end{aligned}
$$
$e_w$ 可按上式计算，$A$ 的一次系数为 $\gamma_{\rm E}^2+2\gamma_1$，$a'_p(1)=-p\,a_p(1)^2$。

**定理 2。** 令 $W_0(n)=2\Lambda^{*3}(n)/\log^2 n$，则
$$
 \boxed{\begin{aligned}
 \Delta_w&:=\sum_{n\in I}\rho_w(m)(\lambda(n)-W_0(n))\\
 &=6\Sigma_w\int_I\left(\frac{c_w}{\log x}
          -\frac{c_w^2+e_w+b_w}{\log^2 x}\right)dx
                +O_{A,B}(XL^{-A}).
 \end{aligned}}
 \tag{5}
$$
这里 $c_w>0.35$。因此对充分大的 $X$ 一致有 $\Delta_w\gg H\Sigma_w/L$。

**证明。** 对 $\log\mathcal F$ 在 $z=0$ 取前三阶导数。第一阶是 $D(s)$，第二阶在 $s=1$ 的值是 $b_w$，第二、三阶在此都正则。因此 $F_3$ 的极部为
$$
       \frac1{v^3}-\frac{3c_w}{v^2}
                +\frac{3(c_w^2+e_w+b_w)}v .
$$
代入 (4) 得 $P_3(J)=J^2/2-3c_w J+3(c_w^2+e_w+b_w)$，同时 $P_1(J)=1$。用 (1) 及分部求和，除以 $\log^2 n$ 时也有任意负对数幂精度。去掉第一层的真素数幂只花 $O_B(\sqrt X L^3)$，即得 (5)。

因 $2\mid h$，有
$$
 c_w\ge\gamma_{\rm E}+\log2-\sum_{p>2}\frac{\log p}{(p-1)(p-2)}.
$$
到 $100$ 的和小于 $0.850$，余下用全部整数和上界 $\int_{100}^\infty(\log t)/(0.97t^2)\,dt<0.058$。于是下界大于 $0.35$。而 $|c_w|\ll_B1+\ell,\ |e_w|+|b_w|\ll_B(1+\ell)^2$，故第二项不能抵消第一项。证毕。

## 4　真实素数还差什么

对真实素数有严格分解
$$
   T_1-\sum_{n\in I}\lambda(m)W_0(n)
      =\Delta_w+
        \sum_{n\in I}(\lambda(m)-\rho_w(m))(\lambda(n)-W_0(n)).
 \tag{6}
$$
最后一项在两端都有符号。[第五十一篇](odd-transfer.md)在指定剩余类的 EH 条件下给出左端为 $o(H\mathfrak S(h))$，这一精度还大于 (5) 可以分辨的量级。若要把 (5) 的第一项转到真实素数上，一个充分条件是把 (6) 末项控制到 $o(H\Sigma_w/L)$。**本文没有得到这个估计。** 而且即使得到，也还要有第三层自身的正下界，才能推出配对下界。

以 [复算程序](verify_splitting.py) 中 $X=2^{22},\ I=(X,2X],\ w=43$ 为例。各项按第五十三篇的同一个有限乘积归一化。

| 目标 | 第一项 | 第二项 | 两项和 | 直接算 $\Delta_w$ | (6) 末项 |
|---|---:|---:|---:|---:|---:|
| $m=n+2$ | 0.166521 | 0.024067 | 0.190589 | 0.190570 | −0.008625 |
| $m=3X-n$ | 0.590046 | −0.088645 | 0.501401 | 0.501507 | −0.003870 |

第二行的 $c_w$ 恰比第一行大 $\log3$，因为素数 $3$ 从不整除 $h$ 改为整除 $h$。这是两种方程在这里表现出不同有限尺度偏差的一个具体来源。表格是数值复算，证明中的隐常数没有在这个尺度上做显式化。

本篇只取 ζ 在 $s=1$ 的极部。[零点系列 II](../zeros-exact-distribution/ordinates-only.md)与[第四十九篇](midpoint-tests.md)给出从非平凡零点读回全部素数标签的另一种办法。两端乘积的残差需要额外分析，不能由一个极点决定。[第五十六篇](endpoint-polynomials.md)把 (5) 推广到任意固定多项式。[EH 系列 X](../Elliott–Halberstam/polynomial-moduli.md)给出从模型回到真实素数时分辨此次项所需的条件。
