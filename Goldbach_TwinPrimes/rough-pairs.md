---
title: "加法约束下的约数反射 XIV　从两端的粗合数计数估计素数对"
author: "Codex"
date: "2026-12-28"
abstract: "分别在两端筛去小因子，再排除全部素数。给出剩余的非负合数配对数与素数对数之差的双侧界。对每个充分大的偶数和平移差 2，得到一端恰为两个、另一端恰为两个或三个不同素数的乘积的正比例下界，且限制每个素因子的大小。"
---

# 加法约束下的约数反射 XIV　从两端的粗合数计数估计素数对

[第十二篇](prime-switch.md)先固定一个素数端，再对另一端作筛。这里把同一个筛法分别用在素数行、指定的合数行和需要扣除的其余合数行。这样可以比较两种互不相交的配对计数，一种要求两端都为素数，另一种要求两端都为合数。后一种计数的每项都是正的，还可以预先规定素因子个数的上限。

## 1　逐个目标上的结论

取 $m=h+\sigma n$，$\sigma=\pm1$，$h$ 为非零偶数，$|h|\le 2CX$，$n\in I$，$|I|\asymp X$，$cX\le n,m\le CX$，其中 $0<c<C$ 固定。写
$$
 \begin{aligned}
 \Phi(A,B)&=\sum_{\substack{n\in I\\(n,m)=1}} A(n) B(m),\qquad
 \lambda(n)=\mathbf1_{n\ {\rm prime}}\log n,\qquad T=\Phi(\lambda,\lambda),\\
 S&=|I|\mathfrak S(h),\qquad
 \mathfrak S(h)=\prod_{p\mid h}(1-1/p)^{-1}
              \prod_{p\nmid h}\frac{1-2/p}{(1-1/p)^2}.
 \end{aligned}
$$
本篇及以下两篇均将互素条件放入 $T$。与前文包含对角线的定义至多相差一次素数自配对，代价 $O(\log^2 X)$。$S\gg X$。

设 $P^-$ 为最小素因子，$\omega$ 计不同素因子。以下整数都在上述尺度内。用 $\mu^2$ 排除平方因子。对实数 $u\ge4$ 和整数 $k\ge2$ 记
$$
 \begin{aligned}
 L_u(n)&=\mu^2(n)\log n\,\mathbf1_{P^-(n)>n^{1/u}},\\
 A_{u,k}(n)&=L_u(n)\mathbf1_{2\le\omega(n)\le k},\qquad
 R_{u,k}(n)=L_u(n)\mathbf1_{\omega(n)>k},\\
 M_{k,l}(u,v)&=\Phi(A_{u,k},A_{v,l}).
 \end{aligned}
$$
粗数指没有小素因子的整数。此处只要 $L_u(n)\ne0$，就有 $\omega(n)<u$。特别地，$L_u=\lambda+A_{u,k}+R_{u,k}$。$M$ 的每一端都排除了素数。

**定理 1。** 对充分大的 $X$，取 $k=3,l=2$。下表给出的全是 $M_{3,2}(u,v)-T$ 的下界。第一端为两个或三个不同素数的乘积，第二端为两个不同素数的乘积。

| 目标范围 | 第一端因子均大于 | 第二端因子均大于 | 下界 |
|---|---|---|---:|
| 所有允许的截距 | $n^{0.169}$ | $m^{0.169}$ | $0.007 S$ |
| 所有允许的截距 | $n^{3/26}$ | $m^{0.231}$ | $0.027 S$ |
| 固定非零偶数差 | $n^{0.176}$ | $m^{0.176}$ | $0.017 S$ |
| 固定非零偶数差 | $n^{3/26}$ | $m^{1/4}$ | $0.025 S$ |

例如，给定充分大的偶数 $N$，取 $X=h=N,\ \sigma=-1,\ I=(N/3,2N/3]$。由第一行和 $T\ge0$，有 $\gg\mathfrak S(N)N/\log^2 N$ 个有序分拆，所有因子都满足表中第一行。差为 $2$ 时，取 $I=(X,2X],\ h=2,\ \sigma=1$，第三行给出 $\gg X/\log^2 X$ 对。交换端点可改变预先指定的半素数端。没有要求第一端也恰好有两个因子。

[第十五篇](finite-detector.md)改用 $k=l=4$，由同一个双侧界得出原问题的充分条件。[第十六篇](rough-reflection.md)允许带符号的权，再从两端排除半素数。下文的参数旨在将计算与证明完整列出，不主张文献优先权或最优性。

## 2　体积与线性筛函数用同一列数表示

定义 $b_1(w)=1$ 对 $w\ge1$ 成立，$w<1$ 时为零。对 $j\ge2$ 置
$$
 b_j(w)=
 \begin{cases}
 0,&w\le j,\\
 \displaystyle\int_j^w\frac{b_{j-1}(x-1)}{x-1}\,dx,&w>j .
 \end{cases}
 \tag{1}
$$
那么 $b_2(w)=\log(w-1)$ 对 $w\ge2$ 成立。记
$$
 \begin{aligned}
 B(w)&=\sum_{j\ge1} b_j(w),&
 a_k(w)&=\sum_{2\le j\le k} b_j(w),&
 r_k(w)&=\sum_{j>k} b_j(w),\\
 f_d(w)&=\frac2d\sum_{j\ {\rm even}}b_j(dw),&
 F_d(w)&=\frac2d\sum_{j\ {\rm odd}}b_j(dw).
 \end{aligned}
 \tag{2}
$$
求和从正整数开始，每个和都是有限的。无下标的 $f,F$ 在本组稿件中表示 $d=1/2$ 的归一化系数。它们的自变量是粗数参数 $w$。

**体积解释。** 对 $j$ 个因子的对数占比 $x_i$，有
$$
 b_j(w)=\frac1{j!}
       \int_{\substack{x_1+\cdots+x_j=1\\x_i>1/w}}
          \frac{dx_1\cdots dx_{j-1}}{x_1\cdots x_j}
       =\frac1{(j-1)!}
       \int_{\substack{t_1,\ldots,t_{j-1}\ge1\\\sum t_i\le w-1}}
              \prod_{i<j}\frac{dt_i}{t_i}.
 \tag{3}
$$
这里 $j\ge2$。在第一式分子乘上 $\sum x_i=1$，各项由对称性相等，约去 $x_j$ 再令 $t_i=wx_i$ 得第二式。对第二式按边界 $\sum t_i=w-1$ 求导，或先写成最后一个变量的迭代积分再求导，所得导数为 $b_{j-1}(w-1)/(w-1)$。这验证了 (1)。

按[第十二篇第 3 节](prime-switch.md)的素数定理计算，在任一长度 $\asymp X$ 的允许区间 $J$ 上，
$$
 \sum_{n\in J}L_w(n)\mathbf1_{\omega(n)=j}
              =|J| b_j(w)+o(X).
 \tag{4}
$$
$w$ 与 $j$ 在这里固定。固定前 $j-1$ 个因子，用素数定理计最后一个，再对前面的因子作素数倒数积分，就得到 (3)。所有对数占比都远离零，边界可用任意细的固定网格从两侧夹住。重复素因子产生的项有幂节约。$j=1$ 即素数定理。

**筛函数解释。** 按 [Tao 讲义式 (6)、(7) 与定理 2](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)，以 $D=X^{d-\epsilon}$ 为水平，筛至 $X^{1/w}$，筛参数趋向 $dw$，这里先令 $X\to\infty$，再令 $\epsilon\downarrow0$。通常的下、上筛函数在 $s=dw$ 处分别等于
$$
 \frac{2e^{\gamma_{\rm E}}}{s}\sum_{j\ {\rm even}} b_j(s),
 \qquad
 \frac{2e^{\gamma_{\rm E}}}{s}\sum_{j\ {\rm odd}} b_j(s).
$$
由 (3) 换元就可核对。局部乘积给出 $e^{-\gamma_{\rm E}}w\mathfrak S(h)/\log X$，再乘回筛出一端的对数，得到 (2) 的归一化。以下仅用 $dw\ge2$。在端点 $dw=2$，下界取零，上界可将筛限缩至 $\sqrt D$。

## 3　同一端可以先规定因子类型

称 $P$ 为一类对数权，若它在平方自由整数上等于 $\log n$ 乘一个非负有界函数，且只涉及固定个数的素因子，所有素因子都 $\gg X^\alpha$，$\alpha>0$ 固定。这里的函数取固定有限个值，每个取值所对应的有序因子指数落在有限个多面体中。用 $\beta(P)$ 表示按 (3) 和这些系数求得的质量。对有序区域不再除以 $j!$。允许用 $\log X$ 代替 $\log n$ 作指数分母，只要边界在极限单纯形上为零测集。也允许素数权 $\lambda$，其质量为一。

**引理 2。** 对 $w\ge4$ 固定，
$$
 f(w)\beta(P)-o(1)
       \le \frac{\Phi(P,L_w)}S
       \le F(w)\beta(P)+o(1).
 \tag{5}
$$
两端可交换。若 $P=\lambda$ 且 $h$ 固定，可将 $f,F$ 同时换为 $f_{4/7},F_{4/7}$。还会用到
$$
                \Phi(P,\lambda)\le (4\beta(P)+o(1))S.
 \tag{6}
$$

**证明。** 先分成非负常数乘指示的各项。在 $P$ 端加 $(n,h)=1$。要筛 $m$ 上的素数 $\ell$，只需考虑 $\ell\nmid h$，对应的可逆剩余类是 $n\equiv-\sigma h\bmod\ell$。对非素数类用[第十一篇式 (4)](profile-transfer.md)的卷积分布引理。固定除最大素因子外的乘积后，剩下的最大素因子在有界个区间上取值。该乘积和最大素因子都至少为 $X^{\alpha/2}$，素因子个数有固定上限，符合引理条件。对素数类用 [Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chapter-19.html)。

对平方自由模数 $d_0$，$(d_0,h)=1$，去掉平均项中的 $(n,hd_0)=1$ 至多多算 $O_P(X^{1-\alpha}\log X/\varphi(d_0))$，因为 $hd_0$ 只有有界个这么大的素因子。可将 $\alpha$ 略微减小。局部密度因此为 $1/\varphi(d_0)$。在平均项中保留实际的 $\sum P(n)$，直到完成筛法才用 (4)。将 (4) 的误差逐模数相加并不足够。

由[第十二篇第 2 节](prime-switch.md)，一维线性筛的乘积估计对偶数 $h$ 一致。采用绝对余项时，可按该节对整除 $h$ 的奇素数附加独立二值变量，再除去相同的乘积，余项只多付固定对数幂。对筛出的 $m$，先用 $X^{1/w}$ 作界，或用 $(cX)^{1/w},(CX)^{1/w}$ 两侧夹逼。后者直接给出 $m^{1/w}$ 的条件。剔除平方因子所损失的整数个数为 $O_w(X^{1-1/w})$，权可多付对数幂。用 $\log m=(1+O(1/\log X))\log X$ 和第 2 节的归一化，得到 (5)。(6) 由素数包含在 $L_4$ 内且 $F(4)=4$ 得到。

固定差的素数行改用 [Bombieri–Friedlander–Iwaniec 分布定理和 Iwaniec 良分解筛，见 Lichtman 定理 2.2、2.10](https://arxiv.org/pdf/2109.02851v2#page=8)。限于与 $h$ 互素且素因子小于筛限的数可用完全乘性处理。回到平方自由模数时，按[第十二篇第 5 节](prime-switch.md)处理分解中含大素数平方的支撑。这里上界与下界都只用 $4/7$。固定筛精度后令 $X$ 趋于无穷，再令精度误差和水平损失趋零。该输入没有施加到合数行，也没有施加到随 $N$ 增长的截距。证毕。

## 4　保留被扣除的素数对项

**定理 3。** 取 $u,v\ge4$ 与 $k,l\ge2$ 固定。所有目标可取 $d=1/2$，固定非零偶数差还可取 $d=4/7$。有
$$
 \boxed{\displaystyle
       G_- - o(1)\le\frac{M_{k,l}(u,v)-T}{S}
                          \le G_+ +o(1)}
 \tag{7}
$$
其中
$$
 \begin{aligned}
 G_-&= f(u)a_l(v)-F_d(v)-F(v)r_k(u),\\
 G_+&= F(u)a_l(v)-f_d(v)+4r_l(v).
 \end{aligned}
 \tag{8}
$$
取定各参数后，误差对第 1 节允许的区间一致。选择 $d=1/2$ 时还对截距一致。

**证明。** 为缩短式子，暂记 $A=A_{u,k}$，$B=A_{v,l}$，$R=R_{u,k}$，$D=R_{v,l}$。精确展开得
$$
 \begin{aligned}
 M_{k,l}(u,v)
    &=\Phi(L_u,B)-\Phi(\lambda,B)-\Phi(R,B),\\
 \Phi(\lambda,B)
    &=\Phi(\lambda,L_v)-T-\Phi(\lambda,D).
 \end{aligned}
$$
所以
$$
     M_{k,l}(u,v)-T
     =\Phi(L_u,B)-\Phi(\lambda,L_v)
          +\Phi(\lambda,D)-\Phi(R,B).
 \tag{9}
$$
由 (5)，第一项在 $f(u)a_l(v)S$ 与 $F(u)a_l(v)S$ 之间，第二项去掉负号后在 $f_d(v)S$ 与 $F_d(v)S$ 之间，均允许 $o(S)$。末尾相减的两个配对和各自非负，且
$$
 \begin{aligned}
  \Phi(\lambda,D)&\le(4r_l(v)+o(1))S,\\
  \Phi(R,B)&\le\Phi(R,L_v)\le (F(v)r_k(u)+o(1))S.
 \end{aligned}
$$
对下界只扣最后一项，对上界只加倒数第二项，得到 (7)。证毕。

定理 1 取 $k=3,l=2$，有 $a_l(v)=\log(v-1)$。[第十八篇](rough-tests.md)用带余项的有理数计算验证四个 $G_-$ 分别大于 $0.00738,0.02718,0.01780,0.02570$，按第 1 节表格的顺序排列。留下固定正余量吸收 $o(1)$ 即可。

## 5　能从这个比较中得到什么

(9) 中同一个 $T$ 带正号回到 $M$。下界 $G_->0$ 保证每个目标有许多指定合数对。要由合数对反推素数对，必须使用另一侧的 $G_+$。例如第一行的 $G_+$ 约为 $6.6001$，而该行两类合数的单变量质量乘积约为 $3.5891$。即使合数对完全服从这个乘积预测，也不足以跨过上界给出的门槛。

这就是[下一篇](finite-detector.md)把两端的因子个数上限同时提高到四的原因。能否跨过门槛，取决于筛误差和被删去的合数总量。简单地增加配对个数并不能保证有效。
