---
title: "加法约束下的约数反射 II　移动直线上的双截断主项"
author: "Codex"
date: "2026-12-28"
abstract: "在平移和反射两类直线上，给出带平方自由限制的双截断约数和主项。当各截点指数不超过 1−b 时，允许指数和达到 1+δ，其中 δ 小于 2b 和 1/38。估计对线性尺度内的非零移动截距及任意子区间一致，另处理一个截点等于一的边界。"
---

# 加法约束下的约数反射 II　移动直线上的双截断主项

本篇证明[第一篇](divisor-bridge.md)中张量在指定直线上可计算的区域。关键在于截距可以和观测范围一起增长。若把一个只对固定差成立的估计用于 $m=N-n$，隐常数就可能吃掉全部节约。

## 1　结论

固定 $0<c<C$。设 $\sigma=\pm1$，$h$ 是非零整数，$|h|\le 2CX$，$m=h+\sigma n$。令 $I$ 为任意实区间，其上 $cX\le n,m\le CX$，长度用 $|I|$ 表示。令 $L=\log X$，写
$$
 W_s(n)=\sum_{d\mid n}\mu(d)\log_+(n^s/d),\qquad
 K(s,t)=\sum_{n\in I\cap\mathbb Z}\mu^2(nm)W_s(n)W_t(m).
$$
$\log_+ y=\max(0,\log y)$。特别地 $W_1=\Lambda$，$W_0=0$。平方自由限制同时要求两端各自平方自由且互素。记
$$
 \mathfrak S(h)=
 \prod_{p\mid h}(1-1/p)^{-1}
 \prod_{p\nmid h}\frac{1-2/p}{(1-1/p)^2}.
$$

**定理 1。** 固定 $0<b<1/4$ 和 $0<\delta<\min(2b,1/38)$。在下列两类固定参数上，对每个 $A>0$，有
$$
 K(s,t)=|I|\mathfrak S(h)+O_A(XL^{-A}).
 \tag{1}
$$

- 内部取 $0<s,t\le1-b$，$s+t\le1+\delta$。
- 边界取一个参数为一，另一个固定在 $(0,1/2)$。

隐常数可依赖 $c,C,b,\delta,s,t,A$，与 $h,I,\sigma$ 无关。$s=0$ 或 $t=0$ 时直接取零。没有包括 $(1,1)$。本篇允许对任意给定的有限个参数一起用 (1)。误差尺度是 $X$，对很短的 $I$ 不声称相对误差小。

本定理借用本地狄克森两式研究中对 Kloosterman 分数的分段方法。这里用两个独立的截断，单独排除与 $h$ 共享的素因子，并对移动的 $h$ 重证最简频率合并。外部估计为 [Bettin–Chandee 定理 1](https://arxiv.org/pdf/1502.00769#page=2)、[加法大筛](https://kskedlaya.org/ant/chapter-17.html)、[Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chapter-19.html)和经典素数定理。无需假设 GRH、EH 或对素数对的猜想。

## 2　把算术条件和移动截距分开

由于 $(n,m)=(n,h)$，有精确分解
$$
 \mu^2(nm)=1_{(n,h)=1}\mu^2(n)\mu^2(m).
$$
在求和前先把 $d\mid n,e\mid m$ 的约数限制为
$$
                  (de,h)=(d,e)=1 .
 \tag{2}
$$
这在有贡献的行上自动满足。然后把右侧展开为
$$
 \sum_{\substack{k\mid h\\ k\mid n}}\mu(k)
 \sum_{\substack{a^2\mid n\\(a,h)=1}}\mu(a)
 \sum_{\substack{b_1^2\mid m\\(b_1,h)=1}}\mu(b_1).
 \tag{3}
$$
$a,b_1$ 可要求互素。$k$ 是专门为 $p\mid h$ 保留的因子。仅仅把这里的 $k$ 截到对数幂，在移动截距上不能直接给出任意对数节约。

取 $B$ 足够大，$\eta>0$ 稍后取充分小。先截 $a,b_1\le L^B$，再截 $k\le X^\eta$。前一截断时保留精确的互素指示，按[第一篇式 (5)](divisor-bridge.md)的约数矩及 Cauchy，含大平方因子的行总误差为 $O_A(XL^{-A})$。后一个截断漏掉的行须有 $k\mid h,k\mid n,k>X^\eta$，行数 $\ll\tau(|h|)(X^{1-\eta}+1)$。每行所有绝对权之和至多 $X^{o(1)}$。故后者有幂节约。

固定 $k,a,b_1$，设 $q=k a^2 b_1^2$，$n\equiv r\bmod q$ 是 (3) 强制的唯一剩余类。非零权中 $d,e$ 均平方自由，必能写成
$$
 d=d_0 u,\quad e=e_0 v,\qquad
 d_0\mid a,\quad e_0\mid b_1,\quad
 (uv,qh)=(u,v)=1 .
$$
例如若 $p\mid b_1$ 又 $p\mid d$，则 $p\mid h$，与 (2) 矛盾。给定 $u,v$ 后，整数只需满足
$$
 n\equiv r\bmod q,\qquad n\equiv0\bmod u,\qquad
 n\equiv-\sigma h\bmod v .
 \tag{4}
$$
这给出模 $quv$ 的唯一类，记作 $R$。

为了避免把依赖 $n$ 的截点当作常数，可逐项使用
$$
 \log_+(n^s/d)=\int_1^{(CX)^s}1_{d\le z}1_{z\le n^s}\,\frac{dz}{z}
$$
及另一端的同式。固定两个积分变量后，$n$ 仍只被截到某个子区间，$u,v$ 的上界各自独立，积分总质量 $O(L^2)$。因此只须把 (4) 的计数换成长度除以 $quv$，并在两个短约数的系数下求和。以下证明对任意分别依赖于 $u,v$、模长至多一的系数均成立，只要求支撑满足上面的单变量限制，特别是 $u,v$ 平方自由。

## 3　越过乘积临界线

分成 $u\asymp U,v\asymp V$ 的二进盒。令 $D=UV$。若 $U<V$，改以 $m$ 为自变量，此时 $n=-\sigma h+\sigma m$，交换相应角色。于是可设
$$
 U\ge V,\qquad U\ll X^{1-b},\qquad D\ll X^{1+\delta}.
$$
当 $D<X^{1-10\eta}$，逐类取整总误差 $O(D)$ 已足够。其余情形 $D\ge X^{1-10\eta}$。这里 $q\le X^{2\eta}$，$k$ 只有 $\tau(|h|)=X^{o(1)}$ 种，其余外层选择至多对数幂。下面的指数余量先由 $b,\delta$ 确定，$\eta$ 比它们小得多。

### 3.1　非零频率的长度

对所需的子区间，用相对坐标上的光滑函数 $\xi(n/X)$ 代替指示函数。边缘改动宽度 $O(X^{1-10\eta})$，$0\le\xi\le1$，$\xi^{(j)}\ll_j X^{10j\eta}$。可用非负紧支撑光滑卷积，即使区间短于改动宽度也成立。实际和的误差为 $O(X^{1-10\eta+o(1)})$，因为每个整数处只计入约数对。密度和端部误差也只需乘上 $\sum_{u,v}1/(quv)\ll1$。

置 $e(z)=e^{2\pi iz}$，$\widehat\xi(w)=\int\xi(y)e(-wy)\,dy$。Poisson 求和的零频给出所需密度，非零项为
$$
 \frac X{quv}\sum_{j\ne0}
       \widehat\xi\left(\frac{Xj}{quv}\right)e(jR/(quv)).
$$
保留 $|j|\le (D/X)X^{15\eta}$ 即可。事实上用 $r'$ 次分部积分，整个盒中尾和至多常数倍
$D X^{10r'\eta-(15\eta-2\eta)(r'-1)}$，$r'$ 取得充分大便有任意固定幂节约。若上界小于一则无保留项。

由中国剩余定理，横线在所在分母下取逆，
$$
 \frac{R}{quv}\equiv\frac{r\overline{uv}}q
                 -\frac{\sigma h\overline{qu}}v\pmod1 .
 \tag{5}
$$
将 $u,v$ 分到模 $q$ 的剩余类，第一项只给 $j$ 一个相位。分正负号及 $|j|\asymp J$。除去 $X/(qD)$ 后，对三个变量作分部求和，用相对坐标上各变量至多一次的混合导数，代价为 $X^{O(\eta)}$。这来自 $\sup_w |w^i\widehat\xi^{(i)}(w)|\ll_i X^{10i\eta}$，$0\le i\le3$，由对 $y^i\xi(y)$ 分部积分可得。剩余类分组也只损失 $q^2\le X^{4\eta}$。因此只需证明存在 $\kappa=\kappa(b,\delta)>0$ 使
$$
 \begin{split}
 \mathcal B&=\sum_{u,v,j;\ (u,v)=1}
        \alpha_u\beta_v\gamma_j e\left(\frac{\pm jh\overline{qu}}v\right)
        \ll D X^{-\kappa+O(\eta)+o(1)},\\
 &\qquad 1\le J\ll (D/X)X^{15\eta}.
 \end{split}
 \tag{6}
$$
三组系数绝对值不超过一，可任意再截子区间。为免混淆，以下 $X^{O(\eta)}$ 的常数不依赖 $\eta$，分部积分尾估计的常数可以依赖它。

### 3.2　两个长度相近时

因 $\delta<1/38$，存在 $\rho>0$ 使
$$
 J\ll D^{1/39-\rho}
$$
对一切足够小的 $\eta$ 成立。若 $U\le D^{20/39}$，用 Bettin–Chandee 的三线性估计，取 $M\asymp qU,N\asymp V,A'\asymp J,\vartheta=\pm h$，在 $m'=qu$ 以外的系数补零。三个二范数的乘积至多常数倍 $\sqrt{DJ}$。含截距的因子满足
$$
 \left(1+\frac{|h|J}{qD}\right)^{1/2}\ll X^{O(\eta)} .
$$
这里用的是 $|h|\le 2CX$ 和 (6)，没有把 $h$ 当作固定常数。对任意 $\epsilon>0$，所得界为
$$
 |\mathcal B|\ll_\epsilon X^{O(\eta)+O(\epsilon)}
 \left((DJ)^{17/20}U^{1/4}+ D^{7/8}J U^{1/8}\right).
 \tag{7}
$$
第一项在 $J=D^{1/39}$、$U=D^{20/39}$ 时指数恰为 $1$，实际有 $17\rho/20$ 的余量。第二项在该点指数严格小于一。选取充分小的 $\epsilon,\eta$ 即得幂节约。

### 3.3　两个长度相差较大时

设 $U>D^{20/39}$。对固定的平方自由 $v$，把
$$
 g_v(u)=1_{(u,v)=1}\sum_{j\asymp J}\gamma_j
                     e(\pm jh\overline{qu}/v)
       =\sum_{a\bmod v} b_{v,a} e(au/v)
$$
作加法 Fourier 展开。下文将相同的最简频率合并，不能直接把不同 $v$ 当作正交。

将 $a/v$ 约至最简分母 $t$，写 $v=td$，$(t,d)=1$。对固定 $v,t$，将所有这类 $a$ 视作一个系数向量。模 $d$ 的加法频率为零，该分量给 Ramanujan 和 $c_d(j)/d$，因为 $(h q,d)=1$。模 $t$ 上是单位逆元的相位和。由 Parseval，
$$
 \left(\sum_{a:\ v/(a,v)=t}|b_{v,a}|^2\right)^{1/2}
 \ll \frac{\sqrt{1+J/t}}d
             \left(\sum_{j\asymp J}(j,d)^2\right)^{1/2}.
 \tag{8}
$$
具体地，模 $t$ 上的函数在单位 $x$ 处是
$\sum_j\gamma_j(c_d(j)/d)e(\pm jh\overline{qd}\,\bar x/t)$，其余处补零。先把最简分子放宽到全部分子，再把 $\bar x$ 的平方和放宽到所有剩余类，正交条件为 $t\mid j-j'$，因为 $(h,t)=1$。每个 $j$ 的同伴数至多 $O(1+J/t)$。用 $|c_d(j)|\le(j,d)$ 得 (8)。分母一按唯一的零频理解。

当 $t\ge J$，由 $\sum_{j\asymp J}(j,d)^2\ll Jd\tau(d)$，对 $d\asymp V/t$ 使用三角不等式，合并后的二范数 $\ll X^{o(1)}\sqrt{JV/t}$。当 $t<J$，逐个 $j$ 先对模 $t$ 的 Fourier 系数取二范数再相加，用 $\sum_{j\asymp J}(j,d)\ll J\tau(d)$，每个 $d$ 得 $O(J\tau(d)/d)$，合并后为 $JX^{o(1)}$。两步都允许保留 $|\beta_v|\le1$。因此所有最简频率的系数平方和为
$$
                   \ll X^{o(1)}(JV+J^3).
$$
它们的间距 $\gg V^{-2}$。由加法大筛及 Cauchy，
$$
 \frac{|\mathcal B|^2}{D^2}
 \ll X^{o(1)}
 \left(\frac J V+\frac{JV}U+\frac{J^3}{V^2}+\frac{J^3}{D}\right).
 \tag{9}
$$
四项依次用
$$
 \frac J V\ll X^{-b+15\eta},\quad
 \frac{JV}U\ll D^{-\rho},\quad
 \frac{J^3}{V^2}\ll X^{\delta-2b+45\eta},\quad
 \frac{J^3}{D}\ll D^{3/39-1}.
$$
这解释了为何保留 $\delta<2b$ 的条件。不能在长度悬殊的盒中无条件删去 $J^3$ 项。由这些严格余量先定 $\rho$，再取 $\epsilon,\eta$ 足够小，(6) 的估计吸收前述所有损失。合并二进盒，密度替换完成。

## 4　算出内部主项

在连续密度中补回 (3) 的截断。这里给出绝对收敛控制。固定 $a,b_1,k$ 后，$d_0,e_0$ 的选择至多 $\tau(a)\tau(b_1)$。对 $u,v$ 的调和和及两项对数权合计 $O(L^4)$，所以相应密度绝对值至多
$$
 \ll L^4\frac{\tau(a)\tau(b_1)}{k a^2 b_1^2}.
$$
用 $\sum_{k\mid h}1/k\ll L$、$\sum_{k\mid h,\ k>X^\eta}1/k\le X^{-\eta}\tau(|h|)$ 即得所需尾界。先对固定的 $d,e$ 计算 (3) 的完整密度，再对它们作双 Dirichlet 级数。

若 $p\mid h$，局部必须 $p\nmid n$，给因子 $1-1/p$。若 $p\nmid h$，有两个不同的坏类使 $p^2$ 除尽某一端。排除后，$p\mid d$ 或 $p\mid e$ 各自对应密度 $(p-1)/p^2$，不可同时发生。计入 Möbius 符号，得到
$$
 \begin{aligned}
 D_h(z,w)
 &=\prod_{p\mid h}(1-1/p)
   \prod_{p\nmid h}\left(1-\frac2{p^2}
                -\frac{p-1}{p^2}(p^{-z}+p^{-w})\right)\\
 &=\frac{H_h(z,w)}{\zeta(1+z)\zeta(1+w)} .
 \end{aligned}
 \tag{10}
$$
特别地 $H_h(0,0)=\mathfrak S(h)$。设 $H_h=\sum c_h(a,d)a^{-z}d^{-w}$，$\lambda_0=1/\log L$。对足够大的 $X$，有
$$
 \sum_{a,d}|c_h(a,d)|(ad)^{\lambda_0}\ll L^{O(1)}
 \tag{11}
$$
且常数与 $h$ 无关。普通素数的一阶项抵消，局部绝对和为 $1+O(p^{-2+2\lambda_0})$。对 $p\mid h$，为 $1+O(p^{-1+\lambda_0})$。至多 $O_C(L)$ 个不同素因子，把它们按大小用从二开始的连续整数代替，幂和为 $O(\log L)$，足以证明 (11)。

在连续积分的点 $x$ 处置 $y=h+\sigma x$。由[第一篇式 (7)](divisor-bridge.md)的 $M$，所求值为
$$
         \sum_{a,d} c_h(a,d) M(x^s/a) M(y^t/d).
$$
若 $a>X^{s/2}$ 或 $d>X^{t/2}$，由 (11) 损失至多对数幂乘 $\exp(-\min(s,t)L/(2\log L))$。其余项两个 $M$ 可各自按任意对数精度换成一。故积分为 $|I|\mathfrak S(h)+O_A(XL^{-A})$。这证明内部情形。

## 5　一个端点取一

只需证 $s=1,\ 0<t<1/2$，可交换两端。此时第一端是素数对数权。因 $n\asymp X$，$n\mid h$ 的素数只有 $O_C(1/c)$ 个，去掉它们的代价为 $X^{o(1)}$。不再需要对 $k\mid h$ 展开。第二端平方自由条件以 $\sum_{a^2\mid m}\mu(a)$ 截到 $a\le L^B$，尾部如第 2 节。将 $e\mid m$ 限制为 $(e,h)=1$，并取 $(a,h)=1$。

这时 $m\equiv0\bmod v$，$v=[a^2,e]\ll L^{2B}X^t$。对应的 $n$ 在模 $v$ 的一个可逆类中。在这些已限制 $(ae,h)=1$ 的和里补回 $n\mid h$ 的素数，仍只付 $X^{o(1)}$，因为每个这样的 $n$ 最多涉及约数个数的固定次幂。将素数权换成 $\Lambda$ 的误差合计 $\ll X^{1/2+o(1)}$，因为在每个高次素数幂上只涉及约数个数的幂。先用第 2 节的对数积分分离截点，再应用带最大类和最大端点的 Bombieri–Vinogradov 定理。给定 $a,v$，$e$ 是平方自由数，$e$ 在 $p\nmid a$ 处的部分由 $v$ 决定，故最多 $\tau(a)$ 种。这样重复模数只多付对数幂。因 $t<1/2$ 固定，可获得任意对数节约。

密度 $1/\varphi([a^2,e])$ 的尾部按 $e=e_0 e'$、$e_0\mid a$ 分开。用 $\varphi(u)^{-1}\ll (\log(3u))/u$ 和 $\sum_{j\le Z}1/\varphi(j)\ll\log(3Z)$，可补回全部 $a$。在 $p\nmid h$ 处，排除 $p^2\mid m$ 后的总密度是 $1-1/(p(p-1))$。其中 $p\mid m$ 的部分为 $1/(p-1)-1/(p(p-1))=1/p$。因此一变量级数为
$$
 \prod_{p\nmid h}\left(1-\frac1{p(p-1)}-\frac{p^{-w}}p\right)
          =\frac{H_h^*(w)}{\zeta(1+w)},\qquad
           H_h^*(0)=\mathfrak S(h).
$$
同 (11) 和 $M$ 估计给出 (1)。证毕。

## 6　从截点转到区间

若 $J=(u,v]\subset(0,1]$，记
$$
 B_J(n)=W_v(n)-W_u(n)=\log n\int_J\sum_{d\mid n,\ d\le n^x}\mu(d)\,dx .
$$
在 $\mu^2(nm)$ 外权下，它与[第一篇](divisor-bridge.md)的 $\int_J F_n$ 一致。若矩形 $J\times J'$ 的四个顶点都是上述可算点或坐标轴上的点，则
$$
 \sum_{n\in I}\mu^2(nm) B_J(n)B_{J'}(m)
     =\mathbf1_{u=0}\mathbf1_{\inf J'=0}
         |I|\mathfrak S(h)+O_A(XL^{-A}).
 \tag{12}
$$
这是将 (1) 逐端点作差的直接结果。特别地，每个可算矩形的主项只检查它是否触及原点。把主项当作矩形面积乘常数会给出错误的素数对系数。
