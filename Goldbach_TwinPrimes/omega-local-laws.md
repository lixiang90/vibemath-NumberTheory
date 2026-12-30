---
title: "素因子奇偶性与加法图 IV　逐个次数的统一数量级"
author: "Codex"
date: "2026-12-30"
abstract: "在固定差或指定偶数和上保留至多两个大素因子的第二端。第一端在每个次数直至任意常数倍二重对数上都有同阶上下界。按重数计时，最小允许素数的幂给出截断指数和。"
---

# 素因子奇偶性与加法图 IV　逐个次数的统一数量级

沿用[第三篇](omega-cofactors.md)的 $I,X,h,\sigma,m=h+\sigma n$，$Y=|I|$，$L=\log X,\ \ell=\log L$。始终要求
$$
              m\in E_{0.19},\qquad (nm,h)=1 .
$$
即 $m$ 为素数或两个相异且均超过 $X^{0.19}$ 的素数之积。记 $T_k$ 为满足这些条件且 $\Omega(n)=k$ 的表示数，$T_k^{\rm sf}$ 另要求 $n$ 平方自由。下文按重数计，不把 $\omega$ 与 $\Omega$ 混用。

## 1　一个覆盖稀疏层和中心层的式子

设
$$
  \mathcal U=\frac{Y\mathfrak S(h)}{L^2},\qquad
  H=\sum_{\substack{p\le X\\p\nmid h}}\frac1p,\qquad
  r=\min\{p:p\ {\rm prime},\ p\nmid h\},\qquad l=k-1 .
$$
这里 $H$ 是素数倒数和，与前篇的筛权常数 $H_B$ 无关。$h$ 为偶数，故 $r\ge3$。由素数定理及 $|h|\ll X$，有 $r\ll L$。分开 $p\le L$ 与 $p>L$ 的素因子并用 Mertens 公式，得 $H=\ell+O(\log(2\ell))$，对所有允许的 $h$ 一致。

**定理 1。** 对任意固定 $C>0$，在整个 $1\le k\le C\ell$ 上一致有
$$
 \boxed{\begin{aligned}
 T_k^{\rm sf}&\asymp_C \mathcal U\,\frac{H^l}{l!},\\
 T_k&\asymp_C \mathcal U\,r^{-l}
                       \sum_{i=0}^{l}\frac{(rH)^i}{i!}.
 \end{aligned}}                                                       \tag{1}
$$
常数还可依赖于中央区间的固定参数。两式均为数量级结论，没有把比值断言为趋于一。$k=1$ 给出素数与 $E_{0.19}$ 的配对，不要求 $m$ 为素数。对于任意指定的正偶差或负偶差，只要落在第一篇的区间条件内，同一证明也适用。

平方自由行的阶乘与 Hardy–Ramanujan 型上界有关，参见 [Ford 关于移位素数和筛余集的论文](https://www.ford126.web.illinois.edu/wwwpapers/HR_shift.pdf)。本文下界在存在至多两个大素因子的另一端上证明，所用的核心输入是[小余因子的例外界](omega-cofactors.md)。

## 2　下界所需的不同因子

写 $\eta=1/2500$，选常数 $P_0$ 充分大及 $\delta>0$ 充分小，均可依赖 $C,\eta$。设
$$
        \mathcal P=\{p:P_0<p\le X^\delta,\ p\nmid h,\ p\ne r\},
        \qquad S=\sum_{p\in\mathcal P}1/p=H+O_{C,\eta}(1).
$$
对每个 $0\le i\le l$，有
$$
 \sum_{\substack{d=p_1\cdots p_i\le X^{\eta/2}\\
           p_j\in\mathcal P\ {\rm distinct}\\ p_1<\cdots<p_i}}
                           \frac1d\gg_C \frac{H^i}{i!}.                \tag{2}
$$
$i=0$ 取 $d=1$。证明是按 $1/(pS)$ 独立取 $i$ 次。碰撞概率至多
$$
       \binom i2 S^{-2}\sum_{p>P_0}p^{-2}<1/4.
$$
乘积对数的期望为
$$
   \frac iS\sum_{p\in\mathcal P}\frac{\log p}{p}
                  \le \frac iS(\delta L+O(1)).
$$
故超过 $\eta L/2$ 的概率小于 $1/4$。保留下来的有序选择去掉排列即可。由于 $i=O_C(H)$，$S^i\asymp_C H^i$。这也解释了为何这里必须把 $H$ 中整除移动截距的素数扣掉。

对平方自由行取 $i=l$ 和 $b=d$。第三篇的 $w(b)\ge1$，合格的 $b$ 每个至少给 $0.001\mathcal U/b$ 个点。例外倒数和小于任意固定负对数幂。它可以吸收，因为
$$
               H^l/l!\gg_C L^{-A_C}
$$
对某个固定 $A_C$ 成立，直接用 $l!\le l^l$ 即可。大素数 $q$ 唯一且不整除 $d$，故给出平方自由下界。

对允许重复的行，对每个 $i$ 令 $b=r^{l-i}d$。由于 $r\ll L$，$r^l\le\exp(O_C(\ell^2))<X^{\eta/2}$。各个 $i$ 的整数不重叠，因 $d$ 没有素因子 $r$。先把所有 $i$ 的倒数质量相加，再一次性扣除例外集。总质量至少为
$$
           \gg_C\sum_{i=0}^l r^{-(l-i)}H^i/i!;
$$
它包含 $i=l$ 项，故上述例外估计仍然够用。这证明两条下界。

## 3　按最大素因子分段的上界

每个 $n$ 唯一写成 $bq$，$q=P^+(n)$，允许 $q\mid b$。按
$$
          X^{1/(j+1)}<q\le X^{1/j}
$$
分段。因 $q^k\ge n\ge cX$ 且 $k=O_C(\ell)$，有 $1\le j\le k+1$。此时
$$
  b\ge cX^{1-1/j},\qquad P^+(b)\le X^{1/j},\qquad
  M=X/b\ge X^{1/(j+1)},\quad q\asymp M .
$$
$b=1$ 时最大因子条件视为自动成立。对给定 $(b,h)=1$，上筛两个线性式 $q,h+\sigma bq$，得到
$$
 \#\{q:bq\in I,\ q\ {\rm prime},\ m\in E_{0.19}\}
         \ll\frac{Y}{b(\log M)^2}\mathfrak S(h)w(b)
         \ll \mathcal U (j+1)^2\frac{w(b)}b .                           \tag{3}
$$
这里 $w(b)=\prod_{p\mid b}(p-1)/(p-2)$。

给出 (3) 的初等上筛细节，便于查核系数随 $b,h$ 的一致性。取 $D=M^{1/12},z=M^{1/100}$。允许的素数 $q$ 和 $m$ 都没有小于 $z$ 的素因子。对素数 $p<z$，禁类个数为 $p\mid bh$ 时的一，否则为二。记该数为 $\rho(p)$，$g(p)=\rho(p)/p,\ t(p)=g(p)/(1-g(p))$，对平方自由数乘法延拓。令
$$
 G=\sum_{\substack{d\le D\\p\mid d\Rightarrow p<z\\d\ {\rm squarefree}}}t(d).
$$
用 Selberg 上筛的平方权，也可比较[筛法讲义](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)。在该支撑内，以反演指定
$$
       y_r=\sum_{r\mid d}\xi_d g(d)=\mu(r)t(r)/G .
$$
则 $\xi_1=1,\ |\xi_d|\le1/g(d)\le d$，而
$$
       \sum_{d,e}\xi_d\xi_e g([d,e])=\sum_r y_r^2/t(r)=1/G.
$$
第一等号来自 $1/g((d,e))=\sum_{r\mid(d,e)}1/t(r)$。展开 $\big(\sum_{d\mid qm}\xi_d\big)^2$，逐类计数的总误差 $\ll D^6$，因为每对的类数至多 $[d,e]\le D^2$。以概率 $g(p)$ 独立纳入各 $p<z$，乘积的对数期望至多 $2\log z+O(1)<\tfrac12\log D$。故 $G\ge\frac12\prod_{p<z}(1-g(p))^{-1}$。逐素数比较给出 (3)。误差 $D^6=M^{1/2}$ 由 $M\to\infty$ 一致吸收。

## 4　消去对数分段造成的损失

令 $u=j/L$。由 $b\ge c X^{1-1/j}$，在第 $j$ 段有
$$
       \frac{w(b)}b\ll e^{-j}\frac{w(b)}{b^{1-u}} .                  \tag{4}
$$
对 $p\le X^{1/j},\ p\nmid h$，记 $a_p=p^{-1+u}$。有
$$
       \sum_p w(p)a_p\le H+O(1),\qquad a_p\le e/p .
$$
这是因为 $p^u-1\le e\,u\log p$，$u\sum_{p\le X^{1/j}}(\log p)/p\ll1$，而 $w(p)-1=1/(p-2)$。平方自由时 $\Omega(b)=l$ 的加权和因此至多 $(H+O(1))^l/l!\ll_C H^l/l!$。结合 (3)、(4) 及 $\sum_j(j+1)^2 e^{-j}<\infty$ 就得到第一条上界。

允许重复时，先看大于某个固定 $P_1=P_1(C)$ 的允许素数。以下的不等号 $\preceq$ 表示逐系数不超过。以 $z$ 为形式变量，
$$
 \begin{aligned}
 \prod_{p>P_1}\left(1+w(p)\sum_{d\ge1}(a_pz)^d\right)
    &\preceq e^{Az}\,B(z),\qquad A=\sum_{p>P_1}w(p)a_p,\\
 B(z)&=\prod_{p>P_1}\left(1+w(p)\sum_{d\ge2}(a_pz)^d\right).
 \end{aligned}
$$
所有素数都还受上面的范围与互素条件限制。取 $R=2C+3$，$P_1>2eR$，则 $B(R)\ll_C1$。用 $A\le H+C_1$，$C_1$ 为固定正常数，并对 $i\le l$ 取系数，
$$
  [z^i]e^{Az}B(z)
      \le\frac{(H+C_1)^i}{i!}\,
                 B\big(i/(H+C_1)\big)
      \ll_C H^i/i!.
$$
若 $r>P_1$，这已给出比所需更强的上界。若 $r\le P_1$，所有 $\le P_1$ 的允许素数在总次数 $d\le l$ 上的系数为 $O_C(r^{-d})$。确实，倾斜因子总共至多 $P_1^{ul}=1+o(1)$。先取 $r$ 的幂，其他质数按 $r/p<1$ 求有限个收敛几何级数，每个出现的质数只付一次 $w(p)$。和大素数的界卷积，得到
$$
        \ll_C \sum_{i=0}^l r^{-(l-i)}\,H^i/i!.
$$
再用 (3)、(4) 对 $j$ 求和即得第二条。证毕。

定理把每个奇数层与相邻的偶数层分开。它没有把 $m$ 为素数和半素数两部分分开。[下一篇](omega-transition.md)说明 (1) 在中心窗口、极端次数和带符号的交数上分别意味着什么。
