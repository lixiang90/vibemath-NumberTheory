---
title: "从素数分布到因子分拆 II　带标记的 Selberg 恒等式与短余因子"
author: "Codex"
date: "2026-12-29"
abstract: "固定一个乘数，在移动偶截距的两条线性式上研究广义 von Mangoldt 权。对 Möbius 反演中余因子短的一端给出带避筛条件的绝对均值界。另一端只留下指定剩余类的素数分布误差，允许在同一公式中选择不同的分布水平。"
---

# 从素数分布到因子分拆 II　带标记的 Selberg 恒等式与短余因子

[第一篇](anchor-pairs.md)讨论测量等差数列误差需要哪些零点信息。现在反过来问，即便这些误差很小，它能怎样限制哥德巴赫或孪生素数问题中的失败方式？

基本操作是指定 $n$ 的一个因子 $b$，再考察 $r=n/b$。若 $r$ 是素数，它给出一个大因子。若 $r$ 是两个素数的积，同样的总对数被分成两份。对这两种情形的适当加权和，分布误差的作用可以直接计算。

## 1　无条件估计

沿用[加性系列 XLII](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/slope-balance.html)的约定。取 $0<c<C$ 固定，实区间 $I$ 长 $H\asymp X$，当 $n\in I$ 时
$$
              n,\quad m=h+\sigma n\in[cX,CX],
    \qquad \sigma=\pm1,\quad 0\ne h\in2\mathbb Z.
$$
$h$ 可变。$p,s$ 指素数。写 $L=\log X,\ \ell=\log L$，用 $\lambda(p)=\log p$，在非素数上 $\lambda=0$。$\Lambda$ 包括所有素数幂。定义
$$
 \begin{aligned}
 \Sigma&=\mathfrak S(h)=
 \prod_{s\mid h}(1-1/s)^{-1}\prod_{s\nmid h}(1-1/(s-1)^2),\\
 S&=H\Sigma,\qquad a(b)=\prod_{s\mid b,\ s>2}\frac{s-1}{s-2},
 \qquad B_b=\frac{S a(b)}b\quad((b,h)=1),\\
 E_q(h)&=\sup_{J\subset[cX,CX]}
  \left|\sum_{\substack{m\in J\\m\equiv h\bmod q}}\lambda(m)
                         -\frac{|J|}{\varphi(q)}\right|
                         \quad ((q,h)=1).
 \end{aligned}
 \tag{1}
$$
$J$ 取任意区间，$|J|$ 为实长度。$\Sigma\ge\mathfrak S(2)>0$。下文 $b$ 是正整数，$(b,h)=1$。参数为
$$
                  y=X/b,\qquad L^3\le Y\le y^{1/100},
             \qquad U=\log Y,\qquad M=\log y.
$$
所以 $m$ 大于任何 $d\le C X/\sqrt Y$。用 $*$ 表示 Dirichlet 卷积。两次用 $\mathbf1*\Lambda=\log$ 或对其作对数微分，得到
$$
          \Lambda_2=\mu*\log^2=\Lambda\log+\Lambda*\Lambda .
 \tag{2}
$$
这里 $\log^2$ 是逐点平方，$\Lambda\log$ 是逐点乘积。

**定理 1。** 有绝对的固定幂 $D$，使
$$
 \boxed{\begin{aligned}
 \sum_{br\in I}\lambda(h+\sigma br)\Lambda_2(r)
    &=2B_b\log y+O\left(B_b\frac L M U+\frac H b(1+\ell)^D\right)\\
    &\quad+O\left(M^2\!\!\sum_{\substack{d\le Cy/\sqrt Y\\(d,h)=1}} E_{bd}(h)\right).
 \end{aligned}}
 \tag{3}
$$
常数可依赖区间的固定比较常数。可在求和前为每个 $b$ 单独选择 $Y$。当 $y\ge X^\delta,\ Y=X^\varepsilon,\ 0<\varepsilon<\delta/100$ 时，第一行误差至多 $O_\delta(\varepsilon B_b L)+o(B_b L)$。第二行须在对 $b$ 求和之后控制。

这是一条广义 von Mangoldt 权的渐近筛估计。相关原理见 [Friedlander 与 Iwaniec](https://www.numdam.org/item/ASNSP_1978_4_5_4_719_0.pdf)及 [Ford 对 Bombieri 渐近筛的说明](https://ford126.web.illinois.edu/wwwpapers/asymsieve.pdf)。这里给出直接证明，以便同时处理随目标改变的局部因子、余因子截断和下一篇所需的附加避筛。

## 2　一个上界筛

从至多 $C_1 y/j$ 个连续整数中，对每个素数 $s\le z_0=y^{1/100}$ 排除 $\nu(s)\le2$ 个类，$\nu(s)<s$。若 $j\le\sqrt{Cy}$，剩余个数
$$
                  \ll\frac yj\prod_{s\le z_0}(1-\nu(s)/s).
 \tag{4}
$$
给出常数一致的证明。忽略 $\nu(s)=0$ 的素数。在余下素数生成的平方自由整数上乘性延拓 $g(s)=\nu(s)/s,\ k(s)=g(s)/(1-g(s))$。令 $D_0=y^{1/10},\ G=\sum_{d\le D_0} k(d)$。以概率 $g(s)$ 独立选取各素数，乘积的对数期望至多 $2\log z_0+O(1)$。Markov 不等式给出
$$
            G\ge\tfrac12\prod_{s\le z_0}(1-g(s))^{-1}.
$$
只取 $d\le D_0$，由三角方程
$$
       \sum_{d:\,v\mid d}l_d g(d)=\mu(v)k(v)/G
$$
确定 $l_d$。反演得 $l_1=1,\ |l_d|\le k(d)/g(d)\le 3^{\omega(d)}$。对整数 $u$，把每个 $s\mid d$ 处均命中禁类的 $l_d$ 相加后平方。幸存者上取一。展开后密度的二次型为
$$
 \sum_{d,e}l_dl_e g([d,e])
 =\sum_v\frac1{k(v)}
    \left(\sum_{v\mid d}l_dg(d)\right)^2=\frac1G ,
$$
因为 $1/g((d,e))=\sum_{v\mid(d,e)}1/k(v)$。中国剩余定理给出的总计数误差为 $O(D_0^{2+o(1)})$，由 $y/j\gg\sqrt y$ 和 Mertens 乘积界可吸收。证毕。

特别地，同时筛 $p,h+\sigma bp$，在 $s\mid bh$ 处仅禁一类，其他处禁两类。加上对数权即得
$$
             \sum_{bp\in I}\log p\ \lambda(h+\sigma bp)
                        \ll B_b L/M .
 \tag{5}
$$
这里仅需 $y$ 充分大。大于 $z_0$ 的局部因子积从下方有正常数界。

## 3　短余因子的绝对均值

令 $F$ 是支撑于 $[-2,1]$ 的固定光滑函数，$i\ge1$。设
$$
       D_{i,F}(r)=U^i\sum_{d\mid r}\mu(d)
                           F\left(\frac{\log(r/d)}U\right).
$$
再取任意素数集 $\mathcal P\subset(Y,z_0]$，记 $P_\mathcal P=\prod_{s\in\mathcal P}s$，
$V_\mathcal P=\prod_{s\in\mathcal P}(1-1/s)$。空集允许。

**引理 2。** 有
$$
 \begin{aligned}
  \sum_{\substack{br\in I\\(r,P_\mathcal P)=1}}
       \lambda(h+\sigma br)|D_{i,F}(r)|
       &\ll_F B_b(L/M)U^{i-1}V_\mathcal P,\\
  \sum_{\substack{br\in I\\(r,P_\mathcal P)=1}}|D_{i,F}(r)|
       &\ll_F (H/b) U^{i-1}V_\mathcal P .
 \end{aligned}
 \tag{6}
$$
同样适用于支撑和各阶光滑界一致的一族 $F$，甚至允许每个 $r$ 选择其中一个函数。

**证明。** 令 $c_r=r/\operatorname{rad}(r)$。非零的 Möbius 项中 $r/d=c_r e$，$e$ 遍历 $\operatorname{rad}(r)$ 的约数。可先删去 $e$ 中含有 $s>Y$ 的项。取 Fourier 反演，$c_r$ 只产生模一因子，因而
$$
 |D_{i,F}(r)|\le\frac{U^i}{2\pi}\int_{\mathbb R}|\widehat F(t)|
    \prod_{\substack{s\mid r\\s\le Y}}\min(2,|t|\log s/U)\,dt .
 \tag{7}
$$
变动的 $F$ 用一致的快速衰减上界。不能一开始把所有因子都换成二。

固定 $t$，置 $z=\exp(U/(1+|t|))$。对 $s\le z$ 保留 $w_s=|t|\log s/U\le1$，对 $z<s\le Y$ 用二。后者的积至多
$$
     2\!\!\sum_{\substack{j\mid r,\ j\le\sqrt{Cy}\\
                        s\mid j\Rightarrow z<s\le Y}}\mu^2(j),
$$
因为子集和补集的两个乘积至少有一个不超过 $\sqrt{Cy}$。对每个 $j$ 写 $r=ju$。若 $(j,h)>1$，第一行无贡献。否则按以下方式在 $u$ 上使用 (4)。

* 在 $s\le z_0$ 处要求 $h+\sigma bju\not\equiv0\bmod s$。若 $s\mid bj$，这一条自动满足。
* 在 $s\le z$ 处以概率 $1-w_s$ 独立加禁 $u\equiv0\bmod s$。这给出所需乘积权的期望。
* 在 $s\in\mathcal P$ 处总加禁 $u\equiv0\bmod s$。

偶数 $h$ 保证在二处至多禁一类。先对每次选择用 (4)，再取期望。对 $s\le z,\ s\nmid hbj$，平均因子为 $1-(2-w_s)/s$，至多 $(1-1/s)^2(1+O(w_s/s))$。若 $s\mid bj$，平均因子是 $1-(1-w_s)/s$，相对于前式的平方基准只需多付一次 $s/(s-1)$，再乘 $1+O(w_s/s)$。若 $s\mid h$，禁类重合。由 $\sum_{s\le z}w_s/s\ll1$，这些修正的总量至多常数倍的 $\Sigma a(bj)$。在 $z<s\le z_0$ 对应的基准是 $1-1/s$，若 $s\in\mathcal P$ 再乘 $1-1/s$。附加禁类在 $s\mid h$ 时重合的损失至多
$\prod_{s\mid h,\ s>Y}(1-1/s)^{-1}\ll1$，用了 $Y\ge L^3$。

乘回 $\lambda\ll L$，第一行中该 $j$ 的贡献，在外侧 $U^i$ 和 Fourier 权之外，至多
$$
         \ll B_b\frac{a(j)}j\frac{L\,V_\mathcal P}{M\max(1,\log z)} .
$$
若不筛 $h+\sigma bju$，同一计算给出 $O((H/bj)V_\mathcal P/\max(1,\log z))$。最后
$$
    \sum_j\frac{\mu^2(j)a(j)}j
        \le\prod_{z<s\le Y}(1+a(s)/s)\ll 1+|t|,
       \qquad
    1/\max(1,\log z)\le(1+|t|)/U .
$$
在这里的和中 $j$ 仅用该区间的素数。代入 (7) 即得 (6)。证毕。

## 4　长余因子的连续主项

取光滑函数 $\chi$ 支撑在 $[-2,1]$，在 $[0,1/2]$ 恒等于一。对 $v\ge0$ 令 $f(v)=v^2(1-\chi(v/U))$，对 $v<0$ 令 $f(v)=0$。有 $\|f''\|_\infty\ll1$。从 (2) 中删去 $D_{2,F}$，$F(x)=x^2\chi(x)$，由 (6) 代价已在 (3) 中。余下
$$
 \sum_{d\le Cy/\sqrt Y}\mu(d)
       \sum_{\substack{n\in I\\bd\mid n}}
            \lambda(h+\sigma n) f(\log(n/(bd))).
$$
若 $(d,h)>1$，内和为零。否则将内和换为
$\int_I f(\log(t/(bd)))\,dt/\varphi(bd)$。被积函数的上界和总变差为 $O(M^2)$，故分部求和的误差给出 (3) 第二行。

为以后使用，给出更一般的主项公式。令 $f$ 在负轴为零，二阶导数有界，$x$ 为实数。则
$$
 \sum_{(d,h)=1}\frac{\mu(d)}{\varphi(bd)}f(x-\log d)
   =\frac{\Sigma a(b)}b f'(x)
     +O\left(\frac{(1+\ell)^D}b\|f''\|_\infty\right).
 \tag{8}
$$
先算没有局部修正的和。经典素数定理的 Möbius 余项给出
$$
 \sum_{j\ge1}\frac{\mu(j)}j=0,\qquad
 \sum_{j\ge1}\frac{\mu(j)\log j}j=-1,\qquad
 \sum_{j\le e^v}\frac{\mu(j)}j\ll_A(1+v)^{-A}\quad(v\ge0).
$$
第二式也可由 $1/\zeta(1+s)$ 在零处的一阶项得到。对 $f(x-v)-f(x)+vf'(x)$ 分部求和，其导数的模至多 $v\|f''\|_\infty$。因此
$$
       \sum_{j\ge1}\frac{\mu(j)}j f(x-\log j)
                = f'(x)+O(\|f''\|_\infty)
$$
一致于 $x$。

提取 $1/\varphi(b)$ 后，(8) 左边的系数有 Dirichlet 级数 $G(s)/\zeta(1+s)$，其中
$$
 G(s)=\prod_p\frac{1-u(p)p^{-1-s}}{1-p^{-1-s}},\qquad
 u(p)=\begin{cases}0&p\mid h,\\1&p\mid b,\\p/(p-1)&p\nmid bh.\end{cases}
$$
若 $G(s)=\sum g(j)j^{-s}$，则 $\sum |g(j)|(1+\log j)\ll(1+\ell)^{D-1}$，增大固定 $D$ 即可。事实上 $p\nmid bh$ 处的非常数项绝对和为 $1/(p-1)^2$，对数矩为 $O(\log p/p^2)$。在 $p\mid h$ 处用 $\prod_{p\mid h}(1-1/p)^{-1}\ll 1+\ell$ 和 $\sum_{p\mid h}\log p/p\ll 1+\ell$，后者按 $p\le L$ 与 $p>L$ 拆开即可。再用 $b/\varphi(b)\ll1+\ell$。卷积后把 $f'(x-\log j)$ 换为 $f'(x)$，由一阶绝对矩控制误差。逐素数相乘给出 $G(0)/\varphi(b)=\Sigma a(b)/b$，证得 (8)。

在 $x=\log(t/b)$ 处，$f'(x)=2x=2\log y+O(1)$。对 $t\in I$ 积分，(3) 得证。

## 5　哪些误差可以支付

若对某一范围 $Q\le X$ 有
$$
           \sum_{q\le Q,\ (q,h)=1} E_q(h)\ll_A X L^{-A}
                  \quad\text{对一切固定 }A>0,
 \tag{9}
$$
则左边增添任意固定幂的 $\tau(q)L$ 仍有相同形式。确实 $E_q(h)\ll XL/q$，用 Cauchy 不等式和 $\sum_{q\le X}\tau(q)^j/q\ll_j L^{O_j(1)}$ 即得。若 $b$ 是固定个数有序素数的积，同一 $q=bd$ 的所有标记可由此支付。

* 对任意指定精度，$Q=\sqrt X/L^{B}$，$B$ 充分大时，可用 [Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chapter-19.html)。若定理仅取固定端点，用步长 $X/L^F$ 的网格及每类至多 $X/(qL^F)+1$ 个整数即可，先取 $F$，再选定理的精度。
* 若每个固定 $\theta<1$ 都允许 $Q=X^\theta$，这是 EH 的指定剩余类版本。完整 EH 还允许每个模数各取自己的最坏剩余类。[第一篇](anchor-pairs.md)说明如何更换素数幂约定。
* 若 $Q$ 增长到 $X\exp(-(\log X)^\beta)$，$0<\beta<1$，这需要额外假设。不能把 EH 里依赖 $\theta$ 的常数带进移动极限。

[加性系列 L](../Goldbach_TwinPrimes/fragmentation.md)把 (3) 用在每一组已指定的素因子上，[LI](../Goldbach_TwinPrimes/odd-transfer.md)只取一次反演，保留分布误差的符号。[第三篇](end-remainder.md)保留 $i=1$ 时的整个短端，[第四篇](thin-moduli.md)再使用 (6) 的附加避筛因子。
