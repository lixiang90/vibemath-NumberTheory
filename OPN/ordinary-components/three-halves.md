---
title: "受限奇完全数的不同素因子数上界与欧拉指数"
author: "Codex"
date: "2026-12-15"
abstract: "设恰有一个非欧拉素数的指数大于 2。以有效截断 Vojta 不等式为输入，证明不同素因子数至多为 3 的指数的 1.5 倍加可计算绝对常数。不使用此输入时，仍可把误差控制在欧拉指数的平方根量级。关键是控制两个只各占一份普通重数的来源共用同一目标的次数。"
formula: '2\omega(N)+3h+J+T\le 3v_3(N)+O(1)'
---

# 受限奇完全数的不同素因子数上界与欧拉指数

称恰有一个非欧拉素数的指数大于 2 的奇完全数为受限奇完全数。依 [Ochem–Zelinsky 的结构定理及第 4 节](https://arxiv.org/html/2607.19746v1#S4)，它必有形式

$$
 N=3^A p^E\prod_{q\in S}q^2,\qquad
 p\equiv1\bmod12,\qquad E\equiv1\bmod4,\qquad A>2 .
$$

其中各底数是不同的奇素数。$p$ 是欧拉素数，$S$ 是普通素数集。记 $F(s)=s^2+s+1$，$U=\{q\in S:q\equiv1\bmod3\}$，$u=|U|$，$h=v_3(E+1)$。每个普通分量的约数和 $F(s)$ 除掉 3 以后只能含 $p$ 及 $U$ 中的素数。

**后续进展。** [固定欧拉素数的统一计数](uniform-pairs.md)给出了另一条证明。只用经典定理即可在下文式 (1) 的左端再加 $k_0$，并取 $C=3\cdot10^{20}$。下文仍保留原来的高度方法，因为它另外给出跨所有 $p$ 的有效有限性。

## 一、结论

定义

$$
 \begin{aligned}
 w(s)&=\sum_{r\in U}v_r(F(s)),\qquad
 J=\sum_{r\in U}v_r\big(\sigma(3^A)\sigma(p^E)\big),\\
 T&=\sum_{s\in S}\max(w(s)-2,0),\qquad
 E_*=\sum_{s\in S} v_p(F(s))=E-v_p(\sigma(3^A)).
 \end{aligned}
$$

$J$ 记录两个非普通来源向 $U$ 贡献的总重数，$T$ 记录每个普通来源超过两份的那部分。它们都非负。

**定理 1。** 以[两个第三分圆值的有效有限性](../cyclotomic-pairs/joint-height.md)中所用的 OpenAI 有效截断 Vojta 不等式 A 为前提，存在与 $N$ 无关的可计算常数 $C$，使

$$
 \boxed{2\omega(N)+3h+J+T\le 3A+C.}
 \tag{1}
$$

特别地，$\omega(N)\le 3A/2+O(1)$。常数未实际算出。若 $p$ 超过一个可计算但尚未数值化的绝对阈值，式 (1) 可直接取 $C=54$。

**定理 2。** 不用上述高度不等式，也有

$$
 2\omega(N)+3h+J+T
 \le 3A+6+O\big(\sqrt{E_*}\big).
 \tag{2}
$$

下文给出只含整数的显式版本。因而若有一列受限奇完全数满足 $A\to\infty$ 和 $E_*=o(A^2)$，沿此列无条件有 $\limsup\omega(N)/A\le 3/2$。若 $E_*$ 有界，误差是绝对有界的。

[仓库先前的计数](https://github.com/lixiang90/vibemath-NumberTheory/blob/d70ee4115959b227da91698c2beef55eafbc78cb/OPN/ordinary-components/counting.md)给出 $\omega(N)+h(2+\tau((E+1)/3^h))\le2A+3$，其中 $\tau$ 为约数个数。本篇改善了渐近主系数。由于 $C$ 未算出，不可直接把新系数代入已有的数值筛法。

## 二、只需控制同一目标接收两次的情形

记 $b_i=\#\{s\in S:w(s)=i\}$。由 $\sigma(N)=2N$ 及提升指数公式，

$$
 A=u+h,\qquad \sum_{s\in S}w(s)=2u-J.
$$

第一个等式中每个 $s\in U$ 恰贡献一个 3，且 $v_3(\sigma(p^E))=h$。第二个等式按 $U$ 中每个接收素数在 $N$ 中指数为 2 计数。另一方面 $\sum w(s)=2|S|-2b_0-b_1+T$。由 $\omega(N)=|S|+2$ 得到恒等式

$$
 2\omega(N)+3h+J+T=3A+4+2b_0+(b_1-u).
 \tag{3}
$$

沿用[普通分量计数的三种例外互斥性](https://github.com/lixiang90/vibemath-NumberTheory/blob/d70ee4115959b227da91698c2beef55eafbc78cb/OPN/ordinary-components/counting.md)，有 $b_0\le1$。这项输入也可替换为较弱的 $b_0\le3$，相应地将常数增加 4。

每个 $w=1$ 的来源只指向一个 $r\in U$，并只用它的一份重数。令 $k$ 为收到两个这样的来源的目标数，$k_0$ 为一个也没收到的目标数。于是 $b_1-u=k-k_0$，从而

$$
 2\omega(N)+3h+J+T+k_0\le 3A+6+k.
 \tag{4}
$$

若 $r$ 收到两个这样的来源，两个约数和可写为

$$
 F(x)=c p^a r,\qquad F(y)=e p^b r,\qquad c,e\in\{1,3\}.
 \tag{5}
$$

指数相等时，要么底数相等，要么交换后 $F(x)=3F(y)$。后一情形由[配套文章中的初等论证](../cyclotomic-pairs/joint-height.md)排除，因为 $y$ 是奇素数。因此可按 $a>b\ge0$ 排列，且 $x>y$。一行不能同时出现在两个这样的目标处，故所有 $k$ 对的指数和满足

$$
 \sum_{\text{各对}}(a+b)\le E_* .
 \tag{6}
$$

## 三、固定指数对的初等界

**引理。** 固定 $p,c,e,a,b$，$a>b\ge0$。满足 (5) 的目标素数 $r\in U$ 至多有 12 个，且当 $b=0$ 时至多有 6 个。这里及本节均不用高度不等式。

设 $d=a-b,\ t=p^d$。由 $r\ne p,3$，$r$ 全部落在 $x-y,x+y+1$ 中的一项，记这一项为 $N_1$，另一项为 $M_1$。若 $b=0$ 或 $p^b\mid M_1$，置 $N_1=rz,\ M_1=p^b u_1$。则

$$
 u_1z=ct-e,\quad D=rz^2-p^b(ct+e),\quad
 D^2+3z^2=4ce p^{a+b},\quad p\nmid z .
 \tag{7}
$$

这是对 $(2y+1)^2+3=4e p^b r$ 的配方。

若 $b>0$ 且 $p^b\mid N_1$，置 $N_1=p^b r z,\ M_1=u_1$，则 $u_1z=ct-e$ 且同样配方给出

$$
 D=p^b r z^2-(ct+e),\qquad
 D^2+3z^2=4ce p^d,\quad p\nmid z .
 \tag{8}
$$

两种分配的 $z$ 都是正整数。对 (7) 或 (8) 中的任意一种，$D,z$ 同奇偶，故 $\alpha=(D+z\sqrt{-3})/2$ 是 Eisenstein 整数，范数为 $ce p^m$，其中 $m=a+b$ 或 $d$。环 $\mathbb Z[(1+\sqrt{-3})/2]$ 对范数欧几里得，单位有六个。3 分歧，$p\equiv1\bmod3$ 分裂成共轭的两个素元。若两个素元同时整除 $\alpha$，则 $p\mid z$，与 $z\mid ct-e$ 矛盾。这些分解事实也可由等边三角格的最近点除法及 $X^2+X+1$ 在模 $p$ 下有两个不同的根得到。因而选定分配后，至多有两个方向、每个方向六个单位，取 $z>0$ 后至多剩六个 $(D,z)$。每一对由 (7) 或 (8) 唯一确定 $r$。

所以 $b=0$ 时至多 6 个，两种分配合计至多 12 个。引理得证。这里按 $(D,z)$ 计数已足够，附加的整除性、素性及 $x,y$ 的条件只会减少选择。

## 四、两个方向的间隔与平方根误差

以固定 $N$ 为背景，令 $K(L)$ 表示满足 $a+b\le L$ 的目标数。我们证明对一切正整数 $L$ 有

$$
 K(L)\le240 L .
 \tag{9}
$$

**先处理 (8)。** 固定 $c,e$ 及 $d=a-b\le L$，由 (8) 的范数得到至多六个 $(D,z)$，而

$$
 p^b r=\frac{D+cp^d+e}{z^2}
$$

唯一确定 $b$ 和 $r$，因为 $p\nmid r$。这一部分合计至多 $24L$。下面只需处理 (7)，令 $s=a+b$。

**固定素元方向与单位。** 选定范数为 $p$ 的 Eisenstein 素元 $\pi$。若需要，对 $\alpha$ 取共轭，使 $\pi$ 的指数为 $s$。令 $3^f=ce$。于是

$$
 \alpha'=\epsilon(\sqrt{-3})^f\pi^s,\qquad
 z=\frac{2|\operatorname{Im}\alpha'|}{\sqrt3},
 \quad D=2\operatorname{Re}\alpha'.
$$

这里 $\alpha'$ 是 $\alpha$ 或其共轭，$\epsilon$ 是六个单位之一。固定 $c,e,\epsilon$，一共有 24 种选择。在每种选择中，每个 $s$ 只给一个 $(D,z)$，每个 $b$ 最多给一个 $r$。分两种情况计数。

**第一种，$z\ge p^{s/4}$。** 对同一个 $s$，若有两个不同的 $b$，则由 $z\mid cp^{s-2b}-e$ 得

$$
 z\mid e(p^{2|b-b'|}-1),\qquad
 2|b-b'|>s/4-\log_p 3 .
$$

对相邻可能的 $b$ 同时计数。若有 $n\ge2$ 个这样的指数，其跨度小于 $s/2$，故

$$
 (n-1)(s/4-\log_p3)<s .
$$

当 $s\ge11$ 时，由 $p\ge13$ 得 $\log_p3<1/2$，所以 $n-1<4s/(s-2)<5$，即 $n\le5$。当 $s\le10$ 时 $0\le b<s/2$ 直接给出 $n\le5$。因此每种选择贡献至多 $5L$。

**第二种，$z<p^{s/4}$。** 写 $\pi=\sqrt p\,\exp(i\theta)$，$\phi=\arg(\epsilon(\sqrt{-3})^f)$。若指数 $s$ 落在第二种，则

$$
 |\sin(s\theta+\phi)|<\frac{\sqrt3}{2\sqrt{ce}}\,p^{-s/4}.
$$

若 $s<s'$ 同在这一种，令 $\Delta=s'-s$。用差角公式得

$$
 |\sin(\Delta\theta)|<\sqrt3\,p^{-s/4}.
$$

但 $\pi^\Delta$ 是非实 Eisenstein 整数。若为实数，它就等于其共轭，与唯一分解矛盾。故虚部绝对值至少 $\sqrt3/2$，给出

$$
 \frac{\sqrt3}{2p^{\Delta/2}}<\sqrt3\,p^{-s/4},
 \qquad \Delta>s/2-2\log_p2 .
$$

对 $p\ge13$ 有 $2\log_p2<1$。因此当 $s\ge4$ 时 $\Delta>s/4$，而 $s=1,2,3$ 时由整数性同样有 $\Delta>s/4$。这些 $s$ 逐次增长超过 $5/4$ 倍，故 $s\le L$ 的所有这种 $s$ 之和小于 $5L$。每个指数有至多 $\lceil s/2\rceil$ 个 $b$，从而每种选择至多贡献 $5L$。还可把 $\lceil s/2\rceil\le 3s/4$ 用于 $s\ge2$，并给 $s=1$ 另留 $1/4$，总数至多 $4L$。

两种情况相加并计入 (8)，得到 $K(L)\le24L+24(5L+4L)=240L$。这就证明了 (9)。

把 $k$ 个指数和依次排为 $s_1\le\cdots\le s_k$。由 $i\le K(s_i)\le240s_i$ 及 (6) 得

$$
 \boxed{k(k+1)\le480E_*.}
 \tag{10}
$$

这与 (4) 一起证明定理 2。还可利用小 $s$ 的层数，令 $k_s=K(s)-K(s-1)$，$K(0)=0$。第三节直接给出

$$
 k_s\le4(6+12(\lceil s/2\rceil-1))\le24s .
$$

对任意正整数 $L$，有 $Lk\le E_*+\sum_{s<L}(L-s)k_s\le E_*+4(L^3-L)$。故可把 (4) 中的 $k$ 换为下列两界中较小的一项，

$$
 \left\lfloor\frac{\sqrt{1+1920 E_*}-1}{2}\right\rfloor,\qquad
 \min_{L\ge1}\left(\left\lfloor\frac{E_*}{L}\right\rfloor+4(L^2-1)\right).
 \tag{11}
$$

若沿某列 $A\to\infty$ 且 $\omega(N)\ge(3/2+\delta)A$，其中 $\delta>0$ 固定，那么 $k\ge2\delta A-6$，从而 $E_*\gg_\delta A^2$。它必须由普通分量供应，仅让 $v_p(\sigma(3^A))$ 很大并不能满足这个条件。

## 五、用联合高度把误差降至常数

在定理 1 的前提下，[配套文章的定理](../cyclotomic-pairs/joint-height.md)把 $a+b\ge3$ 的全部解限制在与 $p$ 无关的可计算有限表中。设表中四种 $(c,e)$ 合起来共有 $B$ 个解。$a+b<3$ 时只有 $(1,0),(2,0)$，固定欧拉素数后，第三节对每组指数和每个 $(c,e)$ 至多留下 6 个目标。因此 $k\le B+48$。代入 (4) 即得 (1)，并可取 $C=B+54$。当 $p$ 超过有限表中出现的所有 $p$ 时，没有高次贡献。这证明了定理 1。

## 六、与现有计数的结合

若 $W=(E+1)/3^h$，则 [原始素因子计数](https://github.com/lixiang90/vibemath-NumberTheory/blob/d70ee4115959b227da91698c2beef55eafbc78cb/OPN/ordinary-components/counting.md)给出 $J\ge h\tau(W)$。把它和 $T,k_0\ge0$ 代入 (4) 可得只含指数与 $k$ 的版本。若已掌握 $J,T$ 的实际值，应保留它们。

另一项独立的限制来自 $k_0$。令 $J_2$ 是那些仅由 $\sigma(3^A)\sigma(p^E)$ 就收到两份重数的 $r\in U$ 的个数，则 $k_0\ge J_2$。类似地，若一个 $r$ 从 $w\ge2$ 的普通来源中收到了两份重数，也必须计入 $k_0$。这里每个目标的重数总额为 2，不能把已由某一过程计入 $k_0$ 的同一目标再计一次。

这些限制加强了受限结构的必要条件。它们没有给出 $A$ 的绝对上界，因而尚未证明这一类奇完全数有限或不存在。

## 七、复核方式

用安装了 SymPy 的 Python 运行 [check_three_halves.py](check_three_halves.py)。程序核对 (7)、(8) 的配方、配套文章的三次与四次实参数恒等式、(3) 及部分整数界。另对整数 $1\le y\le2000$、$7\le p\le199$ 且 $p\equiv1\bmod3$ 的素数、$1\le a-b\le8$ 做有限测试，取 $r$ 为除去 3 和 $p$ 的全部幂后剩下的素数，允许 $x$ 为合数。所得 $b=0$ 的命中数为 69，$b>0$ 且按 (7) 分配的命中数为 2，(8) 在该窗口没有样本。两种分配都有符号恒等式检验。程序不验证预印本、曲线论证或全部数论推理。
