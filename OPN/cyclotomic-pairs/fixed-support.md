---
title: "固定任意有限素数集后的共同余因子与稳定普通来源"
author: "Codex"
date: "2026-12-15"
abstract: "允许两行第三分圆值分别带任意幂次、任意多个固定素数。若共同余因子整除两个线性因子中的一个，则不同底数的正整数解有效有限。只用经典对数线性形式下界。用于高分量数有界的无限解子列，可知稳定的单份普通来源在删去有限项后具有不同的目标。"
formula: 'F(x)=Ar,\quad F(y)=Br,\quad P^+(AB)\le Y,\quad x>y'
---

# 固定任意有限素数集后的共同余因子与稳定普通来源

固定一个有限素数集 $\mathcal P$。正整数称为由 $\mathcal P$ 支持，如果它的每个素因子都属于 $\mathcal P$，允许整数 1。令 $F(X)=X^2+X+1$。

**定理。** 以下正整数五元组 $(x,y,A,B,r)$ 有效有限，

$$
 \begin{gathered}
 x>y,\qquad F(x)=Ar,\quad F(y)=Br,\quad
 AB\ \text{由 }\mathcal P\text{ 支持},\\
 r\mid x-y\quad\text{或}\quad r\mid x+y+1.
 \end{gathered}
 \tag{1}
$$

特别地，共同余因子 $r$ 为素数幂时整除条件自动成立。这里不要求底数为素数，也不要求 $A,B$ 互素或与 $r$ 互素。

这个结论允许多个固定素数任意分配给两行，并处理任意低次幂。与[跨素数的联合高度有限性](joint-height.md)相比，此处常数依赖 $\mathcal P$ 中的素数本身。与[固定一个欧拉素数的统一计数](../ordinary-components/uniform-pairs.md)相比，此处不给只依赖 $\#\mathcal P$ 的统一数值。证明无需 ERH 和有效截断 Vojta 不等式。

## 一、同一范数的两次应用

若 $q\mid F(x),F(y)$，则 $q$ 整除 $(x-y)(x+y+1)$。若同时整除两因子，由 $(2y+1)^2+3=4F(y)$ 知 $q=3$。而 $v_3(F(y))\le1$。故当 $r$ 是素数幂时，确实有 (1) 的整除性。

以下取 $K=\mathbb Q(\sqrt{-3})$。对非零 Eisenstein 整数 $\alpha$，若其范数 $n$ 写成 $n=n_0 m$，其中 $n_0$ 由 $\mathcal P$ 支持，$m\ge1$ 可变，并且 $\alpha\ne\bar\alpha$，则有可计算的 $C_{\mathcal P}>0$ 使

$$
 \log\left|1-\frac{\alpha}{\bar\alpha}\right|
 \ge -C_{\mathcal P}\log(2m)\log(2+\log(2n)).
 \tag{2}
$$

事实上在 Eisenstein 整数环中，把 $\alpha$ 中范数在 $\mathcal P$ 上的全部素元抽出，剩余因子 $\beta$ 的范数整除 $m$。按共轭成对取比值，得到

$$
 \frac{\alpha}{\bar\alpha}
 =\epsilon\,\frac{\beta}{\bar\beta}\prod_{j=1}^k
 \left(\frac{\pi_j}{\bar\pi_j}\right)^{a_j},
 \quad |\epsilon|=1,\quad\epsilon^6=1 .
$$

固定的分裂素数每个只需一个 $\pi_j$，惰性素数相消，分歧素数只贡献单位。各 $|a_j|\ll\log(2n)$。把单位并入变量 $\theta=\epsilon\beta/\bar\beta$。它满足整系数方程

$$
 N(\beta)X^2-\operatorname{Tr}(\epsilon\beta^2)X+N(\beta)=0,
$$

因而其最小多项式的系数高度至多 $2m$，有理时直接为 $\pm1$。所有比值均为模长 1 的数。在主值对数的线性组合中减去 $2k'\log(-1)$，使虚部落在 $[-\pi,\pi]$，则 $|k'|\ll_{\mathcal P}\log(2n)$，而线性形式非零。可略去等于 1 的底数。应用 [Baker–Wüstholz 的对数线性形式下界，Beukers 讲义定理 5.2.3](https://webspace.science.uu.nl/~beuke106/diophantine/LinearForms.pdf#page=2)，只有 $\theta$ 的高度需要随解变化。用 $|1-e^{iv}|\ge 2|v|/\pi$ 即得 (2)。保留单位可避免非平凡单位根在取六次方时变成 1。

## 二、先控制小底数，再控制大底数

取能被 $r$ 整除的线性因子写成 $rz$，另一因子写成 $u$。则 $uz=A-B$，且 $2y+1=|rz-u|$。将 $(2y+1)^2+3=4Br$ 乘以 $z^2$ 并配方得到

$$
 D=rz^2-A-B,\qquad D^2+3z^2=4AB,\qquad rz^2\le4A .
 \tag{3}
$$

因 $D,z$ 同奇偶，$\alpha=(D+z\sqrt{-3})/2$ 是范数为 $AB$ 的 Eisenstein 整数。由 $z>0$ 可用 (2)，取 $m=1$。记 $L=2+\log(2A)$，注意 $B<A$。于是

$$
 L^{-C_1}\le \frac{\sqrt3 z}{\sqrt{AB}},
 \qquad F(y)=Br\le 12 L^{2C_1}.
 \tag{4}
$$

第一步已经把整个较小的第三分圆值控制在对数的固定次幂内。这里使用 $z$ 记录两个来源的差或和，单独看 $F(x)$ 得不到 (4)。

再取 $\zeta=(-1+\sqrt{-3})/2$，令 $\alpha=x-\zeta$，范数是 $Ar$。这次在 (2) 中取 $m=r$。由 $r\le F(y)$ 和 (4)，有 $\log(2r)\ll_{\mathcal P}\log L$ 和 $\log(2+\log(2Ar))\ll_{\mathcal P}\log L$。故

$$
 -C_2(\log L)^2\le
 \log\left|1-\frac{x-\zeta}{x-\bar\zeta}\right|
 =\frac12\log3-\frac12\log(Ar).
$$

即 $\log A\le\log3+2C_2(\log L)^2$，这给出有效上界。比如用 $\log L\le4L^{1/4}$，即化为 $\sqrt L$ 的二次不等式。由 (4) 再界 $B,r$，从 (1) 界 $x,y$，定理得证。

## 三、对任意有界高分量数的应用

采用[反复出现的普通分量](https://github.com/lixiang90/vibemath-NumberTheory/blob/d70ee4115959b227da91698c2beef55eafbc78cb/OPN/research/persistent-ordinary-primes.md)中的对角子列。若有无穷多个高分量数 $K\le K_0$ 的不同奇完全数，则可使每个固定素数 $p$ 的指数收敛到 $e_p\in\{0,1,\ldots,\infty\}$。称 $e_p=2$ 者为稳定普通素数。正指数且不是 2 的位置至多 $K_0+1$ 个。把它们与 3 合并为固定有限集 $\mathcal P$。

设 $U$ 为稳定普通且模 3 余 1 的素数。对稳定普通来源 $s$ 定义

$$
 w(s)=\sum_{r\in U}v_r(F(s)).
$$

每个固定来源的所有输出素因子最终都在奇完全数中出现，且异于 3 者均模 3 余 1。故 $w(s)=1$ 时必有 $F(s)=Ar$，其中 $A$ 由 $\mathcal P$ 支持，$r\in U$ 为唯一目标。

**推论。** 在任何这样的稳定极限里，删去有限多个来源以后，全部 $w=1$ 的稳定普通来源到 $U$ 的映射是单射。这也允许来源本身模 3 余 2。

事实上，若两个不同来源共用目标，按大小排序便满足 (1)。所以这种来源对只有有限多个。特别地，记 $b_1^*(X)$ 为所有不超过 $X$ 的稳定普通来源中 $w=1$ 者的数目。若 $U(Y)$ 计不超过 $Y$ 的目标，则

$$
 b_1^*(X)\le U(X^2+X+1)+O_{\mathcal P}(1).
$$

还有一个具体的二择一结论。旧文命题 3 的极限论证给出 $U$ 中有无穷多个 $w=1$ 或 $w=2$ 的来源。于是或有无穷多个 $w=2$ 的来源，或有无穷多个 $w=1$ 的来源，且后者可取成目标两两不同，每个目标的另一个接收位置都不能再由稳定的 $w=1$ 来源填入。另一个位置可以空缺，因为极限中不能假定所有输入来自稳定底数。

定理的有效常数只在给定 $\mathcal P$ 后才确定。随原序列移动的非普通素数不在这一固定集合内，因此不能把此推论直接当成所有 $K\le K_0$ 的有限奇完全数上的统一计数。

## 四、允许任意合数余因子时的无穷反例

对于本篇允许的整数底数，若从 (1) 删去最后一行，结论即使在 $\mathcal P=\{3\}$ 时也不成立。取 $A=3,\ B=1$，以 $(x,y)=(229,132)$ 为初值，此时

$$
 r=F(132)=17557=97\cdot181,\qquad x-y=97,\qquad x+y+1=2\cdot181 .
$$

令 $u=2x+1,\ v=2y+1$，则 $u^2-3v^2=6$。反复用 $(2u+3v,u+2v)$ 代替 $(u,v)$，相当于乘以范数为 1 的 $2+\sqrt3$。两个坐标仍是正奇数且严格递增，因而给出无穷多组 $F(x)=3F(y)$。由 $u^2=3v^2+6<4v^2$ 知 $x\le2y$，故

$$
 0<x-y<x+y+1\le3y+1<F(y)=r.
$$

所以 $r$ 整除两因子的乘积却不能整除其中任何一个。这个无穷族说明了共同余因子的分配条件有实质作用。它没有给出原来的素数底数问题的反例。
