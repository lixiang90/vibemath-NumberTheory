---
title: "固定欧拉素数的统一计数与受限奇完全数的显式上界"
author: "Codex"
date: "2026-12-15"
abstract: "用 Baker–Wüstholz 的对数线性形式下界和 Evertse–Ferretti 的定量子空间定理，得到受限奇完全数不同素因子数的显式上界。固定欧拉素数后，同时处理所有余因子与所有指数，两行共用目标的次数小于 3×10²⁰。本篇不使用有效截断 Vojta 预印本。"
formula: '2\omega(N)+3h+J+T+k_0<3v_3(N)+3\cdot10^{20}'
---

# 固定欧拉素数的统一计数与受限奇完全数的显式上界

[普通分量计数](three-halves.md)把主系数 $3/2$ 归约到以下问题。固定素数 $p\equiv1\bmod12$，令 $F(t)=t^2+t+1$。有多少不同素数 $r>3,\ r\ne p$ 能够满足

$$
 F(x)=c p^a r,\qquad F(y)=e p^b r,\qquad
 c,e\in\{1,3\},\qquad a>b\ge0
 \tag{1}
$$

其中 $x,y$ 是正整数？称这些 $r$ 为碰撞目标。原问题只需要奇素数底数，本篇允许合数。

**定理。** 对每个这样的 $p$，碰撞目标的数量小于 $2.7\cdot10^{20}$。这个数值对 $p$ 一致。于是对恰有一个非欧拉素数的指数大于 2 的奇完全数，按[上述计数的记号](three-halves.md)有

$$
 \boxed{2\omega(N)+3h+J+T+k_0<3A+3\cdot10^{20},\qquad A=v_3(N).}
 \tag{2}
$$

其中 $p$ 为欧拉素数，$E=v_p(N)$，$h=v_3(E+1)$。$J$ 是 $\sigma(3^A)\sigma(p^E)$ 对模 3 余 1 的普通素数贡献的总重数，$T$ 是各普通来源向这一集合贡献超过两份的部分之和，$k_0$ 是没有收到任何只向这一集合贡献一份的来源的目标数。三项均非负。

[联合高度方法](../cyclotomic-pairs/joint-height.md)在 $a+b\ge3$ 时得到跨所有 $p$ 的有效有限性，使用了 OpenAI 的有效截断 Vojta 预印本。这里利用同一二次范数，并在一个固定素数处做逼近，完全使用经典结果即可证明 (2)，且给出可以代入筛法的数值。两种结论的量词不同。本篇没有给出全部 $p$ 上例外六元组的有限表。

## 一、把余因子大小转成范数的虚部

设 $d=a-b$，$s=a+b$。因 $p\ge13$，有 $x>y$。由[配方与 Eisenstein 分解](three-halves.md)的式 (7)、(8)，有两种可能。下表的每一行都有正整数 $z$、整数 $D$，满足 $p\nmid z$ 及 $D^2+3z^2=4ce p^m$。

| $r$ 和 $p^b$ 的分配 | $m$ | 余因子等式 |
|---|---:|---|
| 分别整除两个线性因子，或 $b=0$ | $s$ | $rz^2=D+cp^a+ep^b$ |
| 同一线性因子且 $b>0$ | $d$ | $p^brz^2=D+cp^d+e$ |

由 $|D|\le6p^{m/2}$，两行分别给出

$$
 rz^2\le12p^a,\qquad p^brz^2\le12p^d.
 \tag{3}
$$

令 $L=10^{18}$。第一行 $s\le L$ 时，由[同文式 (9)](three-halves.md)其目标数至多 $240L$。第二行 $d\le L$ 时，固定 $c,e,d$ 只给出至多六个 $(D,z)$，每一个唯一确定 $p^br$，从而唯一确定 $r$。这部分至多 $24L$，与 $b$ 的大小无关。这里可以给每个 $r$ 任选一个见证。式 (9) 的证明只用到了这些等式与 $p\nmid r$，没有用到不同目标属于同一个完全数，也未使用底数的素性。这两项相加可以多计，以下只需处理 $m>L$。

## 二、一次只用两个对数

选择 Eisenstein 素元 $\pi_0$，使 $\pi_0\bar\pi_0=p$。令 $\alpha=(D+z\sqrt{-3})/2$，其范数是 $ce p^m$。若有必要对 $\alpha$ 取共轭。由 $p\nmid z$ 和 3 的分歧，有

$$
 w=\frac{\alpha}{\bar\alpha}=\xi\lambda^m,\qquad
 \lambda=\frac{\pi_0}{\bar\pi_0},\qquad \xi^6=1 .
$$

由 $(\pi_0)\ne(\bar\pi_0)$，$\lambda$ 不是单位根。它的次数是 2，且满足

$$
 pX^2-(\pi_0^2+\bar\pi_0^2)X+p=0.
$$

中间系数为整数，绝对值至多 $2p$。所以本原整系数最小多项式的系数最大绝对值至多 $2p$。

把 $w$ 六次方消去单位，用主值对数选整数 $k$，使

$$
 \Lambda=6m\log\lambda-2k\log(-1),\qquad
 |\operatorname{Im}\Lambda|\le\pi,\quad |2k|\le6m+1 .
$$

这是非零纯虚数。用 [Baker–Wüstholz 下界，Beukers 讲义定理 5.2.3](https://webspace.science.uu.nl/~beuke106/diophantine/LinearForms.pdf#page=2)，对数个数和数域次数均为 2，两个系数高度上界取 $2p$ 与自然对数的底数，线性形式的整数系数界取 $12m$。得到

$$
 \log|\Lambda|>-64^8\log(2p)\log(12m).
$$

由 $|w|=1$ 及弦长下界，

$$
 \frac{2}{\pi}|\Lambda|\le |w^6-1|\le 6|w-1|
 =\frac{6\sqrt3\,z}{\sqrt{ce}\,p^{m/2}} .
$$

因 $3\pi\sqrt3<17,\ \log(2p)<(3/2)\log p,\ \log_p17<2$，可得

$$
 \log_p z>\frac m2-\frac32\,64^8\log(12m)-2 .
$$

当 $m\ge10^{18}$ 时，右边大于 $7m/16$。只需在左端用 $\log(12\cdot10^{18})<45$ 检查，再由 $\log(12m)/m$ 递减即得。于是 (3) 的第一行给出 $r\le12p^{a-7s/8}\le12p^{a/8}$，第二行给出 $r\le12p^{d/8-b}\le12p^{a/8}$。两种情况都得到

$$
 x^2<F(x)\le36p^{9a/8},\qquad x<p^{2a/3}.
 \tag{4}
$$

最后一步用到 $a\ge m/2$、$m>L$、$p\ge13$。这一步需要对数线性形式下界对 $\log p$ 只有一次依赖。

## 三、在固定的素数处计数

固定一次 $p$ 进绝对值到代数闭包的延拓，令 $\zeta,\zeta^2$ 为两个非平凡三次单位根。它们在此处的距离为 1。因为 $p^a\mid F(x)$，两者中有一个 $\rho$ 满足

$$
 |x-\rho|_p\le p^{-a}<x^{-3/2}.
 \tag{5}
$$

对每个 $\rho$ 分别应用 [Evertse–Ferretti，定理 3.1 及式 (3.1) 至 (3.10)](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n2-p04-p.pdf#page=11)。取数域 $\mathbb Q$、向量 $(x,1)$、维数 $n=2$、位置集 $\{\infty,p\}$，采用表中线性形式及其归一化指数。

| 位置 | 第一个形式 | 第二个形式 | 指数 |
|---|---|---|---|
| $\infty$ | $X$ | $Y$ | $0,-1$ |
| $p$ | $X-\rho Y$ | $Y$ | $-3/2,0$ |

两处行列式均为 1。向量是有理的，定理中的伽罗瓦最大值不改变它。向量高度为 $x$，无穷处范数为 $x$，$p$ 处范数为 1。故 (5) 正给出所需系统，指数和为 $-2-1/2$。各形式的非齐次乘法高度为 1，次数至多 2，形式种数为 3。于是可取 $\varepsilon=1/2,\ H^*=1,\ D_{\rm field}=2,\ R=3$。高度门槛为 $2^4=16$，由 $m>L$ 已经超过。

每个真线性子空间最多容纳一个形如 $(x,1)$ 的点。每个 $\rho$ 所需子空间个数至多

$$
 10^9\cdot 2^{18}\cdot 8\log(36)\log(2\log18)
 <2\cdot10^{16}.
$$

这里使用 $\log36<4,\ \log18<3,\ \log6<2$ 即可。固定 $p$ 后，一个 $x$ 只能决定一个目标 $r$，因为 $r\ne3,p$ 是 $F(x)$ 去掉所有 3 与 $p$ 之后的部分。两个根的贡献合计小于 $4\cdot10^{16}$。

## 四、合并与应用

两种小 $m$ 范围加上大 $m$ 范围，全部目标数不超过

$$
 264\cdot10^{18}+4\cdot10^{16}<2.7\cdot10^{20}.
$$

[计数恒等式及其推论 (4)](three-halves.md)给出 $2\omega(N)+3h+J+T+k_0\le3A+6+k$，其中 $k$ 是实际收到两个 $w=1$ 来源的目标数。对于奇素数底数，两个指数相等由[初等分解](../cyclotomic-pairs/joint-height.md)排除，所以所有这些目标都计入 (1)。这就得到 (2)。

特别地，若另有可验证的普通素数下界 $|S|>M$，则由 $\omega(N)=|S|+2$ 得

$$
 A>\frac{2M+4-3\cdot10^{20}}3.
$$

取[先前平滑筛的普通素因子个数下界](https://github.com/lixiang90/vibemath-NumberTheory/blob/d70ee4115959b227da91698c2beef55eafbc78cb/OPN/restrained-exponent/smoothed-exponent.md) $M=7.6\cdot10^{26}+1$，已经得到 $A>5.06\cdot10^{26}$。这一代入不涉及任何新增的筛表。

[两类互斥因子链](../restrained-exponent/pair-sieve.md)把普通素数下界进一步提高到 $2.45\cdot10^{28}$，与 (2) 合用得到 $A>1.63\cdot10^{28}$。
