---
title: "加法图上的素数配对 III　平方根以上每个可逆类的素数倍偏移下界"
author: "Codex"
date: "2026-12-30"
abstract: "对一族超过平方根、具有指定大小因子的偶模数，除任意负对数幂比例的例外，对每对可逆类和每个相容的指定目标，在目标加减模数乘素数后，有正比例的辅助素数各自给出正确量级的真素数对下界。允许平移和反射。证明使用 Maynard 的素数下界权及同一列上的加权有理频率估计。没有得到零偏移。"
---

# 加法图上的素数配对 III　平方根以上每个可逆类的素数倍偏移下界

[第一篇](graph-pairs.md)计算了替换后的一端或两端。在本篇，等式的两个端点都要求为真正的素数，偏移也只允许一种很窄的形式。给定目标 $h_0$ 和模数 $q$，研究
$$
                   v-\sigma u=h_0\pm qP,\qquad u,v,P\ {\rm prime}.
 \tag{1}
$$
$\sigma=1,\ h_0=2$ 给孪生素数的平移问题，$\sigma=-1,\ h_0=X$ 给指定偶数和的平移问题。我们得到的是偏移后许多个独立目标上的下界。(1) 没有包括 $P=0$，因而不包含这两个猜想的指定等式。

## 1　同时性与下界

取充分小的固定 $\delta>0$，$X$ 充分大，$L=\log X$。存在常数 $c_0=c_0(\delta)>0$，置 $Q=c_0 X^{1/2+\delta}$。考虑
$$
       Q/2<q\le Q,\quad 2\mid q,\qquad
       q\text{ 有一个约数在 } [X^{0.41},X^{0.42}].
 \tag{2}
$$
这样的 $q$ 至少有常数乘 $Q$ 个。确实，取该区间内的素数乘上相应大小的偶数，按素数倒数求和即可。两个该区间内的素数之积已超过 $Q$，不会重复。

**定理 1。** 有常数 $\eta,c_1,c_2>0$。对每个固定 $A>0$，除至多 $O_{A,\delta}(Q L^{-A})$ 个模数，对 (2) 中其余的每个 $q$，以下陈述**同时**对全部参数成立。
取任意 $\sigma=\pm1$，整数 $|h_0|\le3X$ 和模 $q$ 的可逆类 $a,b$，要求
$$
                    b\equiv \sigma a+h_0\pmod q .
$$
令 $N=\lceil X/q\rceil$。至少有 $c_1 N/L$ 个不同的素数 $P\in[\eta N,6N]$，每个 $P$ 至少有一个符号 $\tau=\pm1$，使 $h=h_0+\tau qP$ 满足 $|h|\ge\eta X$，并且
$$
 \boxed{\displaystyle
   \#\{u,v\in[\eta X,X]\text{ 为不同素数}:
        u\equiv a,\ v\equiv b\bmod q,\ v-\sigma u=h\}
                \ \ge\ c_2\,\frac N{L^2}\left(\frac q{\varphi(q)}\right)^2 .}
 \tag{3}
$$
计有序对。所有下界常数都可以依赖 $\delta$，与剩余类和目标无关。$P$ 的集合及 $\tau$ 可以依赖这些参数。定理还可要求 $P\nmid q$。当 $h_0\ne0$ 时还可要求 $P\nmid h_0$。

特别地，对每个满足 $(a(a+2),q)=1$ 的类，可以把 $b$ 取为 $a+2$。对偶数 $X$，每个 $(a(X-a),q)=1$ 的类，可以把 $b$ 取为 $X-a$。上述两次使用不需要分别删模数。第二个结论也允许 $a=b$，这时配对要求仍为两个不同素数。

## 2　把有限个局部条件一次做完

用 $\lambda(n)=(\log n)\mathbf1_{n\ {\rm prime}}$。对任意先固定的 $z\ge2$，令 $W=\prod_{p\le z}p$，取 $c_0=1/(2W)$。下面的常数 $c_3$ 可以与 $z$ 无关。

**引理 2。** 除去定理所允许的例外，对 $qW$ 的每个可逆类 $v_0$ 都有
$$
             \sum_{\substack{n\le X\\ n\equiv v_0\bmod qW}}
                    \lambda(n)\ge c_3\,\frac X{\varphi(qW)}.
 \tag{4}
$$

**证明。** 使用 [Maynard，《Primes in arithmetic progressions to large moduli III》，定理 1.3](https://arxiv.org/pdf/2006.08250#page=4)。这里明列所需的参数，避免将只对固定剩余类成立的定理误用为逐模最大值。对充分小的固定 $\delta$，有实下界权 $\rho(n)\le \mathbf1_{n\ {\rm prime}}$，且 $\sum_{n\le X}\rho(n)\ge\pi(X)/8$。若
$$
 X^{2/5+5\delta}\le Q_1\le X^{3/7},\qquad Q_1 Q_2=X^{1/2+\delta},
$$
则对 $d=d_1d_2$，
$$
 \sum_{d_1\le Q_1}\sum_{d_2\le Q_2}
   \max_{(v,d)=1}\left|
     \sum_{\substack{n\le X\\n\equiv v\bmod d}}\rho(n)
        -\frac1{\varphi(d)}\sum_{\substack{n\le X\\(n,d)=1}}\rho(n)
            \right|\ll_{B,\delta} X L^{-B}
 \tag{5}
$$
对任意固定 $B$ 成立。$\rho$ 允许负值。删去与 $d$ 不互素的项，总质量至多损失 $\omega(d)$，因为正值只可能出现在整除 $d$ 的素数上。

取 (2) 的约数为 $d_1$，按二倍段选取 $d_1\le Q_1<2d_1$，使 $d_2=qW/d_1\le Q_2$。取 $\delta<1/1000$ 且满足上述定理，便处处留有余量。每段用 (5) 删除误差超过 $X/(32LqW)$ 的模数。用 $B>A+4$ 并合并 $O(L)$ 个段，例外数满足要求，常数可依赖先选定的 $W$。普通素数定理及下界权给出每个类至少常数乘 $X/(L\varphi(qW))$ 个素数。因 $qW>\sqrt X$，每个类至多一个素数不超过 $\sqrt X$，其余乘上至少 $L/2$ 的权即得 (4)。证毕。

## 3　用一个素数作商

取 $1\le a,b\le q$ 为代表，置
$$
 x_i=\lambda(a+qi)\mathbf1_{a+qi\le X},\quad
 y_j=\lambda(b+qj)\mathbf1_{b+qj\le X},\quad
 s=j-\sigma i+(b-\sigma a-h_0)/q .
$$
于是 $v-\sigma u-h_0=qs$，所求加权总量为
$$
              T=\sum_{i,j<N} x_i y_j\lambda(|s|).
$$
由[交数理论第十一篇](../算术张量几何与合成算术上同调/graph-prime-edges.md)式 (10)，
$$
 T=\frac W{\varphi(W)}
          \sum_{\substack{i,j<N\\(s,W)=1}}x_i y_j
                     +O\left(z^{-1/4}(X/\varphi(q))^2\right).
 \tag{6}
$$
绝对误差常数不依赖 $z$。取 $i\bmod W$ 时，使 $(a+qi,qW)=1$ 的类有 $D=\varphi(qW)/\varphi(q)$ 个，$j$ 端相同。由 (4)，在这两个类集上，每个类的质量至少为 $c_3 X/\varphi(qW)$。

从两个类集各自等概率独立选一项，计算 $W\mathbf1_{(s,W)=1}/\varphi(W)$ 的期望。对 $p\mid q$，两坐标都自由，局部期望为一。对 $p\nmid q$，两个原整数的坐标是独立的非零类，$s=0\bmod p$ 对应 $v-\sigma u=h_0\bmod p$。若 $p\mid h_0$，坏对数为 $p-1$，否则为 $p-2$。故期望为
$$
 \prod_{\substack{p\le z\\p\nmid q,\ p\mid h_0}}\left(1-\frac1{(p-1)^2}\right)
 \prod_{\substack{p\le z\\p\nmid q,\ p\nmid h_0}}\left(1+\frac1{(p-1)^3}\right)
           \ \ge\ \prod_{p>2}\left(1-\frac1{(p-1)^2}\right)>0 .
 \tag{7}
$$
这里用到了 $2\mid q$。由 (4) 的逐类下界，(6) 主项至少为 (7) 乘 $c_3^2(X/\varphi(q))^2$。先取 $z$ 充分大、再按第 2 节确定 $c_0$，得到
$$
                     T\gg (X/\varphi(q))^2 .
 \tag{8}
$$
到这里还不能断言有正比例的 $P$。还须排除少数异常偏移独占这个总量。

## 4　每个偏移的上界

对 $h\ne0$，记
$$
          V_q(h)=\prod_{\substack{p\mid h\\p\nmid q}}(1-1/p)^{-1},
           \qquad B_q=(q/\varphi(q))^2 .
$$
设 $i$ 在任意一个至多 $M$ 个连续整数的位置中，$u=a+qi,\ v=\sigma u+h$ 仍在 $[1,X]$。则两者同为素数的无权个数满足
$$
               \ll (M+\sqrt N)\frac{B_q}{L^2} V_q(h),
                      \qquad M\le N .
 \tag{9}
$$

下面给出所需筛上界的证明。令 $Z=N^{1/20}$，只用 $p\nmid q$ 的素数筛去 $p\mid uv$ 的位置。每个 $p$ 的坏类集 $\Omega_p$ 大小为 $\nu_p=2-\mathbf1_{p\mid h}$，因 $2\mid q$ 而有 $\nu_p<p$。取
$$
 t_p(i)=\frac{\nu_p-p\mathbf1_{i\bmod p\in\Omega_p}}{p-\nu_p},
 \quad F(i)=\sum_{\substack{d\le Z\\(d,q)=1}}\mu^2(d)\prod_{p\mid d}t_p(i),
 \quad G=\sum_{\substack{d\le Z\\(d,q)=1}}\mu^2(d)
                                     \prod_{p\mid d}\frac{\nu_p}{p-\nu_p}.
$$
$t_p$ 局部均值为零，均方为 $\nu_p/(p-\nu_p)$。故在所给区间上 $\sum F(i)^2\le M G+O(Z^4)$。确实，每对分母的完整周期平均由正交性得到，余段长度最多是两分母之积，单个分母对应的乘积绝对值至多二，只有 $p=3$ 可能超过一，故两个分母对应的乘积绝对值至多四。筛后位置均有 $F(i)=G$。

为下估 $G$，取 $z_1=Z^{1/10}$，先把 $p\le z_1,\ p\nmid q$ 的 Euler 乘积完全展开。按各项的权重归一到概率一，$\log d$ 的期望为
$\sum_{p\le z_1,p\nmid q}(\nu_p/p)\log p\le 2\log z_1+O(1)$。所以 $d\le Z$ 保留至少一半权重。比较局部因子并用 Mertens 估计得
$$
 G\gg \prod_{\substack{p\le z_1\\p\nmid q}}(1-\nu_p/p)^{-1}
          \gg L^2(\varphi(q)/q)^2/V_q(h).
$$
除去 $u$ 或 $v$ 不超过 $Z$ 的至多 $2Z$ 个位置，其余素数对都在筛后。故上界为 $M/G+O(Z^4/G^2+Z)$。这给出 (9)。

还需要对每个固定符号 $\tau$ 有
$$
    \sum_{\substack{P\le6N\ {\rm prime}\\h=h_0+\tau qP\ne0}}
                                  V_q(h)^2\ll N/L .
 \tag{10}
$$
将平方展开为 $\sum_{d\mid h,(d,q)=1}\gamma(d)$，系数支撑在平方自由数上，$\gamma(p)=(1-1/p)^{-2}-1\le4/p$ 对 $p\ge3$ 成立。对 $d\le\sqrt N$，$P$ 必须落在一个模 $d$ 的类。若可逆，素数个数 $\ll N/(L\varphi(d))$。这是 Brun–Titchmarsh 上界，也可用刚才的筛式只筛一个线性式、置 $\nu_p=1$ 对 $p\nmid d$，在长度 $O(N/d)$ 的区间内得到。若不可逆，至多有一个素数，也可并入该界。因为 $\sum_{d\ {\rm odd}}\gamma(d)/\varphi(d)<\infty$，这部分满足要求。更大的 $d$ 对每个 $h$ 的贡献至多
$$
             N^{-1/2}\sum_{d\mid h}4^{\omega(d)}
                  \ll N^{-1/2} X^{o(1)}=o(1)
$$
这里 $0<|h|\ll X$，只需对平方自由约数求和，也可用一般约数界。由素数定理即得 (10)。

## 5　从总量到正比例

式 (8) 中有 $P=|s|\le 6N$，每个三元组的权至多 $O(L^3)$。$h=0$ 或 $u=v$ 的贡献为 $O(NL^3)$，可以删去。在 (9) 中限制 $u<\eta X$ 或 $v<\eta X$，位置数至多 $\eta N+2$。结合 (10) 与 Cauchy，这两部分的加权总量为
$$
                   O((\eta+N^{-1/2})N^2 B_q).
$$
对每个符号，$P<\eta N$ 或 $|h|<\eta X$ 将素数限制在总长 $O(\eta N)$ 的至多两个区间。固定 $\eta>0$ 后，素数定理的统一前缀误差给出 $O(\eta N/L)$ 个素数。再用 (9)、(10) 和 Cauchy，这部分的加权总量至多 $O(\sqrt\eta\,N^2 B_q)$。因此取充分小的固定 $\eta$，仍保留 (8) 的固定正比例。

记剩余每个 $P,\tau$ 的无权计数为 $R_{P,\tau}$。于是
$$
 \sum_{P,\tau} R_{P,\tau}\gg \frac{N^2 B_q}{L^3},\qquad
 \sum_{P,\tau} R_{P,\tau}^2\ll \frac{N^3 B_q^2}{L^5}.
$$
第二式是 (9)、(10) 的直接结果。共有 $O(N/L)$ 项。先删去 $R_{P,\tau}<c_2 N B_q/L^2$ 的项，取 $c_2$ 充分小，剩下的和仍有同阶下界。由 Cauchy 至少有常数乘 $N/L$ 项，每个 $P$ 至多算两次。还可删去整除 $q$ 或非零 $h_0$ 的 $O(1)$ 个大素数。这证明定理 1。

## 6　适用范围

对这些 $q$，$P$ 是与 $X/q$ 同阶的单个素数。偏移由 $q$ 和这个素数组成，无需再乘一个不受控的小整数。代价是 $|qP|\ge\eta X$。本定理不给出指定差二、指定和 $X$，也不能据此推断它们的计数大于零。

[下一篇](graph-three-primes.md)允许把偏移放进指定的较短区间，计算主项，但剩余类的选择须遵守另一组量词。[EH 的反向公式](../Elliott–Halberstam/graph-prime-test.md)解释为什么仅有 (8) 的固定常数下界还不能给出完整的分布定理。这里用的深输入是前述 Maynard 下界权，未另行提高它的分布指数。
