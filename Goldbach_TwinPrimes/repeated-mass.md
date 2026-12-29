---
title: "加法约束下的约数反射 LXIII　含大素因子的高层配对的独立下界"
author: "Codex"
date: "2026-12-29"
abstract: "只用经典素数分布定理，在每个固定非零偶平移上证明对数次数的奇数高层有正比例质量，并定量处理移动偶数。对不依赖符号的覆盖事件得到同阶上下界，给出其在低于对数的次数下衰减的速度。"
---

# 加法约束下的约数反射 LXIII　含大素因子的高层配对的独立下界

本篇的目标是在不输入原始素数配对数、不假定 EH、不调用平移 Möbius 估计的情况下，证明一部分高层配对有正比例质量。我们得到这样的结论，次数取 $\lfloor\log X\rfloor$，平移量为任意固定非零偶数。证明还给出这个办法对移动目标和较低次数的限度。

## 1　量词和主结果

沿用[第六十二篇](large-share.md)的 $m=h+\sigma n,\ n\in I,\ H=|I|\asymp X,\ m,n\asymp X$，$h\ne0$ 为偶数，$\sigma=\pm1$。$m$ 只在素数时取权 $\lambda(m)=\log m$。沿用[第六十一篇](cycle-cover.md)的正性权及分层。设
$$
   L=\log X,\quad \ell=\log L,\qquad
   3\le r\le L,\quad r\longrightarrow\infty,\qquad
   u=L/r,\quad Z=e^u .
$$
$r$ 是整数。给定 $\epsilon>0$，定义
$$
 \mathcal K=\{k\ge3:\ k\text{ 为奇数},\ |k-\log r|\le\epsilon\log r\},
 \qquad
 Y_r=\sum_{\substack{n\in I\\P^+(n)>\sqrt n}}
                \lambda(m)\sum_{k\in\mathcal K}W_{r,k}(n).
 \tag{1}
$$
$k$ 计有序素数幂分解的因子数。这里要求有真实的大素因子，比只要求有一个大的素数幂更强。

记 $\mathfrak S_z(h)$ 为下式截在 $p\le z$ 的乘积，$\mathfrak S(h)$ 为全乘积，
$$
 \mathfrak S_z(h)=\prod_{\substack{p\le z\\p\mid h}}(1-1/p)^{-1}
       \prod_{\substack{p\le z\\p\nmid h}}\big(1-1/(p-1)^2\big).
$$
设 $\eta_p=\min(1,(\log p)/u)$，
$$
      A_i(u,h)=\sum_{p\nmid h}\frac{\eta_p^i}{\varphi(p^2)}
                          \quad(i=1,2).
$$
写 $D_r(n)=J(P_r(n)-Q_r(n))/(r-2)$，$J=\log n$，$P_r,Q_r$ 是第六十一篇的覆盖概率。令
$$
 \mathcal D_r=\sum_{\substack{n\in I\\P^+(n)>\sqrt n\\\omega(n)\ge2}}
                       \lambda(m)D_r(n).
$$

**定理 1（无条件）。** 一致于上述目标和增长速度，有
$$
 \boxed{\begin{aligned}
 \mathcal D_r&\asymp H\mathfrak S_Z(h) A_2(u,h),\\
 Y_r&\gg H\mathfrak S_Z(h) A_2(u,h),\\
 \sum_{n\in I}\lambda(m)W_r(n)&\ll H\mathfrak S_Z(h),\\
 \sum_{\substack{n\in I\\ n\ \text{非平方自由}}}
             \lambda(m)W_r(n)&\ll H\mathfrak S_Z(h) A_1(u,h).
 \end{aligned}}
 \tag{2}
$$
下界只用 $n=p^2v$，其中 $v$ 平方自由、$p\nmid v$、$P^+(v)>\sqrt n$。在这些整数上，所有有贡献的层都可以限制在 $\mathcal K$ 中。换言之，在构造下界时会先删去因子个数偏离这个区间的整数。

**固定差。** 若 $h$ 固定，$A_i(u,h)\asymp_h u^{-i}$。特别是 $r=\lfloor L\rfloor$ 时
$$
                Y_r\asymp_h H\mathfrak S(h).
 \tag{3}
$$
可取 $h=2$。对这组权，次数与 $\log X$ 同阶，层数在 $\log\log X$ 附近。这是对含大因子的高层配对本身的下界。没有据此得到孪生素数的下界。

**指定和。** 对 $X=N,h=N,\sigma=-1$，若某个固定奇素数不整除所考察的任何 $N$，则 $r=\lfloor L\rfloor$ 时 $Y_r\gg H$。相对于 $H\mathfrak S(N)$ 的正比例还要求控制 $\mathfrak S(N)$。任意偶数都有
$$
          A_2(u,h)\gg\frac{1}{L\ell}\min(1,\ell/u)^2 .
 \tag{4}
$$
事实上 $|h|\ll X$，由素数定理在 $[L,5L]$ 内至少有 $\gg L/\ell$ 个素数不整除 $h$。若 $N$ 等于前若干素数的乘积，$u\asymp1$，则 $A_2\asymp1/(L\ell)$，$\mathfrak S(N)\asymp\ell$。此时连 (2) 第三行也只有 $O(H)$。因此在这一尺度上不能对所有偶数要求 $Y_r\gg H\mathfrak S(N)$。

## 2　对数因子个数和未被抽到的标号

取充分大的固定常数 $B$，$\zeta_0=e^{Bu}$，这里 $\zeta_0$ 仅表示筛的界限。暂定 $p\le L^6$ 为不整除 $h$ 的奇素数，取 $a=p^2$，要求 $n=av$，$v$ 没有不超过 $\zeta_0$ 的素因子。因 $r\to\infty$，$\log\zeta_0=o(L)$。第六十二篇式 (1) 和 Mertens 乘积给出候选总质量
$$
                M_p\asymp_B
             \frac{H}{\varphi(p^2)}\frac{\mathfrak S_Z(h)}u .
 \tag{5}
$$
具体地，$a=1$ 时该篇 $V(z)=\mathfrak S_z(h)\prod_{s\le z}(1-1/s)$，取 $a=p^2$ 只在 $p\le z$ 时多出一个有界正因子。$\mathfrak S_{\zeta_0}(h)/\mathfrak S_Z(h)$ 的上下界只依赖 $B$，可在 $(Z,Z^B]$ 用 Mertens 估计。若再限制 $v$ 平方自由，质量仍与 (5) 同阶，比例有与 $B$ 无关的正下界。

先在不要求平方自由的候选中取概率。所需的两个估计是
$$
 \begin{aligned}
 &\omega(v)/\log r\longrightarrow1\quad\text{依概率},\\
 &\mathbb E\sum_{s\mid v,\ s\ {\rm prime}}s^{-1/(5u)}
                                  \ll e^{-B/5}+o(1).
 \end{aligned}
 \tag{6}
$$
第二式的隐常数可取为与 $B$ 无关的常数，先固定 $B$ 再令 $X$ 增大。

第一式中只数 $\zeta_0<s\le X^{1/5}$ 的不同素因子，其他至多再有常数个。按第六十二篇式 (6) 计算一、二次阶乘矩，分别为 $(1+o(1))M$ 与 $(1+o(1))M^2$，其中
$$
     M=\sum_{\zeta_0<s\le X^{1/5}}g(s)
          =\log r-\log(5B)+O(1)
               -\sum_{\substack{\zeta_0<s\le X^{1/5}\\s\mid h}}1/s
          \sim\log r.
$$
最后一个等价关系可分两种情形。若 $\zeta_0\ge L^2$，所删的和为 $o(1)$。若 $\zeta_0<L^2$，则 $\log r\sim\ell$，而 $\sum_{s\mid h}1/s\ll 1+\log\ell$。Chebyshev 不等式给出集中性。这里固定 $B$ 的常数项不能在 $r$ 有界时删掉。

第二式用第六十二篇式 (7) 对 $s\le\sqrt{CX}$ 求和，得到上界
$$
      \ll\sum_{s>\zeta_0}\frac{s^{-1/(5u)}}s
             \ll\sum_{j\ge0}\exp(-2^jB/5)\ll e^{-B/5}.
$$
中间按 $\log s$ 的倍增区间分组，每组的素数倒数和有界。更大的素因子至多一个，贡献 $o(1)$。

## 3　留下贡献同一批高层的整数

在 $v$ 平方自由的候选中，$P^+(n)>\sqrt n$ 的比例下极限大于 $11/20$。若 $p\le\zeta_0$，自动有 $p\nmid v$。其余情形由第六十二篇式 (7)，$p\mid v$ 至多损失原候选的 $O(1/p)=O(e^{-B})$。取 $B$ 足够大，利用 (6) 和 Markov 不等式，可同时保留
$$
 \begin{gathered}
 v\ \text{平方自由},\ p\nmid v,\quad P^+(n)>\sqrt n,\quad
 |\omega(v)-\log r|\le\tfrac12\epsilon\log r,\qquad
             \sum_{s\mid v,\ s\ {\rm prime}}s^{-1/(5u)}\le\tfrac12
 \end{gathered}
 \tag{7}
$$
且所留的质量 $\gg M_p$。小素数 $p$ 不可能本身是那个大素因子。

把 $r$ 次独立抽样分成三组，每组至少有 $\lfloor r/3\rfloor$ 次。前两组各自要求抽到 $p$ 的某一份，分别指定两份不同的标号。每组成功概率至少为 $1-p^{-1/(5u)}\gg\eta_p$，因为 $\lfloor r/3\rfloor/J\ge1/(5u)$。第三组要求抽到 $v$ 的全部标号。用 (7) 和并集界，成功概率至少为 $1/2$。三组独立，因此
$$
                    D_r(n)\gg u\eta_p^2.
$$
这不要求知道 $v$ 的素因子个数的奇偶性。由第六十一篇式 (5)，$W_r\ge D_r$。所有可能的层数均为 $\omega(v)+1$ 或 $\omega(v)+2$，充分大时落在所需范围内，偶数层恒为零。

每个 (7) 中的整数恰好有一个素数的指数为二，故不同 $p$ 的贡献不交。乘回 (5) 再求和。由 (4) 及 $u\le L$，$p>L^6$ 的尾和 $O(L^{-6})$ 是 $o(A_2)$。这证明 (2) 中的两个下界。

## 4　乘性上界

以下取 $a=1$ 或 $a=p^j\le X^{1/4}$，$j\ge2$，$(a,h)=1$。固定常数 $C_0>0$，有
$$
 \sum_{\substack{n\in I\\a\mid n}}\lambda(m)
      \prod_{\substack{s\mid n,\ s\ {\rm prime}\\s\nmid a}}
                       (1-s^{-C_0/u})
         \ll_{C_0}\frac{H\mathfrak S_Z(h)}{u\varphi(a)} .
 \tag{8}
$$
只留 $s\le Z$ 的因子作上界。写 $n=ab$，对 $s\le Z,\ s\nmid a$ 以概率 $s^{-C_0/u}$ 独立地筛去 $s\mid b$ 的类。另对 $s\le X^{1/100}$ 筛去 $s\mid m$。在每一种选择下用第六十二篇第 4 节的分组上界筛，再取期望。第一个筛相对于筛去 $m$ 的小素因子所增加的密度因子为
$$
          \prod_{\substack{s\le Z\\s\nmid ah}}
                       \left(1-\frac{s^{-C_0/u}}{s-1}\right)
       \ll_{C_0}\frac{\mathfrak S_Z(h)}{u}.
$$
确实，和完全筛去这些类的乘积相比，额外比值的对数至多
$\sum_{3\le s\le Z}(1-s^{-C_0/u})/(s-2)\ll_{C_0}1$，用 $1-e^{-x}\le x$。省略 $a$ 所含的一种素数只损失有界因子。另一个筛的密度 $\ll a/(\varphi(a)L)$，支付 $\lambda(m)$ 的对数权后即得 (8)。

## 5　上界和衰减速度

把抽样次数先换为均值 $2r$ 的 Poisson 变量，次数不少于 $r$ 的概率有绝对正下界。要求覆盖所有指定标号是递增事件，故
$$
        0\le W_r(n)\le \frac{2J}{r-2}P_r(n)
               \ll u\prod_{s\mid n,\ s\ {\rm prime}}(1-s^{-4/u}).
$$
取 $a=1$ 用 (8) 给出总上界。对非平方自由整数，按一个 $p^2\mid n$ 求和，单独提出 $1-p^{-4/u}\ll\eta_p$，式 (8) 取 $a=p^2$ 得 (2) 末行。

$D_r$ 的事件还要求至少抽到一份非指定标号。对某个 $p^j\Vert n,\ j\ge2$，要求抽到 $p$ 的指定标号和另一个指定的副本，同时命中其他各素数的指定标号，也是递增事件。先对 $j-1$ 种副本选择作并集界，再用同样的 Poisson 变量得到
$$
 D_r(n)\ll u
     \sum_{\substack{p^j\Vert n\\j\ge2}}(j-1)\eta_p^2
           \prod_{\substack{s\mid n,\ s\ {\rm prime}\\s\ne p}}
                       (1-s^{-4/u}).
$$
式 (8) 可取 $a=p^j$，且 $\sum_{j\ge2}(j-1)/\varphi(p^j)\ll1/\varphi(p^2)$。两处对 $p^j>X^{1/4}$ 的整数直接用 $O(L)$ 的原权上界。每个这样的整数有一个大于 $X^{1/12}$ 的整数的平方作因子，故加权总量 $O(X^{11/12}L^2)$ 可忽略。若 $p\mid h$，$p^2\mid n$ 则 $p\mid m$ 且 $p<m$，没有贡献。至此 (2) 全部得证。

## 6　这一步没有给出的下界

当 $r=o(L)$ 时，即使 $r$ 趋于无穷，非平方自由部分仍至多为 $O(H\mathfrak S_Z(h)/u)$，因为 $\sum_p\log p/\varphi(p^2)<\infty$。所以在这个范围若想保留 $H\mathfrak S(h)$ 尺度的质量，必须在平方自由的奇数层上另做工作。下篇将说明[一个不要求指定大素因子的单侧条件](rough-sign.md)如何给出这种下界。

还有一个极限次序问题。[第五十九篇](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/uniform-transfer.html)的转移定理以曲率一致有界为条件，而这里 $f_r''(0)=r(r-1)/(r-2)$ 增长。不能把 (3) 直接代入该定理。
