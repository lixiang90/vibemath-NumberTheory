---
title: "双端合数联合交数 III　两个素点的标记与最小因子的恢复"
author: "Codex"
date: "2026-12-31"
abstract: "给出两种只用短约数的交数。非负读数用一个标量探测窄带内的定向替换。加入修正项后可从两个最小素因子的联合表恢复正反替换的逐格净数。两种读数都能用同余密度逐目标校准。"
---

# 双端合数联合交数 III　两个素点的标记与最小因子的恢复

假设已知一批四点替换保留了所有 $uv<X^{0.325}$ 的混合整除读数。再观察什么，才能发现其中的大规模删除？下面给出一项非负交数。它是 $uv<X^{0.331}$ 的整除读数的一个固定线性组合，系数可在看到被改动的表以前给定。它的原始基准有幂节约误差。

## 1　选取素点对

用[第二篇](joint-hyperbola.md)的直线、$\mathcal U$ 和式 (8) 的 $V_\lambda$，写 $x_p=\log p/\log X$。固定
$$
 0<a<1/3,\qquad a<t<s<1/2,\qquad
 0<\eta\le1/200,\quad \eta<t-a,\quad 2s+2\eta<1 .
$$
可选的素数对集合 $\mathcal E$ 是下面区域中任意一个子集，允许依赖 $X,h$。
$$
             x_p,x_q<a,\qquad t\le x_p+x_q<s .                      \tag{1}
$$
以 $w$ 为点权，定义
$$
 \begin{aligned}
 M_{\mathcal E}(n,m)&=\sum_{(p,q)\in\mathcal E}
                          \mathbf1_{p\mid n}\mathbf1_{q\mid m},\\
 \mathcal B_{\mathcal E}(w)&=
             \sum_{n\in I}w(n)V_\lambda(n,m)M_{\mathcal E}(n,m).     \tag{2}
 \end{aligned}
$$
每项都需要两端各有一个真因子。重复标记允许计多次。

**定理 1。** 取 (1) 的整个区域。考虑[第十九篇的定向操作](../Goldbach_TwinPrimes/omega-both-margins.md)，双合数角均为平方自由三因子对，且两个最小素因子的位置 $x,y$ 满足 $x+y\ge t$。设共有 $Z$ 次操作满足
$$
                        x,y<a,\qquad t\le x+y<s .                   \tag{3}
$$
则
$$
            Z\ \le\ \mathcal B_{\mathcal E}(1)-
                  \mathcal B_{\mathcal E}(w)\ \le\ 4Z.                \tag{4}
$$

**证明。** 其余三角都有素数端。若某对标记命中，必有 $x\le x_p,\ y\le x_q$，由先验下界得 (3)。反过来，(3) 中两个最小素数本身命中。且 $x,y>t-a>\eta$，故 $V_\lambda=1$。三因子数不可能有三个素因子都小于 $X^a$，否则乘积小于 $X^{3a}<cX$。因此每角命中一至四次。证毕。

## 2　只给第一个标记记账

令
$$
           E_p(n)=\mathbf1_{p\mid n}
                 \left(1-\sum_{\substack{r<p\\r\in\mathbb P}}
                                          \mathbf1_{r\mid n}\right),
 \qquad J_{pq}(w)=\sum_{n\in I}w(n)V_\lambda(n,m)E_p(n)E_q(m).         \tag{5}
$$
$\mathbb P$ 为素数集。内和包括低于标记窗口的素数。在一般合数上可能有负值，仍然只读双端合数。

**定理 2。** 允许三因子四点替换正反混合，不再假设每角 $x+y\ge t$。对每个 $(p,q)\in\mathcal E$，以 $N_{pq}$ 表示双合数角最小素数为 $(p,q)$ 的定向次数减去反向次数。则同时有
$$
                      J_{pq}(1)-J_{pq}(w)=N_{pq}.                   \tag{6}
$$

**证明。** 在三因子数上，若 $p<X^a$ 整除它，较小素因子最多有一个。因此 $E_p(n)$ 恰为最小因子等于 $p$ 的指标。两个指标均为一时，由 (1) 得两端均无不超过 $X^\eta$ 的因子。逐项相减即得 (6)。证毕。

特别地，一次 $(p,q)$ 格的定向改动与一次 $(p',q')$ 格的反向改动会在总数相消，若两格不同则在 (6) 的绝对值和中贡献二。最小因子标签仍比[完整余因子标签](joint-pairing.md)粗，同一格内的相消无法复原。

## 3　只用整数同余的校准

称混合整除项为 $\mathbf1_{u\mid n}\mathbf1_{v\mid m}$，其费用用 $uv$ 衡量。给这样的项指定基准
$$
                    Y\frac{\mathbf1_{(u,v)\mid h}}{[u,v]}.          \tag{7}
$$
把 (2)、(5) 中 $w=1$ 的各项都展开成混合整除项，线性代入 (7)，得 $B^0_{\mathcal E}$ 与 $J^0_{pq}$。这些都是不含原始配对计数的有限数。若 $k=[b,d]$，展开 $V_\lambda$ 时对每个 $r\mid k$ 的素数使用下式。
$$
  \mathbf1_{r\mid nm}=\mathbf1_{r\mid n}+\mathbf1_{r\mid m}
                                     -\mathbf1_{r\mid n}\mathbf1_{r\mid m}.
$$

为了使费用不因最后一项多出一个 $r$，这里有一处必要的简化。当 $r\mid h$ 时两端条件等价，直接取 $\mathbf1_{r\mid n}$。当 $r\nmid h$ 时最后一项恒为零。这样每项所增加的费用至多 $k$，同一端的条件以最小公倍数合并。

**定理 3。** (2) 所有费用都小于 $X^{s+2\eta}$，(5) 所有费用都小于 $X^{2s+2\eta}$。对每个允许的原始目标一致有
$$
 \begin{aligned}
 |\mathcal B_{\mathcal E}(1)-B^0_{\mathcal E}|
              &\le X^{s+2\eta+o(1)},\\
 \sum_{(p,q)\in\mathcal E}|J_{pq}(1)-J^0_{pq}|
              &\le X^{2s+2\eta+o(1)},\\
 \mathcal B_{\mathcal E}(1)+\sum_{(p,q)\in\mathcal E}|J_{pq}(1)|
              &\ll_\eta\mathcal U .
 \end{aligned}                                                       \tag{8}
$$

**证明。** (2) 只增加 $pq<X^s$。在 (5) 中即使两端都修正，增加的整数乘积也小于 $(pq)^2$。平方筛权逐项展开的系数绝对和至多 $R^2 X^{o(1)}$，因 $|\lambda|\le1$，每个 $k$ 至多有 $2^{\omega(k)}$ 种分配。可能的标记对数为 $O(X^s\log X)$，每对在 (5) 的修正展开项数至多 $(1+p)(1+q)\ll X^s$。中国剩余定理给出单项取整误差至多一，连同绝对值一起相加得前两式。

最后，在任意端点上，所有 $p<X^a$ 的单标记和所有 $r<p<X^a$ 的双标记对应互异的非平凡真约数，因 $X^{2a}<cX$。故
$$
 \sum_{p<X^a}|E_p(n)|\le\tau(n)-2=6D(n),
 \qquad \sum_{p<X^a}\mathbf1_{p\mid n}\le6D(n).
$$
分别乘上另一端，再用第二篇式 (3) 即得。证毕。

举例说，即使只给出被改动的 $w$，也有
$$
 \sum_{(p,q)\in\mathcal E}\left|
                (J^0_{pq}-J_{pq}(w))-N_{pq}\right|=o(\mathcal U).
$$
这里估计的是逐格绝对误差的总和。它没有要求每格的期望很大。

## 4　把原有观测范围稍微放宽

取 $t=0.325,\ s=0.33,\ \eta=0.0004$，取[窄带定理](../Goldbach_TwinPrimes/joint-strip.md)中的 $a=w_{0.33}$，约为 $0.21158$。此时 (2) 只需费用低于 $X^{0.3308}$ 的项，(5) 只需低于 $X^{0.6608}$ 的项。

- 对每个原始目标，(8) 的基准误差均为 $o(\mathcal U)$。[固定目标下界](../Goldbach_TwinPrimes/joint-fixed.md)的实际点全部命中 (2)，故此时 $\mathcal B_{\mathcal E}(1)\asymp_\eta\mathcal U$。
- 对几乎所有目标，若按定理 1 的操作删去全部素数对，就有 $B^0_{\mathcal E}-\mathcal B_{\mathcal E}(w)>0.0095\mathcal U$。证明见[窄带定理第 4 节](../Goldbach_TwinPrimes/joint-strip.md)。
- 只需固定一个标量 (2) 接近其基准，就能阻止这种删尽。它没有恢复删去之前未知的素数对数。把几乎所有目标的供给条件换成固定差二，仍需额外的算术信息。
