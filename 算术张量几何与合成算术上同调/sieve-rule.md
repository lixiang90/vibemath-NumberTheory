---
title: "从等差数列到二元加法 II　改动禁余类后的线性形式计数"
author: "Codex"
date: "2027-01-02"
abstract: "在改动素数的倒数和有限时，将非平行形式的联合计数化为素数线性方程定理。给出单点分布、等差数列计数与局部因子。"
---

# 从等差数列到二元加法 II　改动禁余类后的线性形式计数

取[第一篇](sieve-source.md)的规则
$$
 b_2=b_3=0,\quad D_b=\{p:b_p\ne0\},\quad \sum_{p\in D_b}1/p<\infty,
 \quad A_b=\{n\ge2:\ n\bmod p\ne b_p\ (p\le\sqrt n)\}.
$$
为了处理二元计数的平均值，需要先说明一批方向不同的线性形式可以怎样同时进入 $A_b$。

## 1　整数盒上的上界

以下给出所用上界筛的一个统一证明，方法同[上一组上界筛](tuple-compact.md)。在边长 $O(H)$ 的 $d$ 维整数盒内，对一些 $p\le H^\delta$ 各排除模 $p$ 的向量集合 $\Omega_p$，记 $g_p=|\Omega_p|/p^d\le K/p$ 且 $g_p<1$。固定 $K,d$，取 $\delta>0$ 充分小，则剩余点数
$$
                  \ll H^d\prod_p(1-g_p).                           \tag{1}
$$
常数与各集合的形状无关。若遇到 $g_p=1$ 则无剩余点。

略去 $g_p=0$ 的素数，令 $M=H^{1/10}$，所有指标限于所用素数支撑的平方自由数，写 $f(a)=\prod_{p\mid a}g_p/(1-g_p)$，$G=\sum_{a\le M}f(a)$。取独立 Bernoulli 变量 $Y_p$，均值为 $g_p$，置
$$
 U=\frac1G\sum_{a\le M}\mu(a)\prod_{p\mid a}\frac{Y_p-g_p}{1-g_p}.
$$
全零处 $U=1$，正交性给 $\mathbb E U^2=1/G$。按 $\prod_{p\mid l}Y_p$ 展开，系数绝对值至多一，因为分子中的
$\prod_{p\mid l}(1-g_p)^{-1}\sum_{a\le M/l,(a,l)=1}f(a)$
可展开为 $G$ 中互不重复的项。

换成实际禁类指标。对模 $r\le M^2$，交集含 $r^d\prod_{p\mid r}g_p$ 个向量类，每类的盒计数误差 $O_d((H/r)^{d-1})$。所以 $U^2$ 的计数误差至多
$$
       O_d\left(H^{d-1}\sum_{r\le M^2}(3K)^{\omega(r)}\right)
                           \ll H^{d-1+1/5+o(1)} .
$$
在全体 $f(a)$ 归一化的概率下，$\log a$ 的均值为 $\sum g_p\log p\le K\delta\log H+O_K(1)$。由 Markov 不等式取 $\delta$ 足够小便有 $G\ge\frac12\prod(1-g_p)^{-1}$。有限个 $p\le 2K$ 的非零剩余比例至少为 $p^{-d}$，其余由 Mertens 公式给出乘积下界 $\gg_{K,d}(\log H)^{-K}$。误差可吸收，得 (1)。

特别地，若排除 $k$ 个固定的两两不平行仿射形式分别命中一个指定剩余类，则除有限多个素数外
$$
                         g_p=k/p+O_{\Psi}(p^{-2}).
$$
这是因为每个超平面占 $1/p$，每对交集占 $1/p^2$。从而上界为 $O_\Psi(H^d/\log^k H)$。删去一个筛素数只改变常数，有限个坏素数可以直接忽略。对整数区间中的两个平行形式，若知道每个素数排除的类数，则直接用 (1) 中的实际乘积。

## 2　固定形式的结论

设 $\psi_i(x)=a_i\cdot x+c_i$ 为固定整数仿射形式，$1\le i\le k$，$a_i\ne0$，任意两个在 $\mathbb Q$ 上不成比例。设凸体 $\mathcal K_X\subset[-CX,CX]^d$，上面所有 $\psi_i$ 都在 $[cX,CX]$，$0<c<C$ 固定。写
$$
 B_p(b,\Psi)=\frac{\Pr_{x\bmod p}(\psi_i(x)\ne b_p\ \forall i)}
                         {(1-1/p)^k}.
$$

**定理 1。** 对每条固定规则，
$$
 \#\{x\in\mathcal K_X\cap\mathbb Z^d:\ \psi_i(x)\in A_b\ \forall i\}
   =\frac{\operatorname{vol}(\mathcal K_X)}{\log^k X}
          \prod_p B_p(b,\Psi)+o_{b,\Psi,c,C}(X^d/\log^k X).          \tag{2}
$$
局部因子可为零。其他情况下乘积收敛到正数，因为通常素数处 $B_p=1+O_\Psi(p^{-2})$，对禁类一致。

使用的外部输入是固定非平行仿射形式在素数上的渐近式，见 [Green–Tao 的线性方程论文](https://arxiv.org/abs/math/0606088)、[Möbius 与幂零序列的正交性](https://arxiv.org/abs/0807.1736)及 [Green–Tao–Ziegler 逆定理](https://arxiv.org/abs/1009.3998)。在固定正比例区间内可将对数权除掉。高次素数幂只涉及 $O_C(X^{1/2}\log X)$ 个值，每个值有 $O_\Psi(X^{d-1})$ 个原像，乘固定对数幂仍可忽略。以下给出从该输入到 (2) 的推导。

## 3　有限修改和精确的局部因子

先假设 $D_b$ 有限。可再取有限素数集 $S\supset D_b$，包含所有需要观察的固定模数的素因子。固定足够大的整数 $V$，令 $M=\prod_{p\in S}p^V$。先舍弃某个 $p^V\mid\psi_i(x)$ 的点。对固定的 $p,i$，这个条件占 $O_\Psi(p^{-V})$ 的向量类，因为可沿 $a_i$ 的一个非零系数求解。对每个这样的类写 $x=r+p^V u$，在其他小素数处使用 (1)，得到被舍弃的合格点总数至多
$$
         O_{\Psi,c,C}\left(\frac{X^d}{\log^k X}
                          \sum_{p\in S}p^{-V}\right)
$$
对每个固定 $S,V$ 且 $X$ 足够大成立。这里参数盒的边长为 $O(X/p^V)$，可先固定 $V$ 再令 $X$ 增长，上界常数不随 $V$ 增长。

其余按 $x=r+Mu$ 分类。丢掉在 $S$ 中命中禁类的 $r$。令
$$
 a'_i=\prod_{p\in S}p^{v_p(\psi_i(r))},\qquad
                    L_i(u)=\frac{\psi_i(r+Mu)}{a'_i}.
$$
指数都小于 $V$ 且在该类固定，$L_i$ 为整数仿射形式，在每个 $p\in S$ 处恒为单位。对充分大的 $X$，端点 $\psi_i(x)\in A_b$ 当且仅当 $L_i(u)$ 是素数。若商为合数，其不超过商的平方根的素因子在 $S$ 外，会被零禁类排除。若商为素数，它大于 $\sqrt{\psi_i(x)}$，因为 $a'_i$ 固定。商为一的可能也已由 $X$ 足够大排除。

对 $L_i$ 使用素数形式定理。在 $p\notin S$ 处，变量替换和除数均可逆，故局部因子为 $B_p(0,\Psi)$。在 $p\in S$ 处，因所有商均为单位，因子为 $(1-1/p)^{-k}$。每类体积为 $\operatorname{vol}(\mathcal K_X)/M^d$。对 $r$ 求和再让 $V\to\infty$，可用类的比例趋于
$\prod_{p\in S}\Pr_{x\bmod p}(\psi_i(x)\ne b_p\ \forall i)$。
这恰好恢复 (2)。证明允许进一步固定 $x$ 的任一固定模数的类，只须在 $r$ 求和时计入这一限制。

## 4　无限修改

把 $p>Y$ 的禁类改回零，记为 $b^{[Y]}$。若两次计数不同，某个 $i$ 在某个 $p\in D_b$，$Y<p\le\sqrt{CX}$，命中零或 $b_p$。并且所有端点都通过了两套规则之一的全部小素数检查。取 $Y$ 大于固定坏素数。命中条件有至多 $2p^{d-1}$ 个向量类。在每类上写 $x=r+pu$，略去 $p$ 对其余筛选用 (1)，边长参数 $H\asymp X/p\gg\sqrt X$，所以代价至多
$$
               \ll_{\Psi,c,C}\frac{X^d}{p\log^k X}.
$$
具体地，其他素数上的变量替换可逆，小素数的筛限可选为 $H^\delta<\sqrt{cX}$。对两套规则、位置及 $p$ 求和，归一化后的代价为 $O(\sum_{p\in D_b,p>Y}1/p)$。局部乘积则由绝对收敛趋于目标。先令 $X\to\infty$，再令 $Y\to\infty$ 即证。

## 5　单点及等差数列

取一个形式 $x$。对每个固定 $m$ 及剩余类 $r$，上述固定模数版本给出
$$
 \#\{n\le X:n\in A_b,\ n\equiv r\bmod m\}
 =\frac{X}{\log X}\left(
   \frac{\mathbf1_{r\not\equiv b_p\bmod p\ \forall p\mid m}}{\varphi(m)}
                           +o_{b,m}(1)\right).                      \tag{3}
$$
从二倍区间到初段可先相加有限层，余尾由 (1) 的单点上界求和，归一化后可任意小。取 $m=1$ 即得 $|A_b\cap[1,X]|\sim X/\log X$，从而倒数和发散。

若存在共同整数向量 $v$ 使 $a_i\cdot v=1$ 对所有 $i$ 成立，则各处作平移 $x\mapsto x-b_p v$，得到 $B_p(b,\Psi)=B_p(0,\Psi)$。特别是 $x,x+t,\ldots,x+(k-1)t$ 的主项和真正素数完全一样。对 $x,y,z,x+y-z$ 也如此，这正是[二元平均篇](../Goldbach_TwinPrimes/sieve-average.md)所需的四点计数。对于平行的两形式，(2) 不适用，见[稳定性篇](sieve-stability.md)。
