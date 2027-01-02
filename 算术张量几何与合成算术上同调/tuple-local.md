---
title: "素数元组的局部概率 I　从同余计数到一个缺失的极限"
author: "Codex"
date: "2027-01-02"
abstract: "从中国剩余定理推导奇异级数，区分有限同余、单点素数定理与多点稀有事件。在同一个带参数的约数和中连接可算的局部平均和真正的素数元组。"
---

# 素数元组的局部概率 I　从同余计数到一个缺失的极限

取互异的固定整数 $h_1,\ldots,h_k$，记 $\mathcal H=\{h_1,\ldots,h_k\}$。在 $X<n\le2X$ 中等概率抽一个整数，问 $w_i=n+h_i$ 同时为素数的概率。本文始终先固定 $k$ 和这些位移，再令 $X$ 增长。讨论的是哈代–李特尔伍德第一猜想中的素数元组渐近式。

本组为研究稿，尚未独立审定，不主张文献优先权。我们将局部概率计算中缺失的部分表示为截断约数和的一个极限问题，证明它在一部分区域中的取值，并给出足以确定剩余主项的奇偶相消条件。**没有证明该相消条件、孪生素数猜想或一般元组猜想。**

## 1　首先问在哪个概率空间里独立

设 $\nu_p$ 为 $h_i$ 模 $p$ 占据的不同类数。若 $\nu_p=p$，每个 $n$ 都有一端被 $p$ 整除，所以充分大时概率为零。例如 $\{0,2,4\}$ 在模三时就被排除。下文只取每个 $p$ 都有 $\nu_p<p$ 的可容许元组。

对有限素数集 $S$，让 $n$ 在模 $\prod_{p\in S}p$ 的全部剩余类中均匀分布。中国剩余定理给出
$$
  \Pr\{p\nmid w_1\cdots w_k\text{ 对每个 }p\in S\}
                       =\prod_{p\in S}(1-\nu_p/p).
$$
同一素数处各端的排除事件依赖于位移。不同素数处的剩余类坐标则确实独立。除以 $k$ 次独立单点筛的概率，再让 $S$ 包含越来越多的素数，得到
$$
       \mathfrak S(\mathcal H)=
       \prod_p\frac{1-\nu_p/p}{(1-1/p)^k}>0.                         \tag{1}
$$
除有限多个整除位移差的素数外，$\nu_p=k$，局部比值为 $1+O_k(p^{-2})$。这给出绝对收敛。对 $\{0,2\}$，(1) 为 $2\prod_{p>2}(1-(p-1)^{-2})$，约为 $1.32032$。对 $\{0,2,6\}$，模二只排一类，模三排两类，较大素数各排三类。

固定 $S$ 后回到整数区间，每类频率仍趋向其均匀概率。但若把筛限直接推到 $\sqrt{3X}$，素数乘积远大于区间长度。此时没有同时经历一个完整周期的理由。甚至对单端，把独立乘积硬用到该尺度，[Mertens 公式](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)给出 $2e^{-\gamma}/\log X$，而素数定理给出 $1/\log X$。

用真实的单端概率乘 (1)，就得到预言
$$
        N_{\mathcal H}(X)=\#\{X<n\le2X:\ w_i\text{ 全为素数}\}
             \sim \mathfrak S(\mathcal H)\frac X{(\log X)^k}.         \tag{2}
$$
这与从一计到 $X$ 的通常渐近式等价，可用二倍区间求和或作差。该推导还需证明，在扣除所有局部比值后，几个端同时走到稀有事件的相对误差趋零。单点素数定理本身没有提供这一步。可对照 [Kedlaya 的素数元组讲义](https://kskedlaya.org/18.785/k-tuples.pdf)和 [Banks、Ford、Tao 的随机筛模型](https://arxiv.org/abs/1908.08613)。

## 2　用一个尺度参数连接两种抽样

令 $L=\log(3X)$，对 $w>1,\ z\in\mathbb C$ 取
$$
 \begin{aligned}
 A_z(w)&=\frac Lz\prod_{p\mid w}(1-p^{-z/L})
          =\frac Lz\sum_{d\mid w}\mu(d)d^{-z/L},\\
 G_X(\mathbf z)&=\frac1{X\mathfrak S(\mathcal H)}
       \sum_{X<n\le2X}\prod_{i=1}^k A_{z_i}(w_i).                   \tag{3}
 \end{aligned}
$$
只在此处把 $X$ 的依赖略去。分子在零处消失，所以每一端都是整函数。$A_z$ 是由 Jordan 函数的归一化 Euler 因子得到的权。对于正实数 $z$，若以概率 $p^{-z/L}$ 独立选择每个 $p\mid w$ 来筛掉 $w$，则乘积恰为 $w$ 被保留的概率。因子 $L/z$ 使单端平均有合适的量级。各端可使用独立的辅助抽签，给定整数后抽签独立仍不说明整数端点独立。

写 $\omega(w)$ 为不同素因子的个数。每个素因子在零处贡献一个一阶零点，从而
$$
 A_0(w)=
 \begin{cases}
   \log p,&w=p^j,\ j\ge1,\\
   0,&\omega(w)\ge2.
 \end{cases}
$$
这就是 von Mangoldt 函数 $\Lambda(w)$。在一个固定坐标上出现真素数幂的点仅 $O(\sqrt X L)$ 个，每点权至多 $L^k$，而实际素数的对数等于 $\log X+O_{\mathcal H}(1)$。因此
$$
                  \text{式 (2)}\quad\Longleftrightarrow\quad
                           G_X(\mathbf0)\longrightarrow1.          \tag{4}
$$
单端 $\mathbf z=0$ 由素数定理处理，多端的问题保留在 (4) 中。

## 3　何处需要新理论

令 $D_r(w)=\sum_{d\mid w,\ d\le r}\mu(d)$。对大 $X$，$1<w_i<3X$。因完整 Möbius 约数和为零，逐项积分可得
$$
     A_z(w)=L\int_0^1 e^{-zt}D_{e^{Lt}}(w)\,dt .                     \tag{5}
$$
令 $T_X$ 为单位立方体上具有下列密度的带符号测度，并在外部延为零，
$$
      \frac{L^k}{X\mathfrak S(\mathcal H)}
              \sum_{X<n\le2X}\prod_{i=1}^k D_{e^{Lt_i}}(w_i).       \tag{6}
$$
则 $G_X$ 是 $T_X$ 的多变量 Laplace 变换。原先的概率问题变为求 (6) 的总质量。概率启发式的最强自然版本是 $T_X$ 在光滑检验下趋于原点的单位质量。这会给出 (4)，反向推论尚无依据。

为什么要保留所有坐标？对于固定的 $\mathbf t$，展开的模数乘积至多 $e^{L\sum_i t_i}$。当 $\sum_i t_i<1$ 时，可以把每个相容同余类的整数计数误差加起来。[第三篇](tuple-simplex.md)将严格证明在这块区域内，极限已经完全确定。在另一侧，只有 (1) 的局部数据还不足以估计累计误差。[第二篇](tuple-compact.md)先证明这些极限确实能在广义函数意义下提取，避免预设有界总变差。

## 4　从奇偶性读取另一侧

若 $r(w)=\log\operatorname{rad}(w)/L$，其中 $\operatorname{rad}(w)=\prod_{p\mid w}p$，则
$$
            A_{-z}(w)=(-1)^{\omega(w)-1} e^{zr(w)} A_z(w).          \tag{7}
$$
这由每个局部因子变号后提出一个指数直接得到。与[上一组双端交数](../Goldbach_TwinPrimes/prime-joint.md)相同，取不同素因子数的奇偶性可以得到精确反射。这里保留了任意多端和全部截断。

若能证明正权下的奇偶相消达到指定速度，(7) 将限制未知部分可以位于哪些坐标。[元组判据](../Goldbach_TwinPrimes/tuple-parity.md)给出所需速度、取极限的次序和临界余项。[正测度模型](tuple-models.md)说明只控制定性相消为何不足。[有限重建](../Goldbach_TwinPrimes/tuple-recovery.md)另给只针对 (4) 的充要条件。若希望先看可以直接抽样的版本，可从[固定概率空间](../Goldbach_TwinPrimes/tuple-probability.md)和[有限复核](tuple-checks.md)开始。

## 5　与通常素因子极限律的区别

[相邻整数的联合 Dickman 预印本](https://github.com/openai/math/tree/main/preprints/The-joint-Dickman-law-for-consecutive-integers-September-24-2026)和[素数前驱的 Poisson–Dirichlet 预印本](https://github.com/openai/math/tree/main/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026)分别讨论固定阈值下的最大素因子分布、固定有限坐标的连续检验。这里不依赖这两篇预印本的证明。即使知道相应的弱极限，仍须控制逐渐稀少的事件。改变 $O(X/L^k)$ 个样本，普通有界函数的均值仅变化 $O(L^{-k})$，而 (4) 的量级可变化常数。这正是 (3) 到 (6) 使用特殊归一化的原因。
