---
title: "素数图的条件配对 XXXVI　随机分组让筛的矩阶增长"
author: "Codex"
date: "2026-12-30"
abstract: "在上轮正筛中心矩的基础上，给偏移独立涂色，再对不同颜色的中心平方和取乘积。每个坐标至多出现两次，所得高阶尾界的常数只呈指数增长。允许真实计数与非负上界权不同。"
---

# 素数图的条件配对 XXXVI　随机分组让筛的矩阶增长

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

[上轮正筛中心矩](../zeros-exact-distribution/positive-sieve-moments.md)证明了任意**固定**阶的估计。若直接让阶数增长，单个上界多项式的大次幂带来的常数很大。这里把偏移随机分组，每组只算二次方，再对**不同组**相乘。这样每个坐标在任何单项式中至多出现两次。

## 1　只准每个坐标出现两次

取 $H\ge2$，$\mathcal D\subseteq[-2H,2H]\cap\mathbb Z$。对 $4H<p\le z$ 中任取的一组素数 $\mathcal P$，各自独立等概率选 $n\bmod p$，写
$$
 X_{p,d}=\mathbf1_{p\mid n+d},\quad
 I_d=\prod_{p\in\mathcal P}(1-X_{p,d}),\qquad
                        \Pi=\prod_{p\in\mathcal P}(1-1/p).
$$
给每个坐标配上上轮的多项式
$$
 \begin{aligned}
   \mathcal P_j&=\mathcal P\cap(z^{2^{-j-1}},z^{2^{-j}}],\\
   F_d&=\prod_{j\ge0}\sum_{i=0}^{4+2j}(-1)^i
                        \binom{\sum_{p\in\mathcal P_j}X_{p,d}}i,
                   \qquad \nu=\mathbb E F_d .                       \tag{1}
 \end{aligned}
$$
只用非空块。$F_d\ge I_d$，$\nu\ll\Pi$，展开的系数绝对值和不超过 $z^{12}$。常数都是绝对的。以下 $C$ 表示可逐次增大的绝对常数。

**引理 1。** 给定 $1\le k\le H$ 和 $b\le2k$ 个不同坐标，$v_i\in\{1,2\}$，恰有 $a$ 个一次方，则
$$
 \left|\mathbb E\prod_{i=1}^b(F_{d_i}-\nu)^{v_i}\right|
                        \le C^k\Pi^b (k/H)^{a/2}.                  \tag{2}
$$
此处不把对 $k$ 的依赖藏入常数。

**证明。** 用[上轮引理 1 和式 (4)](../zeros-exact-distribution/positive-sieve-moments.md)。在每个 $p$ 上，以 $B_i=\delta_0+p^{-1}\Delta_i$，$\Delta_i=\delta_1-\delta_0$ 表示单坐标律，实际联合律等于
$$
  \bigotimes_i B_i+
    \sum_{|S|\ge2}(-1)^{|S|-1}(|S|-1)p^{-|S|}
                  \bigotimes_{i\in S}\Delta_i\bigotimes_{i\notin S}B_i.
                                                                    \tag{3}
$$
这是把至多一个命中的分布从 $\delta_0$ 基展开到 $B_i$ 基的精确恒等式。若一个一次方未被任何 $S$ 选中，其积分为零。各坐标在 $t$ 次强制改值后的绝对一、二阶中心矩均 $\le C^{1+t}\Pi$，这里用到的最高阶恒为二。确实各块的参数和有界，未改值块的相对尾由 $\sum_{i>4+2j} C^i/i!$ 控制，改值块直接用多项式不超过二的命中数次幂。

每个被选坐标乘上 $\sqrt{H/k}$，再补回 $(k/H)^{a/2}$。对所有选择取绝对值求和，除 $C^b\Pi^b$ 外，代价至多
$$
    \prod_{p>4H}
       \left(1+\sum_{j=2}^b\binom bj(C\sqrt{H/k}/p)^j\right)
       \le\exp\left(C' kH\sum_{p>4H}p^{-2}\right)\le C''{}^k .
$$
因 $b\sqrt{H/k}/p\le1$，指数级数从二阶起的部分在有界区间内可用二次项的常数倍控制。这就证明了 (2)。

## 2　非负测试多项式

取确定权 $a_d\ge0$，设 $\mu\ge k$，并假设
$$
 \Pi\sum a_d\le\mu,\qquad \Pi\sum a_d^2\le\mu,\qquad \mu\le H,
           \qquad \max a_d I_d\le b_0 \ \text{在所测样本上}.       \tag{4}
$$
最后一条也可只在要估计的事件上成立。给每个 $d$ 独立均匀涂上 $2k$ 种颜色之一。令
$$
    Z_j=\sum_{d:\,\text{颜色为 }j}a_d(F_d-\nu),\qquad
    P=\mathbb E_{\mathrm{col}}\sum_{\substack{J\subseteq[1,2k]\\|J|=k}}
                                                \prod_{j\in J} Z_j^2 .
$$
颜色平均取在所有涂法上。这是有限多项式，不需要实际枚举。

**定理 2。** 若 $b_0\le\mu/k$，有
$$
 \begin{aligned}
                   \mathbb E P&\le(C\mu/k)^k,\\
        \sum a_d I_d>C_1\mu&\quad\Longrightarrow\quad
                                                  P\ge(\mu/k)^{2k}.
 \end{aligned}                                                       \tag{5}
$$
其中 $C_1$ 是足够大的绝对常数。若只知需要下界的真实权 $0\le s_d\le a_d I_d$ 满足 $\max s_d\le\mu/k$，则第二行可直接用 $\sum s_d>C_1\mu$ 作为前提，完全不限制 $\max a_d I_d$。

**证明上界。** 固定涂法和一组 $J$。展开每个平方。对同一颜色可以两次选同一坐标，或选两个不同坐标。由 (2)，这些颜色的乘积期望的绝对值至多
$$
           C^k\prod_{j\in J}\left(V_j+(k/H)M_j^2\right),
 \quad V_j=\Pi\sum_{d:\,j}a_d^2,\quad M_j=\Pi\sum_{d:\,j}a_d.
$$
由均值不等式对平方根作估计，
$$
 \frac1k\sum_{j\in J}\sqrt{V_j+(k/H)M_j^2}
      \le \sqrt{\mu/k}+\frac{\mu}{\sqrt{kH}}\le2\sqrt{\mu/k}.
$$
再用几何平均，求和时计入 $\binom{2k}k\le4^k$ 即得第一行。

**证明下界。** 在给定的真实样本上，令 $s=\sum s_d>C_1\mu$。由涂色的独立性，每一颜色中真实质量的均值为 $s/(2k)$，方差至多 $\mu s/(2k^2)$。因此低于 $s/(4k)$ 的概率至多 $8\mu/s$。另一方面各颜色中 $\nu\sum_{d:\,j}a_d$ 合计至多 $C\mu$，其中大于 $s/(8k)$ 的颜色数至多 $8C k\mu/s$。取 $C_1$ 充分大，用 Markov 不等式，至少一半的涂法有 $k$ 种以上颜色同时通过两个门槛。对每个这种颜色，
$$
                    Z_j\ge s/(8k)
$$
由 $F_d\ge I_d$ 及 $s_d\le a_d I_d$ 得到。其余颜色虽可有任意符号，但所有乘积均非负。因此 $P\ge\tfrac12(s/(8k))^{2k}\ge(\mu/k)^{2k}$。证毕。

若 $a_d$ 是由另一批独立素数决定的权，只需在每组给定值下满足前面三个幂和条件。先在大素数上用第一行再解除条件即可。下界不使用素数处的独立性。

## 3　转移代价

设 $a_d$ 本身也可写成筛多项式，每个系数绝对和至多 $B\ge1$，其素数与 $\mathcal P$ 分离。则 $P$ 的展开系数绝对和至多
$$
                     (C(1+H)B z^{12})^{2k}.                        \tag{6}
$$
因为固定涂法和一组颜色只需乘 $2k$ 个一次和，颜色平均没有额外代价。若在长 $M$ 的数列 $n=a+qj$ 上取平均，各素数处的变量由 $n$ 的同余给出，整除 $q$ 者事先固定，其余素数在模型中独立，则每个单项式的期望至多改变 $1/M$。冲突条件在两边都为零。故 (6) 除以 $M$ 即为转移代价。

[下一篇](trace-sharp-window.md)把权直接取成对数插值成本，用一次涂色替代逐半径的删除。[短数列版本](trace-short-products.md)另处理每条数列可用的筛水平。
