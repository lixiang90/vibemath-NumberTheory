---
title: "加法约束下的约数反射 LIV　任意素数子集上的斜率偏差"
author: "Codex"
date: "2026-12-29"
abstract: "固定若干有标记素数，允许根据素数本身乃至实际配对数选择子集。证明在指定类 EH 条件下，每组斜率偏差是共同有界变量的近似条件期望。用独立重复、二项分布和饱和事件的并集得到定量上下界。"
---

# 加法约束下的约数反射 LIV　任意素数子集上的斜率偏差

[第五十篇](fragmentation.md)中，取一个固定区间 $a\le\log p/\log X\le b$。在另一个因子 $q$ 和 $h+\sigma pq$ 都是素数时，配对总量由一个常数决定。若事后根据每个 $p$ 上的实际配对数来分组，能否把全部偏差集中起来？这时测试函数随 $X$ 变化，弱收敛不直接回答这个问题。

以下假定第五十篇的 **(E)**，要求对每个固定 $\theta<1$、每个固定对数精度成立。没有使用带标记预印本假设 H。

## 1　重复抽取同一类乘数

沿用 $n\in I,\ m=h+\sigma n,\ L=\log X,\ S=|I|\mathfrak S(h)$。为免混淆，乘数用 $d$ 表示。对 $(d,h)=1$ 定义
$$
        T_d=\sum_{dp\in I}\log p\ \lambda(h+\sigma dp),\qquad
        B_d=\frac{S a(d)}d,\qquad
        a(d)=\prod_{p\mid d,\ p>2}\frac{p-1}{p-2}.
$$
令 $c_X=T_1/S-1$。固定正整数 $l,k$，取紧集 $D\subset(0,1)^l$，体积 $|D|>0$，边界零测，且在 $D$ 上
$$
                    \sum_{i=1}^l x_i\le b,\qquad kb<1 .
$$
一组标记是有序 $l$ 元组 $P=(p_1,\ldots,p_l)$，每个 $p_i$ 是不整除 $h$ 的素数，$(\log p_i/L)_i\in D$。按
$$
                 w(P)=\prod_{i=1}^l\frac{a(p_i)\log p_i}{p_i L}
$$
归一化抽取，允许重复。记乘积 $d(P)=\prod_i p_i$，并设
$$
          Y(P)=(-1)^l\left(T_{d(P)}/B_{d(P)}-1\right).
$$
独立抽 $k$ 组 $P_1,\ldots,P_k$，设 $d_*=\prod_i d(P_i)$，
$$
          Y_*=(-1)^{kl}\left(T_{d_*}/B_{d_*}-1\right).
$$
这些随机性只来自有限集合的抽取。各个 $T_d$ 始终是真实素数计数。

**定理 1。** 当 $X\to\infty$ 时，有
$$
 \begin{aligned}
 &\mathbb E Y(P)=c_X+o(1),\qquad
             \mathbb E(|Y_*|-1)_+=o(1),\\
 &\boxed{\mathbb E\left|\mathbb E(Y_*\mid P_i)-Y(P_i)\right|=o(1)}
                           \qquad (1\le i\le k),\\
 &\boxed{\mathbb E|Y(P)-c_X|
                    \le\sqrt{(1-c_X^2)_+/k}+o(1).}
 \end{aligned}
 \tag{1}
$$
例如取 $l=1,\ D=[a,b]$。若能同时装下 $k$ 个来自这个区间的因子，按给定倒数对数权抽取的斜率，其配对量 $T_p/B_p$ 与 $2-T_1/S$ 的平均绝对差至多 $1/\sqrt k+o(1)$。若 $T_1=o(S)$，对每个固定 $b<1$，此差都趋于零。

## 2　允许事后挑选标记

我们先证明对任意 $0\le W_X(P)\le1$，
$$
       \mathbb E\, W_X(P_1)Y_*=
                   \mathbb E\, W_X(P)Y(P)+o(1)
 \tag{2}
$$
且余项一致。允许 $W_X$ 依赖整数 $p_i$ 的全部信息。以下给出子列论证，特别说明保留标记后还可以在哪些坐标上交换。

从任意序列抽取子列，在标记坐标 $\boldsymbol x=(\log p_i/L)_i$ 上使
$$
       \sum_{P} W_X(P)w(P)\delta_{\boldsymbol x}
                            \longrightarrow w_0(\boldsymbol x)\,d\boldsymbol x .
$$
由第五十篇 (4)，$0\le w_0\le\mathbf1_D$，未加权总质量为 $|D|+o(1)$。对 $j\ge1$，在第五十篇 $\mathcal M_{l+j}$ 中指定前 $l$ 位，加权 $W_X(P)$，其余 $j$ 位不加权。再取共同子列，极限有密度
$$
       f_j(\boldsymbol x;z_1,\ldots,z_j),\qquad
       \sum z_i=t=1-\sum x_i .
$$
积分坐标为 $\boldsymbol x,z_1,\ldots,z_{j-1}$。这是由未加权上界和紧性得到的。边界的 $O(1/L)$ 移动不影响极限。$W_X$ 自身始终在原素数元组上取值，不把它的自变量挪动。

在前 $l+j-1$ 位上应用[带标记恒等式](../Elliott–Halberstam/marked-selberg.md)，乘 $W_X$ 和任意连续坐标检验，所有误差按第五十篇第 3 节的绝对值估计仍成立。参考测度变为 $w_0(\boldsymbol x)d\boldsymbol x$ 乘其余坐标的 Lebesgue 测度。局部修正 $a(d)$ 的重复因子问题仍由无权的零测对角面处理。写 $u=z_j$，则
$$
      u f_j(\boldsymbol x;\boldsymbol z',u)
       +\int_0^u f_{j+1}(\boldsymbol x;\boldsymbol z',v,u-v)\,dv
                      =2u\,w_0(\boldsymbol x).
 \tag{3}
$$
非负性给 $0\le f_j\le2w_0$。只有未标记的 $j$ 个坐标需要对称。由 Fubini，对几乎处处的固定 $\boldsymbol x$，所有这些恒等式在长度 $t$ 的各单纯形上几乎处处成立。把 $[0,1]$ 改成 $[0,t]$，对 $(-1)^{l+j-1}(f_j-w_0)$ 用第五十篇的独立切点证明。于是有某个 $v_0(\boldsymbol x)$，使
$$
       f_j=w_0(\boldsymbol x)+(-1)^{l+j-1}v_0(\boldsymbol x)
                        \qquad (j\ge1).
 \tag{4}
$$

取 $j=1$，(2) 右端的极限为 $|D|^{-1}\int_D v_0$。确实，将 $T_d/B_d$ 乘 $w(P)$ 后，正好得到第五十篇 (1) 的权，至多相差一个 $\prod a(p_i)/a(d)$。在这里 $p_i$ 至少为 $X$ 的固定正幂，这个商一致为 $1+o(1)$，且 (3) 所需的各 $T_d/B_d$ 由上界筛一致有界。再取 $j=(k-1)l+1$，让前 $(k-1)l$ 个未标记坐标分别按组落在 $D$。因为 $kb<1$，最后一个坐标总是正的，无其他限制。积分多出 $|D|^{k-1}$，归一化恰好抵消，得到 (2) 左端相同的极限。子列可以从任何反例序列中选取，故 (2) 对所有 $W_X$ 一致。

## 3　由条件期望到绝对偏差

在 (2) 里分别取条件期望差为正及为负的指示，得 (1) 第二行。第五十篇不加标记的 (2) 直接给 $\mathbb E Y(P)=c_X+o(1)$。对 $kl$ 个标记重复第 2 节的证明，取 $W_X$ 为 $T_{d_*}/B_{d_*}>2$ 的指示，$f_1\le2w_0$ 给出
$$
                  \mathbb E(T_{d_*}/B_{d_*}-2)_+=o(1).
$$
由于 $T_{d_*}\ge0$，这就给 (1) 第一行的另一式。上界筛又给 $Y_*=O_{D,k}(1)$，因而
$\operatorname{Var}Y_*\le(1-c_X^2)_++o(1)$。

令 $s_i=\operatorname{sgn}(Y(P_i)-c_X)$。由 (2) 及独立抽取，
$$
 \begin{aligned}
 \mathbb E|Y(P)-c_X|
      &=\mathbb E\left[(Y_*-c_X)\frac1k\sum_{i=1}^k s_i\right]+o(1)\\
      &\le \sqrt{\operatorname{Var}Y_*/k}+o(1).
 \end{aligned}
$$
这里先从 $Y_*$ 减去其均值，再用 $\operatorname{Var}(k^{-1}\sum_i s_i)\le1/k$。这证明定理。

## 4　有多少斜率没有解

设 $\mathcal A$ 为任意标记子集，$s=\Pr(P\in\mathcal A)$，$N$ 服从二项分布 $\operatorname{Bin}(k,s)$，$Z=N/k-s$。令 $d_X$ 为 $1+c_X$ 截到 $[0,2]$ 的值。对任意 $-1\le u\le1$，
$$
  \mathbb E\big[\mathbf1_{\mathcal A}(P)(Y(P)-c_X)\big]
                 \le d_X u+2\mathbb E(Z-u)_++o(1).
 \tag{5}
$$
由 (2)，左边等于 $\mathbb E[(1+Y_*)Z]+o(1)$，其中 $N$ 取实际命中数。将 $1+Y_*$ 截到 $[0,2]$，代价 $o(1)$，再写 $Z=u+(Z-u)$ 即可。可以在有限个二项分布的取值上优化 $u$。这比只看方差多保留了子集大小。

对奇数 $l$ 还有一个特别直观的结论。取
$$
       \mathcal A=\{P:T_{d(P)}\le\delta B_{d(P)}\},\qquad 0\le\delta\le2.
$$
这时 $1-Y(P)=T_{d(P)}/B_{d(P)}$。用 (2) 估计至少命中一次的事件，其上 $1-Y_*$ 的总期望至多为 $k\delta s+o(1)$，因为负部可由 (1) 略去。一次也未命中的概率是 $(1-s)^k$，其上 $1-Y_*$ 的期望贡献至多 $2(1-s)^k+o(1)$。所以
$$
               \boxed{\frac{T_1}S
                        \ge 2\big(1-(1-s)^k\big)-k\delta s-o(1).}
 \tag{6}
$$
例如 $l=1,\ k=4,\ b<1/4$。如果按上述权至少十分之一的 $p$ 根本没有对应配对，取 $\delta=0$ 就有 $T_1/S\ge0.6878-o(1)$。这是条件推论，**未证明真实斜率有这么多空缺**。对 $l$ 为偶数时，同一推导将 $T_1/S$ 换成 $2-T_1/S$。

结果允许先看所有配对数再选出异常子集。它仍要求 $D,k$ 固定且 $kb<1$。不能让 $D$ 随 $X$ 缩到零，也不能在同一个极限中使 $k$ 趋于无穷。关于余因子已经小到亚幂尺度时的办法，见[第五十二篇](multiplicative-end.md)。
