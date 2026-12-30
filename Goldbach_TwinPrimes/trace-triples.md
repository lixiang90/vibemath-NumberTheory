---
title: "条件配对与素数 XIX　大模数上同一个标号的和与差"
author: "Codex"
date: "2026-12-30"
abstract: "在典型大偶模数的一条相容列内，让同一个偏移素数同时产生和式与差式，给出不相交配对的两个精确尺度。求出充分多标号时的最大覆盖比例，写明模三、模五与模数本身的关系。"
---

# 条件配对与素数 XIX　大模数上同一个标号的和与差

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

[第九篇](trace-trees.md)允许一个中心分别选择两个标号。这里强制两者相同。代价是候选表需要更长，而且即使标号数很多，仍可能有小素数禁止满覆盖。

## 1　条件和结论

固定 $0<\eta<3/16,\ c>0,\ K>2$，令 $X$ 为充分大的偶数，
$$
    I=[2X/5,3X/5],\quad L=\log X,\quad
    X^{5/8+\eta}\le Q\le X^{1-\eta},\quad Q\le q<2Q,\quad 2\mid q .
$$
固定 $T=\pm2,\ \xi=\pm1$。取一条相容列
$$
                      (a(a+T)(X-a),q)=1 .
$$
左部为 $u\in I$ 中模 $q$ 为 $a$ 的素数。另两部分别为 $I+T$ 中模 $q$ 为 $a+T$ 及 $I$ 中模 $q$ 为 $X-a$ 的素数。不同部先分别计数。若相应三个类不同，三部在数值上天然不交。给定 $cL\le H\le L^K$，可用标号为 $[H/2,H]$ 的素数，数目为 $s$。每条边为
$$
                v-u=T+\xi qP,\qquad u+w=X+\xi qP .                \tag{1}
$$
记 $\nu_3$ 为不重复使用任一部内顶点的最大边数。置
$$
     B=L\varphi(q)/q,\quad V=|I|/(qB),\quad \lambda=s/B^2 .
$$

**定理 1。** 对任意 $A>0$，删去 $O_A(QL^{-A})$ 个模数后，其余每个模数删去 $O_A(qL^{-A})$ 个类。在剩下的全部相容选择中，各部大小均为 $(1+o(1))V$。按下表取所有适用行的最小值 $\rho$。

| 情形 | 对比例的上限 |
|---|---|
| 始终 | $1$ |
| $3\nmid q$ 且 $X\not\equiv T\bmod3$ | $1/2$ |
| $5\nmid q$ 且 $5\mid X$ | $19/20$ |
| $5\nmid q$ 且 $5\mid X+T$ | $7/8$ |

则 $\nu_3/V\le\rho+o(1)$，并且
$$
 \begin{aligned}
       \liminf \nu_3/V>0&\quad\Longleftrightarrow\quad
                       \liminf H/(B^2\log H)>0,\\
       \nu_3/V-\rho\to0&\quad\Longleftrightarrow\quad
                          H/(B^2\log H)\to\infty .
 \end{aligned}                                                       \tag{2}
$$
临界区间中每个角色及小素数类型的可用边数分布，由[理论 XXX 式 (1)](../算术张量几何与合成算术上同调/trace-hyperdegrees.md)的混合 Poisson 律给出。

**证明。** 用[理论 XXIX](../算术张量几何与合成算术上同调/trace-hypermatching.md)的斜率 $(0,\xi,-\xi)$，三个式子 $x,x+T,X-x$。在 $p\nmid q$ 处用 $T$ 同时除三个位置的值，$z=\xi qP/T$ 均匀取非零值。这正是[第二十一篇](trace-local-proof.md)的模素数及直积计算。若 $p\mid q$，则该处由相容性处理，所以表中不再对它施加限制。用理论 XXIX 的上界和理论 XXX 的两个阈值，最后代入 $s\sim H/(2\log H)$ 即得。证毕。

## 2　每个偶数都有满容量的这种列

取 $q$ 为三十的倍数。若 $3\mid X$ 则取 $T=2$，否则选择 $T=\pm2$ 使 $T\not\equiv X\bmod3$。这样模三至多有两个禁类，模二只有一个，其余素数至多三个。每个此种 $q$ 的相容类数至少
$$
             q\prod_{p\mid q}\left(1-\frac{|\{0,-T,X\}\bmod p|}{p}\right)
                            \gg q/(\log L)^3.
$$
这是中国剩余定理及 $q/\varphi(q)\ll\log L$ 的直接结果。再去掉使三类不相异的至多四个类，仍有远多于例外数的选择。三十的倍数在 $[Q,2Q)$ 中占固定正比例，故每个充分大的偶数 $X$ 都能找到这样的模数和类。此时 $\rho=1$。例如 $H=\lceil L^2(\log L)^{1+\epsilon}\rceil$ 已足够使三个部中各有 $1-o(1)$ 比例的素数参加 (1)。

这些配对在每条所选的列内同时使用同一个标号表，不要求每一组都取相同的 $P$。若要在整个中央区间中使所有真实素数只用一次，需解决不同角色争用同一列的问题，见[第二十二篇](trace-partition.md)。
