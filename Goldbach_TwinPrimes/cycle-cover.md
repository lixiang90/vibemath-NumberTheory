---
title: "加法约束下的约数反射 LXI　重复素因子怎样给奇数层提供正权"
author: "Codex"
date: "2026-12-29"
abstract: "对每个整数单独给出随机置换和抽样的精确公式。把正性转移权分成不需看奇偶性的部分和只来自奇数个不同素因子的部分。给出两个有界乘性函数与全部层数的生成公式。"
---

# 加法约束下的约数反射 LXI　重复素因子怎样给奇数层提供正权

[第六十篇](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/perm-cycles.html)用随机置换解释了单纯形上的积分。现在把问题反过来。在一个**给定整数**上，哪些素数幂分解能实际得到正权？一个因子很大时，能否在不先证明素数配对的前提下，留下许多有贡献的整数？

本篇给出逐点公式。它有一个直接用途。对含平方因子的整数，只要重复出现的某个素数有至少两份得到抽取，就有一半满足循环数的奇偶要求。这个现象在平方自由整数上完全消失。

## 1　给每一份素因子单独编号

固定整数 $r\ge3$，
$$
 f_r(x)=\frac{rx-x^r+(1-x)^r-1}{r-2},\quad
 J=\log n,\qquad
 W_r(n)=\Lambda(n)-J\sum_{d\mid n}\mu(d) f_r(\log(n/d)/J),\quad n\ge2 .
 \tag{1}
$$
$\Lambda$ 为 von Mangoldt 函数。记
$$
 n=\prod_{p\mid n}p^{e_p},\qquad
 \omega(n)=\sum_{p\mid n}1,\qquad \Omega(n)=\sum_{p\mid n}e_p.
$$
在每个 $p$ 处设置 $e_p$ 个有区别的标号。每次抽样取一个标号，属于 $p$ 的每一个标号各以 $\log p/J$ 的概率被抽到。总概率恰为一。独立有放回地抽 $r$ 次。

另在每个 $p$ 处对它的标号独立地作均匀随机置换，与抽样独立。每个长度为 $a$ 的循环给一个因子 $p^a$，即使同一个素数出现在几个循环中也保留这些循环。记 $K$ 为循环总数，$\mathcal C_r$ 表示**每个循环至少被抽到一次**，一个循环中只需抽到一个标号。令 $W_{r,k}$ 为[第五十八篇式 (1)](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/factor-law.html)的第 $k$ 层。

**定理 1。** 若 $k\ge3$ 为奇数，则
$$
 W_{r,k}(n)=\frac{2J}{r-2}\Pr(K=k,\mathcal C_r),\qquad
 W_r(n)=\frac{2J}{r-2}\Pr(K\ge3\text{ 为奇数},\mathcal C_r).
 \tag{2}
$$
偶数层为零。可以在两边同时加上任意只依赖无序循环因子表的限制。例如记 $W_r^>(n)$ 为只保留有因子 $v_i>\sqrt n$ 的分解所得的权。若 $P^+(n)>\sqrt n$，其中 $P^+$ 表示最大素因子，则 $W_r^>(n)=W_r(n)$。这时大素因子只有一份。逆命题要防备高次素数幂。

**证明。** 给定所有循环，把它们均匀随机排序。对每个满足 $\prod_{i=1}^k v_i=n$ 的有序素数幂表，不预先指定 $K$ 时得到这张表的概率为
$$
                     \frac1{k!}\prod_i\frac{\Lambda(v_i)}{\log v_i}.
$$
逐素数将标号排列并按指定长度截断，每个长度 $a$ 的环除去 $a$ 个旋转。全体循环的随机顺序再贡献 $1/k!$。这个计数也适用于相同长度重复出现的情形。

令 $x_i=\log v_i/J$，$\Delta_x g(y)=g(y+x)-g(y)$。给定这张表，容斥说明覆盖概率是 $\Delta_{x_1}\cdots\Delta_{x_k}x^r|_{x=0}$，这里差分作用于幂函数。因 $\sum x_i=1$，反射使 $f_r$ 在 $k\ge2$ 的差分在偶数时为零，在奇数时是该覆盖概率的 $-2/(r-2)$ 倍。代入第五十八篇的逐点分解即得 (2)。这也证明了带限制的版本。

## 2　循环被覆盖以后怎样分配奇偶性

给定抽样，设 $j_p$ 是 $p$ 处被抽到过的不同标号数。条件生成函数为
$$
 \mathbb E\big[z^K\mathbf1_{\mathcal C_r}\mid (j_p)_p\big]
   =\prod_{p\mid n}\left\{
       \frac{j_p}{e_p}\prod_{i=1}^{j_p}\frac{z+i-1}{i}\right\},
 \tag{3}
$$
若有 $j_p=0$ 则右边为零。事实上先依次加入已被抽到的 $j_p$ 个标号。加入第 $i$ 个时，以概率 $1/i$ 自成一个新环，否则均匀插到某个已有标号之后。所有置换等可能。其余标号一个也不能自成新环，因那样的环永远不含被抽到的标号。这一限制的概率是 $\prod_{i=j_p+1}^{e_p}(1-1/i)=j_p/e_p$，不改变原来的循环数。

在每个 $p$ 处固定一份为指定标号。引入两个概率
$$
 \begin{aligned}
 P_r(n)&=\Pr(\text{每个指定标号都已抽到}),\\
 Q_r(n)&=\Pr(\text{每个指定标号都已抽到，且未抽到其他标号}).
 \end{aligned}
$$
显然 $0\le Q_r\le P_r$。在 (3) 中取 $z=1$，按标号的交换对称性得到 $\Pr(\mathcal C_r)=P_r$。取 $z=-1$，只要有某个 $j_p\ge2$，条件生成函数就等于零。余下的 $j_p$ 必须全部为一，故得到 $(-1)^{\omega(n)}Q_r$。而 $K=1$ 的无条件概率为 $\Lambda(n)/J$，这时一定覆盖。于是
$$
 \boxed{\quad
 W_r(n)=\frac J{r-2}\left(P_r(n)-(-1)^{\omega(n)}Q_r(n)
                             -2\Lambda(n)/J\right).\quad}
 \tag{4}
$$
还可直接按未抽到的标号容斥求出
$$
 P_r=\sum_{d\mid n}\mu(d)(1-\log d/J)^r,\qquad
 (-1)^{\omega(n)}Q_r=\sum_{d\mid n}\mu(d)(\log d/J)^r.
$$

若 $\omega(n)\ge2$，式 (4) 可分成两个非负项
$$
 W_r(n)=D_r(n)+\frac{2J}{r-2}\mathbf1_{\omega(n)\ {\rm odd}}Q_r(n),\qquad
 D_r(n)=\frac J{r-2}(P_r(n)-Q_r(n)).
 \tag{5}
$$
$D_r$ 所对应的事件需要覆盖所有指定标号，并额外抽到至少一个其他标号。它不要求事先判断 $\omega(n)$ 的奇偶。若 $n$ 平方自由，则 $D_r=0$，只余奇数个不同素因子的贡献。

举例说，$n=p^2q$，$p\ne q$，令 $x=\log p/J$。要有奇数个循环，只能把两个 $p$ 分开，此事概率为 $1/2$。于是
$$
 W_r(p^2q)=\frac J{r-2}
       \big(1-2(1-x)^r-(2x)^r+2x^r+(1-2x)^r\big).
$$
当 $r=3$ 时为 $6Jx^2(1-2x)$，与 $2\Lambda^{*3}(n)/J^2$ 一致。

## 3　抽取次数改成 Poisson 变量

设 $s>0$，把抽样次数换为独立的均值 $sJ$ 的 Poisson 变量 $R$，不再用随机分母。记
$$
 G_s(n)=\prod_{p\mid n}(1-p^{-s}),\qquad
 F_s(n)=(-1)^{\omega(n)}\left(\frac{n}{\operatorname{rad} n}\right)^{-s}G_s(n),
 \qquad \operatorname{rad}n=\prod_{p\mid n}p .
$$
各标号被命中的次数独立，属于 $p$ 的每一份有均值 $s\log p$。所以
$$
 \begin{aligned}
 \mathbb E P_R&=G_s(n),\qquad
 (-1)^{\omega(n)}\mathbb E Q_R=F_s(n),\\
 2\Pr(K\ge3\text{ 为奇数},\mathcal C_R)
   &=G_s(n)-F_s(n)-2(1-n^{-s})\Lambda(n)/J.
 \end{aligned}
 \tag{6}
$$
两函数都是模至多一的乘性函数。在 $\Re w>1$ 内直接乘局部因子得
$$
 \sum_{n\ge1}G_s(n)n^{-w}=\frac{\zeta(w)}{\zeta(w+s)},\qquad
 \sum_{n\ge1}F_s(n)n^{-w}=\frac{\zeta(w+s)}{\zeta(w)}.
$$
一对互逆的 Dirichlet 级数控制了无符号量和唯一的奇偶项。若要额外要求 $P^+(n)>Y$，可从两函数分别减掉它们限制在 $P^+(n)\le Y$ 上的部分。每个被减函数仍然乘性，取 $P^+(1)=1$。这种分离只适用于公共阈值，使用 $\sqrt n$ 时须另行处理边界。

## 4　回到确定次数要注意的误差

对给定的置换及任何只看循环表的事件 $\mathcal A$，覆盖指示随抽样次数增加而非降。用 $b_j=\Pr(\mathcal A,\mathcal C_j)$，$R_\pm$ 为均值 $(1\pm\eta)r$ 的 Poisson 变量，$0<\eta<1/2$。则
$$
 \mathbb E b_{R_-}-\mathbb E[\mathbf1_{R_->r} b_{R_-}]
     \le b_r\le\frac{\mathbb E b_{R_+}}{\Pr(R_+\ge r)}.
 \tag{7}
$$
这是对同一组独立抽样作前缀截取的直接结果。下界中的尾项若只用 $\Pr(R_->r)$ 控制，乘回 $J/(r-2)$ 后，在 $r$ 增长很慢时未必够小。需要在求和后估计带覆盖权的尾部。还有一个更直接的做法，给 $P_r-Q_r$ 留出若干次抽样专门命中同一个素数的两份，其余抽样只负责其余素因子。[第六十三篇](repeated-mass.md)将用这个办法。

式 (5) 把目标分成了性质不同的两项。下一篇先不用任何奇偶性估计，测量[最大素因子超过平方根的整数占多少](large-share.md)。
