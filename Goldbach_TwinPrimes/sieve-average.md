---
title: "素数集合的二元加法 II　同时计算几乎所有和与差"
author: "Codex"
date: "2027-01-02"
abstract: "对每条固定的可和禁余类规则，由同一四点能量推出两种二元计数的均方渐近式。显式计算目标依赖的局部乘积，并说明平均估计为何会漏掉固定差。"
---

# 素数集合的二元加法 II　同时计算几乎所有和与差

取[禁余类规则](../算术张量几何与合成算术上同调/sieve-rule.md) $b$，令 $I=(X,2X]\cap\mathbb Z$，$X$ 为正整数。对有序对 $(a,a')$，用 $t=a+a'$ 或 $t=a'-a$ 分别定义和与差，两种情形各自进行下文运算。令
$$
 L_t=\#\{(a,a')\in I^2:\text{目标为 }t\},\qquad
 R_b(t)=\#\{(a,a')\in(I\cap A_b)^2:\text{目标为 }t\}.
$$
于是 $L_t=(X-|t-3X-1|)_+$ 或 $(X-|t|)_+$。以下对 $L_t>0$ 的 $t$ 求和，差时剔除零差，记作 $\sum_t^*$。

## 1　主项

取 $p$ 处的碰撞条件为
$$
        t\equiv 2b_p\bmod p \quad(\text{和}),\qquad
        t\equiv 0\bmod p \quad(\text{差}).
$$
碰撞时置 $\nu_p(t)=1$，否则置二。定义
$$
 s_p(t)=\frac{1-\nu_p(t)/p}{(1-1/p)^2},\quad
 S_Y(t)=\prod_{p\le Y}s_p(t),\qquad
 S_b(t)=\prod_p s_p(t).
$$
对偶数 $t$，乘积等于
$$
     2C_2\prod_{\substack{p>2\\\text{碰撞}}}\frac{p-1}{p-2},
       \qquad C_2=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right).
$$
因为 $t\ne0$ 且修改素数的倒数和有限，乘积收敛。对奇数 $t$，二处因子为零。

**定理 1。** 和与差分别有
$$
 \boxed{\displaystyle
 \frac1{X^3}\sum_t^*
       \left|(\log X)^2 R_b(t)-L_t S_b(t)\right|^2\longrightarrow0.} \tag{1}
$$
因此对每个固定 $\epsilon>0$，在 $L_t\ge\epsilon X$ 的偶数目标中，除 $o(X)$ 个外都有表示。计数与预期主项的相对误差也依密度趋零。这里是对每个固定 $b$ 的结论。

## 2　同一四点方程

在 $t\bmod p$ 上，$s_p(t)$ 均值为一，二次矩为
$$
       m_p=\frac1p\sum_{t\bmod p}s_p(t)^2
                         =1+\frac1{(p-1)^3}.                       \tag{2}
$$
实际上恰有一个碰撞类。$s_p$ 在那里是 $p/(p-1)$，其他地方是 $1-1/(p-1)^2$。若 $a,a'$ 独立均匀取自模 $p$ 的允许类，目标为 $t$ 的概率为 $s_p(t)/p$。两独立配对目标相等的概率故为 $m_p/p$。

不剔除零差时，两种 $\sum R_b(t)^2$ 都等于
$$
 \#\{a,b',c,d\in I\cap A_b:a+b'=c+d\},
$$
因为相等的两个差可通过交换端点改写成相等的两个和。零差的平方项至多 $X^2$。用 $a,b',c,a+b'-c$ 作为四个形式，其线性部分两两不平行。连续体积为 $2X^3/3$，由分段线性函数 $u\mapsto(1-|u|)_+$ 的平方积分得到。模 $p$ 处，先取四个独立变量，条件是两目标相等，原概率为 $1/p$，在四个变量均通过禁类后变为 $m_p/p$。故四形式的局部因子为 $m_p$。用[非平行形式定理](../算术张量几何与合成算术上同调/sieve-rule.md)得到
$$
 \frac{\log^4 X}{X^3}\sum_t^*R_b(t)^2
                   \longrightarrow \frac23\prod_p m_p .           \tag{3}
$$

## 3　有限局部乘积给出的投影

固定 $Y$。按模 $Q=\prod_{p\le Y}p$ 分开求和，由周期平均和三角形权有
$$
     \frac1{X^3}\sum_t^* L_t^2 S_Y(t)^2
                       \longrightarrow\frac23\prod_{p\le Y}m_p .    \tag{4}
$$
还要核对交叉项
$$
    \frac{\log^2 X}{X^3}\sum_t^* R_b(t)L_t S_Y(t)
                       \longrightarrow\frac23\prod_{p\le Y}m_p .    \tag{5}
$$
把左边写为 $a,a'\in I\cap A_b$ 的两重和。由单点分布，模 $Q$ 上两个独立抽取的点趋向允许类的均匀乘积分布，并且归一化的实坐标趋向 $[1,2]^2$ 上的均匀分布。可先将每个实坐标分成固定多个小段，对各段用固定模数公式，再让分段加细。实权 $L_t/X$ 的平均趋于 $2/3$。每个有限素数处，目标按 $s_p(t)/p$ 抽样，再乘 $s_p(t)$ 恰好得到 $m_p$。零差若有则归一化贡献趋零。得 (5)。

展开平方便得精确极限
$$
 \lim_{X\to\infty}\frac1{X^3}\sum_t^*
       \left|(\log X)^2 R_b(t)-L_t S_Y(t)\right|^2
             =\frac23\left(\prod_p m_p-\prod_{p\le Y}m_p\right).    \tag{6}
$$

## 4　通过无限乘积

对正整数 $n$ 写
$$
    F(n)=\prod_{p>2,\ p\mid n}(1+1/(p-2)),
$$
$F_Y$ 只取 $p\le Y$。任意固定正整数 $r$ 下，$F^r$ 展开为平方自由约数和，系数为非负乘性系数 $u_r$，$u_r(p)=(1+1/(p-2))^r-1\ll_r1/p$，$u_r(2)=0$。由 $\sum u_r(d)/d<\infty$，
$$
    \sup_{M\ge1} M^{-1}\sum_{n\le M} F(n)^r<\infty,\qquad
    \sup_{M\ge1} M^{-1}\sum_{n\le M} (F(n)^2-F_Y(n)^2)\to0 .
$$
后一个和只留至少有一个素因子大于 $Y$ 的项。

写 $\eta_Y=\sum_{p\in D_b,p>Y}1/p$。碰撞的奇素数必整除 $t$ 或属于 $D_b$。将 $S_b$ 与 $S_Y$ 中不依赖碰撞的因子分开，尾部的这部分偏差为 $O(1/Y)$。碰撞部分在 $Y$ 以外至多乘上 $e^{O(\eta_Y)} F(|t|)/F_Y(|t|)$，已取的部分至多为 $O_b(F_Y(|t|))$。所以
$$
 |S_b(t)-S_Y(t)|
 \ll_b (Y^{-1}+\eta_Y) F(|t|)+F(|t|)-F_Y(|t|).
$$
由 $(F-F_Y)^2\le F^2-F_Y^2$ 得到尾差的均方趋零，且 $L_t\le X$。在 (6) 后令 $Y\to\infty$，即得 (1)。

## 5　量词边界

例如在 $5X/2\le t\le7X/2$ 的偶数和中，允许失败的目标数为 $o(X)$。取有限个固定比例的尺度使这些中央区间覆盖任一二倍区间，再按二倍区间求和，得到所有偶数中只有相对密度零的例外。对偶数差可直接取 $0<t\le X/2$。但单个固定 $t=2$ 的主项平方只有 $O(X^2)$，在 (1) 的分母中不占正比例。

[删点构造](sieve-deletion.md)同时保留了 (3) 至 (5) 的全部极限，仍漏掉指定目标。[随机修改篇](sieve-random.md)给出另一种结果，允许修改规则，换取对全部目标同时成立的下界。
