---
title: "素数图的条件配对 XLVI　一张移位素数差表适用所有整数集"
author: "Codex"
date: "2026-12-30"
abstract: "从总变差有界的余弦核抽样，构造规模为密度倒数的平方乘一个对数的普通素数表。全部概率空间上的保测变换、有限群、整数集与有限多组同步配对都可使用同一张表。给出抗删标号的定量下界。"
---

# 素数图的条件配对 XLVI　一张移位素数差表适用所有整数集

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

给定密度门槛 $0<\delta<1/4$，想选出一些素数 $P$，使**每一个**密度至少 $\delta$ 的集合都在某个 $P-1$ 处与自身有大交集。这里允许对方先看表，再选择区间长度、底层空间、变换和集合。

## 1　同一张表

**定理 1。** 取 $\tau=1$ 或 $-1$。存在绝对常数 $C,C_1,c>0$。有一张不同素数的表 $\mathcal T=\mathcal T_{\delta,\tau}$，满足
$$
      |\mathcal T|=\lceil C_1\delta^{-2}\log(2/\delta)\rceil,\qquad
             \delta^{-3}<P-\tau\le\delta^{-C}\quad(P\in\mathcal T).
                                                                    \tag{1}
$$
若 $U$ 是任意 Hilbert 空间的酉算子，$P_0$ 投影到其不动子空间，则
$$
  \boxed{\displaystyle
   \frac1{|\mathcal T|}\sum_{P\in\mathcal T}
       \big|\Re\langle f,U^{P-\tau} f\rangle\big|
                       \ge c\left(\|P_0 f\|^2-\delta\|f\|^2\right).} \tag{2}
$$
特别地，任意可逆保测系统中的集合 $A$，若 $\mu(A)=\alpha\ge2\delta$，则
$$
       \frac1{|\mathcal T|}\sum_{P\in\mathcal T}
                    \mu(A\cap U^{-(P-\tau)}A)\ge c\alpha^2/2 .     \tag{3}
$$
保测系统用概率测度。一般向量需要式 (2) 中的绝对值。对集合指标，相关值自动非负。

## 2　抽样

取 $N=\lfloor\delta^{-B}\rfloor$，$B$ 为足够大的绝对常数，使用[第四十五篇](trace-damped.md)的 (1)、(7)。记 $V=\sum|a_d|\le C_0$，按 $|a_d|/V$ 独立取 $m$ 个 $d_i$，保留 $\epsilon_i=\operatorname{sgn}a_{d_i}$。取
$$
                      m=\lceil C_1\delta^{-2}\log(2/\delta)\rceil .
$$
经验余弦和 $K(\theta)=V m^{-1}\sum_i\epsilon_i\cos(2\pi d_i\theta)$ 的期望正是原余弦和。两者 Lipschitz 常数均至多 $2\pi C_0N$。在网距 $\delta/(1000C_0N)$ 的圆周网格上用有界独立变量的 Hoeffding 不等式，
$$
 \Pr\{\|K-\mathbb E K\|_\infty>\delta/8\}
                         \ll (N/\delta)\exp(-c_1m\delta^2).
$$
为保证下式，可先把误差容限再调小一个绝对倍数。重复抽到同一整数的概率至多 $m^2N^{-2/5}$。先定 $B$ 再定 $C_1$，对充分小的 $\delta$，存在无重复取样使
$$
                    K(0)\ge1-\delta/8,\qquad K(\theta)\ge-\delta/4 .
$$
定理的常数可放大以处理其余 $\delta$，或统一在充分小于 $\delta$ 的固定倍数上取样。

## 3　频谱转移

对酉算子取 $f$ 的谱测度，质量为 $\|f\|^2$，零频原子为 $\|P_0 f\|^2$。积分上式得到
$$
  \frac{V}{m}\sum_i \epsilon_i \Re\langle f,U^{d_i}f\rangle
                   \ge (1-\delta/8)\|P_0f\|^2-\delta\|f\|^2/4.        \tag{4}
$$
若所有相关值非负，去掉符号只会放大左侧。一般向量要先取绝对值。对 $f=\mathbf1_A$，相关值非负且 $\|P_0f\|^2\ge\alpha^2$，所以得到 (3)。置 $P_i=d_i+\tau$ 即为所求表。

## 4　整数与同步版本

给任意连续 $M$ 个整数上的 $S$，$|S|=\alpha M$，$\alpha\ge4\delta$，$M>\delta^{-C}$。把 $S$ 放在 $\mathbb Z/(2M)$，按一格平移。由 (3)，
$$
           \frac1{|\mathcal T|}\sum_{P\in\mathcal T}
                  \#\{x:x,x+P-\tau\in S\}\gg\alpha^2 M .             \tag{5}
$$
没有绕回产生的边。每个标号贡献至多 $\alpha M$，故至少 $c_2\alpha|\mathcal T|$ 个标号各有 $\ge c_2\alpha^2M$ 条边。若整数距离改为 $b(P-\tau)$，其中 $b\ge1$ 是整数，只须 $M>b\delta^{-C}$。此时平移可能不遍历，(3) 仍成立。

还可取有限多个区间和整数集 $S_i$，令 $\alpha_i=|S_i|/M_i$，允许不同步长 $b_i$。若 $M_i>b_i\delta^{-C}$ 且 $\prod_i(\alpha_i/2)\ge2\delta$，在各个循环群的直积中用一次 (3)，得到
$$
   \frac1{|\mathcal T|}\sum_{P\in\mathcal T}
             \prod_i\frac{\#\{x:x,x+b_i(P-\tau)\in S_i\}}{|S_i|}
                          \gg \prod_i(\alpha_i/2).                  \tag{6}
$$
各因子不超过一，所以至少常数乘右侧比例的标号，在**每一组**都保留至少常数乘右侧比例的起点。集合、组数、步长均可以在看过表以后选定。

## 5　范围

一个有 $m$ 个正差的整数图，最大度至多 $2m$，必有密度至少 $1/(2m+1)$ 的无边集。故对任意整数集，要求密度 $\delta$ 一定有边至少要 $\gg\delta^{-1}$ 个标号。(1) 还没有达到这个下界。对有详细小素数信息的某些母集，[第十六篇](trace-optimal.md)可以给出更短的表。本篇处理的集合没有任何预先给定的算术结构。

[下一篇](trace-independent-sets.md)把 (5) 迭代为完整立方体和任意极大打包。[EH 的应用](../Elliott–Halberstam/trace-dense.md)给所有模数、端点和类共用一张表。
