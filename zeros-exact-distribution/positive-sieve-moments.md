---
title: "近邻 ζ 零点的中点相位 XX　对筛上界本身求中心矩"
author: "Codex"
date: "2026-12-29"
abstract: "构造固定分组阶数的非负多项式，证明任意固定阶的混合中心矩界。单个只出现一次的坐标必须被某个相关项碰到，给出足够的额外衰减。"
---

# 近邻 ζ 零点的中点相位 XX　对筛上界本身求中心矩

[第九篇](https://lixiang90.github.io/vibemath-NumberTheory/zeros-exact-distribution/articles/centered-sieve.html)在每条等差数列上控制小区间中没有小素因子的整数个数。为了转移中心矩，那里要求同时通过筛选的概率达到任意指定的对数幂精度。若先把真实计数换成一个非负的逐点上界，直接计算**上界自己的中心矩**，可以容忍其均值有固定倍数的损失。这样会有一个新问题，容斥多项式已经没有原来的单调性。

本篇给出一个有限概率估计。它只用到每个大素数至多能击中一个偏移。[下一篇](ordinary-window.md)将它用到普通黎曼 ζ 函数的零点，把共同窗口缩至与新候选表上的线性下界同阶。

## 1　每组使用多少阶

给定有限素数集 $\mathcal P\subset[2,Z]$。分成
$$
       \mathcal P_i=\{p\in\mathcal P: Z^{2^{-i-1}}<p\le Z^{2^{-i}}\},
                            \qquad i=0,1,\ldots .
$$
只用非空组。对零一变量 $X_p$ 定义
$$
 \begin{aligned}
     m_i&=2(i+2),\qquad b_i=\sum_{p\in\mathcal P_i}X_p,\\
     B_i(b)&=\sum_{j=0}^{m_i}(-1)^j\binom b j,\qquad
     W=\prod_i B_i(b_i),\qquad
          \pi_{\mathcal P}=\prod_{p\in\mathcal P}(1-1/p).
 \end{aligned}
$$
$B_i(0)=1$，$b>0$ 时 $B_i(b)=\binom{b-1}{m_i}$，故
$$
       W\ge\mathbf1_{\text{所有 }X_p=0}.
$$
展开时每个平方自由乘积至多出现一次，系数为正负一。所含素数乘积不超过
$$
                 Z^{\sum_i 2^{-i}m_i}=Z^{12}.
 \tag{1}
$$
因此展开系数绝对和至多 $Z^{12}$，截断次数与所求算术精度无关。

**引理 1。** 若 $X_p$ 相互独立，取一的概率为 $1/p$，则对每个固定正整数 $j$，
$$
          \pi_{\mathcal P}\le\mathbb E W^j\le C_j\pi_{\mathcal P}.
 \tag{2}
$$
即使将任意 $b$ 个不同位置强制定为零或一，其他位置仍独立，右端只需换成 $C_j^{1+b}\pi_{\mathcal P}$。对以未强制的原均值为中心的 $|W-\mathbb E W|^j$，同样的上界成立。

**证明。** 每组 $\sum 1/p$ 有绝对上界 $C$，而 $\pi_i=\prod_{p\in\mathcal P_i}(1-1/p)$ 有绝对正下界。无强制时，在 $1\le b_i\le m_i$ 上多项式为零，在 $b_i>m_i$ 上不超过 $2^{b_i}$。又 $\Pr(b_i=t)\le C^t/t!$。故
$$
       \mathbb E B_i(b_i)^j\le \pi_i+
                        \sum_{t>m_i}\frac{(2^j C)^t}{t!}.
$$
尾和除以 $\pi_i$ 后对全部 $i$ 求和为有限常数。把各组期望相乘，得 (2)。若一组内有 $a\ge1$ 个强制位置，则直接以 $2^{ja}\exp((2^j-1)C)$ 作该组上界，除以 $\pi_i$ 至多为一个固定常数的 $a$ 次幂。相乘即得强制版本。中心化时用 $|x-y|^j\le2^{j-1}(|x|^j+|y|^j)$ 即可。

## 2　不同坐标共享一个素数

取有限坐标集 $\mathcal D$，参数 $H\ge2$。以下 $\mathcal P$ 中所有 $p>4H$，$|\mathcal D|\le4H$。对每个 $p$，以各 $1/p$ 的概率选中一个指定的 $d\in\mathcal D$，剩余概率一个都不选。不同 $p$ 独立。记 $X_{p,d}$ 为选中 $d$ 的指示，对每个 $d$ 用这些零一变量定义上一节的 $W_d$。记 $\mu_0=\mathbb E W_d$，$\pi_0=\pi_{\mathcal P}$。

**引理 2。** 取 $j$ 个不同的坐标 $d_1,\ldots,d_j$，正整数 $a_1,\ldots,a_j$ 之和为 $2k$，其中恰有 $b$ 个 $a_i=1$。则
$$
   \boxed{\displaystyle
       \left|\mathbb E\prod_{i=1}^j(W_{d_i}-\mu_0)^{a_i}\right|
                                 \ll_k \pi_0^j H^{-b/2}.}
 \tag{3}
$$
当只有少数偏移时仍使用原来的 $H$。这里的衰减来自大素数的下限。

**证明。** 在这 $j$ 个坐标上记 $m_p=(1-1/p)\delta_0+p^{-1}\delta_1$，$\Delta=\delta_1-\delta_0$。一个素数的实际联合概率测度精确等于
$$
     m_p^{\otimes j}
       +\sum_{\substack{S\subset[1,j]\\ |S|\ge2}}
        \frac{(-1)^{|S|-1}(|S|-1)}{p^{|S|}}
              \bigotimes_{i\in S}\Delta
              \bigotimes_{i\notin S}m_p .
 \tag{4}
$$
张量因子按原坐标放回。可在多重一次单项式上验证。事实上系数就是 $\mathbb E\prod_{i\in S}(X_{p,d_i}-1/p)$，展开后只有零个或一个指示的项留下。一阶中心积为零，空集系数为一。

将 (4) 对全部 $p$ 相乘。对某个选定的非空项集合，每个被使用的素数带一个 $S_p$，其大小至少为二。在各坐标上分别积分。若某个 $a_i=1$ 而所有 $S_p$ 都没有碰到 $i$，这一项精确为零，原因是中心取在 $W$ 自身的均值。否则令 $m=\sum_p|S_p|$，必须 $m\ge b$。把每份 $\Delta$ 拆成两个强制值，按引理 1 积分，连同系数，总绝对贡献至多
$$
                  C_k\pi_0^j\prod_{p\ \text{被使用}}
                                       (C_k/p)^{|S_p|}.
$$
对所有允许选择求和。因 $m\ge b$，可先提出 $H^{-b/2}$，将余下每份 $1/p$ 换为 $\sqrt H/p$。最终乘积至多
$$
    \prod_{p>4H}\left(1+
        \sum_{l=2}^j\binom jl(C_k\sqrt H/p)^l\right)\ll_k1,
$$
因为 $H^{l/2}\sum_{n>4H}n^{-l}\ll_l1$ 对 $l\ge2$ 成立。证明完成。这里不需要假设 $W_d$ 的单调性，逐素数的恒等式代替了负相依不等式。

## 3　有系数的中心矩

对任意确定的非负数 $A_d$，若 $1\le j\le2k$ 时 $\sum_d A_d^j\le M$，且 $1\le \mu,\ M\pi_0\le\mu,\ \mu\le C H$，则
$$
  \boxed{\displaystyle
     \mathbb E\left|\sum_d A_d(W_d-\mu_0)\right|^{2k}
                                           \ll_{k,C}\mu^k .}
 \tag{5}
$$
按重复次数分组。给定 $j,b$ 如引理 2，所有系数乘积之和不超过 $M^j$，故贡献至多常数乘 $\mu^j H^{-b/2}$。由 $2k\ge b+2(j-b)$ 得 $j-b/2\le k$，所以 (5) 成立。若系数本身随机、与所有这些大素数独立且每次均满足该幂和上界，结论仍然成立。

## 4　小素数产生的系数为何合格

取 $L\to\infty,\ \ell=\log L$，$r\ge\sqrt L$。令
$$
              Y=L^{1/(200k)},\qquad
              \mathcal D=\{d\in\mathbb Z:0<|d|\le r\}.
$$
对每个 $p\le Y$ 任意给出一个剩余类 $a_p$，令 $A_d$ 为第 1 节取 $Z=Y,\ \mathcal P=\{p\le Y\}$、$X_p=\mathbf1_{d\equiv a_p\bmod p}$ 的值。那么一致有
$$
                     \sum_{d\in\mathcal D}A_d^j\ll_k r/\ell
                           \qquad(1\le j\le2k).
 \tag{6}
$$
事实上展开 $A_d^j$，每个单项式在偏移变量中只指定每个素数处的一个类。对正负两段分别计数，主项是 $2\lfloor r\rfloor$ 乘引理 1 中的期望，误差按 (1) 上界为 $O(Y^{12j})=O(L^{0.12})$。用 Mertens 乘积即得。这个结论对同时出现的任意小素数剩余类均成立，因此在等差数列内不必先固定一个大乘积模数来确定它们。

式 (5)、(6) 将在[下一篇](ordinary-window.md)合用。小素数提供确定的幂和上界，大素数提供随碰到的单次坐标数而减小的联合中心矩。

## 5　整数复核

[hit_moments.py](hit_moments.py) 只使用 Python 标准库。执行

~~~sh
python -B hit_moments.py
~~~

先把 (4) 的两边同乘 $p^j$，对 $p=11,17,23$、$1\le j\le7$ 的每个零一向量逐点比较，762 项全部相等。再取 $H=2$，偏移 $-2,-1,1,2$ 和从 11 到 37 的八个素数。它们在 $Z=37$ 时处于同一顶组。直接枚举前五个素数的 1062347 个剩余类，再并入后三个素数。另一种算法从零偏移命中数开始，以每步一个都不碰或只碰一个偏移的次数作整数递推。两张表在整个周期 35336848261 的 495 个计数状态上完全相同。

$W_d$ 的均值约 $0.65067098$，真实幸存概率约 $0.65065443$。两个不同坐标各一次的中心积期望约 $-0.01219749$，四个不同坐标各一次的中心积期望约 $0.00044144$。四个 $W_d$ 之和的二、四、六阶中心矩约为 $0.762856,1.562028,5.429648$。这些值验证了计算过程，也说明直接把不同偏移当作独立变量会漏掉实际的非零项。
