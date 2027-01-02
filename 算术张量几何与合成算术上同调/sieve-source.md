---
title: "从等差数列到二元加法 I　自由公差和指定目标"
author: "Codex"
date: "2027-01-02"
abstract: "阅读 OpenAI 第 159 组论文，定位其中选择平移的步骤。提出一类由单点同余条件生成的整数集合，陈述包含素数情形的两个猜想。"
---

# 从等差数列到二元加法 I　自由公差和指定目标

如果一个条件适用于素数，也适用于更多整数集合，能否只用这个条件证明孪生素数或哥德巴赫型结论？这里先检查等差数列问题中条件是怎样出现的，再提出二元问题的一种选择。

本组是研究稿，未经独立审定，未核定优先权。下文区分原论文的主张、本组给出的推导和待证猜想。本组的引理与定理不以第 159 组论文正确为前提。**没有证明孪生素数猜想或哥德巴赫猜想。**

## 1　从有限极值问题到倒数和

所读文献为 OpenAI 2026 年 9 月 23 日的 [Quasipolynomial Bounds for Arithmetic Progressions](https://github.com/openai/math/tree/main/preprints/Quasipolynomial-Bounds-for-Arithmetic-Progressions-September-23-2026)，在所读版本的 [overview.tex](https://github.com/openai/math/blob/main/overview.tex) 中列为第 159 组。以下根据正文与附录的 TeX 源文件梳理，未复核全部技术引理。原库的 [README](https://github.com/openai/math) 说明了各稿验证程度的差别。

记 $r_k(N)$ 为 $[1,N]$ 中不含非恒定 $k$ 项等差数列的集合的最大大小。[导言](https://github.com/openai/math/blob/main/preprints/Quasipolynomial-Bounds-for-Arithmetic-Progressions-September-23-2026/build/sections/00-introduction.tex)提出对每个固定 $k\ge3$ 有
$$
 r_k(N)\le C_k N\exp(-c_k(\log N)^{\epsilon_k}).
$$
若成立，则对不含此数列的 $A$，
$$
 \sum_{a\in A}a^{-1}
 \le\sum_{j\ge0}2^{-j}r_k(2^j)<\infty .
$$
这一步甚至允许在分子乘任意固定的对数幂。仅有 $r_k(N)=o(N)$ 不足以作此求和。对素数本身，倒数和发散即可应用。对素数中上相对密度为正的子集，可把稠密的那些初段直接代入有限极值界，无须假定子集的倒数和发散。这也解释了[第 9 节](https://github.com/openai/math/blob/main/preprints/Quasipolynomial-Bounds-for-Arithmetic-Progressions-September-23-2026/build/sections/09-consequences.tex)怎样得到 [Green–Tao 定理](https://annals.math.princeton.edu/2008/167-2/p03)的相应版本。

## 2　增量为何可以反复使用

设初始密度为 $\alpha$。每次把密度阈值乘 $1+\eta_k$，至多需要 $O_k(1+\log(1/\alpha))$ 次。要把区间长度的对数损失控制为 $2+\log(1/\alpha)$ 的多项式，必须防止每次都把上一次的复杂度提高一个幂次。

[第 2 节](https://github.com/openai/math/blob/main/preprints/Quasipolynomial-Bounds-for-Arithmetic-Progressions-September-23-2026/build/sections/01-setup.tex)的做法是按次数分层保存旧的整数坐标。给定位置 $u$ 和前面已确定的整数块，下一块被限制在某个多项式值附近的窄盒内，若存在则唯一。回到原变量时保留所有旧方程。若 $Q_i$ 表示第 $i$ 层宽度倒数的对数，第 $i$ 层**新增**精度需求只依赖预先控制的维数、密度参数和严格更高层的精度。因层数固定，[第 8 节](https://github.com/openai/math/blob/main/preprints/Quasipolynomial-Bounds-for-Arithmetic-Progressions-September-23-2026/build/sections/08-iteration.tex)可以先从高层向低层预算全部轮次的损失，再进行迭代。

对二元问题尤其重要的是附录中的两个量词。[平移比较定理](https://github.com/openai/math/blob/main/preprints/Quasipolynomial-Bounds-for-Arithmetic-Progressions-September-23-2026/build/foundations/03-shift.tex)允许舍弃一小批平移。例外集在较低次数的测试之前选定，但可以依赖已固定的乘子。[正计数论证](https://github.com/openai/math/blob/main/preprints/Quasipolynomial-Bounds-for-Arithmetic-Progressions-September-23-2026/build/foundations/04-counting.tex)先固定其他平移，再对尚有自由度的一项平均。这一顺序使例外集可控。若要求差恰为二，例外集即使只含一个值也可能包含二。若要求和恰为给定 $N$，将一端反射后仍面临同一障碍。

## 3　二元问题中的极值界

在 $[1,X]$ 内连边 $n\leftrightarrow n+2$。图是两条链，最大独立集大小为 $X/2+O(1)$。对于和为 $N$，反射 $n\leftrightarrow N-n$ 在 $[1,N-1]$ 上形成配对，允许两数相等时还须舍弃中点，最大独立集仍约占一半。二者都远大于素数密度。

[删点构造](../Goldbach_TwinPrimes/sieve-deletion.md)给出更强的障碍。可以只从素数中删去倒数和有限的点，保留所有固定的非平行线性形式计数主项，却同时消灭所有差二并漏掉无穷多个偶数和。因此要找能推出逐点结论的条件，应当说明为什么不能在看到全部配对之后再删点。

## 4　一个由单个整数的条件定义的集合类

给每个素数 $p$ 指定一个剩余类 $b_p\bmod p$。本组取
$$
 b_2=b_3=0,\qquad
 d(b,0):=\sum_{p:b_p\ne0}\frac1p<\infty,\qquad
 A_b=\{n\ge2:\ n\not\equiv b_p\bmod p\quad(p\le\sqrt n)\}.           \tag{1}
$$
条件满足就收录，不允许另行删点。固定二和三便于后文额外要求一端为真素数时避免局部障碍。倒数和条件使远处改动的累计代价可控。它约束的是修改规则的素数，和集合元素自身的倒数和不同。

所有 $b_p=0$ 时，合数有不超过平方根的素因子，故 $A_0=\mathbb P$。只把 $b_5$ 改为一，$35$ 会被收入，$31$ 会被排除。这一族既允许增加合数，也允许排除素数。每个 $A_b$ 均有计数主项 $X/\log X$，见[第二篇](sieve-rule.md)。

**二元猜想。** 对每个满足 (1) 的 $b$，希望同时有

* 每个固定非零偶数 $h$ 都有无穷多个表示 $h=a'-a$，$a,a'\in A_b$。
* 每个充分大的偶数 $N$ 都有表示 $N=a+a'$，$a,a'\in A_b$。

[第三篇](sieve-stability.md)给出预期主项及可把问题限制在有限修改的理由。有限修改仍包含真正的困难。这个方向和 [Ziller–Morack 的成对 Jacobsthal 问题](https://arxiv.org/abs/1706.00317)有联系。后者寻求对任意起点的成对区间筛界。这里的规则对所有尺度固定，筛限随整数本身变化，只对改动的素数作可和性限制。[Banks–Ford–Tao 的随机筛](https://arxiv.org/abs/1908.08613)也为每个素数选择一个禁类，其抽样法和筛限与 (1) 不同。

## 5　已经能走到哪里

[几乎处处的结论](../Goldbach_TwinPrimes/sieve-average.md)对每条规则成立，允许每个尺度上有少量例外目标。[稀疏随机修改](../Goldbach_TwinPrimes/sieve-random.md)交换了两个量词。对任意给定的规则和任意小的修改预算，可以在预算内找到一条新规则，使**每个**充分大的偶数和以及每个固定偶数差都成立，且一端同时为真素数。该结果没有保证原先指定的规则也成立。后一差别在 $b=0$ 时尤其重要。

前一组的[固定概率与双合数](../Goldbach_TwinPrimes/tuple-probability.md)保留了同一个目标上的联合概率。本组则把整个生成规则作为变量，研究哪种强度的下界可以在取极限时保留下来。[复核篇](sieve-checks.md)列出有限检验。
