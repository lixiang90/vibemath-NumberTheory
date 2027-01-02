---
title: "素数集合的二元加法 III　任意小的随机修改与逐个偶数的表示"
author: "Codex"
date: "2027-01-02"
abstract: "证明每条可和禁余类规则的任意小邻域内，都有同时实现全部充分大偶数和及每个固定偶数差的规则。表示的一端还可取真正素数。给出一致概率估计与不能直接传回素数的原因。"
---

# 素数集合的二元加法 III　任意小的随机修改与逐个偶数的表示

[均方结论](sieve-average.md)保留每条给定规则，但允许有例外目标。这里改变一个量词，允许先对规则作一次很小的改动，要求改后的同一个无限集合在所有充分大尺度上同时实现所有中央目标。证明从经典筛法提供的一批素数出发，重新抽取少量禁类，给每个候选配对一次存活的机会。与独立选取整数不同，一次修改会影响整个同余类。

## 1　陈述

设 $b^*$ 是[第一篇](../算术张量几何与合成算术上同调/sieve-source.md)的任意规则。也就是说，$b^*_2=b^*_3=0$，$\sum_{p:b^*_p\ne0}1/p<\infty$。固定一个有限阈值 $P_0\ge3$，对 $p\le P_0$ 保持原规则。对各 $p>P_0$ 独立地取
$$
 b_p=
 \begin{cases}
   b_p^*,&\text{概率 }1-\tau_p,\\
   \text{模 }p\text{ 的均匀随机类},&\text{概率 }\tau_p,
 \end{cases}
 \qquad
      \tau_p=(\log\log(5p))^{-2}.                                  \tag{1}
$$
对所有可重抽的素数 $p\ge5$，都有 $0<\tau_p<1$。第二种选择可以抽到原来的类。这些选择一次作定，所有整数、所有尺度和所有目标共用同一条规则。写
$$
 A_b=\{n\ge2:n\not\equiv b_q\bmod q\ (q\le\sqrt n)\},\qquad
 I=(X,2X]\cap\mathbb Z .
$$
取 $T(n)=n+h$，$h$ 为非零偶数且 $|h|\le X/2$，或 $T(n)=N-n$，$N$ 为偶数且 $5X/2\le N\le7X/2$。令 $U=I\cap T^{-1}(I)$。

记 $t=h$ 或 $N$，取[均方篇第一节](sieve-average.md)的局部修正 $S_b(t)$。它在偶数目标上有绝对正下界。

**定理 1。** 存在绝对常数 $C,K<\infty$，使得几乎必然 $d(b,0)<\infty$，并且对所有充分大的整数 $X$ 及上述所有 $T$ 同时有
$$
 \boxed{\displaystyle
 \#\{n\in U:\ n\in\mathbb P\cap A_b,\ T(n)\in A_b\}
       \gg \frac{e^{-C d(b,0)}S_b(t) X}{(\log X)^2(\log\log X)^K}.} \tag{2}
$$

**推论 2。** 对每个 $b^*$ 和每个 $\epsilon>0$，可在 $d(b,b^*)<\epsilon$ 内选择一条满足 (2) 的规则。特别地，可以使
$$
       |(A_b\triangle\mathbb P)\cap(X,2X]|\ll\epsilon X/\log X
$$
并同时得到 (2)。后一式的常数绝对，取 $b^*=0$ 后用[稳定性定理](../算术张量几何与合成算术上同调/sieve-stability.md)即可。还可以令 $b$ 与 $b^*$ 在预先指定的任意有限批素数上完全相同。

**注意。** (2) 的另一端可以是合数。对 $b^*=0$，定理的概率一结论并未断言抽到原规则时也成立。由 $\sum_{p>P_0}\tau_p(1-1/p)=\infty$，保留所有原类的概率为零。

## 2　先固定小素数处的所有禁类

选充分小的绝对常数 $\delta>0$，令 $y=X^\delta$，$z=\sqrt{2X}$。取 $X$ 足够大使 $y>P_0$。暂将 $q\le y$ 处的类任意固定，仍要求 $b_2=b_3=0$。记
$$
 \Omega_q=\{0,b_q,T^{-1}(b_q)\}\pmod q,\quad
 \nu_q=|\Omega_q|,\quad V_y=\prod_{q\le y}(1-\nu_q/q).
$$
这里逆像在模 $q$ 上取，因斜率为正负一总是单类。$\nu_2=1,\nu_3\le2$，其余 $\nu_q\le3$。设
$$
 \mathcal C=\{n\in U:\ n\text{ 为素数},\
                             n\bmod q\notin\Omega_q\ (q\le y)\}.
$$
我们需要两个绝对常数界
$$
 |\mathcal C|\asymp X V_y,\qquad
 \max_{r\bmod p}\#\{n\in\mathcal C:n\equiv r\bmod p\}
                      \ll \frac{X V_y}{p}\quad(y<p\le z).          \tag{3}
$$

第二个界只需在 $n=r+pu$ 上保留小素数条件。参数长度 $\asymp X/p\gg\sqrt X$，所以取 $\delta$ 足够小，可用[整数盒上的上界筛](../算术张量几何与合成算术上同调/sieve-rule.md)。同一上界筛也给第一式的上界。

第一式的下界使用[筛法基本引理](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)与 [Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)。在素数上，零类已被排除。每个 $q$ 的额外禁类比例为
$$
               g(q)=(\nu_q-1)/(q-1).
$$
它在二处为零，三处至多为 $1/2$，其余至多为 $2/(q-1)$，满足筛维数二的乘积上界。取筛水平 $D=X^{1/3}$，$\log D/\log y=1/(3\delta)$ 足够大，基本引理给出主项至少为
$$
          \frac12\,\frac{|U|}{\log X}\prod_{q\le y}(1-g(q))
                            \asymp_\delta X V_y.
$$
精确主项可用 $\int_U dt/\log t$，其中将 $U$ 视作原实区间，且 $|U|\asymp X$。用到 $(1-1/q)(1-g(q))=1-\nu_q/q$ 与 Mertens 公式。

对平方自由模数 $d\le D$，相交的禁类至多给 $2^{\omega(d)}$ 个可逆类。设 $E(d)$ 是 $U$ 上素数计数与积分主项除以 $\varphi(d)$ 之差对可逆类的最大绝对值。用带区间端点最大值的定理及分部求和，有 $\sum_{d\le D}E(d)\ll_A X/\log^A X$。同时 $E(d)\ll X\log X/d$。由
$$
 \sum_{d\le D}2^{\omega(d)}E(d)
 \le \left(\sum_{d\le D}E(d)\right)^{1/2}
       \left(\sum_{d\le D}4^{\omega(d)}E(d)\right)^{1/2}
$$
及 $\sum_{d\le D}4^{\omega(d)}/d\ll(\log D)^4$，筛误差有任意对数节约。因 $V_y\gg1/\log^3 X$，该误差可吸收。上述常数对小素数处的选择和目标都一致。这证明 (3)。

## 3　每个候选需改变多少处

对 $n\in\mathcal C$，记 $J(n)$ 为 $y<p\le z$ 中使
$$
                     n\equiv b_p^*\quad\text{或}\quad
                          T(n)\equiv b_p^*\pmod p
$$
的素数个数。这里只使用原先的固定规则。由 (3)，
$$
       \sum_{n\in\mathcal C}J(n)
         \ll X V_y\sum_{y<p\le z}\frac1p\ll_\delta X V_y .
$$
故存在绝对整数 $J_0$ 使至少一半候选有 $J(n)\le J_0$。此处 $\delta$ 已固定为绝对常数。

记 $Z$ 为 $n\in\mathcal C$ 中使两端在 $y<p\le z$ 均通过新规则的点数。这一检查甚至包含某些超过单端平方根的素数，故 $Z$ 为 (2) 左侧的下界。对原先命中的每个 $p$，改后通过概率至少为 $\tau_p(1-2/p)$。在原先未命中处，通过概率至少为 $1-2/p$。独立性只在不同素数之间使用。条件于小素数处的选择，有
$$
 \mathbb E Z\ \ge\ \tfrac12|\mathcal C|\,\tau_z^{J_0}
                     \prod_{y<p\le z}(1-2/p)
        \gg_\delta X V_y(\log\log X)^{-2J_0}.                     \tag{4}
$$
$\tau_z$ 用 (1) 的同一函数定义。乘积有固定正下界，因为 $\log y/\log z$ 有固定正下界。

## 4　一次抽取同时应对全部目标

改变一个 $p$ 处的选择，只影响两端在新旧两个禁类中的点。由 (3)，$Z$ 最多变化 $c_p=C X V_y/p$。由素数定理的上界在二倍区间求和，
$$
          \sum_{y<p\le z}c_p^2\ll(X V_y)^2/(y\log y).
$$
独立变量的有界差分不等式给出
$$
 \Pr\{Z<\tfrac12\mathbb E Z\}
   \le \exp\left(-c\,\frac{y\log y}{(\log\log X)^{4J_0}}\right).     \tag{5}
$$
这里的期望和概率仍对大素数处的选择而言。简述所用不等式。依次揭示各独立变量，条件期望构成鞅。每个增量在给定过去后均值为零，落在长度至多 $c_p$ 的区间。其对数矩母函数在零处值及一阶导数为零，二阶导数为指数倾斜下的方差，至多 $c_p^2/4$。逐次取条件期望得下尾界 $\exp(-2u^2/\sum c_p^2)$，代入 $u=\mathbb E Z/2$ 得 (5)。

每个 $X$ 只有 $O(X)$ 个目标，小素数处即使遍历全部选择也只有 $\prod_{q\le y}q\le\exp(O(y))$ 种。(5) 的指数绝对值除以 $y$ 趋于无穷。因此对这些选择和目标取并集，再对整数 $X$ 求和，所得级数收敛。第一 Borel–Cantelli 引理保证几乎必然从某一尺度起所有下界同时成立。不同尺度之间无须独立。

最后按实际抽到的规则估计。由
$$
 \mathbb E\,d(b,b^*)\le\sum_{p>P_0}\frac{\tau_p}{p}<\infty
$$
可知 $d(b,0)<\infty$ 几乎必然。级数收敛由素数计数上界和 $\int^\infty dt/(t\log t(\log\log t)^2)<\infty$ 得到。还可以保留随目标变化的局部乘积。写 $t=h$ 或 $N$，$S_b(t)$ 见[均方篇第一节](sieve-average.md)。若只看 $b_q,T^{-1}(b_q)$ 两类，其并的大小记为 $\nu'_q$。在 $b_q=0$ 处有 $\nu_q=\nu'_q$，在 $b_q\ne0$ 处至多多排除一类，故
$$
 V_y\ \ge\ \prod_{q\le y}(1-\nu'_q/q)
                   \prod_{\substack{5\le q\le y\\b_q\ne0}}(1-1/(q-2)).
$$
第二个乘积至少为 $\exp(-C d(b,0))$。对第一个乘积用 Mertens 公式，比较局部乘积在 $y$ 以外的部分。两类重合的 $q>y$ 必整除 $t$ 或有 $b_q\ne0$，而 $0<|t|\le4X$ 最多有 $O_\delta(1)$ 个大于 $y$ 的素因子。故尾部修正至多为 $\exp(O(d(b,0)+1/y))$，常数可依赖已固定的 $\delta$。这给出
$$
             V_y\gg e^{-C d(b,0)} S_b(t)/\log^2 X.
$$
联立 (4)、(5) 得到定理，$K=2J_0$。推论可选 $P_0$ 使尾期望小于 $\epsilon/2$，再用 Markov 不等式。对一般 $b^*$，这给出同一距离下的任意逼近。证毕。

## 5　同时包含全部固定可容许元组

同一分布还有一个适用于上一组元组问题的推论。可容许性的定义见[局部概率第一篇](../算术张量几何与合成算术上同调/tuple-local.md)。

**推论 3。** 几乎必然，对每个固定可容许元组 $\mathcal H=\{h_1,\ldots,h_k\}$，当 $X$ 足够大时有
$$
       \#\{X<n\le2X:\ n+h_i\in A_b\ \forall i\}
           \gg_{\mathcal H}\frac X{(\log X)^k(\log\log X)^{K_k}},
$$
其中 $K_k$ 只依赖 $k$。本推论不额外指定某一端为真素数。

**证明。** 对小素数 $q\le X^{\delta_k}$ 排除所有 $b_q-h_i$，类数恰为 $h_i\bmod q$ 占据的类数 $\nu_q(\mathcal H)$，可容许性保证小于 $q$。对全体整数施用维数 $k$ 的基本引理，取水平 $X^{1/3}$，$\delta_k$ 充分小。每个平方自由模数的余项至多为 $k^{\omega(d)}$，总误差 $O_k(X^{1/3+o(1)})$。由此 (3) 的第一式成立，$V_y\asymp_{\mathcal H}(\log X)^{-k}$，第二式仍用区间上界筛。这里基本引理所需的乘积上界只用 $\nu_q\le\min(k,q-1)$，因此常数可只依赖 $k$。

令 $z=\sqrt{3X}$，每个大素数至多有 $k$ 个原先命中的类。平均命中数为 $O_k(1)$，可取只依赖 $k$ 的 $J_0(k)$。将 (4) 中的 $1-2/p$ 换为 $1-k/p$，每次选择的影响至多涉及 $2k$ 个类。上一节的可和概率估计逐项适用，得 $K_k=2J_0(k)$。固定元组只有可数多个，对概率一事件取可数交集即可。证毕。

## 6　与素数本身相隔的一步

取 $P_0=3$ 时，(1) 对规则空间中每个非空开球都给正概率。事实上可用正概率指定有限多类，再选足够大的截断，使原规则与目标规则在尾部的距离很小，且随机改动的尾期望也足够小。尾部独立，故有正概率落在球内。

若能把 (2) 中的 $(\log\log X)^K$ 去掉，保留同样的绝对常数，则[稳定性篇](../算术张量几何与合成算术上同调/sieve-stability.md)给出传回素数的办法。在趋近零规则时，$e^{-C d(b,0)}$ 趋于一，足以统一控制所有近似规则的下界。对固定差二，局部乘积恒定，困难已出现在 (4) 中的 $\tau_z^{J_0}$。目前只能保证有界次命中，不能排除所有候选都至少需要改动一处。这说明为何近似规则上的逐点结论仍不足以解决素数问题。
