---
title: "分辨素因子奇偶性的算术交数 VI　同时翻转多少组局部符号"
author: "Codex"
date: "2026-12-30"
abstract: "在有乘积上界的整数表上，证明最优立方体覆盖率的渐近式。素数组可在看完容量后再选。给出临界极限和接近最优时各组的必要平衡条件。"
---

# 分辨素因子奇偶性的算术交数 VI　同时翻转多少组局部符号

沿用[第五篇](omega-matching.md)的普通表或平方自由表，顶点为 $b\le B=X^\eta$，容量 $w(b)/b$，要求 $(b,h)=1$。全部允许的素点为 $\mathcal P$。记
$$
       s_p=-\tfrac12\log\delta_p,\quad S=\sum_{p\in\mathcal P}s_p,\quad
       S_G=\sum_{p\in G}s_p,\qquad \tau_d=d\,e^{-2S/d}.
$$
$\delta_p$ 是素点上的奇偶均值。固定 $d$ 组两两不交的素数后，每个立方体在每一组中各选一个素数，按第五篇式 (1) 形成 $2^d$ 个角。不同立方体可选择不同素数，但必须共用同一组划分。允许有些素数不用。对所有划分和所有分数打包取最大覆盖比例，记作 $F_d$。

## 1　临界量

**定理 1。** 对两种表，$X\to\infty$ 时
$$
                         F_d=\exp(-\tau_d)+o(1).                       \tag{1}
$$
允许 $d\ge1$ 随 $X$ 变化。若 $d$ 有界，式 (1) 只主张趋于一。若 $d\to\infty$ 且
$$
                      2S/d-\log d\longrightarrow s\in\mathbb R ,
$$
则 $F_d\to\exp(-e^{-s})$。$S=\log\log X+O(\log\log\log X)$，所以对每个固定 $0<\varepsilon<2$，
$$
 \begin{aligned}
 d\le(2-\varepsilon)\frac{\log\log X}{\log\log\log X}
             &\ \Longrightarrow\ F_d\to1,\\
 d\ge(2+\varepsilon)\frac{\log\log X}{\log\log\log X}
             &\ \Longrightarrow\ F_d\to0.
 \end{aligned}
$$
这些首项近似不可直接拿来计算临界常数，临界窗口用 $2S/d-\log d$。

## 2　先去掉一个大小边界

先设 $d\to\infty$ 且 $d\le S^2$。更大的 $d$ 在下文直接处理。取
$$
          Y=B^{d^{-1/6}},\qquad \epsilon=d^{-1/12}.
$$
$Y\to\infty$。每个顶点唯一写成 $b=uv$，$u$ 只含 $p\le Y$，$v$ 只含 $p>Y$。先在小素数端用未截断的全部乘积，质量记为 $T_s$。在大素数端至多取 $v\le B$，质量记为 $M_l(B)$。

**引理 2。** 有
$$
       M(B)=T_s M_l(B)(1+o(1)),\qquad
       T_s M_l(B^{1-\epsilon})=M(B)(1+o(1)).                         \tag{2}
$$
的确，截去 $u>B^\epsilon$ 的质量比例由第五篇式 (4) 和 Markov 不等式至多 $O(d^{-1/6}/\epsilon)$，$B^{1-\epsilon}<v\le B$ 的质量比例相对于未截断大素数表至多 $O(\epsilon+1/\log B)$。将这两项从乘积中删去后必有 $uv\le B$。未截断总质量与 $M(B)$ 可比，所以得到 (2)。

## 3　构造下界

若 $\tau_d\to\infty$，下界零已足够。否则可沿子列设 $\tau_d$ 有界，于是 $S/d\to\infty$ 且 $d\le S^2$。只用 $p\le Y$ 的素数分组。Mertens 公式给出
$$
                    \sum_{p\le Y,\ p\in\mathcal P}s_p=S-O(\log d).
$$
依素数递增次序，每次把 $p$ 放入当前 $s_p$ 总和最小的组。最终各组的和为 $S/d+o(1)$，误差对各组一致。为看清这一点，任一组最后一次加入某个权重时，它先前的和不超过最终最小组的和。所以极差首先有常数上界。由于平均趋于无穷，每组最后一次加入的素数都一致趋于无穷，这使极差趋于零。

对小素数的完整乘积使用第五篇定理 1。打包覆盖比例为
$$
           \prod_i(1-e^{-2S_{G_i}})=\exp(-\tau_d)+o(1).
$$
把小素数立方体的最大顶点称为顶角。若它超过 $B^\epsilon$，整个立方体删去。即使 $2^d$ 很大，删除代价仍然很小。因为一个立方体各角的平均对数为
$$
              \log b_{\rm bottom}+\tfrac12\sum_i\log p_i
                 \ge \tfrac12\log b_{\rm top}.
$$
以覆盖质量加权并使用顶点容量上界，因顶角过大损失的比例至多 $2\mathbb E(\log u)/(\epsilon\log B)=o(1)$。余下立方体各自乘上 $v\le B^{1-\epsilon}$，按 $v$ 的容量缩放，由 (2) 得所需下界。

$d$ 有界时可取 $Y=B^{1/\sqrt{\log\log B}}$，$\epsilon=(\log\log B)^{-1/4}$。同样的质量损失估计成立，每组得到趋于无穷的和，故覆盖率趋于一。

## 4　上界允许事后分组

若 $d>S^2$，每个立方体都要用一个各组全负的角。即使在未截断表上，其容量乘 $2^d$ 也只有
$$
            T\prod_i(1-e^{-2S_{G_i}})\le T(1-e^{-2S/d})^d=o(M(B)).
$$
这里用 $\log(1-e^{-2x})$ 的凹性。以后假设 $d\to\infty$ 且 $d\le S^2$。若 $2S/d>2\log d$，右边目标趋于一，上界显然成立。

固定一组任意划分，设
$$
     s_i=\sum_{\substack{p\in G_i\\p\le Y}}s_p,\qquad \alpha_i=e^{-2s_i}.
$$
对组下标的任一子集 $J$，覆盖量均不超过 $2^{|J|}$ 乘以这些组全部负号的顶点容量。固定大素数部分 $v\le B$ 后，它至多能使 $d^{1/6}$ 个组的符号翻转，因为每个大素因子的对数都超过 $d^{-1/6}\log B$。在小素数端放宽大小限制，于是按 (2) 归一化后，只须一致控制
$$
       \prod_{\substack{i\in J\\\text{未翻转}}}(1-\alpha_i)
       \prod_{\substack{i\in J\\\text{已翻转}}}(1+\alpha_i).                   \tag{3}
$$
这里选择 $J$ 在看过划分之后、对 $v$ 求和之前进行，不能逐个 $v$ 更换整张表所检验的符号格。

若有超过 $d^{2/3}$ 个组满足 $\alpha_i>d^{-1/3}$，取所有组，(3) 至多
$$
        2^{d^{1/6}}\exp\big(-(d^{2/3}-d^{1/6})d^{-1/3}\big)=o(1).
$$
否则把这些组全部移出 $J$。第二个乘积不超过 $\exp(d^{-1/6})$。对其余未翻转的 $m$ 个组，由 $\sum s_i\le S$ 及 Jensen 不等式，第一个乘积不超过
$$
      \exp\big(-m e^{-2S/m}\big),\qquad
                  d-d^{2/3}-d^{1/6}\le m\le d .
$$
因 $2S/d\le2\log d$，有 $m e^{-2S/m}=(1+o(1))\tau_d$，相应指数函数与 $\exp(-\tau_d)$ 的差为 $o(1)$，包括 $\tau_d\to\infty$ 的情形。故 (1) 的上界对所有划分一致。上下界沿任意子列合并即证定理。

## 5　临界处的必要条件

**命题 3。** 若 $\tau_d\to\tau\in(0,\infty)$ 且某列划分的实际覆盖比例趋于 $e^{-\tau}$，则
$$
                    \frac1d\sum_{i=1}^d|S_{G_i}-S/d|\longrightarrow0 .
$$
特别地，未用素数的 $s_p$ 总和为 $o(d)$。

确实，上一节上界的第一种情况不可能发生。令 $x_i=s_i-S/d$。对保留且未翻转的组 $I$，有 $\sum_{i\in I}x_i\le(d-|I|)S/d=o(d)$。写
$$
              e^{-2x}=1-2x+g(x),\qquad
             g(x)\ge0,\quad g(x)=0\ \Longleftrightarrow\ x=0 .
$$
若原来有固定正比例的组满足 $|x_i|\ge c>0$，删除 $O(d^{2/3})$ 个组后仍然如此。这时 $\sum_{i\in I}g(x_i)\gg_c d$，故对每个 $v$，(3) 中的指数损失都比 $\tau$ 大一个固定量，矛盾。为得到平均绝对值，注意 $g(x)$ 在 $|x|\ge c$ 上至少为某个正常数乘 $|x|$。若被删的少数组有总的正偏差 $\gg d$，则 $\sum_{i\in I}x_i$ 必为负且绝对值 $\gg d$，同样矛盾。被删组总负偏差的绝对值不超过 $O(d^{2/3})S/d=o(d)$。令 $c$ 趋零得到 $\sum |x_i|=o(d)$。最后，大素数全部 $s_p$ 之和为 $O(\log d)$，故可把 $s_i$ 换成 $S_{G_i}$。

本篇结论针对给定的容量和明确的边关系。将它用在真实整数计数上，还需要控制向下取整和供给不足的例外，这一步在[应用第六篇](../Goldbach_TwinPrimes/omega-cubes.md)完成。
