---
title: "奇偶偏差与联合交数 III　差二上四个合数交数的渐近式"
author: "Codex"
date: "2027-01-01"
abstract: "运用 Tao–Teräväinen 的定量两点相关估计，在对数意义下几乎所有尺度，证明小余因子的四个合数配对交数具有同一主项。允许固定差二和一小段随尺度增长的偶数差。证明通过有限个素因子计数的角色展开，处理权的稀疏性及无界性。"
---

# 奇偶偏差与联合交数 III　差二上四个合数交数的渐近式

在 $m=n+h$ 上，研究[第一篇](bridge-decomposition.md)定义的 $D_R^+,D_R^-$。这里对 $h$ 不作平均，也不假设 EH。所使用的外部两点相关结果是 [Tao–Teräväinen 的预印本 v2，定理 3.1 及第 4.1 节](https://arxiv.org/pdf/2512.01739v2#page=24)。以下结论以该版本定理为依据。本文没有复证该输入。另见[第五篇的逐尺度推导](bridge-every.md)，后者依赖另一份预印本中的谱估计。

**定理 1。** 存在绝对常数 $a_*,\beta>0$，使对任意固定 $0<a<a_*$ 和固定整数 $R\ge4$，在 $\sqrt X\le x\le X$ 中除去集合 $\mathcal E_X$，
$$
   \frac1{\log X}\int_{\mathcal E_X}\frac{dx}{x}=o(1),
$$
对所有 $0<|h|\le(\log X)^\beta$ 的偶数差同时有
$$
 \begin{aligned}
    \Phi(D_R^\epsilon,D_R^{\epsilon'})&=\tfrac14 M_R^2+o(1)
          \qquad(\epsilon,\epsilon'\in\{+,-\}),\\
    \Phi(D_R,D_R)&=o(1),\qquad M_R=e^{-\gamma}\int_1^R B(s)\,ds .
 \end{aligned}                                                       \tag{1}
$$
其中 $n\in(x,2x]$，$L=\log(4x)$，$\ell=(\log X)^a$，$z=e^\ell$ 在整个尺度块上固定。$\Phi$ 的单位是 $x\mathfrak S(h)/L^2$。因此四个交数的主项与素数对预测数具有相同量级。交数按余因子及其对数权计重，不能把它们当成不重复的整数对数。

## 1　只看一段素因子

令
$$
 t_p=\log p/\ell,\quad
 b(u)=\#\{p\mid u:\ 1\le t_p<R\}.
$$
在平方自由端点上写
$$
   F_\pm(u)=\sum_{\substack{\varnothing\ne S\subseteq
                         \{p\mid u:1\le t_p<R\}\\
                             t_S=\sum_{p\in S}t_p<R}}
                     (\pm1)^{|S|}t_S .
$$
下标 $+$ 表示所有项都取正号。忽略可控的边界后，
$$
   (L/\ell) A_R(u)\ \simeq\ R_z(u)F_+(u),\qquad
   (L/\ell) D_R(u)\ \simeq\ R_z(u)\lambda(u)F_-(u).                  \tag{2}
$$
这里 $\simeq$ 只指在本篇双端平均中的替换，以下给出误差证明。等式中的符号来自 $\mu(d)=\lambda(u)\lambda(v)$，其中 $u=dv$，$v$ 是小余因子。特别地，$F_-$ 本身不用知道大于等于 $z^R$ 的素因子。

记正测度
$$
        \mathcal M(G)=\frac{\ell^2}{x\mathfrak S(h)}
                  \sum_{x<n\le2x} R_z(n)R_z(n+h)G(n,n+h).
$$
对任意固定整数 $j\ge0$，
$$
                   \mathcal M((1+b(n)+b(n+h))^j)\ll_{j,R}1.         \tag{3}
$$
展开阶乘矩，指定至多 $j$ 个不同素数分到两端。$|h|<z$，故同一素数不能在两端出现。若所选乘积为 $d_1,d_2$，用中国剩余定理得一个模 $d_1d_2$ 的类，区间长度与模数之比至少为 $x^{1-o(1)}$。对 $p<z$ 排除 $0,-h$，按是否相同排除一个或两个类。由[二维筛法基本引理](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)，可取辅助筛水平 $x^{1/4}$，得到
$$
       \mathcal M(\mathbf1_{d_1\mid n,\ d_2\mid n+h})
          =\frac{e^{-2\gamma}+o(1)}{d_1d_2}.                         \tag{4}
$$
对每组标记计数误差累积至多 $O(x^{1/4}\log x)$，因为筛模数 $l$ 的类数至多为 $2^{\omega(l)}$。局部乘积为 $\mathfrak S(h)\prod_{p<z}(1-1/p)^2(1+O(1/z))$。固定 $j$ 时所有界一致，标记组合数为 $x^{o(1)}$，全部整数计数余项合计 $O(x^{1/4+o(1)})$。再用 $\sum_{z\le p<z^R}1/p=\log R+o(1)$ 即得 (3)。

在 (2) 中，$\log(T/d)/\ell$ 与 $t_S$ 的差为 $O(1/\ell)$，截断仅在 $|t_S-R|\le\log(8)/\ell$ 时有区别。用 (3) 可略去任一端 $b>J$ 的部分，误差随固定 $J$ 增大趋零，因为所有读数在平方自由点上均受固定次数的多项式控制。有重复大素因子的整数在任意固定对数损失后仍可略去。对 $b\le J$ 用 (4) 和素数倒数和，把边界带先放宽为固定宽度 $\delta$，再以 $\prod dt_i/t_i$ 积分。总长为 $R$ 的超平面零测。令 $\delta$ 下降至零便证明了 (2) 的替换。

## 2　无符号部分

用 (4) 直接展开 $F_+(n)F_+(n+h)$。两端各选一个非空子集，分别按无序选择除以阶乘。同一素数跨端出现的对角在独立主项中损失 $O_R(\sum_{p\ge z}p^{-2})$。按子集总长积分，得到
$$
        \mathcal M(F_+(n)F_+(n+h))
            =e^{-2\gamma}\left(\int_1^R B(s)ds\right)^2+o(1)
            =M_R^2+o(1).                                             \tag{5}
$$
此处没有例外尺度。带有一个或两个 $\lambda$ 时，不能仅用同余类计数。

## 3　把局部权改写为有界乘法函数

固定精度，先以 (3) 限制 $b\le J$，将 $[1,R)$ 分成有限个小区间 $I_j$，各自计数为 $b_j(u)$，此处 $b_j(u)$ 特指素数计数。用各小区间代表点代替 $t_p$。除了子集总长靠近 $R$ 的情形，这是有限和逐项逼近，边界按第 1 节处理。得到有界的计数表，令它在总数大于 $J$ 时为零。

取整数 $H>J$，在 $(\mathbb Z/H\mathbb Z)^l$ 上展开此表，其中 $l$ 是区间数，取各剩余类的最小非负代表。读回时若因取模产生额外值，则真实总数超过 $J$，读数至多 $O_R((1+J)^R)$。用 (3) 取足够高的矩，连同另一端的权，此项随 $J\to\infty$ 为小量。因此在规定精度内，只须处理有限多个乘法函数
$$
     g(u)=R_z(u)\lambda(u)^\epsilon
              \exp\left(\frac{2\pi i}{H}\sum_j c_j b_j(u)\right),
          \qquad \epsilon\in\{0,1\}.
$$
每个函数绝对值至多为一，且在 $u$ 的互素乘积上满足乘法性。对于带符号项，两端中至少一端有 $\epsilon=1$，将它作为相关定理的第一个函数，必要时交换两个位移。

## 4　相关定理的适用范围

对 $\epsilon=1$，$g(p)=-1$ 于 $p\ge z^R$。按上述文稿的记号，有某绝对 $\delta_0>0$ 使
$$
 \inf_{\substack{|t|\le X^2\\\chi\bmod q,\ q\le(\log X)^{1/125}}}
     \sum_{p\le X^2}\frac{1-\Re(g(p)\overline{\chi(p)}p^{-it})}{p}
                      \ge\delta_0\log\log X .                       \tag{6}
$$
说明常数为何与网格无关。可取 $a<1/8$，则大 $X$ 时 $z^R<\exp((\log X)^{1/4})$。用[原文第 4.1 节式 (4.9) 的证明](https://arxiv.org/pdf/2512.01739v2#page=36)。对非主特征或 $|t|\ge 2\log\log X$ 的主特征，只保留 $\exp((\log X)^{3/4})$ 至 $X$ 的素数，扭曲倒数和为 $O(1)$。对主特征、$(\log X)^{-1/2}\le|t|<2\log\log X$，改用 $\exp((\log X)^{1/2})$ 至 $X^2$。更小 $t$ 时，取 $\exp((\log X)^{1/4})$ 至 $\exp((\log X)^{1/3})$，此时 $p^{it}=1+o(1)$。三段均只用 $g(p)=-1$ 的范围，各给出正比例的 $\log\log X$。其余素数的贡献非负。

取 $0<b_0<\min(\delta_0,1)$，以 $L_0=(\log X)^{b_0}$ 用 [Tao–Teräväinen 定理 3.1(ii)](https://arxiv.org/pdf/2512.01739v2#page=24)，其中等差数列的模数取一。存在绝对 $c>0$，除对数测度比例 $O(L_0^{-c})$ 的尺度外，有
$$
          \frac1x\sum_{x<n\le2x}g_1(n)g_2(n+h)
                      \ll L_0^{-c}
$$
在所有 $0<|h|\le L_0^c$ 上同时成立。选择 $\beta<b_0c$ 和 $a_*<\min(1/8,b_0c/2)$。这样即使再乘归一化所需的 $\ell^2/\mathfrak S(h)$ 也仍为 $o(1)$。这里需要的是相对稀疏配对主项的节约，只有定性的相关趋零不能支付这项损失。

每个固定逼近只须除去有限个例外集。先固定精度再令 $X$ 增大，最后按精度 $1,1/2,1/3,\ldots$ 选取递增起点，在相邻起点之间用对应的有限逼近，即可使归一化误差与例外比例同时趋零。结合 (2)、(5) 及 $D_R^\pm=(A_R\pm D_R)/2$ 得到 (1)。

## 5　可用与不可用的结论

以 $h=2$ 为例。四种仅含合数的带权配对都有严格正的主项。在每种配对中，可以再把 $b(n),b(n+2)$ 同时限制在一固定大常数以下，主项至少保留一半，见 (3)。每个被保留的点的权积至多为 $O_R((\ell/L)^2)$，常数也依赖这个固定限制。因此每种符号组合都至少有 $\gg_R x/\ell^2$ 个不同整数点。若改为直接按两端 $\lambda$ 的符号分类，应用同一证明于 $R_z(u)(1\pm\lambda(u))/2$，四种类别各为
$$
                   (e^{-2\gamma}/4+o(1))\,x\mathfrak S(h)/\ell^2.
$$
其中含素数端点的至多 $O(x/L)=o(x/\ell^2)$，可以删去。

以上筛限远小于 $T^{1/10}$，没有无条件分离出恰有三、四个素因子的固定格。将其用于该格需要[应用中的额外分布条件](../Goldbach_TwinPrimes/bridge-twins.md)。当 $m=N-n$ 时，这个平移定理不能直接套用，参见[反射篇](../Goldbach_TwinPrimes/bridge-goldbach.md)。
