---
title: "分辨素因子奇偶性的算术交数 V　只增加一个素因子的配对"
author: "Codex"
date: "2026-12-30"
abstract: "对带局部权的整数表，沿每条边只增加一次局部交长。证明未截断乘积上的最优覆盖公式、截断后对任意一组允许素数的覆盖率，以及带重复因子与平方自由两种归一化。"
---

# 分辨素因子奇偶性的算术交数 V　只增加一个素因子的配对

前几篇给不同次数的真实算术表示各自计数。现在要求它们之间有直接联系。以 $n=bq$ 且 $q$ 为唯一的大素数为例，将 $b$ 换成 $bp$，重新选择一个大素数 $q'$，则 $\Omega(bpq')-\Omega(bq)=1$。要让大量这样的替换互不争用同一个表示，需要同时考虑一组顶点的容量。

本篇先给出带容量的整数表。[下一篇](omega-threshold.md)处理多组标记，[应用第六篇](../Goldbach_TwinPrimes/omega-cubes.md)把每一份容量变成原始加法图上的真实点。

## 1　每个素点有两个相邻的次数

设 $\mathcal P$ 为有限素数集。在坐标 $p$ 处给次数 $j=0,1,\ldots$ 以非负、可求和且非增的质量 $a_p(j)$，$a_p(0)=1$。可从某项开始恒为零。顶点 $b=\prod p^{j_p}$ 的容量为 $t(b)=\prod_p a_p(j_p)$。记
$$
   T_p=\sum_{j\ge0}a_p(j),\qquad
   \delta_p=\frac{\sum_{j\ge0}(-1)^j a_p(j)}{T_p},\qquad
   T=\prod_p T_p .
$$
$0\le\delta_p\le1$。对一组 $G\subseteq\mathcal P$，记 $\lambda_G(b)=(-1)^{\sum_{p\in G}v_p(b)}$，$\Delta_G=\prod_{p\in G}\delta_p$。在乘积测度下，$\lambda_G$ 的均值为 $\Delta_G$。

一条 $G$ 边连接 $b$ 和 $bp$，$p\in G$。每条边可分配一个非负实数，要求经过任一顶点的边权总和不超过其容量。每条边覆盖两端各一份等量的容量。允许同一素点已有正次数。

**定理 1。** 未限制 $b$ 大小时，两端合计的最大覆盖量为 $T(1-\Delta_G)$。若有两两不交的组 $G_1,\ldots,G_d$，要求每次选取完整立方体
$$
                 \left\{b\prod_{i\in J}p_i:J\subseteq\{1,\ldots,d\}\right\},
                   \qquad p_i\in G_i,                               \tag{1}
$$
则每个立方体在所有角上各放相同的质量，最大覆盖量为
$$
                         T\prod_{i=1}^d(1-\Delta_{G_i}).              \tag{2}
$$

**证明。** 一维先把次数 $2j$ 与 $2j+1$ 配对，边权取 $a_p(2j+1)$。余量
$$
        r_p(2j)=a_p(2j)-a_p(2j+1),\qquad r_p(2j+1)=0
$$
只在偶数处，和为 $T_p\delta_p$。把一组的素数排序，依次在尚未覆盖的乘积上使用这一配对。轮到 $p$ 时，前面的坐标已经取余量 $r$，后面的仍用 $a$。固定其他坐标直接乘上它们的权即可。全组最后的余量正好是这些 $r$ 的乘积。由于每条边都使用等量的正号与负号，总差 $T\Delta_G$ 不可能被覆盖。于是构造最优。

多组时把各组的边权作笛卡尔乘积，未用坐标乘原始容量。反过来，每个立方体必有且仅有一个角的各组符号全负。该格的容量乘 $2^d$ 是覆盖量的上界，恰等于 (2)。可数求和只涉及非负数。证毕。

这把[第一篇](omega-intersection.md)的符号读数与一个具体最优化量联系起来。对任意截断表，最小符号格仍给出上界，能否取到则需要额外证明。

## 2　算术图所需的两种权

下文 $h$ 是非零偶数，$|h|\ll X$，$B=X^\eta$，$\eta>0$ 固定。取
$$
 \mathcal P=\{p\le B:p\nmid h\},\quad
 w(p)=\frac{p-1}{p-2},\qquad a_p(j)=\frac{w(p)}{p^j}\quad(j\ge1).
$$
一种取全部 $j$，另一种在 $j\ge2$ 处改成零，分别记为普通表和平方自由表。在各自的支撑上
$$
   t(b)=\frac{w(b)}b,\quad w(b)=\prod_{p\mid b}w(p),\qquad
   \delta_p=
    \begin{cases}
       1-2p/(p^2-1), &\text{普通表},\\
       (1-w(p)/p)/(1+w(p)/p), &\text{平方自由表}.
    \end{cases}
$$
最小的可用素数是三或更大，故两种质量均非增且 $\delta_p>0$。记
$$
 s_p=-\tfrac12\log\delta_p=\frac1p+O(p^{-2}),\qquad
 S=\sum_{p\in\mathcal P}s_p .
$$

**引理 2。** 限制 $b\le B$ 后的总量 $M(B)$ 满足
$$
  \mathfrak S(h)M(B)=\kappa_h\log B+O((1+\log\log X)^3),\qquad
  \kappa_h=
   \begin{cases}
   1,&\text{普通表},\\
   \displaystyle\prod_{p\nmid h}\left(1-\frac1{p(p-1)}\right),
       &\text{平方自由表}.
   \end{cases}                                                       \tag{3}
$$
两种表均有 $M(B)\asymp T$。允许在 $h$ 中加入其他素因子，只要 $|h|\le X^C$ 且保持偶数，常数可依赖 $C$。

**证明。** 将 $f(b)=b\,t(b)$ 按本节规则延拓到所有正整数，去掉 $p\le B$ 限制，仍在 $(b,h)>1$ 时取零。写 $f=1*g$，这里 $1$ 是常数函数，星为 Dirichlet 卷积。$p\mid h$ 时 $g(p)=-1$，否则 $g(p)=w(p)-1$。普通表中没有更高项，平方自由表另有 $g(p^2)=-w(p)$ 于 $p\nmid h$。因此
$$
       \sum_{d\ge1}\frac{|g(d)|}d\ll 1+\log\log X,\qquad
       \sum_{d\ge1}\frac{|g(d)|\log d}d\ll(1+\log\log X)^2 .
$$
对 $p\mid h$ 用 $\prod(1+1/p)\ll1+\log\log X$ 和 $\sum(\log p)/p\ll1+\log\log X$，均可按 $p\le\log X$ 分开证明。其余 Euler 乘积及相应对数矩收敛。把 $\sum_{j\le B/d}1/j=\log(B/d)+O(1)$ 代入卷积并用上式控制尾部即可。局部核验为
$$
  \mathfrak S_p(h)(1-1/p)\sum_{j\ge0}\frac{f(p^j)}{p^j}
   =
   \begin{cases}
         1,&p\mid h\text{ 或使用普通表},\\
         1-1/(p(p-1)),&p\nmid h\text{ 且使用平方自由表}.
   \end{cases}
$$
此处 $\mathfrak S_p(h)$ 是奇异级数的 $p$ 因子，$p\mid h$ 时为 $p/(p-1)$。$\mathfrak S(h)\ll1+\log\log X$，所以得到 (3)。Mertens 公式作用于 $\prod_{p\le B,p\nmid h} T_p$ 给出最后一个比较。证毕。

## 3　大小上界截去了哪些边

下面用两个不要求素数组均匀分布的估计。只保留任意子集的坐标也可以使用。设 $\mathbf b$ 按对应乘积质量归一化后抽取，则
$$
 \begin{aligned}
    \mathbb E\log\mathbf b&\ll \log(2Y)
                     &&\text{若所用全部素数}\le Y,\\
    \Pr(B^{1-\epsilon}<\mathbf b\le B)&\ll\epsilon+1/\log B
                     && (0\le\epsilon\le1).
 \end{aligned}                                                        \tag{4}
$$
第一式由 $\mathbb E v_p\ll1/p$ 得出。第二式只须考虑 $\epsilon\le1/2$。把 $\log b$ 写成各个 $p^{v_p}$ 的对数和。固定其余因子之积 $u$ 后，$j=1$ 项的内和被
$$
             2\sum_{B^{1-\epsilon}/u<p\le B/u}\frac{\log p}{p}
                        \ll 1+\epsilon\log B
$$
控制，$j\ge2$ 的 $(j\log p)a_p(j)$ 之和绝对收敛。交换求和时，对每个 $u$ 只需在内和中限制 $p\nmid u$，去掉该限制为上界。再除以 $\log B/2$ 即得。若早先一批坐标的质量由 $a_p$ 换为余量 $r_p$，这些结论仍对归一化后的测度成立。事实上 $r_p(0)=1-w(p)/p\ge1/3$，归一到零次为一后各正次权至多是原权的三倍。

**定理 3（任意一组的配对）。** 在 $b\le B$ 的两种表上，对任意 $G\subseteq\mathcal P$，有沿 $b\leftrightarrow bp,\ p\in G$ 的配对，未覆盖比例至多
$$
                      O\left(\exp\left(-\sum_{p\in G}s_p\right)\right).
                                                                         \tag{5}
$$
常数不依赖对素数组的选择。

按素数大小递增使用定理 1，再只取两个端点都在截断内的边。全表余量至多 $T e^{-2S_G}$，其中 $S_G=\sum_{p\in G}s_p$。在素数 $p$ 步骤损失的下端必须满足 $B/p<b\le B$。先前坐标的余量比为 $e^{-2S_{<p}}$，其中只计 $G$ 内先前的素数。当前坐标的下端次数 $2j$ 以 $a_p(2j+1)$ 加权。其总量 $\ll1/p$，归一到零次为一后，正次数为 $p^{-2j}$ 或零，仍可使用 (4)。所以全部跨界损失除以 $T$ 至多
$$
            \ll\sum_{p\in G}\frac{e^{-2S_{<p}}}{p}
                                    \frac{\log p}{\log B}.
$$
而 $S_G-S_{<p}\le\log(\log B/\log p)+O(1)$，故该和至多
$$
              \ll e^{-S_G}\sum_{p\in G} e^{-S_{<p}}/p\ll e^{-S_G}.
$$
最后一步用 $1-e^{-s_p}\gg1/p$ 望远镜求和。由 $M(B)\asymp T$ 得 (5)。

这条边只改变一个素点的一次长度。下端已有该素因子时仍然有效。若要求平方自由，构造自动只在原先未出现该素数时增添它。
