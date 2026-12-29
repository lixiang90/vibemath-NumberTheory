---
title: "从素数分布到因子分拆 VIII　共端点的两条三项数列和最坏剩余类"
author: "Codex"
date: "2026-12-29"
abstract: "把每个模数所选的剩余类截成短段。在稠密段内找两条共端点的三项等差数列，用五个投影控制公差，得到带显式参数的有限不等式。只用三项数列的密度定理，就把稀疏例外界中的指数从 5/11 改成 3/7。另给出与算术 Kakeya 问题的联系。"
---

# 从素数分布到因子分拆 VIII　共端点的两条三项数列和最坏剩余类

[第七篇](sparse-incidence.md)把模数看成许多等差数列公差的因子。现在把区间截短，直接让模数本身成为投影的输出。困难是四项以上的固定图形需要更强的密度估计。下面让图形随数据变化，只要求**两条三项数列共用一个端点**。

## 1　有限不等式

令 $X,Q$ 为正整数，$\mathcal A\subset[1,X]\cap\mathbb Z$，$M=|\mathcal A|$。记
$$
   I_Q=\sum_{Q/2<q\le Q}\max_{a\bmod q}
             \#\{n\in\mathcal A:n\equiv a\bmod q\}.
$$
记 $r_k(N)$ 为 $[1,N]$ 中不含非平凡 $k$ 项等差数列的整数集的最大大小。记 $b(N)$ 为其中不含两条不同非平凡三项等差数列共用端点的最大大小。这里端点指最小项或最大项。若无共端点，所有三项数列的端点两两不交，每条删去一个端点还剩至少一半元素，并且没有三项数列。因此
$$
                           b(N)\le2r_3(N).
 \tag{1}
$$

**定理 1。** 任意整数 $P\ge2$ 都有
$$
 \boxed{
 I_Q\le
 \left\lceil\frac X{PQ}\right\rceil\left\lceil\frac Q2\right\rceil b(2P)
        +2P(4P^2)^{4/7} Q^{3/7} M.}
 \tag{2}
$$
第一项只用一维三项数列信息。第二项与 $\mathcal A$ 的大小成正比。常数和整数取整全部保留。

## 2　五个投影

用 [Katz 与 Tao 的垂直线段法](https://arxiv.org/pdf/math/0102135#page=4)。以下给出特别适合共端点图形的形式。令 $u,v$ 为非零有理数，$u\ne v,\ u+v\ne0$。设有限非空 $G\subset\mathbb Q^2$，写 $\pi_r(x,y)=x+ry$。若
$$
 |\pi_r(G)|\le N,\qquad r\in\{0,u,2u,u+v,2v\},
$$
则
$$
                         |\{y:(x,y)\in G\}|\le N^{7/4}.
 \tag{3}
$$
允许某些输入投影重合。

每个 $y$ 留一个 $(x,y)$。仍记为 $G$。取
$$
          V=\{(x,y,y'):(x,y),(x,y')\in G\}.
$$
由 Cauchy 有 $|G|^2\le N|V|$。在 $V$ 上取均匀分布，考察两对读数
$$
      D_1=(x+2uy,x+2vy'),\qquad
      D_2=(x+(u+v)y,x+(u+v)y').
$$
它们各自都决定 $\nu=x+uy+vy'$。第一对取平均，第二对分别乘 $u/(u+v),v/(u+v)$ 后相加。两对合起来唯一决定 $(x,y,y')$，因为 $2u\ne u+v$。给定 $\nu$ 和 $x+uy$，先得到 $y'$，再由去重得到 $x$，最后得到 $y$。故每个 $\nu$ 的纤维至多 $N$ 个点。

以 $\mathrm H$ 表示离散熵。上述两个性质分别给出
$$
 \begin{aligned}
      \log|V|&=\mathrm H(D_1,D_2)
             \le\mathrm H(D_1)+\mathrm H(D_2)-\mathrm H(\nu)
             \le4\log N-\mathrm H(\nu),\\
      \mathrm H(\nu)&\ge\log|V|-\log N.
 \end{aligned}
$$
第一行是先给定公共读数再用熵的次可加性。合并得 $|V|\le N^{5/2}$，这就证明 (3)。

## 3　从稠密短段得到五个投影

给每个模数选好一个类。把 $[1,X]$ 切成长度 $PQ$ 的整数块，末块可较短。每块 $B$ 内，每个所选类至多有 $2P$ 个位置，因为相邻位置相距 $q>Q/2$。在这个类内按次序从一编号。若命中 $\mathcal A$ 的编号多于 $b(2P)$ 个，就有两条数列
$$
         a,\ (a+t)/2,\ t,\qquad
         t,\ (t+d)/2,\ d
$$
全部命中。$a,t,d$ 互异，允许按递减方向书写。必要时交换 $a,d$，使 $t+d\ne2a$，因为同时有 $t+a=2d$ 将迫使 $a=d$。令
$$
                   u=(t-a)/2,\qquad v=(d-a)/2.
$$
两者都是整数，满足第 2 节的条件，$|u|,|v|<P$。以编号 $a$ 对应的原整数为 $x$，就有
$$
             x,\quad x+uq,\quad x+2uq,\quad
                         x+(u+v)q,\quad x+2vq\in\mathcal A\cap B.
$$

每个这样的模数只选一次。固定 $B,u,v$，把 $(x,q)$ 收集成图，应用 (3)。记 $M_B=|\mathcal A\cap B|$，则该块超过门槛的模数总数至多
$$
      \min(Q,4P^2 M_B^{7/4})
            \le Q^{3/7}(4P^2)^{4/7}M_B .
$$
乘以每模最大贡献 $2P$，对块求和，再加没有超过门槛的贡献，即得 (2)。

## 4　对 EH 误差范数的后果

固定 $0<\alpha<1$，写 $L=\log X,\ \ell=\log L$。若 $Q\le X\exp(-L^\alpha)$，在 (2) 中取 $P=\lceil\exp(\ell^D)\rceil$。由 [Kelley–Meka 的三项数列界](https://arxiv.org/abs/2302.05537)，固定 $D$ 充分大时，对任意固定 $A>0$ 有
$$
          I_Q\ll_A XL^{-A}+Q^{3/7}\exp(O(\ell^D))M .
 \tag{4}
$$
因为 $b(2P)/P\ll\exp(-c(\log P)^{c_1})$，可选 $Dc_1>1$，并且 $PQ\le X$。这里没有用四项或更长的数列定理。

结合第七篇中两两同余式的界，取
$$
      g_*(\theta)=\min\{(2\theta-1)_+,3\theta/7\},\qquad 0<\theta\le1 .
$$
若 $Q_*\le\min(X^\theta,X\exp(-L^\alpha))$ 且 $M\le X^{1-g_*(\theta)-\eta}$，其中 $\eta>0$ 固定，则
$$
        \sum_{q\le Q_*}\max_{a\bmod q}
              \#\{n\in\mathcal A:n\equiv a\bmod q\}\ll_{A,\eta,\alpha} XL^{-A}.
 \tag{5}
$$
事实上每块可取 (4) 和 $I_Q\ll(M(Q^2+XL^3))^{1/2}$ 中较好的界，逐次以 $\lfloor Q/2\rfloor$ 作为下一块上端。证明也给出更局部的信息。若 $I_Q\ge XL^{-A}$，则至少 $\gg X/(PQL^A)$ 块各有
$M_B\gg Q^{4/7}P^{-8/7}L^{-4A/7}$。理由是每块总贡献至多 $2PQ$，轻的类已由 (2) 第一项控制，余下至少这么多块有 $\gg Q L^{-A}$ 个超过门槛的模数。

用于[第一篇的近邻检验](anchor-pairs.md)，以 $H_0=\lfloor X^\delta\rfloor$ 为寻找下一个素数的范围。由第七篇第 4 节的两种素数间隙界，第一篇式 (5) 现在只需
$$
             \delta>\min\{g_*(\theta),(0.23+g_*(\theta))/2\}.
 \tag{6}
$$
例如 $\theta=0.75$ 可取 $\delta=0.276$。到 $\theta=1$ 且保留上述距离限制，可取 $\delta=0.330$，即仅用 $|2t|\le X^{-0.670+o(1)}$ 的中点频率。这里依然需要第一篇的零点高度和相位精度。**(5) 只转移稀少例外造成的误差，没有证明 EH 本身。**

## 5　更长的数列可能再节省多少

以下是单列的条件加强。设某个固定 $k$ 和 $s\ge1$ 具有如下性质。对任意有限整数集 $A_0$，其中 $k$ 项等差数列的不同正公差个数至多 $C_s |A_0|^s$。那么第 3 节同样的分块给出
$$
 I_Q\le\left\lceil X/(PQ)\right\rceil\left\lceil Q/2\right\rceil r_k(2P)
          +2P(2PC_s)^{1/s} Q^{1-1/s} M .
 \tag{7}
$$
因为若超过门槛，就有公差 $jq,\ 1\le j\le 2P$。给定这个公差至多有 $2P$ 个 $q$，再用 $\min(Q,2PC_sM_B^s)$ 插值即可。

[Katz–Tao 的投影定理](https://arxiv.org/pdf/math/0102135#page=7)以及 [Tao 对有理斜率指数的说明](https://arxiv.org/pdf/2511.15135#page=3)允许取 $s=1.676$ 和某个固定的 $k$。说明一下这里的换元。输出斜率以有理射影变换移到无穷远，此时输出为 $y$，输入为一组有限有理斜率 $r$ 的 $x+ry$。再对这些斜率作仿射变换，清分母并平移，全部落在 $\{0,\ldots,k-1\}$。对图形 $(x,y)$ 取 $x$ 为首项、$y$ 为公差，所有输入都在 $A_0$ 中。用投影指数的已知上界 $1.67513\ldots<1.676$ 即得。这里不需要知道最短可行的 $k$。

若另接受 OpenAI 预印本 [Quasipolynomial Bounds for Arithmetic Progressions](https://github.com/openai/math/tree/main/preprints/Quasipolynomial-Bounds-for-Arithmetic-Progressions-September-23-2026) 对每个固定 $k$ 的估计
$r_k(N)\ll_k N\exp(-c_k(\log N)^{\varepsilon_k})$，(4) 中的 $3/7$ 可按 (7) 换成 $1-1/1.676$。在 $\theta=1$ 时 (6) 允许 $\delta=0.317$。这里只把所引长数列界作为输入，未独立核证该预印本。

若再假定[算术 Kakeya 猜想](https://link.springer.com/article/10.1007/s10998-018-0270-z)，$s$ 可以任意接近一，于是任何固定 $\delta>0$ 都足够。这个推论涉及两个额外输入，不能用来声称已给出任意短的伴随素数区间。有限投影、端点选择及分块计数的复算见[第九篇](incidence-tests.md)。
