---
title: "素数图的条件配对 XXXIII　短区间替换中保留一整组平行条件"
author: "Codex"
date: "2026-12-30"
abstract: "证明一个带分组筛权的相对广义 von Neumann 估计。一个方向上允许同时附着多个相关的素数或粗筛条件。先把这些平行条件合成一个局部禁集，再对不同方向作 Cauchy 迭代。用分块初等筛控制任意移动截距下的权重误差。"
---

# 素数图的条件配对 XXXIII　短区间替换中保留一整组平行条件

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

对 $n,n+2$ 是否都为素数，不能从单个素数的均匀性直接作答。但是如果还要测量 $n+cP$ 上的素数，可以把前两个条件留在同一个方向上。问题在于保留后的权比单个素数更稀疏。把它简单地用最大值上估，几乎所有短区间上的定性一致性就失去了用处。

下面证明[下一篇](trace-sparse-labels.md)所需的相对估计。基本思路可参阅 [Green、Tao，附录 C、D](https://arxiv.org/pdf/math/0606088#page=60)。这里使用[第十三篇的分块筛](trace-cover.md)，直接处理随长尺度改变的截距。

## 1　按方向合并的筛权

取 $w$ 大，$W=\prod_{p\le w}p$。令 $N$ 为趋于无穷的素数，$G=\mathbb Z/N\mathbb Z$，取中心整数代表 $\widetilde x$。固定一个正整数 $U$，令 $Z=N^{1/(40U+60)}$。对于每个 $w<p\le Z$，任给至多 $r$ 个禁类 $\Omega_p\subset\mathbb F_p$，定义
$$
            \nu(x)=\prod_{w<p\le Z}
              \frac{\mathbf1_{\widetilde x\bmod p\notin\Omega_p}}
                                     {1-|\Omega_p|/p}.              \tag{1}
$$
$r$ 固定，$w>2r$。例如把若干个 $\pm W\widetilde x+a_j$ 同时筛到 $Z$，所有根合成一个禁集。无论有多少根在某个素数处重合，分母均用真实的不同根数。空禁集给常函数一。

对固定维数和固定个数的整系数仿射式 $L_i$，要求线性部分固定、非零且两两不成比例。常数项可任意变化。给每个式子各取一个 (1) 型权，允许使用不同的禁集。则
$$
       \mathbb E_{\mathbf x\in G^d}\prod_i\nu_i(L_i(\mathbf x))
                 =1+O(\Delta),\qquad
       \Delta=w^{-1}+\exp(-cU\log U)+o_{w,U}(1) .                  \tag{2}
$$
这里 $U$ 充分大，$\lim_{N\to\infty}o_{w,U}(1)=0$，$c>0$ 与固定复杂度有关。常数对禁集一致。下文只需对有限多种固定线性部分应用此式。

**证明。** 先将群的代表盒按各式绕回的整数倍划为有界个凸多面体，在每块上都只需算普通整数仿射式。常数项先取中心代表，故块数与面数有界。在每个 $p>w$ 上，每个式子禁集的比例为 $|\Omega_{i,p}|/p$。两式的线性部分有一个非零的固定二阶子式，取 $w$ 足够大后它在模 $p$ 下可逆。由两两独立和并集的二阶上下界，联合通过率是
$$
                   \prod_i(1-|\Omega_{i,p}|/p)(1+O(p^{-2})).
$$
在各素数上相乘，归一化后为 $1+O(1/w)$。

要把独立剩余类的计算带回多面体，对每个素数用“至少一次违规”的单个指标。其均匀概率 $O(1/p)$。按[第十三篇式 (2)–(4)](trace-cover.md)用该指标做相同的分块容斥，多面体的维数不影响独立模型中每块的阶乘尾。相对误差为 $O(\exp(-cU\log U))$，因为每块的尾至多为 $C^{2(U+j)+1}/(2(U+j)+1)!$，而每块通过率有一致的正下界。

展开中每个平方自由模数 $b\le Z^{4U+6}=N^{1/10}$ 仅需一个模 $b$ 的集合，系数绝对值至多一。按边长 $b$ 的整盒分块，边界损失 $O_d(b N^{d-1})$，由面数有界即得。对全部模数相加归一化后为 $O(N^{-4/5})$。分母至多再损失对数的固定幂。相加各多面体得到 (2)。证毕。

## 2　相对估计

固定 $m\ge2$。在 $G^2$ 上取 $m+1$ 个不同方向的仿射式 $L_0,\ldots,L_m$，条件同上。允许复函数满足
$$
                      |f_i|\le D(1+\nu_i),\qquad D\ge1 .
$$
以 $U^m(G)$ 记使用平均的 Gowers 范数。则有
$$
 \left|\mathbb E_{\mathbf x}\prod_{i=0}^m f_i(L_i(\mathbf x))\right|
 \ll_m D^{m+1}
       \left(\|f_0/D\|_{U^m(G)}^{2^m}+O_m(\sqrt{\Delta})\right)^{1/2^m}.
                                                                    \tag{3}
$$
式中的 $O_m$ 可取非负常数倍，亦允许依赖固定线性部分和 $r$。只要 $D$ 至多是 $U$ 的固定次幂，按 $N\to\infty$、$w\to\infty$、$U\to\infty$ 的次序，$\Delta$ 引起的损失就可以任意小。

**证明。** 除去常数倍 $2D$，可假设 $|f_i|\le\mu_i=(1+\nu_i)/2$，(2) 对 $\mu_i$ 仍成立。以 $\dot L_i$ 记线性部分，取固定非零整向量 $v_i\in\ker\dot L_i,\ 1\le i\le m$。若 $j\ne i$，则 $\dot L_j(v_i)\ne0$。

依次沿 $v_i$ 方向作 Cauchy。具体地，在第 $i$ 步先用 $\mathbf x\mapsto\mathbf x+t v_i$ 平移并平均，全部第 $i$ 种因素都不变。用其绝对值的上界乘积作 Cauchy 的权。一份权独立取平均，由 (2) 为 $1+O(\Delta)$。另一份权留在式中，同时把仍依赖于 $t$ 的因子复制为两份，用平移差 $h_i$ 作为新变量。前面已留下的权也参与复制。因而 $2^m$ 次幂后，只差有界的外因子，所得上界为如下平均的绝对值
$$
 \begin{aligned}
   &\mathbb E_{\mathbf x,\mathbf h}\ 
        \mathcal F(L_0(\mathbf x),\mathbf h)\,\mathcal W(\mathbf x,\mathbf h),\\
   \mathcal F(t,\mathbf h)&=
         \prod_{\omega\in\{0,1\}^m}\mathcal C^{|\omega|}
           f_0\left(t+\sum_j\omega_j h_j\dot L_0(v_j)\right),\\
   \mathcal W(\mathbf x,\mathbf h)&=
         \prod_{i=1}^m\prod_{\omega\in\{0,1\}^{[m]\setminus\{i\}}}
            \mu_i\left(L_i(\mathbf x)+\sum_{j\ne i}
                                      \omega_jh_j\dot L_i(v_j)\right).
 \end{aligned}                                                       \tag{4}
$$
$\mathcal C$ 表示复共轭。在第 $i$ 步即使已有若干个该种因素，使用 (2) 也是合法的，因为同种因素在先前的增量变量上系数不同，且在 $\mathbf x$ 上有相同的非零线性部分。不同种因素在 $\mathbf x$ 上已经不平行。

给定 $t=L_0(\mathbf x),\mathbf h$，把 $\mathcal W$ 对 $\mathbf x$ 作条件平均得 $\overline{\mathcal W}$。令 $\mathcal V$ 为 $\mathcal F$ 中每个 $f_0$ 都换为 $\mu_0$ 得到的非负乘积。则
$$
       \mathbb E\mathcal V=1+O(\Delta),\qquad
       \mathbb E\mathcal V|\overline{\mathcal W}-1|^2=O(\Delta).      \tag{5}
$$
展开平方时，两份 $\mathbf x$ 可取为 $\mathbf x,\mathbf x+t'v_0$，其中 $v_0$ 是 $\ker\dot L_0$ 中的一个固定非零整向量，$t'$ 独立均匀。第二份 $\mathcal W$ 中每个线性式都带有非零的 $t'$ 系数。故无论取零、一或两份，所有线性部分都两两不平行，(2) 分别给 $1+O(\Delta)$。相减得 (5)。

因为 $|\mathcal F|\le\mathcal V$，Cauchy 和 (5) 允许在 (4) 中把 $\overline{\mathcal W}$ 换成一，损失 $O(\sqrt\Delta)$。余下的平均就是 $\|f_0\|_{U^m(G)}^{2^m}$，因为所有 $\dot L_0(v_j)$ 非零。补回常数即得 (3)。

## 3　为什么这一步保留了原问题

若指定某些 $n$ 已满足一整组难以平均的素数条件，它们只出现在一个方向上，可以使用 (1) 的联合禁集作上界。在 (3) 中只对另一个单独的素数条件使用一致性。这样不需要也不会推出第一组条件本身的密度。反过来，若想把同方向上的两个素数之一换掉，所需的向量 $v_i$ 会同时使另一个方向的增量为零，(5) 的论证便不再成立。
