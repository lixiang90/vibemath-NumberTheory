---
title: "素数图的条件配对 IX　多组算术条件的共同短位移"
author: "Codex"
date: "2026-12-30"
abstract: "对移动截距和任意可逆列上的粗筛集合，证明任意固定正相对密度的子集都在许多短素数步长上与自身有大交。允许固定多组这样的集合共用标号，并给出不必排除重合位移的窗口必要条件。"
---

# 素数图的条件配对 IX　多组算术条件的共同短位移

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

本篇将[第八篇](trace-systems.md)用在完整的表示上。平移之前和之后都保留原集合的所有限制。若表示的某个位置是反射 $X-n$，指标增加时它会同步减少。

## 1　回到同一个集合

固定 $r,k\ge1,\ \alpha>0,\ \epsilon>0,\ 0<\eta,\kappa<1,\ c\ge1$。有 $r$ 组第八篇 (1) 的数据，均以 $X$ 为尺度，分别记作
$$
           q_i,\ a_i,\ \mathcal H_i,\ N_i=X/q_i,\ B_i,\ \mathcal A_i
                             \qquad(1\le i\le r).
$$
每组至多 $k$ 个不同截距。记 $\mathcal E_i=\{t:q_i t\in\mathcal H_i-\mathcal H_i\}$。对子集 $S_i\subset\mathcal A_i$，其中的元素是列上的**指标**，要求
$$
              |S_i|\ge\alpha N_i/B_i .
$$
给定整数 $H$ 和同一符号 $\vartheta=\pm1$，使
$$
       \max_i B_i\log^{1+\epsilon}(2H)\le H\le\min_i N_i .           \tag{1}
$$

**定理 1。** 存在只依赖固定参数的 $c_*>0$，使至少 $c_* H/\log H$ 个素数 $c_* H\le P\le H$ 同时满足
$$
 \boxed{\displaystyle
    P-\vartheta\notin\bigcup_i\mathcal E_i,\qquad
    \#\{n\in S_i:n+P-\vartheta\in S_i\}
                 \ge c_*\frac{N_i}{B_i^2}\qquad(1\le i\le r).}       \tag{2}
$$
还可以指定 $P\equiv\vartheta\bmod d_0$，其中 $d_0$ 为固定正整数，常数允许依赖 $d_0$。

例如 $q_i=1$，$\mathcal H_i=\{0,2\}$，$B_i\asymp(\log X)^2$。对于使 $n,n+2$ 同时没有小素因子的集合，可以再要求 $n$ 是素数、$n+2$ 至多有两个素因子。对于另一组 $\mathcal H_j=\{0,-X\}$ 可以同时要求 $n$ 是素数且 $X-n$ 至多有两个素因子。这些附加条件只须各自有足够多的顶点。[配对 IV](../Goldbach_TwinPrimes/trace-chen.md)将给出这样的实际应用。

## 2　怎样开始第一次迭代

令 $W$ 为固定正整数，含有每个 $p\le y$ 且为 $d_0$ 的倍数。设 $h=\lfloor(H-2)/W\rfloor,\ M=8h$，用模 $M$ 的中心代表元及归一化 Fourier 系数。引入
$$
    K_0(t)=\beta_h(t)\frac{\varphi(W)}W
                     \lambda(W|t|+\vartheta)\quad(t\ne0),
                    \qquad K_0(0)=0 .
$$
三角因子 $\beta_h(t)=(1-|t|/h)_+$ 使常数模型有非负 Fourier 系数。我们需要的初始界是
$$
        \widehat K_0(0)=1/8+o_W(1),\qquad
        \min_j\widehat K_0(j)\ge -\frac1{y-1}-o_W(1).                \tag{3}
$$

**证明。** 第一条由固定模数的素数定理。对第二条，先在正的 $1\le t<h$ 上估计频率 $\alpha$。由[第四篇第 2 节](trace-transfer.md)使用的 Vaughan 估计与 Siegel–Walfisz 定理，离开足够大的固定对数幂所定义的有理弧，归一化指数和为 $o_W(1)$。详细地，换元 $n=Wt+\vartheta$ 并展开模 $W$ 条件，只要有一个变换后的频率 $(\alpha+j)/W$ 处在分母 $\le R=(\log h)^{C_2}$、半宽 $2R/(Wh)$ 的主弧，$\alpha$ 就处在分母 $\le R$、半宽 $2R/h$ 的主弧。其余情况分别用次弧估计，三角权由分部求和加入。

在 $\alpha=l/d+\beta,\ (l,d)=1$ 的弧上，正半轴的主项是
$$
  \left(\frac{\varphi(W)}{\varphi(Wd)}
       \sum_{\substack{s\bmod d\\(Ws+\vartheta,d)=1}}e(ls/d)\right)
                   \sum_{1\le t<h}\beta_h(t)e(\beta t)
$$
加 $o_W(h)$。若有 $p\mid(W,d)$，则在该素数幂上对所有类求原始加法特征的和，系数为零。若 $(W,d)=1$，换元后括号的模为 $|\mu(d)|/\varphi(d)$。故 $d>1$ 时该模至多 $1/(y-1)$。$d=1$ 时合并正负两半，补回零处的一，得到非负的 Fejér 核。除以 $8h$ 后所补项趋零。这证明 (3)。

## 3　分列时没有丢失相对密度

每个原类 $a_i\bmod q_i$ 分成模 $q_iW$ 的类。只留所有平移都避开 $p\mid W$ 的子列。保留数恰为
$$
     R_i=W\prod_{\substack{p\mid W\\p\nmid q_i}}(1-\nu_{i,p}/p).
$$
合格顶点全部在这些子列中。新列的参数是
$$
   N'_i=N_i/W,\qquad B'_i=B_i R_i/W,\qquad R_i N'_i/B'_i=N_i/B_i .
$$
即使 $W$ 含素数幂或与 $q_i$ 有公因子，这些等式仍成立。对固定 $W$，最终满足第八篇的窗口要求，参数可用 $\eta/2,\epsilon/2$。在子列中取 $f=B'_i$ 乘所选顶点的指示函数。各子列平均密度的均值为 $B_i |S_i|/N_i\ge\alpha$。

取各子列上 $R_f^\circ$ 的算术平均 $R_i^\circ(t)$。对 $1\le i\le r$ 依次作
$$
                 K_i=K_{i-1}\beta_h R_i^\circ .
$$
第八篇定理 2 的常数在 $W$ 固定后不随它增大。确实，附加因子只有固定个数，截距 $q_iWt+h_d-h_e$ 在 $|t|\le h$ 时为 $O_c(X)$，$(\log X)/h\to0$，可用该篇 (6) 的固定常数 $C=2$。由 (3) 及该篇 (7)，先让容许的初始负部充分小，再选定 $y,W$，最后增大 $X$，得到
$$
                         \widehat K_r(0)\gg1 .                      \tag{4}
$$
这是固定次的递推。具体地，与[多列素数的证明](../Goldbach_TwinPrimes/trace-shared.md)一样，从 $\delta_0$ 出发令 $\delta_{i+1}=2(C_i+1)\sqrt{\delta_i}$。$\delta_0$ 趋零时，每一步的误差都趋零，每一步零频下界的乘数至少为固定正数。无需对随 $X$ 增大的列数作推断。

## 4　由零频得到同一个 $P$

用 $\mu(t)=h^{-1}\varphi(W)\lambda(Wt+\vartheta)/W,\ 1\le t<h$。由 (4) 有 $\sum_t\mu(t)\prod_i R_i^\circ(t)\gg1$。由第八篇 (4) 及[第六篇引理 1](trace-weights.md)，任意固定次幂的乘积对这个测度都有有界矩。故可先删去 $t<\zeta h$，再分别删去 $R_i^\circ(t)<\zeta$ 的部分，取 $\zeta>0$ 充分小。余下第一矩仍有正下界。用二次矩得余下标号的 $\mu$ 质量也有正下界，因而有 $\gg_W H/\log H$ 个不同的 $P=Wt+\vartheta$。

每个入选 $t$ 对每个 $i$ 至少给出
$$
     \zeta\,R_iN'_i/(B'_i)^2
           =\zeta\,(W/R_i)N_i/B_i^2\ge\zeta N_i/B_i^2
$$
个有序对。原指标之差为 $Wt=P-\vartheta$，而 $t$ 避开了子列的重合位移，故 (2) 成立。证毕。

## 5　必要的窗口与随机表长度

单独考虑一个有 $|S|\ge\alpha N/B$ 个顶点的集合。由第八篇引理 1，$|S|\ll N/B$。对不在 $\mathcal E$ 中的 $t=P-\vartheta$，用该引理及[第六篇 (2)](trace-weights.md)，便有
$$
  \sum_{\substack{P\le H\\P-\vartheta\notin\mathcal E}}
       \#\{n:n,n+P-\vartheta\in S\}
              \ll \frac{N}{B^2}\frac{H}{\log(2H)}
                       \qquad (H\gg\log X,\ H\le N/2).             \tag{5}
$$
确实取变量 $P$、受检素数式 $P$，局部因子为 $g_q(q(P-\vartheta)+h_d-h_e)$。$P\le\sqrt H$ 的部分也可直接用 $g_q\ll\log(2H)$ 上估。第八篇引理 1 的证明只需要 $|t|\le N$，不需要 (3) 的下界。这里的常数可依赖 $H/\log X$ 的固定正下界。若 $N/2<H\le N$，仍可用同样的估计，$t>N$ 时实际配对数为零。

若 $H\le C_3 B\log(2H)$，则 $H\ll_{C_3}B\log(2B)$。可以将上限先放大到 $H_*=\lceil C_4 B\log(2B)\rceil$，取 $C_4$ 足够大，由 (2) 前所用的第八篇规模界知 $H_*\gg\log X$ 且 $H_*=o(N)$。将 (5) 用于 $H_*$，总边数为 $O(N/B)$。即使把 $\mathcal E$ 中的标号全部补回，每个标号也至多加 $|S|$ 条边，仍为 $O(N/B)$。按[配对 III 第 5 节](../Goldbach_TwinPrimes/trace-shared.md)的随机排列论证，存在 $\gg N/B$ 个互不相邻的顶点。

因此只要有正密度的母集合，若要求**任意**固定正密度的子集都产生配对，就至少需要 $H/(B\log(2H))\to\infty$。此处隐含的反例子集的密度可以随 $C_3$ 减小。这个结论不排除母集合本身早已有配对。

最后，在 (1) 的窗口中，对单个预先选定的 $S$，只考虑非重合位移。若从所有 $P\le H$ 中无放回均匀抽 $l$ 个标号，则以趋一概率匹配 $|S|-o(|S|)$ 个顶点的充要条件是 $l/B\to\infty$。充分性直接用定理 1 和[配对 I 第 5 节](../Goldbach_TwinPrimes/trace-shifts.md)的逐次选择法。必要性用 (5) 代替该篇的总边数上界。每个允许标号能触及的顶点数至多
$$
                 O\left(\frac{N}{B^2}
                           (\log\log(3X))^{O_k(1)}\right)=o(|S|),
$$
因为第八篇 (4) 中每个非零参数的大小均为 $O_c(X)$。于是该篇对未命中点数的方差估计不变。若允许重合位移，当 $l\le C B$ 时抽到这至多 $k^2$ 个例外标号的概率为 $O_k(l/\pi(H))=o(1)$，故门槛仍不变。
