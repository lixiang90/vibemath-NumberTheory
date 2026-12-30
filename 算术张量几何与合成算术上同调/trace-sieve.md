---
title: "素数图的条件配对 III　短块闭路上的两次筛选"
author: "Codex"
date: "2026-12-30"
abstract: "先沿长变量筛去端点的小素因子，再沿短变量估计互异边上的辅助素数。给出带全部误差项的偶次迹上界，允许模数接近任意固定小于一的幂，列和截距任意选取。"
---

# 素数图的条件配对 III　短块闭路上的两次筛选

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

本篇证明[第二篇](trace-cycles.md)所需的算术估计。筛选分两次进行。第一次的变量长约 $X/q$，每个端点看成这个变量的一次式。第二次的变量长约 $H$，每条边要求一个小得多的素数。两个长度可以相差接近一个幂次。

## 1　参数和结论

固定 $0<\eta<1$，$c\ge1$。取充分大的 $X$ 及整数 $q,H$。约定
$$
 \begin{gathered}
  1\le q\le X^{1-\eta},\quad N=X/q,\quad L=\log X,\quad
  \delta_q=q/\varphi(q),\quad B=L/\delta_q,\\
  D=\log(2H),\quad d=\log(2D),\qquad BD\le H\le N .
 \end{gathered}                                                      \tag{1}
$$
由 $\delta_q\ll\log(2L)$ 得 $D\gg\log(2L)$ 及 $H\gg L$。取 $m=2s\ge4$ 固定，$J\ge 4m$ 固定，
$$
  w=D^J,\qquad u=d^2,\qquad z=N^{1/(4u)},\qquad
  V=\prod_{\substack{p\le z\\p\nmid q}}(1-1/p),\qquad
  \omega(n)=V^{-1}\!\!\prod_{\substack{p\le z\\p\nmid q}}\mathbf1_{p\nmid n}.
 \tag{2}
$$
最终 $w<z$，且 $V^{-1}\asymp_{\eta}B/u$。事实上 $p>z$ 而 $p\mid q$ 的倒数和至多 $L/(z\log z)$，再用 Mertens 乘积估计。这个权允许负整数，零处按整除性定义。

沿用第二篇的 $U_i,V_j,h$，要求 $|u_0|,|v_0|\le cX,\ (u_0v_0,q)=1$。$x$ 在任一长度 $\asymp N$ 的整数区间上均匀取值，两个可比常数固定。指标范围如第二篇。取
$$
   a_i(x)=\omega(U_i),\qquad b_j(x)=\omega(V_j),\qquad
   K(i,j)=k(j-\sigma i).
$$
设 $k$ 支撑在 $[-2cH,2cH]$，当 $h+qt=0$ 时 $k(t)=0$。记 $\lambda(n)=(\log n)\mathbf1_{n\in\mathbb P}$，非正整数处取零。假定对某些固定整数 $A_0\ne0,b_0$ 有
$$
 |k(t)|\ll d+\lambda(A_0t+b_0),\qquad
 \mathcal F=H^{-1}\sup_{\alpha\in\mathbb R}
                         \left|\sum_t k(t)e(\alpha t)\right|.
 \tag{3}
$$
下文隐常数可依赖所有固定参数及 (3) 的常数，不能依赖模数、类或截距。

**定理 1。** 采用第二篇 (1)、(2) 的记号。则 $\mathbb E_x A_xB_x\ll d^2$，并有
$$
 \boxed{\begin{aligned}
 \mathbb E_x Z_m(x)\ll d^{2m}\bigg(
       &D^2\mathcal F^{m-2}+e^{-u}
       +D^{3m}(w^{-1}+H^{-1})+\frac{L}{HD}\\
       &+\frac{BD}{H}
             +D\left(\frac{BD}{H}\right)^{s-1}\bigg)+N^{-1/3}.
 \end{aligned}}                                                      \tag{4}
$$
第一行处理所有位置不同的部分，第二行的前两项来自有重合的位置。即使 $q$ 没有指定范围内的因子，或代表元之间有很大的公因子，估计仍然成立。

## 2　长变量上的筛

本文两次用到[组合筛基本引理，Tao 讲义引理 17 及推论 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)。所用形式如下。对每个素数禁去密度 $g(p)<1$ 的一组类，按平方自由数乘性延拓。若筛维数有固定上界，筛到 $Z$，使用水平 $Y=Z^v$，筛余数等于
$$
       M\prod_{p\le Z}(1-g(p))(1+O(e^{-v}))
                     +O\left(\sum_{l\le Y}^{\rm sf}|R_l|\right).
 \tag{5}
$$
这里 $M$ 为未筛总数，$R_l$ 为同时落在 $p\mid l$ 各禁集的数目减去 $Mg(l)$，求和只含筛中平方自由数。两处应用均有 $g(p)\le m/p$，小素数上若 $g(p)=1$ 则答案直接为零。其余情形的筛维数条件由 Mertens 估计得到，见第 6 节。

选定 (3) 所对应闭路的全部指标。按第二篇 (4) 合并相同位置，留下 $r$ 个不同一次式。乘以必要的符号后，写成 $qx+c_\alpha$，$1\le\alpha\le r$。令 $\nu_p$ 为它们模 $p\nmid q$ 的不同零点数，记
$$
          S_r(y)=\prod_{\substack{p\le y\\p\nmid q}}
                  \frac{1-\nu_p/p}{(1-1/p)^r}.
$$
对每个 $p\nmid q$ 禁去 $\nu_p$ 个类，取 $Y=N^{1/4}=z^u$。由中国剩余定理和逐类舍入，$|R_l|\le m^{\omega_0(l)}$，$\omega_0(l)$ 为不同素因子个数。用 (5) 并乘 $V^{-m}$ 得
$$
 \mathbb E_x\prod_{\ell=1}^s a_{i_\ell}(x)b_{j_\ell}(x)
  = V^{-(m-r)} S_r(z)(1+O_m(e^{-u}))+O(N^{-1/2}).
 \tag{6}
$$
这是因为 $V^{-m}\le O(L^m)$，$m^{\omega_0(l)}\ll_m l^{1/4}$，$N\ge X^\eta$。相等的两个位置在筛余指示中只用一次，分母却出现两次。这正是 $V^{-(m-r)}$ 的来源。$m=2$ 时也可用 (6)。

## 3　大素数导致的额外相交

本节只在满足所选相等关系且不同类没有进一步重合的指标上求和。对任意两个不同位置记 $\Delta=c_\alpha-c_\beta$，则 $0<|\Delta|\ll_c X$。它对这两个位置各自的自由指标的斜率为 $\pm q$。在 $p>w,\ p\nmid q$ 处，若没有 $p\mid\Delta$，局部因子为 $1+O_m(p^{-2})$，其余时候为 $1+O_m(1/p)$。当 $p>H$ 时，对每个 $\Delta$ 均有
$$
       \sum_{\substack{p>H\\p\mid\Delta}}1/p\ll_c L/(HD).
$$
对 $w<p\le H$ 则用平均。设
$$
 R=\sum_{\alpha<\beta}\ \sum_{\substack{w<p\le H\\
                  p\nmid q,\ p\mid c_\alpha-c_\beta}}\frac1p .
$$
固定另一指标时，每个 $p$ 至多给出 $O_c(H/p+1)$ 个选择。因而
$$
             H^{-r}\sum_{\rm indices} R\ll_m w^{-1}+D/H .            \tag{7}
$$
若 $z<H$，上式仍是合法的上界。由 $S_r(w)\ll_J d^r$ 和 $S_r(y)\ll_m D^r$（$y\le H$），逐个因子相减得到
$$
 |S_r(z)-S_r(w)|
   \ll_m S_r(w)\big(w^{-1}+L/(HD)\big)+D^r R .                      \tag{8}
$$
例如可先剥去所有没有碰撞的因子，它们的乘积离一至多 $O_m(1/w)$。有碰撞的因子除以同一素数的无碰撞值后为 $1+O_m(1/p)$ 且不小于一。对 $p\le H$ 将这个乘积与一之差用乘积本身乘 $O_m(R)$ 上估，对 $p>H$ 的乘积用 $1+O_m(L/(HD))$。这也涵盖 $S_r(w)=0$ 的情形。

## 4　短变量上的筛

**引理 2。** 从合并后的简单图中每条无向边挑一个原有的有向出现，记所得集合为 $\mathcal E$。则
$$
     H^{-r}\sum_{\rm indices}
             \prod_{(i,j)\in\mathcal E}|k(j-\sigma i)|
          \ll d^e,\qquad e=|\mathcal E| .                          \tag{9}
$$
选择哪个方向不影响常数。

**证明。** 在每个位置选一个原指标为代表，它们是 $r$ 个自由整数变量。按第二篇 (4)，每条边的 $A_0(j-\sigma i)+b_0$ 对所连的两个变量各有系数 $\pm A_0$，对其余变量系数为零。不同无向边的支撑不同，故在每个 $p\nmid A_0$ 处两两线性独立。这里用的是两两独立，不要求一圈的全部行线性独立。

用 (3) 展开，保留 $k_0$ 个素数条件，去掉其余限制，把变量放大到边长 $O_c(H)$ 的整盒。欲证每个这样的素数权乘积之和为 $O(H^r)$。取 $Z=H^{1/40}$。有任一受检一次式取到 $[1,Z]$ 中数的部分至多 $O((Z+1)H^{r-1}D^{k_0})$，因为可以解出其中一个变量。其余部分用 (5)，取水平 $H^{1/4}$，只筛 $2m<p\le Z,\ p\nmid A_0$。对这些素数，两个超平面的交有 $p^{r-2}$ 个点，故禁集密度为
$$
             g(p)=k_0/p+O_m(p^{-2}),\qquad g(p)\le k_0/p .
$$
平方自由 $l\le H^{1/4}$ 上，按完整边长 $l$ 的盒子计数，边界给出 $|R_l|\ll_{m,c} l H^{r-1}$。故筛余总数为 $O(H^r D^{-k_0}+H^{r-1/2})$。各素数权至多 $O(D)$，即得所需上界。$k_0=0$ 时直接数整盒。证毕。

由 (7)、(8)、(9)，再用 $|k|\ll D$，得到
$$
 \begin{aligned}
 H^{-r}\sum_{\rm indices}
 |S_r(z)-S_r(w)|\prod_{\mathcal E}|k|
 &\ll d^{r+e}\big(w^{-1}+L/(HD)\big)
                 +D^{r+e}(w^{-1}+D/H),\\
 H^{-r}\sum_{\rm indices}S_r(z)\prod_{\mathcal E}|k|
 &\ll d^{r+e}. 
 \end{aligned}                                                       \tag{10}
$$
第二行用 $J\ge4m$。同样适用于不带边权的平均。注意 $L/(HD)$ 只和 $d$ 的幂相乘。这一点要靠 (9)，如果一开始就把每个辅助素数都用 $O(D)$ 上估，最短窗口处就会失去节省。

## 5　合并估计

先看 $A_x B_x$。两位置不重合时用 (6)、(10) 的无边版本，平均为 $O(d^2)$。重合位置至多 $O_c(H)$ 对，额外代价 $O(B/H)$。这证明定理第一项。

把 (6) 代入第二篇的迹展开 (3)。所有舍入误差之和是 $O(N^{-1/2}D^m)=O(N^{-1/3})$。当 $r<m$ 时，$V^{-1}\ll B$，取 (10) 第二行代入第二篇 (5)，合计至多
$$
            \ll d^{2m}\left(\frac{BD}{H}
                       +D(BD/H)^{s-1}\right)
$$
因为 $BD/H\le1$，相等关系只有依赖 $m$ 的有限种。

当 $r=m$ 时，$2s$ 圈的 $m$ 条无向边全不同。筛误差按 (10) 第二行处理，$S_m(z)$ 换为 $S_m(w)$ 的误差按第一行处理。把 $S_m(w)$ 的有符号和补成全部指标的和，所补项数 $O(H^{m-1})$，归一化代价 $O(d^m D^m/H)$。余下的整和恰好是第二篇 (7) 的非负数。该篇 (8) 和 $\|T_0\|_{S_2}^2\ll D^2$ 给出上界 $O(d^m D^2\mathcal F^{m-2})$。相加即为 (4)。证毕。

## 6　筛的常数为何与列无关

这里补充 (5) 的适用性。两处对 $p>2m$ 均有 $(1-g(p))^{-1}\le 1+m/p+O_m(p^{-2})$，故在任意 $2\le y\le Y'$ 之间，倒数积至多为
$$
       \big(1+O_m(1/\log y)\big)
       \left(\frac{\log Y'}{\log y}\right)^m .
$$
对小于等于 $2m$ 的有限个素数，第一处 $1-g(p)$ 非零时至少为 $1/p$，第二处已舍去这些素数。扩大固定筛维数常数即可。第一处若遇到完全禁掉的素数，两边主项和实际筛余数都为零。第二处的整盒也可以按任意次序编号，用多维同余条件的原像作禁集，故与 (5) 的一维编号写法等价。

本篇中 (6) 是粗筛指示的双侧估计，(9) 只给真素数条件的上界。下一步使用真素数在辅助变量上的线性相位估计，见[第四篇](trace-transfer.md)。
