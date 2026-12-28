---
title: "加法约束下的约数反射 XXVI　两端同时误报的常数与第二层判据"
author: "Codex"
date: "2026-12-29"
abstract: "求出共同模数占用规则中两端同时误报的渐近常数，从而覆盖临界指数及其上方。取两套记录时，保留只有一端真实的有限步数和后，再分离出低一阶的主项。组长为对数的三分之一次幂时，新的充分条件只需在校准量上多出区间长度除以对数的三分之二次幂。"
---

# 加法约束下的约数反射 XXVI　两端同时误报的常数与第二层判据

[第二十二篇](shared-columns.md)证明，两套共同模数、每组约有 $L^{1/3}$ 个位置时，误报的第一项来自恰有一个端点是真素数的位置。现在要分辨比该项更小的量，有两个问题必须同时解决。

- 两端都不是素数的位置，恰好借用两对不同见证的概率是多少？
- 第一项中把有限个步数换成无穷平均所产生的误差，会不会掩盖第二项？

本篇对第二项算出完整常数，对第一项则保留有限和，避免要求一个未经证明的收敛速度。

## 1　全部尺度上的两种误报

使用[第二十五篇](off-step.md)的整数区间、两端指示 $x_n,y_n$、质量 $\alpha,\beta$、$L=\log X$、$Q=\lfloor H/L^B\rfloor$、$K=H/Q$。固定 $0<B<1$ 和正整数 $d$。令
$$
 \begin{aligned}
 p_n&=\mathbb E_q\mathbf1_{A_q(n)>0}\mathbf1_{B_q(n)>0},\\
 E_{ab}&=\sum_{\substack{n\in I\\x_n=a,\ y_n=b}}w_n p_n^d,\qquad
 \xi=K/L,\qquad Y_d=K^d/L^{d-1}.
 \end{aligned}
$$
每次对两个端点用同一个 $q$。不同次独立有放回抽取。$\widehat M_d$ 给每次都通过的位置权 $w_n=\log n\log m_n$。真实配对量为 $M$，所以
$$
                 \mathbb E\widehat M_d=M+E_{10}+E_{01}+E_{00}.
$$
令 $z_p=1-(2-\mathbf1_{p\mid h})/p$，即模 $p$ 下两个原端点同时可逆的比例。定义
$$
 \begin{aligned}
 b_p&=1-1/p,\qquad a_p=1-1/p+\frac p{(p-1)^2},\\
 \mathfrak B_d(h)&=\prod_p\big((1-z_p)b_p^d+z_p a_p^d\big),\\
 \eta_d(h)&=(\alpha\beta/2)^d\mathfrak B_d(h).
 \end{aligned}
 \tag{1}
$$
因 $a_p=1+O(p^{-2})$ 且 $1-z_p\le2/p$，局部因子为 $1+O_d(p^{-2})$，乘积一致收敛且上下均有正的常数界。

**定理 1。** 对每个固定 $d,B$，在全部允许目标上一致有
$$
 \boxed{\displaystyle E_{00}=(\eta_d(h)+o(1))H Y_d^2.}
 \tag{2}
$$
结合第二十二篇的 $\kappa_d(h)$ 得
$$
 \mathbb E\widehat M_d-M
   =H\big((\kappa_d(h)+o(1))Y_d+(\eta_d(h)+o(1))Y_d^2\big).
 \tag{3}
$$
这就确定了临界点 $B=1-1/d$ 和上方的渐近系数。$Y_d\to0$ 时，(3) 的第一个误差未必小于第二个主项，第 5 节将专门处理。

## 2　先消除同一位置与多次命中

记 $P(n)$ 为第二十五篇的不同非零步数配对的平均计数，$D(n)$ 为同一非零步数配对的平均计数。设 $U=(1+\log L)^{C_d}$，下文常数 $C_d$ 可逐行放大。我们证明
$$
              E_{00}=L^2\sum_{n\in I}P(n)^d+o(HY_d^2).
 \tag{4}
$$

首先，用第二十二篇引理 2 对 $n,q_1,\ldots,q_d$ 作上界筛。展开 $P^d$ 时有 $2d$ 个不同式子，组内两步非零且不同，组间使用不同变量。模数平均抵消 $Q^d$，得 $\sum P^d\ll H\xi^{2d} U$。展开 $D^d$ 只有 $O(K^d)$ 种步数选择，仍是 $2d$ 个不同式子，因 $h\ne0$。所以
$$
              \sum_n D(n)^d\ll H K^d L^{-2d}U .
$$
这里把引理中的奇异级数幂与步数差的因子都粗略放入 $U$。因 $K$ 是固定正对数幂，由 Hölder 不等式，
$$
 \sum_n\big((P+D)^d-P^d\big)
                       \ll H\xi^{2d} U/K=o(H\xi^{2d}) .
$$
若 $x_n=y_n=0$，则 $p_n\le P(n)+D(n)$。这给出 (4) 所需的上界。

反方向，令 $N_q(n)$ 为两端非零且不同步数的见证对数，平均是 $P(n)$。若有多个见证对，必能在一个见证对之外，在某一端选出另一个位置。于是
$$
 0\le N_q-\mathbf1_{N_q>0}\le
 \sum_{\substack{j,k\ne0\\j\ne k}} x_{n+jq}y_{n+kq}
 \left(\sum_{\ell\ne0,j}x_{n+\ell q}+\sum_{\ell\ne0,k}y_{n+\ell q}\right).
$$
内和中的 $\ell$ 分别排除 $0,j$ 和 $0,k$。将右端取模数平均，再乘 $dP^{d-1}$ 求和。现在有 $2d+1$ 个不同式子、至多 $O_d(K^{2d+1})$ 种步数选择。此误差至多 $O(H\xi^{2d+1}U)=o(H\xi^{2d})$。用 $p_n\ge\Pr(N_q(n)>0)$ 和幂差公式即可。最后将 $x_n=1$ 或 $y_n=1$ 的行从 $\sum P^d$ 中删去，只增加一个零斜率式子，代价 $O(H\xi^{2d}U/L)$。由 $w_n=L^2(1+O(1/L))$ 得 (4)。

## 3　不同步数的局部密度

按第二十五篇定理 1，$P$ 在绝对和意义下能以任意对数精度换成 $P^*$。取幂时也可以这样做。说明精度的选择，以免截断 $R$ 过大造成循环。

对任意固定 $r\ge1$，由第二十五篇式 (4)、Hölder 不等式及平移，
$$
       H^{-1}\sum_n |P^*(n)|^r \ll_r K^{2r}(1+\log R)^{O_r(1)} .
$$
例如先对模数和至多 $4K^2$ 个步数对用幂平均，再对 $n$ 用两个 $2r$ 阶矩。$P\le4K^2$。因此用 $L^1$ 与 $L^{2d}$ 插值即可使归一化 $L^d$ 误差小于任意事先指定的负对数幂。这里 $R$ 是 $L$ 的固定幂，调整该幂只改变 $\log R$ 前的常数。

展开 $(P^*)^d$。每组取非零有符号步数 $j_i,k_i$，$j_i\ne k_i$，绝对值至多 $K$。先以 $L$ 代替模型中的各对数分母。按上述矩界对绝对值估计，归一化误差为 $O(\xi^{2d}(1+\log R)^{O_d(1)}/L)$。所需的 $2d$ 个整数线性式按符号归一化后为
$$
       \ell_i=n+j_iq_i,\qquad \ell_i'=n+\sigma h+k_iq_i.
$$
$W_R$ 对正负号不敏感。记 $\mathbf j=(j_i)_i,\mathbf k=(k_i)_i$。定义
$$
 \begin{aligned}
 \beta_p(\mathbf j,\mathbf k;h)
    &=\mathbb E_{n,q_1,\ldots,q_d\bmod p}
           \prod_i\frac{\mathbf1_{p\nmid \ell_i\ell_i'}}{(1-1/p)^2},\\
 \mathfrak C(\mathbf j,\mathbf k;h)&=\prod_p\beta_p(\mathbf j,\mathbf k;h).
 \end{aligned}
 \tag{5}
$$
再令 $G(\mathbf s,\mathbf t)$ 为下列区域在 $[0,1]\times[1,2]^d$ 中的体积，
$$
       0<r+s_i v_i\le1,\qquad 0<r+t_i v_i\le1
                                  \quad(1\le i\le d).
$$
它是有界连续函数。接下来证明
$$
 \frac{\sum_n P(n)^d}{H\xi^{2d}}
 =\frac{(\alpha\beta)^d}{K^{2d}}
   \sum_{\mathbf j,\mathbf k}
       G(\mathbf j/K,\mathbf k/K)\mathfrak C(\mathbf j,\mathbf k;h)+o(1).
 \tag{6}
$$

展开 $W_R$ 的平方自由和。固定各形式的分母后，乘积关于每个变量周期整除分母的最小公倍数 $m\le R^{2d}$，模至多一。将区域按边长 $m$ 的整格盒子剖分，内部整盒用完整周期平均，边界盒总体积除以 $HQ^d$ 为 $O_d(m/Q)$。理由是归一化区域由固定多个半空间截成，边界盒在各个超平面的 $O_d(m/Q)$ 邻域内。求完至多 $R^{2d}$ 种分母，误差仍为 $O_d(R^{4d}/Q)$。

还要把各分母从不超过 $R$ 延伸到完整欧拉乘积。记
$$
            \Delta=\prod_i |j_i k_i(j_i-k_i)|>0 .
$$
第二十五篇式 (5) 中的 $u_p$ 均值为零，绝对值至多一。$p\nmid\Delta$ 时任意两个形式在模 $p$ 下线性部分独立。因此只出现一个 $u_p$ 的局部项均值为零，出现两个以上时，取任两个的绝对值平均即得上界 $4/p^2$。$p\mid\Delta$ 时粗用 $2/p$。若某个分母大于 $R$，则 $m>R$。以 $(m/R)^{1/2}$ 放大尾和，得到绝对误差
$$
  \ll_d R^{-1/2}\prod_{p\mid\Delta}(1+C_d p^{-1/2})
         \ll_{d,\epsilon} R^{-1/2}\Delta^\epsilon .
$$
最后一步仅需在充分大的素数上用 $1+C_dp^{-1/2}\le p^\epsilon$。因为 $\Delta\ll_d K^{3d}$，截断幂可取足够大。完整局部和即 (5)，这证明 (6)。这一估计不要求任何一个局部因子非零。

## 4　平均步数后只剩一维的局部选择

令 $\langle\cdot\rangle$ 表示按 (6) 的步数范围求和后除以 $K^{2d}$。先只保留 $p\le P_0$。固定截距在这些素数下的剩余类，使用周期 Riemann 和。去掉零步与相等步只损失 $O_{P_0,d}(1/K)$ 比例的点。连续体积的积分由先固定 $r,v_i$ 得到。每个 $s_i,t_i$ 的可用长度都是 $1/v_i$，所以
$$
         \int G(\mathbf s,\mathbf t)\,d\mathbf s\,d\mathbf t
                       =\left(\int_1^2v^{-2}\,dv\right)^d=2^{-d}.
$$

局部部分先固定 $n\bmod p$。对第 $i$ 组，以 $1-1/p$ 的比例有 $q_i\ne0\bmod p$，此时两个独立均匀步数使两式独立均匀，归一化平均为一。若 $p\mid q_i$，两个位置都退回原来的剩余类。于是该组平均为
$$
        1-\frac1p+\frac1p\frac{\mathbf1_{p\nmid n m_n}}{(1-1/p)^2}.
$$
取 $d$ 次幂后才对 $n$ 平均，得到 (1)。同一个基点在各组间共用，这一步的次序不能交换。

说明截断素数尾部。由第 3 节的估计，$|\beta_p-1|\ll_d p^{-2}+p^{-1}\mathbf1_{p\mid\Delta}$。乘积绝对值由常数乘 $\prod_{p\mid\Delta}(1+C_d/p)$ 控制，后者的任意固定阶平均矩有界，见第二十二篇式 (4) 及其后的坐标差论证。因为 $\Delta\ne0$，对 $p\le 2K$，$p\mid\Delta$ 的步数比例 $\ll_d 1/p$，更大的素数不出现。以乘积差展开和 Cauchy 不等式，平均尾误差至多
$$
           O_d\left(\sum_{p>P_0}(p^{-2}+p^{-3/2})\right).
$$
这与 $h$ 无关。先令 $X$ 趋于无穷，再令 $P_0$ 增大，(6) 与 (4) 即证 (2)。

## 5　两套记录的第二层公式

令 $d=2$，$Y=Y_2=K^2/L$。对 $j,k$ 为非零有符号步数，定义
$$
 \begin{aligned}
 \gamma_p&=1-\frac{\mathbf1_{p\nmid h}}{p-1},\\
 G_1(s,t)&=\int_1^2\int_1^2\int_0^1
       \mathbf1_{0<r+sv\le1}\mathbf1_{0<r+tw\le1}\,dr\,dv\,dw,\\
 \mathcal B_1&=\frac{H(\alpha\beta^2+\beta\alpha^2)}L
       \sum_{0<|j|,|k|\le K} G_1(j/K,k/K)
             \frac{|jk|}{\varphi(|j|)\varphi(|k|)}
                    \prod_{p\mid jk}\gamma_p .
 \end{aligned}
 \tag{7}
$$
这里两个步数分属两个模数，可以相等。$G_1$ 用两次独立积分，和第 3 节每组共用同一 $v_i$ 的 $G$ 有区别。

**定理 2。** 对每个固定 $0<B<1$，一致地有
$$
 \boxed{\displaystyle
       \mathbb E\widehat M_2
           = M+\mathcal B_1+(\eta_2(h)+o(1))H Y^2 .}
 \tag{8}
$$

**证明。** 在第二十二篇命题 3 的证明中保留有限步数，直到该篇第三步之前停止。具体地，单端的非零步平均命中数为
$$
 \frac\beta L\int_1^2\sum_{0<|j|\le K}
           \mathbf1_{n+jQv\in I}\frac{|j|}{\varphi(|j|)}
                          \mathbf1_{(m_n,j)=1}\,dv+O(\xi/L)
$$
及其交换端点版本。平方后对一个真实端点求和，按 $[|j|,|k|]$ 的可逆类使用小模数素数定理，正好给出 (7)。下表列出误差的上界。$U$ 仍代表固定的 $\log L$ 幂。

| 误差来源 | 对 $E_{10}+E_{01}$ 的代价 |
|---|---:|
| 对数权替换及小模数分布 | $O(HY/L)$ |
| 同一端出现两个不同的非零见证 | $O(HY\xi U)$ |
| 补入两端都真实的位置 | $O(H\mathfrak S(h)\xi^2)$ |

第二行来自三个不同式子的上界筛，再乘另一套的 $O(\xi)$ 命中率和 $O(L^2)$ 权重。第三行用真实配对位置至多 $O(H\mathfrak S(h)/L^2)$。三项除以 $HY^2$ 后分别为 $O(1/K^2)$、$O(U/K)$、$O(\mathfrak S(h)/K^2)$，均趋零。再用定理 1，证毕。

**应用。** 在 $B=1/3$ 时，$Y^2\sim L^{-2/3}$。两端取素数，若对某个固定 $\epsilon>0$ 能证明
$$
     \mathbb E\widehat M_2\ge
          \mathcal B_1+(\eta_2(h)+\epsilon)H Y^2 ,
 \tag{9}
$$
就有 $\gg_\epsilon H/L^{8/3}$ 个互素素数对。对差 $2$ 这将推出无穷多对，对哥德巴赫则给出所有充分大偶数的平衡分拆。与上一轮相比，需要区分的超额从 $H/L^{1/3}$ 缩到 $H/L^{2/3}$，同时必须保留第一项的有限步数修正。**式 (9) 仍未证明。** 去掉正的 $\epsilon$ 并允许 $o(1)$ 误差的下界已由 (8) 和 $M\ge0$ 得到。

步数平均中的局部乘积处理与 [Kowalski 关于欧拉乘积平均的研究](https://arxiv.org/abs/0805.4682) 有关。本篇直接估计了此处随截距变化的尾项。[第二十七篇](fixed-moduli.md)保留已抽到的模数，[第二十八篇](count-excess.md)研究保留列和能否消除更低阶的误报。
