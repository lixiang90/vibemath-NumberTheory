---
title: "加法约束下的约数反射 XXVII　保留模数后怎样降低配对误报"
author: "Codex"
date: "2026-12-29"
abstract: "在临界指数以下，求出指定模数表的误报量在平均绝对误差意义下的主项。主项依赖每个小素数整除几个模数。给出一个正比例的模数表可以逼近、而几乎全部模数表无法显著低于的下端点。差为二且用两套记录时，该系数约为 0.33008。"
---

# 加法约束下的约数反射 XXVII　保留模数后怎样降低配对误报

同一份素数表，取两个都为偶数的模数，和取两个都为奇数的模数，误报会一样多吗？如果 $n$ 为素数，由于 $h$ 为偶数，$m_n$ 已经是奇数。若再用偶模数在右端寻找另一个素数，每一步都自动保留奇性。若模数为奇数，则只有一半步数保留奇性。这个差别在所有允许的步数上积累，进入最后的主项。

下面同时处理各个素数。我们先固定真实配对量，再研究改变模数组合能引起多大的波动。

## 1　保留模数的主项

沿用[第二十六篇](double-errors.md)的两端、区间、质量和独立等概率抽取的模数 $\mathbf q=(q_1,\ldots,q_d)$。取固定整数 $d\ge2$，令 $0<B<1-1/d$，$K=H/Q$，$Y_d=K^d/L^{d-1}\to0$。定义
$$
 \begin{aligned}
 r_p&=\#\{i:p\mid q_i\},\qquad
 \gamma_p=1-\frac{\mathbf1_{p\nmid h}}{p-1},\\
 \mathcal L_h(\mathbf q)&=
       \prod_{p:r_p>0}\gamma_p(1-1/p)^{-r_p},\\
 W_h(\mathbf q)&=(\alpha\beta^d+\beta\alpha^d)
                   \left(\prod_{i=1}^d\frac Q{q_i}\right)\mathcal L_h(\mathbf q).
 \end{aligned}
$$
$M$ 是区间上真实配对的对数加权量。$\widehat M_d(\mathbf q)$ 只要某位置在每个模数下的两列都给出非空回答，便把它计入。

**定理 1。** 当 $X\to\infty$，在所有允许目标上一致有
$$
  \boxed{\displaystyle
  \mathbb E_{\mathbf q}
    \left|\frac{\widehat M_d(\mathbf q)-M}{H Y_d}-W_h(\mathbf q)\right|
                     \longrightarrow0.}
 \tag{1}
$$
因此除去比例趋于零的表，在 $H Y_d$ 的尺度上可以按抽到的模数预测误报。一般不能直接把 $W_h$ 换成它的平均值。也不能把 (1) 解读成对每个单独指定的模数表都有此误差。

例如，两端都是素数时，若 $p\mid h$，局部因子为 $(1-1/p)^{-r_p}$。若 $p\nmid h$，它在 $r_p=1$ 时等于 $1-1/(p-1)^2$，之后每增加一次整除便乘以 $p/(p-1)$。一个模数表里反复出现相同的小素因子会增加这一项。

## 2　先让一个端点真实

由第二十六篇定理 1，两端都不真实的项非负且平均为 $O(HY_d^2)=o(HY_d)$，已可在 (1) 中忽略。先看 $x_n=1,y_n=0$ 的行。以各模数右端非零步的命中个数乘积代替占用比特的乘积，再解除 $y_n=0$ 的限制。这两个改变都只增加计数。由[第二十二篇命题 3](shared-columns.md)证明的第一步，增加量的期望为
$$
       O\big(HY_d(\xi(1+\log L)^{O_d(1)}+\mathfrak S(h)/L)\big)
                        =o(HY_d),\qquad \xi=K/L.
$$
故平均绝对误差也是同一量级。

令 $f(n)=x_n\log n,\ g(n)=y_n\log m_n$，两列均在 $I$ 外补零。各个对数都等于 $L+O(1)$，以带对数权的和来写，原来这一类误报除以 $H Y_d$ 后可换成
$$
  \frac1{K^d}\sum_{0<|j_i|\le K}
           \frac1H\sum_n f(n)\prod_i g(n+j_iq_i).
 \tag{2}
$$
相对的对数换权误差为 $O(1/L)$，(2) 有界的期望由第二十二篇给出。

**替换每个平移列。** 用[第二十五篇](off-step.md)的 $W_R$，设
$g^*(v)=\beta\mathbf1_I(v) W_R(m_v)$。对任意固定 $A$，取足够大的固定截断指数，可将 (2) 中的各 $g$ 换为 $g^*$，平均绝对误差为 $O_A(L^{-A})$。固定其余的模数和全部步数，把其他列的乘积记为 $b_n$。由 Hölder 不等式和第二十五篇式 (4)，$\sum_n|b_n|^2\ll X L^{O_d(1)}$，对所有其余模数一致。记 $z=g-g^*$。因为 $j_i\ne0$，有
$$
 \sum_{Q\le q<2Q}\left|\sum_n b_n z(n+j_iq)\right|^2
       \le\sum_{t\in\mathbb Z}\left|\sum_n b_nz(n+t)\right|^2
       \le\sup_\theta|\widehat z(\theta)|^2\sum_n|b_n|^2.
$$
第二十五篇式 (3) 也适用于带对数的列。除以 $QH^2$，取平方根并提高输入精度即可。这里先对其余模数作条件化，不能在固定其余因子时仍让它们依赖 $q_i$。

**保留未平移的一列。** 展开各 $g^*$ 的平方自由分母。固定分母后，乘积的周期 $m$ 至多是 $R^d$，模值至多一，区间交集记为 $J$。在每个可逆类对 $f$ 用第十九篇式 (6)，非可逆类最终没有贡献。分母项数和剩余类数都只付固定的对数幂。主项是 $\alpha\beta^d |J|/H$ 乘局部因子的截断和。完整局部因子为
$$
 \beta_p(\mathbf j,\mathbf q)=
   \mathbb E_{n\bmod p}
   \frac{\mathbf1_{p\nmid n}\prod_i\mathbf1_{p\nmid n+\sigma h+j_iq_i}}
        {(1-1/p)^{d+1}}.
 \tag{3}
$$
$|J|/H$ 可按实区间长度计算，归一化后就是
$$
   G(\mathbf j/K,\mathbf q/Q)=
       \int_0^1\prod_i\mathbf1_{0<t+(j_i/K)(q_i/Q)\le1}\,dt .
$$

## 3　移动大整数的整除误差

要从 (3) 的截断和过渡到完整乘积，需要控制大小可达 $O(X)$ 的整数。这里给出平均论证。步数在 $0<|j_i|\le K$ 上等权，模数独立均匀。写
$$
             a_i=\sigma h+j_iq_i,\qquad
             \Delta=\prod_i|a_i|\prod_{i<l}|a_i-a_l|.
$$
发生 $\Delta=0$ 的比例 $O_d(1/Q)$，因为固定其他坐标后一个模数至多有一个取值。这部分对 (2) 或固定截断模型的贡献都趋于零，原列与截断列的模至多是固定的对数幂。以下计算完整乘积时一律排除这部分。

对 $\Delta$ 的任一因子 $|a|$，固定常数 $C>0$，有
$$
  \mathbb E_{\mathbf j,\mathbf q}\left[
  \mathbf1_{a\ne0}\prod_{p\mid a}(1+C/\sqrt p)\right]\ll_C1 .
 \tag{4}
$$
事实上，对 $e\le C'X$，先固定 $j_i\ne0$ 及另一项，解关于 $q_i$ 的同余，概率至多为 $(e,j_i)/e+1/Q$。按步数平均，利用 $(e,j)=\sum_{b\mid(e,j)}\varphi(b)$ 得平均最大公因数至多 $\tau(e)$。把 (4) 的乘积展开，上界为
$$
 \sum_{e\le C'X}\frac{\mu^2(e)C^{\omega(e)}}{\sqrt e}
                \left(\frac{\tau(e)}e+\frac1Q\right)\ll_C1.
$$
第二项用 $C^{\omega(e)}\ll_{C,\epsilon} e^\epsilon$，第一项是收敛的欧拉乘积。任意固定次幂可通过增大 $C$ 处理，所以 Hölder 不等式允许在 (4) 中把 $a$ 换成整个 $\Delta$。

验证截断误差。在模 $p$ 的可逆 $n$ 下，展开右端的 $\prod_i(1+u_p(n+a_i))$，其中 $u_p$ 见第二十五篇式 (5)。当 $p\nmid\Delta$，各根互异且非零。单个 $u_p$ 的条件均值为 $-1/(p-1)^2$，两个以上的乘积绝对均值为 $O_d(p^{-2})$，因为最多有一个因子在其根上。$p\mid\Delta$ 时非空子集一律可用 $O_d(1/p)$。与第二十六篇相同，按各分母最小公倍数的平方根放大尾项，得到
$$
       O_d\left(R^{-1/2}\prod_{p\mid\Delta}(1+C_d/\sqrt p)\right).
$$
按 (4) 平均后为 $o(1)$。同理，把完整乘积先截到所有 $p\le P$ 的局部因子，平均绝对尾差为 $O_d(P^{-1/2})$。以上均不要求 $h$ 固定。

## 4　先固定模数，再平均步数

固定 $P$ 与模数组合。对于 $p\le P$，在 (3) 中对步数向量模 $p$ 作平均。若 $p\nmid q_i$，该坐标使像均匀，归一化贡献为一。若 $p\mid q_i$，该像被固定为 $n+\sigma h$。所有这些坐标共用同一个可逆要求。因此只要 $r_p>0$，就付一次 $\gamma_p$ 和 $r_p$ 次 $(1-1/p)^{-1}$。这正是 $\mathcal L_h$ 的局部因子。

在各剩余类上对 $G$ 应用 Riemann 和。$G$ 关于 $\mathbf j/K$ 的连续性对 $1\le q_i/Q\le2$ 一致。固定 $t$，实坐标 $j_i/K$ 的可用长度为 $Q/q_i$，故积分为 $\prod_i Q/q_i$。计算有限乘积时可以加回 $\Delta=0$ 的组合，其平均影响为 $O_{P,d}(1/Q)$。

最后恢复 $p>P$ 对 $\mathcal L_h$ 的影响。其局部因子离一至多 $O_d(1/p)$，且只在某个 $q_i$ 被整除时出现。由 $\Pr(p\mid q_i)\le1/p+1/Q$，以及 $\prod_i q_i/\varphi(q_i)$ 的有界二阶平均矩，Cauchy 不等式把平均绝对尾差控制在
$$
 O_d\left(\sum_{P<p\le 2Q}\frac1p(1/p+1/Q)^{1/2}\right)=o_{P\to\infty}(1)
$$
的逐次极限内。于是 (2) 在平均绝对差意义下等于
$\alpha\beta^d\mathcal L_h(\mathbf q)\prod_i Q/q_i+o(1)$。交换两端，截距只发生符号变化，得到 (1)。证毕。

再将 $W_h$ 对模数平均，连续部分给出 $(\log2)^d$。对每个 $p$，$r_p$ 在极限中服从参数为 $d,1/p$ 的二项分布。局部平均正是
$$
       \gamma_p(1+1/(p(p-1)))^d+(1-\gamma_p)(1-1/p)^d .
$$
所以恢复了第二十二篇的 $\kappa_d(h)$，给出了两种计算的交叉检查。

## 5　哪些模数组合可以降低误报

定义
$$
          b_d(h)=\frac{\alpha\beta^d+\beta\alpha^d}{2^d}
                    \prod_{p\nmid h}\left(1-\frac1{(p-1)^2}\right).
$$
记 $Z=(\widehat M_d-M)/(H Y_d)$。

**定理 2。** 对每个固定 $\delta>0$，一致地有
$$
 \begin{aligned}
      \Pr(Z<b_d(h)-\delta)&=o(1),\\
      \Pr(Z\le b_d(h)+\delta)&\ge c_{\delta,d,\alpha,\beta}>0
                       \qquad(X\text{ 充分大}).
 \end{aligned}
 \tag{5}
$$

**证明。** 逐素数取最小值。当 $p\mid h$ 时选 $r_p=0$，其余素数选 $r_p=1$。再用 $Q/q_i>1/2$ 即得 $W_h\ge b_d(h)$。由 (1) 得第一行。

对第二行，先要求所有 $q_i/Q$ 都在 $(2-\epsilon,2)$ 内，并对 $p\le P$ 指定上述整除模式。比如要求 $p\nmid h$ 的小素数都只整除第一个模数。中国剩余定理保证这个事件有一致的正比例，因 $P,\epsilon$ 固定且只有有限种模式。在这个条件下，对 $p>P$，每个模数的整除概率至多为 $1/p+O_{P,\epsilon}(1/Q)$，由逐个允许的剩余类计数即可。余下因子对最小值的对数增量至多
$$
    O_d\left(\sum_{p>P}p^{-2}
               +\sum_i\sum_{\substack{p>P\\p\mid q_i}}1/p\right).
$$
其条件期望为 $O_d(1/P)+o(1)$。先把 $\epsilon$ 取小，$P$ 取大，用 Markov 不等式便有一半以上的条件概率使 $W_h\le b_d(h)+\delta/2$。再用 (1) 删除比例趋于零的组合，得第二行。证毕。

取两端为素数、$h=2,d=2$。此时
$$
        b_2(2)=\frac12\prod_{p>2}(1-(p-1)^{-2})\approx0.330081,
       \qquad \kappa_2(2)\approx1.91433 .
$$
这两个数分别描述可逼近的下端点与平均系数。给定任意固定精度都存在正比例的组合接近下端点，比例可以很小。定理不保证一个人为挑出的具体模数表一定表现良好。

## 6　用低值出现的频率检验真实配对

例如取 $B=1/3,d=2$。由 (5)，若对某个固定 $\epsilon>0$ 能证明
$$
   \Pr_{\mathbf q}\big(\widehat M_2\le
                 (b_2(h)+\epsilon)H Y_2\big)=o(1),
 \tag{6}
$$
则充分大时 $M>(\epsilon/2)H Y_2$。否则在反例子列上用 (5) 的第二行，取 $\delta=\epsilon/2$ 就产生矛盾。更精确地，若 $M/(H Y_d)\to0$，则对每个固定 $\delta>0$，低于 $(b_d(h)+\delta)H Y_d$ 的记录一定占正比例。

这里把问题转化为控制模数表的低值频率。直接比较 $0.330081$ 与 $1.91433$ 不能推出难度降低了同样的倍数，因为 (6) 需要控制分布的下端。这个关于低值的前提目前仍未得到证明。
