---
title: "素因子奇偶性与加法图 X　保留同余类的翻转和小素数上的任意测试"
author: "Codex"
date: "2026-12-30"
abstract: "在所有对数幂模数的可用类中同时保留小余因子的下界。给出各列完全同形的真实立方体，并证明在一次选定的表中，即使任意读取一长段小素数的全部赋值，总符号的偏差也小于任意固定对数负幂。"
---

# 素因子奇偶性与加法图 X　保留同余类的翻转和小素数上的任意测试

[第六篇](omega-cubes.md)允许沿边改变一个小素数的次数，同时重选最大素数和另一端。若再指定两端的同余类，能否作同样的翻转？本篇还考虑一个较强的统计问题。读完所有小素数交长以后，能否用某个依赖这些读数的函数预测总奇偶性？

## 1　同时控制各列

沿用[第三篇](omega-cofactors.md)的 $n=bq,\ m=h+\sigma n,\ B=X^{1/2500},\ L=\log X,\ \ell=\log L$。设 $J>0$ 固定，$1\le Q\le L^J$，记
$$
 \mathcal C_Q=\{a\bmod Q:(a(h+\sigma a),Q)=1\},\qquad
 C_Q=|\mathcal C_Q|=Q\prod_{p\mid Q}
        \left(1-\frac{1+\mathbf1_{p\nmid h}}{p}\right).
$$
$h$ 是偶数，所以 $C_Q\ge1$。取 $a\in\mathcal C_Q$ 且 $(b,hQ)=1$。以 $N_{b,a,Q}$ 记第三篇式 (1) 另要求 $n\equiv a\bmod Q$ 的计数。

**定理 1。** 除去一个坏集合 $\mathcal D_*$，其余每个 $b\le B$ 对所有允许的 $Q,a$ 均有
$$
       N_{b,a,Q}\ge \frac{c_*\mathcal U}{C_Q}\frac{w(b)}b,\qquad
       \sum_{b\in\mathcal D_*}\frac{w(b)}b\ll_{A,J}L^{-A},
       \qquad c_*=1/1000.                                            \tag{1}
$$
$A$ 任意固定，坏集合取所有合法条件下有一次失败的奇数 $b$。同一 $h,I,\sigma$ 取同一个坏集合。

**证明。** 先固定一个模数和一列。对第三篇的任意子集 $\mathcal D$ 限制 $(b,hQ)=1$。我们只需把该篇式 (3) 两个主项同除以 $C_Q$，余项仍准许是任意对数精度的绝对误差。

正向仍用 $b=b_0b_1$，$v=b_1q$。增加 $v\equiv a/b_0\bmod Q$，这是可逆类。筛 $m$ 时跳过 $p\mid Q$，因该列已通过这些位置。其余总模数 $d$ 改成 $Qd$，筛水平从 $D_0$ 降到 $D_0/Q$，对数比例极限不变。卷积估计可直接限制在这些模数上。增加的初始分母与跳过的局部因子合计为
$$
        \frac1{\varphi(Q)}
            \prod_{\substack{p\mid Q\\p\nmid h}}\frac{p-1}{p-2}
                         =\frac1{C_Q}.                               \tag{2}
$$
此处 $b_0$ 可逆且已无 $p\mid Q$ 的因子。所有表内被标记素数最终都超过 $Q$。

反向在 $m\equiv h\bmod b$ 之外要求 $m\equiv h+\sigma a\bmod Q$，筛 $q$ 时同样跳过 $p\mid Q$。模数为 $bQd$，两个固定条件和 $q\equiv0\bmod d$ 合为一个可逆类，允许 $(b,d)>1$，因为后者与第一条件合为 $m\equiv h\bmod bd$。水平为 $D_1/(bQ)$，上界常数仍小于 $4.005$。第三篇式 (7)、(8) 在 $p\mid b$ 不变，其余新增因子仍为 (2)。总模数重复次数至多其约数个数。同样的二次求和及删点论证给出所需余项。故第三篇式 (4) 的主项同除以 $C_Q$。取本列的坏行作为 $\mathcal D$，至多损失一次 $C_Q$。所有列共 $O(1+L^{2J})$ 个，预增对数精度即可。证毕。

## 2　使所有列的翻转完全一致

固定 $Q$。删去坏行，每个留下的 $b$ 在每列均按 $q$ 递增选取
$$
                    \left\lfloor\frac{c_*\mathcal U w(b)}
                                         {b C_Q}\right\rfloor
$$
个表示。可以先限制 $b$ 平方自由。所得各列记为 $\mathcal V_a$。在相应的普通表或平方自由表上用[理论第五篇](../算术张量几何与合成算术上同调/omega-matching.md)的 $\kappa_{hQ}$ 和 $s_p$。每列等长，且
$$
 \begin{aligned}
        |\mathcal V_a|&=\left(c_*\kappa_{hQ}/2500+o(1)\right)
                                             \frac{Y}{L\varphi(Q)},\\
        S_Q&=\sum_{p\le B,\ p\nmid hQ}s_p .
 \end{aligned}
$$
这是因为 $\mathfrak S(hQ)/\mathfrak S(h)=\varphi(Q)/C_Q$。在这些列上要求所有立方体的底行、方向素数和使用次数逐列完全相同。以每列的实际表示为角，最优覆盖比例仍为
$$
                       \exp(-d e^{-2S_Q/d})+o(1).
$$
确实，容量按行号完全相同，复制一次打包只须将表示换成对应行和列中的同序号表示。[理论第六篇](../算术张量几何与合成算术上同调/omega-threshold.md)可用 $hQ$ 代替 $h$。第六篇的取整和坏行损失相对于每列至多多出固定对数幂。上界理应对单列也成立，由该篇连续容量的上界立即得到。

因此沿每条边，不仅 $h,\sigma$ 固定，$n,m$ 各自的模 $Q$ 剩余类也固定。各模数共用合格行，具体的点集允许随模数改变。

## 3　预测总奇偶性

**定理 2。** 对任一固定 $\varepsilon>0$，设
$$
                 2\le z\le\exp\left(\frac{L}{\ell^{1+\varepsilon}}\right).
$$
在上述同一批点上，对任意取值于单位圆盘的函数 $D$，有
$$
 \frac1{|\mathcal V_a|}\left|
    \sum_{n\in\mathcal V_a}\lambda(n)D\big((v_p(n))_{p\le z}\big)
                 \right|\ll_{A,J,\varepsilon} L^{-A}.                 \tag{3}
$$
此处 $A$ 任意固定，$D$ 可看过样本后再选，也可因列而异。对同时读取两端剩余类及 $n$ 端小素数赋值的测试，逐列相加仍有同一误差率。

**证明。** 最大素数 $q>z$，故 $\lambda(n)=-\lambda(b)$。去除取整和删行的影响后，只需把 (3) 的分子换为容量表上的带符号和，证明在去掉系数 $c_*\mathcal U/C_Q$ 后仍为 $O_{A,J,\varepsilon}(L^{-A})$。

把 $b=tu$ 唯一分成 $p\le z$ 部分及 $p>z$ 部分。小素数端的测试可直接取绝对值。写 $f$ 为理论第五篇中使用 $hQ$ 后的乘法函数，故 $f(b)/b$ 为容量。令 $z'=\max(z,e^{10})$，$\delta=1/\log z'$。有
$$
 \sum_{P^+(t)\le z} f(t)t^{-1+\delta}\ll L^{O(1)} .
$$
这是因为 $p^\delta\le e$，局部级数在最小奇素数处也一致收敛，对数总和为 $O(1+\log\log z')$。所以 $t>\sqrt B$ 的总量被 $B^{-\delta/2}L^{O(1)}$ 控制，连同 $u$ 的绝对和仍小于任意固定对数负幂。

在 $t\le\sqrt B$ 时令 $V=B/t$。写 $f_z(u)=f(u)\mathbf1_{P^-(u)>z}=1*g(u)$，整数一按空乘积处理。$g(p)=-1$ 于 $p\le z$ 或 $p\mid hQ$，否则为 $1/(p-2)$。仅在平方自由表且该素数允许出现时另有 $g(p^2)=-w(p)$。取
$$
       \delta'=\frac1{\log\max(z,L,e^{10})}.
$$
同样有 $\sum_d |g(d)|d^{-1+\delta'}\ll L^{O(1)}$，其中 $p\mid hQ,\ p>L$ 的一阶和由 $O(L)L^{-1+\delta'}$ 控制。由完全乘性，
$$
       \sum_{u\le V}\frac{\lambda(u)f_z(u)}u
        =\sum_{d\le V}\frac{\lambda(d)g(d)}d
                    \sum_{j\le V/d}\frac{\lambda(j)}j .
$$
$d>\sqrt V$ 时使用 $V^{-\delta'/2}L^{O(1)}$。其余 $d$ 用素数定理的任意对数精度，$\sum_{j\le W}\lambda(j)/j\ll_H(\log W)^{-H}$。由 $\lambda(j)=\sum_{a^2\mid j}\mu(j/a^2)$ 和 Möbius 函数的同一估计即可推出，按 $a\le W^{1/4}$ 与其余分开。所有损失均为固定对数幂，$L\delta'\gg\ell^{1+\varepsilon}$，故结论成立。

(3) 给出了定量相消。它没有宣称每种精确的小素数赋值都剩一半正号一半负号，极稀少的赋值允许完全偏向一个符号。第六篇的边构造对未配对比例有自己的估计，不能直接把 (3) 的更小误差当作未配对比例。
