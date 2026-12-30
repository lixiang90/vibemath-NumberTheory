---
title: "素因子奇偶性与加法图 XVI　在每一列核对三因子分解的实际容量"
author: "Codex"
date: "2026-12-30"
abstract: "将整张余因子表细分到对数幂模数的每个可用剩余类。对每个小素数核算三因子分解中可用于补偿的表示数，使同时涉及两个小素数的表示也能逐点安排。"
---

# 素因子奇偶性与加法图 XVI　在每一列核对三因子分解的实际容量

[理论第十八篇](../算术张量几何与合成算术上同调/omega-joint.md)用一个负的三循环和两个正的三循环，补偿两种单标记。要将这种替换移到真实加法图，仅有三因子表示的总数远远不够。可能有些小素数需要许多正表示，实际一个也没有。本篇核对逐个小素数的供给，再由[下一篇](omega-exchange.md)完成整数替换。

## 1　分列的余因子定理

沿用[第十四篇](omega-all-rows.md)的 $X,h,\sigma,c,L=\log X,\ B_*$ 和中央区间。任取固定 $D>0$，允许 $Q\le L^D$，取[第十篇](omega-progressions.md)的
$$
  \mathcal C_Q=\{a\bmod Q:(a(h+\sigma a),Q)=1\},\qquad C_Q=|\mathcal C_Q|.
$$
对 $(b,hQ)=1$，在第十四篇式 (1) 的 $N_b(J)$ 中增加 $n=bq\equiv a\bmod Q$，记为 $N_{b,a,Q}(J)$。$D_b(J)$ 仍为该篇原积分。

**引理 1。** 除 $O_{A,c,D}(XL^{-A})$ 个 $h$ 外，同时对所有这些 $Q,a$ 及两个方向有
$$
   \sum_{\substack{b\le B_*\\(b,hQ)=1}}\sup_J
       |N_{b,a,Q}(J)-D_b(J)/C_Q|\ll_{A,c,D} XL^{-A}.                  \tag{1}
$$

核对与原证明不同的三处。其一，$q\equiv a/b\bmod Q$ 的指标是 $Q$ 个频率的平均，故原式 (3) 的上界不变。其二，展开 $W_R(q)$ 后，令 $l=[Q,r]$ 为最小公倍数。在 $j\bmod l$ 中只取 $j\equiv a/b\bmod Q$，则 $m\equiv h+\sigma bj\bmod bl$。对固定 $b,r,Q,a$ 所需的 $j$ 不依赖 $h$。原式 (4) 将模数上界换成 $B_*QR$ 即可，仍有任意对数精度。对每个固定 $r,Q$，$b\mapsto bl$ 仍单射。所有新求和均只损失固定对数幂。

其三，抽出 $1/(\varphi(b)\varphi(Q))$，若素数 $p\mid Q$，则 $p\mid r$ 时已指定非零类，$c_p(j)=-1$，且 $p$ 不再给最小公倍数增加因子。因此 $a_p$ 改成 $1/(p-1)$，其他素数照旧。总乘积相对原式多出
$$
       \frac1{\varphi(Q)}
        \prod_{p\mid Q,\ p\nmid h}\frac{p-1}{p-2}=\frac1{C_Q}.
$$
尾部按第十四篇第 4 节补齐，只需将 $(r,h)$ 替成 $(r,hQ)\le Q(r,h)$。先选足够高的精度再对各列取并集即得 (1)。

## 2　按一个小素数记账

取 $I$ 长 $Y\ge X/L^D$，仍在中央范围。以下总按 $m=h+\sigma n$ 为素数，$(nm,h)=1$，$n\in I$，$n\equiv a\bmod Q$ 计数。记
$$
      U_{a,Q}=\frac{Y\mathfrak S(h)}{L^2 C_Q},\qquad
                      x_p=\frac{\log p}{L}.
$$
预先将 (1) 的精度取到足以使总余项 $o(U_{a,Q})$。$n$ 为素数时取 $b=1$ 得本列素数对数 $(1+o(1))U_{a,Q}$。

下文固定 $0<t<1/3$，以 $x_p<t$ 称小素数。只对恰有三个不同素因子的 $n$ 作下列计数。所有因子都不小的表示数记为 $C_0$。恰有一个小因子 $p$ 的表示数记为 $A_p$。取 $0<\delta<t/2$，写
$$
    \mathcal R_\delta=\{p:\delta\le x_p\le t-\delta,\ p\nmid hQ\},
    \qquad A(x)=\frac{\log((1-x-t)/t)}{x(1-x)} .
$$
**引理 2。** 在引理 1 的良好目标上，一致有
$$
 \begin{aligned}
     C_0/U_{a,Q}&=\frac13\int_t^{1-2t}A(x)\,dx+o(1),\\
     \sum_{p\in\mathcal R_\delta}
            \left|A_p/U_{a,Q}-x_p A(x_p)/p\right|&=o(1).              \tag{2}
 \end{aligned}
$$
第二式也适用于 $x_p$ 在 $[\delta,t)$ 内的全部素数且 $p\nmid hQ$。

**证明。** 从 $n$ 中删去最大素数 $q$。留下的行号为两个最小素数的积 $b=pr$，$b\le X^{2/3}<B_*$。令 $J$ 再满足 $n>b\max(p,r)$，即保留 $q>\max(p,r)$。若最小素数为指定的 $p$，另一个未删的素数为 $r$，则 $x=x_p,y=x_r$ 满足 $t\le y\le(1-x)/2$，上沿只需 $O_c(1/L)$ 的调整。除这条薄带外，每个可用行的主项除以 $U_{a,Q}$ 为
$$
                   \frac{1+o(1)}{pr(1-x-y)} .                       \tag{3}
$$
因为两个因子都超过固定正幂，$w(pr)=1+o(1)$。薄带内用同阶上界。对 $r$ 用 Mertens 公式，去掉 $r\mid hQ$ 的倒数和为 $o(1)$，并得到
$$
       \int_t^{(1-x)/2}\frac{dy}{y(1-x-y)}
              =\frac{\log((1-x-t)/t)}{1-x}=x A(x).
$$
误差对 $x\in[\delta,t)$ 一致，乘 $1/p$ 求和仍为 $o(1)$。行余项直接用 (1)。这证明第二式。对没有小素数的一类，仍按最小两个位置计一次。极限积分是三坐标均至少 $t$ 的无序单纯形质量。由对称性先固定三个位置中的任一个，再对另两个按大小积分，最后除以三，得到第一式。相等位置在极限积分上为零，真实计数已由行号和严格截断排除。

## 3　两个小素数的同时需求

取一个对称区域 $B\subset[\delta,t-\delta]^2$，要求 $x+y\ge t$，每条竖直截线是有界个区间的并，区域边界面积为零。对 $p,r\in\mathcal R_\delta$，$p\ne r$，若 $(x_p,x_r)\in B$，收下所有 $n=prq$ 且 $q$ 为最大素数的本列表示。记表示总数为 $C_2(B)$，所用到 $p$ 的次数为 $L_p(B)$，每个表示在两行小素数上各计一次。

**引理 3。** 令 $k(x,y)=1/(xy(1-x-y))$，则
$$
 \begin{aligned}
       C_2(B)/U_{a,Q}&=\tfrac12\iint_B k(x,y)\,dx\,dy+o(1),\\
       \sum_{p\in\mathcal R_\delta}
       \left|\frac{L_p(B)}{U_{a,Q}}-
         \frac{x_p}{p}\int_{(x_p,y)\in B} k(x_p,y)\,dy\right|&=o(1).
 \end{aligned}                                                       \tag{4}
$$
这时因 $2t<1-t$，最大素数自动大于 $X^t$。行号 $pr$ 保留两个小素数，无需再截断。用 (3) 对每个 $p$ 的搭档 $r$ 求和，删 $r=p$ 损失 $\ll\sum_p p^{-2}=o(1)$，这里求和只在指定区域。各截线用素数倒数和公式，误差一致。第十四篇的行余项至多计两次。对全部 $p$ 相加并除二即得首式，二维积分也可先用有限矩形夹逼。

若区域 $B$ 满足
$$
              \int_{(x,y)\in B} k(x,y)\,dy\le A(x)
                          \quad(\delta\le x\le t-\delta),
$$
则由两条绝对和估计，
$$
                  \sum_{p\in\mathcal R_\delta}(L_p(B)-A_p)_+
                                      =o(U_{a,Q}).                    \tag{5}
$$
这一步保留了具体素数 $p$ 本身，仅知每一段内的总质量不够。一次删去一个经过超量位置的双标记表示，最多删去 (5) 个，就能让余下的每个双标记都在两端获得不同的单标记供给。删去的点实际带有素数伙伴，操作不涉及近似整数或分数权。
