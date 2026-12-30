---
title: "条件配对与素数 VIII　一端较短时的共同起点与共同偏移"
author: "Codex"
date: "2026-12-30"
abstract: "以 Grimmelt 的两种下界权为输入，在指数 7/120以上的偏移窗口，对固定多组指定和与大差给出逐组下界。多个目标共享靠近 X 的同一大素数。再给出对数幂模数中的版本，并说明与中央区间结果的区别。"
---

# 条件配对与素数 VIII　一端较短时的共同起点与共同偏移

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

把一端的素数放在 $X$ 附近，另一端放在 $X^{21/40+\eta}$ 附近，能把允许的短偏移指数从 $1/9$ 降到 $7/120$ 以上。这两个指数在单一哥德巴赫问题上的来源是 [Grimmelt 的工作](https://arxiv.org/abs/1910.05187)。这里关心多组和差共用同一大素数，以及同一结论在每个小模数可行类中的表现。

## 1　设置

固定 $0<\epsilon<1/10$，取 $\eta>0$ 足够小，使
$$
        (21/40+\eta)(1/9+2\eta)<7/120+\epsilon.
$$
设 $X$ 是充分大的偶数，$L=\log X$，取
$$
 \begin{aligned}
 Y&=X^{21/40+\eta}, & J&=(X-5Y/3,X-4Y/3],\\
 M&=X-2\lfloor 3Y/2\rfloor,&
 X^{7/120+\epsilon}&\le H\le Y/100 .
 \end{aligned}                                                     \tag{1}
$$
固定 $s\ge1$。每个位置 $j\le s$ 各选下列四式中的一个，使用自己的 $t_j\in [H/2,H]\cap\mathbb Z$，共用 $u\in J$。
$$
         v_j=X-u\pm 2t_j,\qquad v_j=u-M\pm 2t_j .                   \tag{2}
$$
全部 $v_j$ 落在 $(Y,2Y]$。前面对应和 $X\pm2t_j$，后面对应差 $M\mp2t_j$。还可将系数二换成任意固定非零偶数，同时把 $H$ 上限适当缩小。

**定理 1。** 给定任意 $A,K>0$，除至多 $O_{A,K,s,\epsilon}(H^s L^{-A})$ 个整数偏移组，以下结论对所有方案、所有 $q\le L^K$ 以及所有 $a\bmod q$ 同时成立。若 $a\prod_j v_j(a)$ 与 $q$ 互素，且 $u\prod_j v_j(u)$ 在每个素数处都有非根，则
$$
  \#\{u\in J:u\equiv a\bmod q,\ u,v_1,\ldots,v_s
                          \text{ 为互异素数}\}
    \gg_{s,\epsilon,K,A}
       \frac{Y}{\varphi(q)L^{s+1}}\left(\frac q{\varphi(q)}\right)^s .
 \tag{3}
$$
特别地，单个位置用 $q=1$ 就说明几乎每个素数 $P\in[H/2,H]$ 同时给 $X+2P,X-2P$ 两个和及 $M+2P,M-2P$ 两个差，各有 $\gg Y/L^2$ 个表示。这里没有把 $Y$ 换成 $X$。

## 2　远端需要第二种下界权

在 $u$ 上直接使用全长素数等分布不能保证 $J$ 中的精度。用 [Grimmelt 引理 5.1 式 (29)](https://arxiv.org/pdf/1910.05187#page=13) 的第二个权 $\omega$。该权在 $(X-3Y,X-Y]$ 上，$\omega\le\lambda$，支撑于没有小素因子的数。对任意充分大的固定 $D$，在原引理取足够高的对数精度，按区间两端相减再作特征正交，得到
$$
    \sum_{u\in J,\ u\equiv b\bmod d}\omega(u)=
        \frac{c_\omega |J|}{\varphi(d)}+O_D(Y L^{-D}),\qquad
            d\le L^D,\quad (b,d)=1,
$$
且 $c_\omega>0.09$。所需的无小素因子范围也可预先取至任意固定对数幂。这里只用文献所给的结论。这个权和下节所用的近端权可以选用不同的精度。

给定方案和 $\mathbf t$，记 $\rho_p$ 为多项式 $u\prod_j v_j(u)$ 模 $p$ 的不同根数。取 $R=(\log Y)^B$，$B>K+2$ 固定，给每个 $p\le R,\ p\nmid q$ 禁去全部这些根。远端真素数 $u>R$ 本身已经避开零类。按[理论 XIII 式 (6)](../算术张量几何与合成算术上同调/trace-cover.md)及 $p\mid q$ 处的已知条件，有
$$
 \begin{aligned}
 &\sum_{u\in J,\ u\equiv a\bmod q}\lambda(u)
                              \prod_{j\le s}C_R(v_j(u))\\
 &\qquad\gg \frac{Y\delta_q^s}{\varphi(q)}
           \prod_{\substack{p\le R\\p\nmid q}}
                      \frac{1-\rho_p/p}{(1-1/p)^{s+1}}
       \gg_s \frac{Y\delta_q^s}{\varphi(q)} ,
                    \qquad \delta_q=q/\varphi(q).
 \end{aligned}                                                     \tag{4}
$$
两处下界常数还可依赖已固定的尺度及精度参数。最后一步用 $\rho_p\le s+1$ 及局部可解。此处没有把两个可能为负的权相乘。

## 3　近端逐个替换

使用[理论 XI 定理 1](../算术张量几何与合成算术上同调/trace-forms.md)处理 $v_j$。该引理没有要求 $u$ 在零附近，只使用区间长度与 $v_j$ 的支撑条件。第一侧权为 $\lambda(u)\mathbf1_{u\in J,\ u\equiv a\bmod q}$，第二侧权为 (3) 失败的偏移组指示，暂时允许端点重复。由 (4) 与第十一篇式 (5)，把 (3) 的常数取得充分小，每个坏组至少消耗常数乘 $Y/\varphi(q)$ 的加权误差。总误差可以压到 $O(Y H^s L^{-A-4K-10})$。先确定所需精度，按此选近端的 $B$，最后选远端的 $D$。求并集，并如[第六篇](trace-minorant.md)删掉使线性式恒等的 $O_s(H^{s-1})$ 个偏移组，就得到 (3)。

## 4　与差二附近的共同偏移

也可在同一批标号上考察 $v-x=2\pm 2P$，只须另用[第六篇](trace-minorant.md)，在那里把中央尺度取成距 $3Y$ 最近的偶数，精度参数可取 $\eta$。因 (1) 的余量，$H$ 满足其下限。合并两个例外集，几乎每个 $P$ 都有以下性质。

* $X\pm 2P$ 的表示中有一端在 $J$，另一端在 $(Y,2Y]$。
* $2\pm 2P$ 的表示中两端都在 $Y$ 的固定倍数范围。

各项均有 $\gg Y/L^2$ 个表示。第二条在较小的尺度上发生，并未给 $X$ 中央区间内的同样结论。[第七篇](trace-grids.md)则保留了所有大素数处在同一尺度的要求。
