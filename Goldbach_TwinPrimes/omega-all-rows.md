---
title: "素因子奇偶性与加法图 XIV　素数伙伴下几乎所有目标的整张余因子表"
author: "Codex"
date: "2026-12-30"
abstract: "把一端的最大素因子删去，另一端要求真素数。对几乎所有目标同时估计每一个余因子的行误差绝对值之和，可事后指定任意行和每行的区间。证明用到素数指数和及大模数上对剩余类的均方估计。"
---

# 素因子奇偶性与加法图 XIV　素数伙伴下几乎所有目标的整张余因子表

[第三篇](omega-cofactors.md)对每个指定目标给出许多余因子的下界，代价是允许素数伙伴变成半素数。本篇坚持素数伙伴，允许删去少数目标。在[此前的指定因子计数](goldbach-layers.md)中，允许先给定素数集，然后估计它产生的一列计数。这里需要先公布全部行，再让读者看着误差挑行。把两步交换需要一项绝对和估计。

## 1　逐行的误差

取[第一篇](omega-two-signs.md)的中央范围，$0<c<1/2$ 固定，
$$
  L=\log X,\quad \ell=\log L,\quad B_*=X^{1-1/\ell^2},\qquad
  n=bq,\quad m=h+\sigma bq,\quad \sigma=\pm1 .
$$
只取非零偶数 $|h|\le2X$。每个 $b\le B_*$ 可选任意实区间 $J$，要求对所有 $t\in J$ 有 $t,h+\sigma t\in[cX,(1-c)X]$。允许空区间。记
$$
 \begin{aligned}
 N_b(J)&=\#\{q:bq\in J,\ q,m\text{ 均为素数},\ (bqm,h)=1\},\\
 D_b(J)&=\frac{\mathfrak S(h)w(b)}b
          \int_J\frac{dt}{\log(t/b)\log(h+\sigma t)},\qquad
 w(b)=\prod_{p\mid b}\frac{p-1}{p-2}.
 \end{aligned}                                                       \tag{1}
$$
下文只使用 $(b,h)=1$，故 $b$ 奇。

**定理 1。** 对每个固定 $A>0$，除去 $O_{A,c}(XL^{-A})$ 个目标 $h$ 后，两个方向同时满足
$$
       \boxed{\quad\sum_{\substack{b\le B_*\\(b,h)=1}}
            \sup_J |N_b(J)-D_b(J)|\ll_{A,c} XL^{-A}.\quad}            \tag{2}
$$
每一行的 $J$ 都能在看到 $h$ 后独立指定。特别地，可在同一个 $I$ 上另要求 $t\ge bP^+(b)$，其中 $P^+$ 为最大素因子，$P^+(1)=1$。这使 $q=P^+(n)$，每个 $n$ 恰进一行。若还要求平方自由，可先保留平方自由 $b$ 再改为严格大于。

删去 $b>B_*$ 的真实行至多损失 $O_{A,c}(XL^{-A})$ 个点，对所有目标成立。因为此时 $P^+(n)\le X^{1/\ell^2}$，用指数 $1-\ell^2/L$ 的 Rankin 上界得 $\ll X e^{-\ell^2}L$，如[第六篇第 4 节](omega-cubes.md)。因此对全表的任意有界实权或复权，含 $\lambda(n)=-\lambda(b)$ 及全部由 $b$ 得到的奇偶读数，可按 (1) 一次计算，单位模权的绝对误差仍是 (2)。本结论没有给每一行同样小的相对误差。

## 2　先换较短的素数列

暂从 $N_b$ 中去掉互素限制，仍只用 $(b,h)=1$。若 $q\mid h$ 则 $m=q$，若 $m\mid h$ 则 $m\mid bq$，又 $m>b$ 故也有 $m=q$。每行至多一个这样的点，因为 $h\ne0$。$B_*$ 小于 $X$ 乘任意固定负对数幂。

设 $M=X/b$，$R=\lfloor L^{C_0}\rfloor$，$c_r$ 为 Ramanujan 和，定义
$$
       W_R(j)=\sum_{r\le R}\frac{\mu(r)c_r(j)}{\varphi(r)},\qquad
       E(j)=\mathbf1_{\mathbb P}(j)-\frac{W_R(j)}{\log j}
                       \quad(cM\le j\le M).
$$
对任意预设 $U$，取 $C_0$ 足够大，有
$$
        \sup_{\alpha,J'}\left|\sum_{j\in J'}E(j)e^{2\pi i j\alpha}\right|
                     \ll_{c,U} M L^{-U},                             \tag{3}
$$
$J'\subset[cM,M]$。这是[前稿第 2 节](off-step.md)的单端估计。简述其一致性。$\log M\ge L/\ell^2\ge\sqrt L$，在分母 $\le L^D$ 且距离 $\le2L^D/M$ 的主弧由 Siegel–Walfisz 及分部求和得到对应的一个既约频率，$D$ 固定。其余频率的几何和总误差 $O(R^4)$。弧外用 [Vaughan 型界式 (3.2)](https://real.mtak.hu/164172/1/PJ_DESCARTES_Conjecture1109.pdf#page=7)，分母介于 $L^D$ 与 $M/L^D$ 之间。$W_R$ 中最近频率若分母超过 $L^D$，其系数 $\ll L^{-D/2}$，否则几何和 $\ll M/L^D$。先取 $D$ 再取 $C_0>D$ 即得 (3)。

记 $P$ 为限制在中央区间的素数指标。对每个固定 $b$ 和 $J'$，Parseval 给出
$$
      \sum_h\left|\sum_{j\in J'}E(j)P(h+\sigma bj)\right|^2
                       \ll X M^2 L^{-2U}.
$$
关键是 Fourier 变换中取频率 $b\alpha$，(3) 的上界仍为 $M$ 乘小量。若先替换长为 $X$ 的另一端，会少掉这里需要的 $b$ 因子。

为把区间上确界移入 $h$ 求和，用长度 $\le M/L^V+1$ 的网格作截断。可用下述不依赖 $C_0$ 的误差界。由完整周期平均和 $|c_r(j)|\le(r,j)$，
$$
       \sum_{j\in K}|W_R(j)|
        \le |K|\sum_{r\le R}\frac{\tau(r)}{\varphi(r)}+O(R^2)
        \ll |K|(1+\log R)^2+O(R^2).
$$
最后的和用 $W_R$ 只含平方自由项，乘积 $\prod_{p\le R}(1+2/(p-1))$ 即可，或对全部 $r$ 求和并吸收高次项。取 $V$ 足够大，端点误差满足预定精度。对 $O(L^{2V})$ 个网格区间用上面的均方界及 Cauchy 不等式，预取 $U$ 远大于 $V$。按 $\sum_b M\ll XL$ 求和，故将 $q$ 的素数指标换成 $W_R(q)/\log q$ 的误差，在 (2) 左侧再对 $h$ 求和后，至多 $O_H(X^2 L^{-H})$，$H$ 可任取。

## 3　大模数不能只取最坏的一个剩余类

对 $r\le R$ 和 $j\bmod r$，$q\equiv j\bmod r$ 对应
$$
                      m\equiv h+\sigma bj\bmod br.
$$
若不是可逆类则无素数，因 $br\le B_*R<cX$。对可逆类要把素数和换成主项。设
$$
 \Delta(d,a)=\sup_{cX\le y\le X}
       \left|\sum_{\substack{cX<m\le y\\m\equiv a\bmod d}}\Lambda(m)
                                  -\frac{y-cX}{\varphi(d)}\right|.
$$
由 [Barban–Davenport–Halberstam 定理 5.3](https://tigerweb.towson.edu/akumchev/distributionofprimesnotes.pdf#page=86)，对任意固定 $H$，
$$
       \sum_{d\le B_*R}\sum_{a\bmod d}^{*}\Delta(d,a)^2
                              \ll_H X^2 L^{-H}.                      \tag{4}
$$
星号取可逆类。说明最大值的处理。在 $[cX,X]$ 上用 $O(L^V)$ 个等距节点，固定端点的均方界为 $O_{H'}(X^2L^{-H'}+XB_*RL)$，后项可任意节省对数幂。节点间由单调性只须再加 $O(X/(L^V\varphi(d)))$。其平方总和 $\ll X^2 L^{1-2V}$。先取 $V$ 再取 $H'$ 即得 (4)。任意开闭端点可用左右极限。

固定 $r,j$，按 $D<b\le2D$ 分段，也包含首个单点。每一剩余类在 $h$ 求和中出现 $O(X/(Dr))$ 次。因 $b\mapsto br$ 单射，Cauchy 不等式和 (4) 给
$$
 \sum_{b\sim D}\sum_{|h|\le2X}^{*}
    \Delta(br,h+\sigma bj)
     \ll \frac{X}{Dr}(D^2r)^{1/2} X L^{-H/2}
     \ll X^2 L^{-H/2}.
$$
高次素数幂另按一阶绝对值删去。每个 $b$ 上一个这样的整数至多涉及 $O(X/(br))$ 个 $h$，总损失 $\ll X^{3/2}L^{O(1)}$。对 $\log m$ 和 $\log((m-h)/(\sigma b))$ 的倒数作分部求和，这两个权在实际区间上各自单调有界。以上误差可吸收所有 $r,j$ 及二进段，因 $R$ 为固定对数幂。这里用到了对目标求和，不能把 (4) 读成每个指定截距的分布定理。

## 4　局部因子乘回原来的形式

第 3 节的主项以 (1) 中的积分为共同因子，系数为
$$
    \sum_{r\le R}\frac{\mu(r)}{\varphi(r)\varphi(br)}
         \sum_{\substack{j\bmod r\\(h+\sigma bj,br)=1}}c_r(j).
$$
抽出 $1/\varphi(b)$ 后，平方自由 $r$ 中每个素因子的贡献为
$$
 a_p=\begin{cases}
      0,&p\mid b,\\
      1/(p-1),&p\nmid b,\ p\mid h,\\
      -1/(p-1)^2,&p\nmid bh .
      \end{cases}
$$
第一行对所有 $j\bmod p$ 求和得零。第二行删去 $j=0$，第三行删去一个非零类。于是完整乘积为
$$
        \frac1{\varphi(b)}\prod_p(1+a_p)
                 =\frac{\mathfrak S(h)w(b)}b.
$$
补齐只需平均估计。固定平方自由 $r$，对 $0<|h|\le2X$ 有
$$
          \sum_h \prod_{p\mid r}|a_p|
             \le \frac1{\varphi(r)^2}
                          \sum_h(r,h)
             \ll \frac{X\tau(r)}{\varphi(r)^2}.
$$
按约数展开最大公因数即得。故尾部在所有目标和行上的损失至多
$$
       \ll X^2\sum_{b\le B_*}\frac1{\varphi(b)}
                     \sum_{r>R}\frac{\tau(r)}{\varphi(r)^2}
                  \ll X^2 L R^{-1/2}.
$$
$C_0$ 可在第 2 节一并取大。把各项的精度均选在 $H>2A+2$，再用 Markov 不等式即得 (2)。

[下一篇](omega-prime-cubes.md)利用行误差绝对和，把所有表示组织成尽可能多的完整奇偶模式。定理 1 本身包括 $b=1$ 的几乎所有目标素数对估计，例外集中完全可能包含同一个固定差。
