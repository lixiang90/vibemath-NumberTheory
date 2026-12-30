---
title: "素因子奇偶性与加法图 III　先给定小余因子时的例外集合"
author: "Codex"
date: "2026-12-30"
abstract: "对 n 等于 b 乘一个大素数的配对，允许 b 取到一个固定正幂。证明除去倒数和任意对数幂小的例外，每个 b 的另一端都能达到同一陈氏型下界。处理 b 的重复素因子与换筛后的局部因子。"
---

# 素因子奇偶性与加法图 III　先给定小余因子时的例外集合

本篇允许 $n$ 有重复素因子。仍用[第一篇](omega-two-signs.md)的 $I,h,\sigma,Y,\mathfrak S(h),\mathcal U$。设 $L=\log X,\ \ell=\log L$，固定
$$
        \eta=1/2500,\qquad \mathcal B=\{b\le X^\eta:(b,h)=1\},
        \qquad w(b)=\prod_{p\mid b}\frac{p-1}{p-2}.
$$
因为 $h$ 为偶数，$b$ 总是奇数。写 $n=bq$，其中 $q$ 是素数。令
$$
      N_b=\#\{q:bq\in I,\ m=h+\sigma bq\in E_{0.19},\
                             (bqm,h)=1,\ q\text{ 素}\}.                 \tag{1}
$$
$m$ 仍为素数或两个不同且均超过 $X^{0.19}$ 的素数之积。每个 $n$ 最多出现一次，因为 $q\ge cX^{1-\eta}>\sqrt X$。因此这里的小余因子 $b=n/P^+(n)$ 是通常意义的整数，$P^+$ 为最大素因子。

## 1　从一批到逐个

**定理 1。** 对每个固定 $A>0$，一致有
$$
 \sum_{\substack{b\in\mathcal B\\N_b<0.001\mathcal U w(b)/b}}
                 \frac{w(b)}b\ll_A L^{-A}.                           \tag{2}
$$
故在任意 $B<b\le2B$ 中，坏的 $b$ 至多有 $O_A(BL^{-A})$ 个。对任何固定 $J$，所有允许的 $b\le L^J$ 最终都合格。此处不需要将 $b$ 限制为平方自由数。

证明的要点是先给出对每个子集 $\mathcal D\subseteq\mathcal B$ 都有效的不等式。记
$$
     M(\mathcal D)=\sum_{b\in\mathcal D}\frac{w(b)}b,\qquad
     W=\text{理论第四篇的 B 表},\quad
     P=(W-\mathbf1_{E_{0.19}})_+ .
$$
把表权在其最小分界以下置零。$W,P$ 在含平方因子时取零。记 $H_B=2\nu_{1/2}^+(W),\ D_B=\nu_1(P)$。下文证明
$$
 \begin{aligned}
 \sum_{b\in\mathcal D}\sum_q^* W(m)
     &\ge (H_B-o(1))\,\mathcal U M(\mathcal D)-O_A(XL^{-A}),\\
 \sum_{b\in\mathcal D}\sum_q^* P(m)
     &\le (4.005D_B+o(1))\,\mathcal U M(\mathcal D)+O_A(XL^{-A}).
 \end{aligned}                                                       \tag{3}
$$
星号要求 $q$ 为素数，$bq\in I$ 且 $(bqm,h)=1$。由逐点比较和[整数证书](../算术张量几何与合成算术上同调/omega-certification.md)，
$$
      \sum_{b\in\mathcal D} N_b\ge
    (0.0010473-o(1))\,\mathcal U M(\mathcal D)-O_A(XL^{-A}).             \tag{4}
$$
以所有坏点为 $\mathcal D$，比较 $0.0010473$ 和 $0.001$，利用 $\mathcal U\gg X/L^2$，将 $A$ 预先增大即可得 (2)。对一个给定的 $b$ 直接求余项，与在看过全部结果后才挑出坏集合，是不同的两种操作。

## 2　正向先合成 $bq$

本节证明 (3) 第一式。沿用[理论第三篇第 2 节](../算术张量几何与合成算术上同调/omega-sieves.md)的卷积 Bombieri–Vinogradov 定理和线性筛。先把 $b$ 写作
$$
 b=b_0 b_1,\qquad b_0=\prod_{p\le Z}p^{v_p(b)},\quad Z=\exp(\ell^2).
$$
可以去掉 $b_0>\exp(\sqrt L)$ 的行。事实上 Rankin 不等式给
$$
 \sum_{\substack{b\le X^\eta\\ b_0>\exp(\sqrt L)}}\frac1b
 \ll L\exp(-\sqrt L/\ell^2)\prod_{p\le Z}(1-p^{-1+1/\ell^2})^{-1}
 \ll_A L^{-A}.                                                       \tag{5}
$$
乘积至多为 $(\log Z)^{O(1)}$，由 $p^{1/\ell^2}\le e$ 以及单独处理最小的几个素数得出。又 $w(b)\ll L^{O(1)}$。$q$ 的平凡计数已足以支付 (5) 的实际损失，因为表权有固定上界。

固定余下的 $b_0$，取 $x=X/b_0$，在这个尺度上读取 $v=b_1q$，以 $h+\sigma b_0v$ 为待筛数。只对 $(d,hb_0)=1$ 的模数 $d$ 用可逆类分布。对任意允许的 $b_1$ 集合，在水平
$$
                         D_0=\sqrt x/L^{C}
$$
有平均余项 $O_A(xL^{-A})$，其中 $C$ 预先取得足够大。逐项核实如下。

- $b_1=1$ 单独使用普通 Bombieri–Vinogradov 定理。
- $b_1>1$ 时 $b_1>Z$，而 $q\gg X^{1-\eta}$。取网格比 $1+L^{-C_1}$，按 $b_1$ 和 $q$ 作乘法盒。$b_1$ 的权是任意子集的指标，不要求它在同余类中均匀。素数变量提供 Siegel–Walfisz 条件，两段长度参数超过任意固定对数幂，符合[卷积定理 16](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)。每项有固定符号，按需要用内盒或外盒。端点带对每个 $b$ 至多花费 $O(X/(bL^{C_1})+1)$，求和可达任意预定的对数精度。也可在每种非负的标记计数上分别做这个夹逼。
- 把分布主项分子中的与模数互素限制去掉，每个 $v$ 的累计误差至多为 $O(\sum_{p\mid v} L/(p-1))\ll L^2/Z$。这是先抽出 $b_0$ 的理由。若把任意小因子也塞进卷积，就不能这样替换。

总质量为
$$
    \sum_{\substack{b\in\mathcal D\\\text{小素数部分为 }b_0}}
        \frac{Y}{bL}\left(\frac{1}{1-\log b/L}+O(1/L)\right),            \tag{6}
$$
由 $I/b$ 上的素数定理得到。这里先保留 $1/(1-\log b/L)$，它对同一个 $b_0$ 下的正、负项是共同主项的一部分。

对 $m$ 使用 B 表每个标记的线性筛。素数 $p\mid b_0$ 时 $p\nmid m$，素数 $p\mid h$ 处先不筛，最后删 $q\mid h$ 的位置。其余密度与理论第三篇相同。标记素数远大于 $X^\eta$，同一模数参与的标记选择数有固定界。由于
$$
            \frac{\log D_0}{L}=\frac12+o(1)
$$
一致成立，主项的分解积分仍是原 B 表的 $H_B$。筛乘积中的奇异级数变为
$$
        \mathfrak S(h b_0)=\mathfrak S(h) w(b_0)
                 =(1+o(1))\mathfrak S(h)w(b).
$$
最后一步用 $p\mid b_1\Rightarrow p>Z$。合并全部标记之后系数为正，才在 (6) 中使用 $1/(1-\log b/L)\ge1$。总余项按 $\sum_{b_0\le\exp(\sqrt L)}1/b_0\ll L$ 求和。被重复大素因子整除的 $m$ 及 $q\mid h$ 的位置，在真实计数上只花费 $O_A(XL^{-A})$，因为 $n=bq$ 的大素因子唯一。第一式得证。

## 3　反向固定 $b$ 的局部密度

现在从分解权 $P(m)\ge0$ 出发。先要求 $m\equiv h\bmod b$，再筛 $q=\sigma(m-h)/b$。$P$ 在 $m$ 上是固定分解区域指标的有限非负组合，所有素因子均超过或等于 $X^{0.06}$。总质量 $(D_B+o(1))Y/L$。筛 $d\mid q$ 使用的是模数 $bd$，基准分母为 $\varphi(b)$。对素数 $p$，密度为
$$
       g_b(p)=
       \begin{cases}
       0,&p\mid h,\\
       1/p,&p\mid b,\\
       1/(p-1),&p\nmid bh.
       \end{cases}                                                    \tag{7}
$$
第二行因为 $\varphi(bp)=p\varphi(b)$，与 $v_p(b)$ 的大小无关。若误用 $1/(p-1)$，正反两次筛的主项便不能配平。

取 $D_1=\sqrt X/L^{C_2}$，水平 $D_1/b$，筛到 $(D_1/b)^{1/2}$，参数二。因 $b\le X^\eta$，每个 $p\mid b$ 都在筛限内。与通常的 Mertens 乘积比较，
$$
     \frac1{\varphi(b)}
        \prod_{p\mid b}\frac{1-1/p}{1-1/(p-1)}
        =\frac1b\prod_{p\mid b}\frac{p-1}{p-2}
        =\frac{w(b)}b .                                               \tag{8}
$$
由 (7) 线性筛的维数常数可统一取。上筛系数至多
$$
     \frac{2}{1/2-\eta}+o(1)<4.005
$$
对充分大 $X$ 成立。

最后核实对 $b$ 的求和。总模数 $u=bd\le D_1$ 的出现次数不超过约数函数 $\tau(u)$。记对应未筛分布的最大可逆类余项为 $r(u)$ 的绝对值。使用组合盒的卷积定理，可令 $\sum |r(u)|\ll_A XL^{-A}$。另有平凡界 $|r(u)|\ll X/\varphi(u)$，因为权有界且 $u\le\sqrt X$。故
$$
    \sum_{u\le D_1}\tau(u)|r(u)|
       \le\left(\sum |r(u)|\right)^{1/2}
          \left(\sum\tau(u)^2|r(u)|\right)^{1/2}
          \ll_A XL^{-A}
$$
只需预先增加第一因子的对数精度，后一因子平方至多 $XL^{O(1)}$，由 Euler 乘积即得。使用外盒时同样对外盒序列证明两种估计，边界带只改变单端质量的 $o(1)$。如需排除重复大素因子，可直接丢掉实际计数中的这些点。这样得到 (3) 的第二式。

本篇允许例外依赖于 $h$。它给出每个固定目标内对小余因子的控制，不能换成对所有目标共用同一个例外集。[下一篇](omega-local-laws.md)用 (2) 在每个目标中分别保住每一个所需的次数。
