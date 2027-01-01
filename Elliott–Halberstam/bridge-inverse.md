---
title: "合数权的指定剩余类 II　本原导子、坏位移和差二的逆向判据"
author: "Codex"
date: "2027-01-01"
abstract: "将限定模数族的单类误差归到相同限制下的本原导子。对任意长 H 的位移区间，无条件给出坏位移数至多为对数幂乘以 H/z 加 x/z²。若差二或指定合数格严重偏离预期，给出大导子必须承担的误差下界。"
---

# 合数权的指定剩余类 II　本原导子、坏位移和差二的逆向判据

本篇研究[第一篇](bridge-level.md)的三个合数权条件。对固定的差，平均估计还有一个量词缺口。本篇将这一缺口具体定位到大导子部分，并估计一个位移区间内可能留下多少例外。前两个定理不预设 EH，也不依赖两点相关估计。

## 1　模数族与它的约数

固定尺度 $x$、大参数 $X$、方向 $\sigma$、$R,u_0,a$。令 $Q=T/z$。对 $t=h$ 或 $-\sigma h$，写
$$
 \begin{aligned}
 \mathcal Q(t)&=\{q\le Q:\mu^2(q)=1,\ (q,t)=1,\ d(q)\le T/z^R\},\\
 d(q)&=\prod_{p\mid q,\ p\ge z}p,\qquad w(q)=\log(T/d(q))/L .
 \end{aligned}
$$
其中 $T=4x,\ L=\log T,\ z=\exp((\log X)^a)$。任一约数 $r\mid q$ 仍在这组模数中，且 $w(r)\ge w(q)$。取[分布篇](bridge-level.md)中的 $D_R^\pm,C,H_4$ 之一作 $K$。区间 $J=I$ 或 $I'$ 按照所固定端点选择。特别地，$K$ 除了区间切口外不随 $h$ 变化，且 $n\in J$ 时 $|n-t|\asymp x$。

定义
$$
 \begin{aligned}
 P_r(J,t)&=\frac1{\varphi(r)}
       \sum_{\chi\bmod r}^{*}\overline{\chi(t)}
                 \sum_{n\in J}K(n)\chi(n),\\
 \mathcal T(t)&=\sum_{\substack{r\in\mathcal Q(t)\\r>1}}
                          w(r)|P_r(J,t)|,\qquad
 \mathcal R(t)=\sum_{q\in\mathcal Q(t)} w(q)|\Delta_{J,q}(K)|.
 \end{aligned}
$$
星号表示本原特征。$\Delta_{J,q}$ 用指定类 $t$。注意绝对值在同导子的特征求和之外。

**定理 1。** 存在固定 $C_1$，使一致有
$$
  \mathcal R(t)\ll L\mathcal T(t)+x L^{C_1}/z,\qquad
  \mathcal T(t)\ll L\mathcal R(t)+x L^{C_1}/z .                       \tag{1}
$$
限制两边都只取不超过同一阈值的模数或导子，这两式仍成立。

**证明。** 特征正交给出
$$
     \Delta_{J,q}(K)=
        \sum_{\substack{r\mid q\\r>1}}
                 \frac{\varphi(r)}{\varphi(q)}P_r(J,t)+E_q .         \tag{2}
$$
误差来自把诱导特征换成本原特征时补入了 $(n,q)>1$ 的点。不可把这种补入对每个特征分别取绝对值。先令同一导子上的特征相加。若 $(n,r)=1$，本原特征和等于
$$
              \sum_{s\mid r}\mu(r/s)\varphi(s)
                                       \mathbf1_{s\mid n-t}.
$$
若 $(n,r)>1$，原本原特征和为零。因此每个补入的 $n$ 均有某个 $p\mid n,\ p\mid q/r,\ p\ge z$，最后一项由 $K$ 的支撑保证。

固定 $n$，交换求和。写 $q=rj$，先对 $p\mid j$ 使用 $\sum_{j\le Q,p\mid j}1/\varphi(j)\ll L/p$。再对 $s\mid r$ 使用 $\sum_{r\le Q,s\mid r}\varphi(s)/\varphi(r)\ll L$，这里 $r$ 平方自由。剩余的 $s$ 必须是 $|n-t|$ 的约数。故
$$
 \sum_{q\in\mathcal Q(t)} |E_q|
 \ll L^2\sum_{n\in J}|K(n)|\,\tau(|n-t|)
                          \sum_{\substack{p\mid n\\p\ge z}}\frac1p
 \ll x L^{O(1)}/z .                                                  \tag{3}
$$
用了 $K\ll L^{O(1)}$、$n-t\ne0$ 及约数函数的一次矩。将 (2) 乘以 $\varphi(q)$ 后可在此模数族内作 Möbius 反演。正向或反向求和时，$r$ 的倍数所给的权至多为 $w(r)\sum_{j\le Q/r}1/\varphi(j)\ll w(r)L$，从而得到 (1)。证毕。

## 2　坏位移的局部计数

**定理 2。** 对任何固定 $A>0$，存在 $C_2$，使每个长度 $H\ge1$ 的实区间内，满足中央区间限制而且 $\mathcal R(t)>x/L^A$ 的整数位移 $h$ 的个数至多为
$$
                 O\left(L^{C_2}\left(\frac H z+\frac{x}{z^2}\right)\right).
                                                                         \tag{4}
$$
可以同时检验上述有限个权与两端。区间的平移位置无关紧要。$H\ge x/z^{2-\epsilon}$ 时，对每个固定 $\epsilon>0$，右侧是 $o(H)$。

**证明。** 由[半水平估计](bridge-level.md)和定理 1，取 $D_0=\sqrt{x}/L^{B_0}$，$B_0$ 足够大，则 $\mathcal T$ 中 $r\le D_0$ 的部分一致为 $O(x/L^{A+3})$。若 (4) 中的坏事件发生，$r>D_0$ 的部分至少为常数乘 $x/L^{A+1}$。

对 $D<r\le2D$，$D_0\le D\le Q$，由特征正交及[乘法大筛，命题 10](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)得
$$
       \sum_{D<r\le2D}\sum_{b\bmod r}
                 \max_{J\subseteq[1,T]} |P_r(J,b)|^2
           \ll \frac{x+D^2}{D}\,x L^{O(1)} .                         \tag{5}
$$
这里 $J$ 只取区间，$K$ 先固定在中央区域之外为零。说明最大值的处理。把 $[1,T]$ 补成二进区间，每个子区间可用 $O(L)$ 块标准二进区间不交拼成。先用 Cauchy 把最大平方和界成 $O(L)$ 乘全部二进块的平方和。对每块用正交性给出 $1/\varphi(r)$ 乘本原特征和的平方和。用大筛时 $1/\varphi(r)\ll D^{-1}r/\varphi(r)$。同层各块的 $\sum|K|^2$ 可直接相加，共 $O(L)$ 层。这就证明 (5)，也允许 $I'$ 随截距变化。

一个长 $H$ 的区间内，每个类出现次数至多 $1+H/r$。按导子用 Cauchy，在平方和中放宽模数限制并用 $w(r)\le1$，得
$$
  \sum_h\left(\sum_{\substack{r\in\mathcal Q(t)\\D<r\le2D}}
                          w(r)|P_r(J,t)|\right)^2
        \ll x L^{O(1)}(H+D)(x/D+D).
$$
求和只在所考虑区间内。因为 $Q=x^{1-o(1)}$，在此范围 $x/D+D\ll Q$。对 $O(L)$ 个二进段再用 Cauchy，最后除以坏事件阈值的平方，得到
$$
          L^{O(1)}\frac{(H+Q)Q}{x}
                        \ll L^{O(1)}(H/z+x/z^2).
$$
证毕。

## 3　差二上的分布误差必须落在哪里

现在取 $R=5,\ u_0=10$，并取[平移相关篇](../算术张量几何与合成算术上同调/bridge-correlation.md)允许的 $a,\beta$。对数意义下几乎所有尺度，对所有 $0<|h|\le(\log X)^\beta$ 的偶数差，有下列条件分支。存在固定 $c_1,c_2>0$，取充分大的固定 $B_0$。

| 发生的偏差 | 需检查的三种端点权 |
|---|---|
| $P\le0.64$ | 右端 $C$，左端 $D_5^+,D_5^-$ |
| $q_{34}\ge1.15$ | 右端 $H_4$，左端 $D_5^+,D_5^-$ |

若一行左侧发生，则右侧至少有一种权同时满足
$$
 \mathcal H_5(J,K)\ge c_1\mathcal U,\qquad
 \sum_{\substack{r\in\mathcal Q(t)\\r>\sqrt{x}/L^{B_0}}}
                  w(r)|P_r(J,t)|\ge c_2\mathcal U/L .               \tag{6}
$$
这里 $\mathcal H_5$ 是 (1) 的 $\mathcal R$ 去掉小模数后的部分。

若第一式无一致正常数，可抽取一列违反目标，使三项均为 $o(\mathcal U)$。由[差二应用中的逐序列比较](../Goldbach_TwinPrimes/bridge-twins.md)，在已排除相关例外集后，分别应有 $P>0.647$ 或 $q_{34}<1.148$，矛盾。取这三项中最大的一项，用 (1) 及小导子的一致估计即得第二式。

对 $h=2$，若孪生素数只有有限多对，则在上述几乎所有大尺度，第一行必然触发。定理 2 不能排除这个指定的差始终是例外。也不能由 (6) 断定一般素数序列违反 EH，因为 (6) 作用于三种合数权，模数上端也随尺度变化。
