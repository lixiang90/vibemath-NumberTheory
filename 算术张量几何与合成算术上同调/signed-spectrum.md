---
title: "带符号的模数平均 IV　截去辅助素数的小端"
author: "Codex"
date: "2027-01-01"
abstract: "在 OpenAI 普通两点相关预印本的谱论方法下，考察将辅助素数限制在短约数范围以外的代价。给出逐尺度推广所需的中心化估计和参数核对，与不需要该输入的结果分列。"
---

# 带符号的模数平均 IV　截去辅助素数的小端

[第三篇](signed-shift.md)依赖已有预印本中明述的定理，允许一组例外尺度。本篇回到另一份预印本的证明内部，考察能否删除这些例外并让短约数超过任意固定对数幂。

**依赖范围。** 用 OpenAI 2026 年 9 月 24 日预印本 [Ordinary two-point correlations of multiplicative functions](https://github.com/openai/math/tree/main/preprints/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026) 第一部分，下称原文。本文提出对其辅助素数集的修改，列出需要的谱输入，并证明在该输入下的推论。原文的主定理没有直接给出这个推广。本文没有独立复证原文的高阶迹界。以下推导和参数变更仍需独立审阅。[同点内积](signed-gram.md)和[逐目标模数分段](../Elliott–Halberstam/signed-matrix.md)不依赖本篇。

## 1　从素数分组改为所有短约数

设 $h>0$ 为固定整数，使用[第一篇](signed-identity.md)的权 $G_s,H_s$，其中 $0\le s\le(\log x)^a$。目标是在每个充分大的尺度，对任意 $F_1,F_2$ 分别选自这些权及其固定项数的有界线性组合，得到
$$
 \frac1x\left|\sum_{x<n\le2x}
   \frac{F_1(n)F_2(n+h)+F_2(n)F_1(n+h)}2\right|
                            \ll_h(\log x)^{-c_0}.                    \tag{1}
$$
这里 $c_0>0$ 是绝对常数，$a>0$ 充分小。只断言两向平均，自相关也在其中。

[上一组的反演](bridge-every.md)按固定有限组的素因子个数作归纳。本篇一个整数可以有很多短约数，归纳常数难以控制。我们改用另一条性质。若放大倍数的所有素因子都超过短约数上界，则小素数的全部赋值不变。这样可以把一个依赖许多小素数的函数整体放入测试向量。

## 2　需要的谱输入及参数检查

在原文的前缀长度 $N\asymp x$，采用
$$
 \mathcal L=(\log N)^{1/A},\quad
 \kappa=1/(1200W),\quad J=\lfloor\kappa\log\mathcal L\rfloor,\quad
 \eta=e^{-J},\qquad K=e^{4J}.
$$
先按原文第 8.4 节选定绝对常数 $A\ge1000,W\ge10$。取 $Z_*=\exp(2(\log x)^a)$。保持原文第 2 节的素数组 $P_i$ 不变，其素数至少为 $\exp(\mathcal L^{0.995})$。把辅助集改为
$$
        Q'=\{Z_*<p\le e^{\mathcal L}: p\not\equiv1\bmod 5,\ p\nmid h\}.
$$
不附加剩余类限制，即原文的 $l=1$。用 $Q'$ **重新定义**权与截断，包括两端的权重分母。具体地，$q$ 为 $Q'$ 中素数的平方自由乘积，$u(q)=4^{\omega(q)}$，$S'=\prod_{p\in Q'}(1+4/p)$，$w'(n)=\sum_{q\mid n}u(q)$，求和只取这些 $q$。$d$ 从每组 $P_i$ 各选一枚素数相乘，$V_*=\sum_d1/d$。

对 $\omega(q)\le100\log\mathcal L$，按 $j\eta\le\log(dq)<(j+1)\eta$ 分箱，$0\le j\eta\le100\mathcal L$，相应集合写作 $\mathcal S'_j$。令 $N_j=Ne^{j\eta}$，对任意有界实函数 $f$ 设
$$
 C'_j(f)=\frac1{N_j}\sum_{n\le N_j}\sum_{(d,q)\in\mathcal S'_j}
     u(q)\mathbf1_{q\mid n}
       \prod_{p\mid d}(\mathbf1_{p\mid n}-1/p)\,f(n)f(n+hqd).
$$
本文所需的**谱输入**为
$$
       \sum_j|C'_j(f)|\ll_h \|f\|_\infty^2 S' V_* e^{-J}.             \tag{2}
$$
下文的结论均可单独读为以 (2) 为前提的定理。

逐项核对原方法对 $Q'$ 的适用性如下。

* 原文第 2.2 节的分箱总权仍至少为 $S'V_*/2$。在概率 $u(q)/(qS')$ 下，每个可选素数以 $4/(p+4)$ 的概率入选。缩小集合后 $\log q,\omega(q)$ 的期望只会减小。第 3 节有限分布比较允许任意这样的素数子集。
* 需要修改的是[第 4.2 节的对数差集中界](https://mathcommunity.github.io/oai-math-revised/papers/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf#page=17)。删去 $p\le Z_*$ 后，特征函数指数上界至多增加 $(16/5)\sum_{p\le Z_*}1/p$。因此在 $|t|\le2$ 的上界为 $O_h((1+\log Z_*)^4(1+\mathcal L|t|)^{-6/5})$。积分后原文 Lemma 4.6 中的 $2^J/K$ 项至多乘 $O_h((1+\log Z_*)^4)$。只要 $4Aa<\kappa$，仍为 $O_h(e^{-J})$。其余次数尾界与稀有事件的矩上界可放宽到全辅助集。
* [第 5 至 7 节](https://mathcommunity.github.io/oai-math-revised/papers/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf#page=23)的控制素数从 $P_i$ 选出，仍与 $h$ 及每个辅助约数互素。数值步长上界、素数标签的取值范围、禁止路径的个数界及重取一列时的整除条件均不需增大。固定辅助约数时的估计对允许的选择一致。对辅助约数求和使用的是同一集合定义的每行截断上界 $K$，即按 $w'$ 归一的分箱权不超过 $K/\mathcal L$。这里需要在新集合上重复原证明，不能简单断言删除矩阵元素会减小带符号矩阵的范数。
* [第 8 节命题 8.3、8.4](https://mathcommunity.github.io/oai-math-revised/papers/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf#page=41)的测试改用 $\sqrt{w'}f$。按齐次性可令 $\|f\|_\infty\le1$，截断的平方范数平均上界只需把 $S$ 换成 $S'$。每箱保留项上界为 $O(S'K(C_3\sqrt W)^J/\mathcal L+e^{-\mathcal L})$，共 $O(\mathcal L/\eta)$ 箱。由 $V_*\ge W^J$ 及原文 $W$ 的选择，连同删边代价得到 (2)。

## 3　对小素数赋值任意变化的测试

令 $k=\lceil 40/\kappa\rceil$，选定 $a>0$ 使
$$
               Aa(2^k+k+10)<\kappa/10^4 .
$$
先对任意实系数 $|b_v|\le 3(1+\log Z_*)$ 处理
$$
         F(n)=\sum_{\substack{v\mid n\\v\le Z_*}} b_v\mu(n/v).
$$
将 $\mu(n/v)$ 改成 $\lambda(n/v)$ 乘以 $n/v$ 不被任何 $p^2,\ p\le Z_*$ 整除的指标，得 $F^*$。$F^*(rn)=\lambda(r)F^*(n)$ 于所有素因子都大于 $Z_*$ 的 $r$。再对 $F^*$ 作对称截断至 $[-M,M]$，$M=\mathcal L^{\kappa/8}$，得 $f$。同样的放大公式保持精确成立。

写 $\tau_*(n)=\prod_{p\le Z_*}(1+v_p(n))$。对任意 $U\ge1$，
$$
       U^{-1}\sum_{n\le U}\tau_*(n)^k
                       \ll_k (1+\log Z_*)^{2^k-1}.                 \tag{3}
$$
将 $\tau_*^k$ 展开为约数和，素数幂增量是 $(j+1)^k-j^k$，非负，故可用 Euler 乘积上界，线性项为 $(2^k-1)/p$。$F,F^*$ 皆受 $3(1+\log Z_*)\tau_*$ 控制。二者不同的点有某个 $p>Z_*$ 的平方整除 $n$，比例 $\ll1/Z_*$。由 (3)、Cauchy 及截断尾界 $M^{2-k}$，一致有
$$
              U^{-1}\sum_{n\le U}|F(n)-f(n)|^2\ll \mathcal L^{-4}. \tag{4}
$$
这一步先固定 $k$ 和 $a$，不对增长的矩阶作一致断言。

## 4　短指数和与中心化

下一步验证在 $e^{\mathcal L^{0.995}}/2\le D\le e^{2\mathcal L}$，$U\ge\exp(\mathcal L^A/2)$，$D$ 取整数时，
$$
 \sup_\theta\sum_{v\le U}
       \left|\sum_{m=1}^D f(v+m)e(\theta m)\right|
                              \ll UD\mathcal L^{-0.8}.               \tag{5}
$$
由 (4) 及 Cauchy，可换回 $F$，损失 $O(UD\mathcal L^{-2})$。利用
$$
           \mu(u)=\sum_{r^2\mid u}\mu(r)\lambda(u/r^2),
$$
$F$ 是 $\lambda$ 与一个系数列的卷积，步长为 $b=vr^2$，系数 $b_v\mu(r)$。这里 $v$ 改指短约数。$b>\sqrt D$ 的部分，用每个整数被至多 $D$ 个窗口覆盖，代价除以 $UD$ 后至多
$$
  O\left((1+\log Z_*)\sum_{v\le Z_*}\frac1v
                      \sum_{r>D^{1/4}/\sqrt v}r^{-2}\right)
          \ll(1+\log Z_*)\sqrt{Z_*}\,D^{-1/4}.
$$
对 $b\le\sqrt D$ 按窗口起点模 $b$ 分组。每组相应的 $\lambda$ 和长度为 $D/b$ 的向上或向下取整，频率 $b\theta$，起点连续。用 [Matomäki–Radziwiłł–Tao 定理 1.3](https://arxiv.org/pdf/1503.05121#page=3)，如[上一组第 3 节](bridge-every.md)的离散化，对全部 $b$ 合计得到
$$
   \ll UD(1+\log Z_*)^2
      \left(\frac{\log\log D}{\log D}+(\log U)^{-1/700}\right).
$$
这就给出 (5)。

展开 $C'_j(f)$ 的中心化乘积。各位置都取整除指标时，换 $n=qdv$，两端的 $\lambda(qd)$ 消掉，整项为
$$
 \frac{u(q)}{qd}\left\{\frac1N\sum_{v\le N} f(v)f(v+h)
                                      +O(M^2(\eta+1/N))\right\}.
$$
这是限制所有辅助素数的目的。其余项设取 $-1/p$ 的素数之积为 $z_0$，$d'=d/z_0$。换 $n=qd'v$ 后，余下的是 $f(v)f(v+hz_0)$ 以 $1/z_0$ 加权，外系数为 $u(q)/(qd')$ 及符号。所有可取的 $z_0$ 分入至多两个倍长区间 $[D,2D)$，满足 (5) 的大小限制。

对 $f/M$ 用[上一组第 3 节](bridge-every.md)的粗整数 Fourier 估计。具体地，移位多项式 $\sum_{z_0}e(hz_0\theta)/z_0$ 的上确界与四次积分分别至多为常数乘 $\mathcal L^{-0.99}$ 和 $D^{-1}\mathcal L^{-3.96}$。在其模小于 $\mathcal L^{-1.05}$ 处用 Parseval，余下集合测度 $\ll D^{-1}\mathcal L^{0.24}$，用 (5) 得单片归一化贡献 $\ll_h\mathcal L^{-1.05}$。平移窗口的首尾误差为 $O_h(D/U)$，可忽略。求和所有位置和分箱后，非完整整除项的绝对代价至多
$$
              O_h(M^2 S'V_* 2^J\eta^{-1}\mathcal L^{-1/20}).
$$
结合 (2) 和分箱总权的下界，
$$
          \frac1N\left|\sum_{v\le N}f(v)f(v+h)\right|
                  \ll_h M^2 e^{-J}\ll\mathcal L^{-3\kappa/4}.       \tag{6}
$$
由 (3)、(4) 换回 $F$，误差更小。对两系数列的半和与半差作极化，得到对称混合版本。前缀相减后可对端点都与 $x$ 同阶的任意子区间使用，误差仍按 $x$ 计。

## 5　恢复随整数移动的切口

以 $P=(\log x)^{1/A}$ 记统一参数，$\mathcal L\asymp P$。在 $[x/2,3x]$ 用长至多 $xP^{-\kappa/4}$ 的 $O(P^{\kappa/4})$ 个网格区间。对每个区间，先把 $u$ 在 $U_i(\log(u/(Yv)))$ 中换成左端点，$i=0,1$ 两个函数见[内积篇](signed-gram.md)。此时已经是第 3 节的固定系数列。对于 $n,n+h$ 分处两格的 $O_h(P^{\kappa/4})$ 个点，可用 $\tau(n)\le n^{o(1)}$ 略去，故两端能用同一分格。把 (6) 的前缀差相加，损失格数后仍为 $O_h(xP^{-\kappa/2})$。

对数权的逐点变化至多为 $O(P^{-\kappa/4}\tau_*(u))$。平截断发生变化时，必有 $v\mid u,\ v\le Z_*$ 且 $|u-Yv|\le xP^{-\kappa/4}$。这样的点数至多为
$$
        O(xP^{-\kappa/4}(1+\log Z_*)+Z_*).
$$
用 (3) 的四次矩形式及 Cauchy，两个端点的乘积在这些点上求和，代价为 $O(xP^{-\kappa/10})$。这里四次矩只需 $(1+\log Z_*)^{19}$，可由 $a$ 的选择支付。这样在谱输入 (2) 下，(1) 成立，可取 $c_0=\kappa/(20A)$。

## 6　可以使用的范围

以 $h=2$、$s=(\log x)^a$ 为例。由 (1)，[差二篇](../Goldbach_TwinPrimes/signed-pairs.md)的双余项在每个充分大的尺度都是小量，可将带符号检验的模数上端取为 $4x\exp(-(\log x)^a)$。对应模数段的应用须用两个方向的平均。这里 $h$ 固定，本篇没有将结果用于随尺度增长的反射截距。本组对哥德巴赫的短区间推导只用第三篇。

即便接受 (2)，仍未控制固定目标上全部大模数对 $C$ 及 $J_s$ 的带符号和。
