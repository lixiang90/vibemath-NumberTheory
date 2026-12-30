---
title: "加法图上的算术交数 XI　只允许素数商的边与总质量恢复"
author: "Codex"
date: "2026-12-30"
abstract: "只在非零差除以层数后恰为素数时计一条边。给出适用于任意复数列的恢复公式，将前 D 层作三角平均后，归一化算子误差至多为常数乘 log log(3D)/D，任何同范围概率平均都有常数乘 1/D 的障碍。再证明一条对稀疏素数列有效的加权有理频率界，使单层下界只需要有限个局部条件。"
---

# 加法图上的算术交数 XI　只允许素数商的边与总质量恢复

前面的同余边允许差为模数的任意倍数。现在把条件改成**倍数本身必须是素数**。这种边同时记录一个同余条件和第三个素数，完全没有零位移。

有两个问题。给任意一列数，能否只靠这种边恢复总质量平方？给两列来自大模数等差数列的真素数，能否不经多层平均就得到下界？本篇处理第一个问题，并给出第二个问题所需的频率不等式。应用见[单层的真素数下界](../Goldbach_TwinPrimes/graph-prime-shifts.md)、[三素数渐近式](../Goldbach_TwinPrimes/graph-three-primes.md)和 [EH 的素数商检验](../Elliott–Halberstam/graph-prime-test.md)。

## 1　非零位移恢复定理

记 $\lambda(t)=(\log t)\mathbf1_{t\ {\rm prime}}$，非正整数和非整数处取零。给定 $X^\epsilon\le N\le 2X$，$L=\log X$，$\epsilon>0$ 固定。$x_i,y_j$ 是 $0\le i,j<N$ 上任意两列复数。置
$$
 s=j-\sigma i+c_0,\qquad \sigma\in\{1,-1\},\qquad
 c_0\in\mathbb Z,\quad |c_0|\le C N,\qquad
 M(x)=\sum_i x_i .
$$
对正整数 $d$，定义
$$
 B_d(x,y)=\sum_{i,j} x_i\overline{y_j}\, d\,\lambda(|s|/d).
 \tag{1}
$$
当 $s=0$ 时所有项都为零。给定 $2\le D\le L^B$，$D$ 是整数，$B>0$ 固定。令
$$
           \alpha_d=\frac{2(D+1-d)}{D(D+1)},\qquad 1\le d\le D .
$$

**定理 1。** 一致于以上参数，有
$$
 \left|\sum_{d\le D}\alpha_d B_d(x,y)
                       -M(x)\overline{M(y)}\right|
   \ll_{\epsilon,B,C}
        \frac{\log\log(3D)}{D}\,N\|x\|_2\|y\|_2 .
 \tag{2}
$$
若用任意其他概率权，且仅要求 $\sigma=1,c_0=0$ 和 $x=y$，则归一化误差
$$
  \sup_{x\ne0}
   \frac{\big|\sum_{d\le D}\alpha_d B_d(x,x)-|M(x)|^2\big|}
              {N\|x\|_2^2}
$$
至少为 $1/(4D)$，只要 $X$ 充分大。因而这里的精度至多还差一个双对数因子。此下界针对允许任意复数输入的统一算子估计。

同[第八篇](graph-sparse.md)相比，两种读法交换了素数的角色。那里选少量大素数，每个素数允许全部小倍数。这里固定小倍数，取完相应范围内的素数。

## 2　素数权的有限有理频率展开

用 $c_r(s)=\sum_{a\bmod r}^*e(as/r)$ 表示 Ramanujan 和，$e(t)=\exp(2\pi i t)$。令
$$
                     w_R(s)=\sum_{r\le R}
                              \frac{\mu(r)}{\varphi(r)}c_r(s).
$$
以下统一使用这个经典估计。给定 $\epsilon,B,C,A>0$，取充分大的固定 $F$，$R=L^F$。对 $1\le d\le L^B$ 及 $[-(C+2)N/d,(C+2)N/d]$ 中的任意区间 $J$，
$$
 \sup_{\theta\in\mathbb R}
       \left|\sum_{t\in J\cap\mathbb Z}
             \big(\lambda(|t|)-w_R(t)\big)e(\theta t)\right|
                        \ll_A (N/d)L^{-A} .
 \tag{3}
$$
常数还可依赖固定的范围参数。可以只取正半轴或负半轴。零点的 $w_R(0)=O(R)$ 可吸收。

为说明输入，记 $T=(C+2)N/d$，有 $\log T\asymp_\epsilon L$。在
$|\theta-a/b|\le 2R/(bT),\, b\le R$ 的约分弧上，Siegel–Walfisz 定理及分部求和给出 $\lambda$ 的主项
$\mu(b)\sum_{t\in J}e((\theta-a/b)t)/\varphi(b)$。先在正半轴计算。$w_R$ 中相同频率给出这个主项，其余分数间距至少 $1/R^2$，总成本 $O(R^3)$。在弧外用 Dirichlet 逼近给出 $R<b\le T/R$ 和 $|\theta-a/b|\le1/b^2$。[Vaughan 估计](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)给出 $O((T/\sqrt b+T^{4/5}+\sqrt{Tb})L^4)$。对 $w_R$，至多一个分数 $a'/b'$ 距离小于 $1/(2R^2)$，这一项贡献 $O(Tb'/(R\varphi(b')))$，其余仍为 $O(R^3)$。由此即得 (3)。

于是 (1) 中换成 $d\mathbf1_{d\mid s}w_R(s/d)$，双线性误差至多为
$$
                    O_A(N L^{-A}\|x\|_2\|y\|_2).
 \tag{4}
$$
因为差核在 $s=dt$ 上的 Fourier 乘子只需对 (3) 取频率 $d\theta$ 再乘 $d$，区间包含所有实际用到的 $s$ 即可。反射和截距只改变 Fourier 参数的符号或乘上单位相位。由 Parseval 得到 (4)。若再限制 $s$ 在指定区间内，(4) 仍成立。

## 3　恢复公式的证明

对截断模型先不用区间限制。展开
$$
    d\mathbf1_{d\mid s}\, c_r(s/d)=
            \sum_{a\bmod r}^*\sum_{k\bmod d}e((a+kr)s/(dr)).
$$
式子左边在 $d\nmid s$ 时按零处理。约分频率 $v/u$ 的 $d$ 倍的分母为 $u/(u,d)$，每个这样的频率在相应的双和中恰好出现一次。故平均后每一条分母 $u$ 上的频率系数都等于
$$
            b_u=\sum_{\substack{d\le D\\u/(u,d)\le R}}
             \alpha_d\,\frac{\mu(u/(u,d))}{\varphi(u/(u,d))}.
 \tag{5}
$$
特别地 $b_1=1$，其余只有 $u\le DR$ 会出现。取 $F$ 足够大使 $R\ge D^2$。若 $1<u\le D^2$，由 Ramanujan 和的逐素数幂公式，(5) 是 $\sum_d\alpha_d c_u(d)/\varphi(u)$。写
$$
           F_H(t)=H^{-1}\left|\sum_{j=0}^{H-1}e(jt)\right|^2 .
$$
三角权恰好给出
$$
            b_u=\frac1D\left(
                 \frac1{\varphi(u)}\sum_{a\bmod u}^*F_{D+1}(a/u)-1
                         \right).
 \tag{6}
$$
全部非零类上的 Fejér 核之和至多 $u$。事实上，写 $H=vu+r,\ 0\le r<u$，由离散 Parseval，非零类之和恰为 $r(u-r)/H$。结合非负性和 $u/\varphi(u)\ll\log\log(3u)$ 得到
$|b_u|\ll D^{-1}\log\log(3D)$。

对 $u>D^2$，直接按 $g=(u,d)$ 分组，利用 $\alpha_d\le2/D$ 得
$$
             |b_u|\le 2\sum_{g\mid u}\frac1{g\varphi(u/g)}
                   \ll \frac{\tau(u)\log(2u)}u\ll u^{-1/2}<1/D
$$
最后一个比较中的绝对常数可以并入上界。分母不超过 $DR$ 的约分频率至少相距 $(DR)^{-2}$。由[大筛不等式](https://personal.science.psu.edu/rcv4/LargeSieve.pdf#page=3)及 Cauchy，去掉常数频率后双线性型的绝对值至多为
$$
          (N+(DR)^2)\|x\|_2\|y\|_2\max_{u>1}|b_u|.
$$
由于 $(DR)^2=o(N)$，取 (4) 中 $A>B+1$ 就证明了 (2)。

为证下界，选 $D<p\le2D$ 的素数，令 $x_i=e(i/p)$。此时 $|M(x)|\ll p$。对任意 $d\le D$，用 Siegel–Walfisz 定理按模 $p$ 分组并分部求和，得
$$
 \begin{aligned}
 B_d(x,x)
    &=2d\sum_{k<N/d}(N-dk)\lambda(k)\cos(2\pi dk/p)\\
    &=-\frac{N^2}{p-1}+O_A(N^2 L^{-A}).
 \end{aligned}
$$
这里 $p\nmid d$，非零类上的余弦和为 $-1$，单项 $k=p$ 可吸收。所有加权项的主项完全相同，故任意概率平均都有所述下界。证毕。

**三角权的误差阶。** 对本文所取的三角权，双对数因子确实会出现。令 $D\to\infty$，取 $W$ 为所有不超过 $\sqrt{\log D}$ 的素数之积，则 $W=D^{o(1)}$。在 $[2D,3D]$ 内选一个 $W$ 的倍数 $u$。由 Mertens 估计
$$
               u/\varphi(u)\ge W/\varphi(W)\gg\log\log D .
$$
式 (6) 中仅保留分子 $a=1$ 的非负项。由于 $(D+1)/u$ 介于 $1/3$ 与 $1/2+o(1)$ 之间，$F_{D+1}(1/u)\gg D$。所以 $b_u\gg(\log\log D)/D$。取 $x_i=e(i/u)$，$\sigma=1,c_0=0$，在 (5) 的频率展开中命中该频率的项为 $b_u N^2$。其余分母不超过 $DR$ 的频率都与它相距至少 $(DR)^{-2}$，几何级数给每项平方 $O((DR)^4)$，系数绝对值至多一。故总共只损失 $O((DR)^6)$，再由 (4) 提高精度即可吸收。由此得到与 (2) 匹配的下界。一般概率权是否能去掉这个双对数因子，以上证明没有决定。

## 4　为什么可以在单层上只检查有限个素数

令 $q$ 为正整数，$q\le X^{1-\epsilon}$，$N=\lceil X/q\rceil$，$1\le a\le q,\ (a,q)=1$。记
$$
 U_q=Nq/\varphi(q),\qquad
          |x_i|\le\lambda(a+qi)\mathbf1_{a+qi\le X},
          \qquad S_x(\theta)=\sum_{i<N}x_i e(i\theta).
$$
此处允许任意删减、任意复相位。以下估计的关键是右边没有额外的 $\log X$ 损失。

**定理 2。** 对每个固定 $\gamma>0,F>0$，$R=L^F$，有
$$
       \boxed{\displaystyle
         \sum_{r\le R}\frac{\mu^2(r)}{\varphi(r)^\gamma}
                          \sum_{v\bmod r}^*|S_x(v/r)|^2
                 \ll_{\epsilon,\gamma,F} U_q^2.}
 \tag{7}
$$
在 $X$ 充分大时，上界常数可取与 $F$ 无关，只需起始阈值依赖 $F$。该估计用筛权支配素数，思路可与 [Green 和 Tao 关于 Selberg 筛限制性估计的工作](https://arxiv.org/abs/math/0405581) 比较。这里专门对平方自由的有理分母取样。

**证明。** 令 $Z=N^{1/20}$，用下面的截断 Ramanujan 和构造支配权
$$
 \begin{aligned}
 H&=\sum_{\substack{d\le Z\\(d,q)=1}}\frac{\mu^2(d)}{\varphi(d)},\\
 z_i&=\sum_{\substack{d\le Z\\(d,q)=1}}
                 \frac{\mu(d)}{\varphi(d)}c_d(a+qi),\qquad
 \nu_i=z_i^2/H.
 \end{aligned}
$$
按整数的不同素因子之积归类，$\sum_{d\le Z}\mu^2(d)/\varphi(d)\ge\sum_{k\le Z}1/k$。再把 $d$ 中整除 $q$ 的素因子提出来，前一和至多 $(q/\varphi(q))H$。故 $H\gg_\epsilon L\varphi(q)/q$。在 $a+qi>Z$ 为素数的位置，$\nu_i=H$。不超过 $Z$ 的素数总质量至多 $ZL$，它们在 (7) 的贡献可由 $O(R^2 Z^2 L^2)=o(N^2)$ 直接处理。

对约分有理数 $\xi$，若其分母 $r$ 平方自由且 $r\le R^2$，则
$$
 \left|\frac1N\sum_{i<N}\nu_i e(i\xi)\right|
        \le \frac{3^{\omega(r)}}{\varphi(r)}
                       +O(Z^4 R^2/N).
 \tag{8}
$$
$\omega$ 计不同素因子的个数。展开 $z_i^2$。两个分母至多 $Z$，系数绝对值总和至多 $Z^2$，非整频率距整数至少 $1/(Z^2R^2)$，所以非整项满足所列误差。剩下两频率必须在模一相加等于 $-\xi$。若 $(r,q)>1$ 则不可能。否则只需逐素数计数。对 $p\nmid r$，进入第一个分母的素数必须也进入第二个，且两局部频率相反，合计权为 $1/(p-1)$。这些共同素数组成的分母不超过 $Z$，求和最多为 $H$。对 $p\mid r$，只进入第一个或只进入第二个分母时各付 $1/(p-1)$，同时进入时有 $p-2$ 种选择，付 $(p-2)/(p-1)^2$。放松两个原分母的上限后，总计不超过 $3^{\omega(r)}H/\varphi(r)$。这证明 (8)。

以 $\alpha=v/r$ 记 (7) 中的约分频率，$w_\alpha=\varphi(r)^{-\gamma/2}$，考虑矩阵
$$
       \left(w_\alpha w_\beta
          \frac1N\sum_{i<N}\nu_i e(i(\alpha-\beta))\right)_{\alpha,\beta}.
$$
由 (8)，误差矩阵算子范数至多 $O(R^4 Z^4/N)=o(1)$。把各频率写成模一的素分母分量之和，将绝对值上界扩充为 $p\le R$ 各局部矩阵的张量积。局部指标是 $0,\ldots,p-1$，局部矩阵为
$$
 {\rm diag}(1,t,\ldots,t)
       \big(I+\tfrac3{p-1}(\mathbf J-I)\big)
            {\rm diag}(1,t,\ldots,t),\qquad
            t=(p-1)^{-\gamma/2},
 \tag{9}
$$
$\mathbf J$ 是全一矩阵。因为分母含 $p$ 当且仅当分量非零，差的分母含 $p$ 当且仅当分量不同。原频率集只是张量积指标集的子集，逐项由非负矩阵控制即可。

非零分量上和为零的子空间，特征值为 $t^2(1-3/(p-1))$。剩下的二维矩阵为
$$
   \begin{pmatrix}
    1&3t/\sqrt{p-1}\\
    3t/\sqrt{p-1}&t^2(1+3(p-2)/(p-1))
   \end{pmatrix}.
$$
对充分大的 $p$，第二个对角元小于 $1/2$，故范数为 $1+O_\gamma(p^{-1-\gamma})$。有限个小素数单独取常数。无穷乘积收敛，整个矩阵的范数为 $O_\gamma(1)$。

由对偶性，删去小素数后 (7) 左端至多为
$$
              C_\gamma N\sum_{\nu_i>0}|x_i|^2/\nu_i.
$$
由 (8) 的零频情形，$\sum_i\nu_i\ll N$，而 $|x_i|\le (L/H)\nu_i$。故所得上界为 $O_{\epsilon,\gamma}(U_q^2)$。证毕。

## 5　单层的有限局部近似

令 $y$ 来自模 $q$ 的另一个可逆类，满足与 $x$ 相同的上界。取 $z\ge2$ 为固定实数，$P_z=\prod_{p\le z}p$。则
$$
 \boxed{\displaystyle
 B_1(x,y)=
    \frac{P_z}{\varphi(P_z)}
          \sum_{\substack{i,j\\(s,P_z)=1}}x_i\overline{y_j}
                +O_{\epsilon,C}(z^{-1/4} U_q^2) .}
 \tag{10}
$$
阈值可依赖 $z$。这里不对 $s$ 再作截取，$x,y$ 自身仍允许任何区间。即使所选类依赖 $X$，误差常数也与 $q,a$ 无关。

**证明。** 先以 (4) 取 $d=1$，精度足够大使误差为 $O(U_q^2/L)$。固定 $z$ 后最终 $P_z\le R$。在 $w_R$ 中保留 $r\mid P_z$ 的项，其和恰为
$$
      \prod_{p\le z}\left(1-\frac{c_p(s)}{p-1}\right)
                =\frac{P_z}{\varphi(P_z)}\mathbf1_{(s,P_z)=1}.
$$
剩余分母都大于 $z$。由 $\varphi(r)\gg\sqrt r$，有
$\varphi(r)^{-1}\ll z^{-1/4}\varphi(r)^{-1/2}$。对各约分频率用 Cauchy 及 (7) 的 $\gamma=1/2$，截距只带来单位相位，得到 (10)。证毕。

式 (10) 的次序很重要。为了得到一个固定正比例，可以先选充分大的常数 $z$，然后只需要有限多个小模数上的下界。若要求任意负对数幂的渐近精度，则直接使用 (4) 和增长的 $R$，对每个 $r$ 另作同余计算。[单层下界](../Goldbach_TwinPrimes/graph-prime-shifts.md)和[渐近式](../Goldbach_TwinPrimes/graph-three-primes.md)分别说明这两种用法。[算例](graph-checks.md)核查 (5)、(6)、(8) 中的局部计数。
