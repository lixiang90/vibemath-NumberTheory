---
title: "在分圆域 ERH 下把受限奇完全数的光滑指数缩至两项"
author: "Codex"
date: "2026-12-15"
abstract: "以分圆域的扩展黎曼假设为额外前提，把受限奇完全数中 3 的指数下界提高到 2×10⁴⁴。若该指数加一是 2850 光滑数，原来的 10 项仅余 2383 的第 14 和第 15 次幂。使用共用移动端点的分段权重、中心化的平方筛与按整数对数分组的有理数验证。"
formula: '\mathrm{ERH}_{\rm cyc}\ \Longrightarrow\ v_3(N)>2\cdot10^{44}'
---

# 在分圆域 ERH 下把受限奇完全数的光滑指数缩至两项

**本文是条件性推论。** 额外输入是 [OpenAI 关于 Dedekind ζ 函数的预印本主定理](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L104-L108)在分圆域上的情形。本文没有独立验证这篇预印本。只接受有限零点验证时，可直接使用[上一文的下界](pair-sieve.md) $A>1.63\cdot10^{28}$ 及 10 个候选。

**定理。** 设奇完全数 $N$ 恰有一个非欧拉素因子的指数大于 2，写 $N=3^A p^E\prod_{s\in S}s^2$，其中 $p$ 为欧拉素数。假设分圆域的 Dedekind ζ 函数的非平凡零点都在临界线上。则

$$
 \boxed{|S|>3.01\cdot10^{44},\quad
 A>2\cdot10^{44},\quad \log_{10} N>2.65\cdot10^{46}.}
 \tag{1}
$$

若 $A+1$ 的所有素因子均不超过 2850，则只剩

$$
 A+1\in\{2383^{14},2383^{15}\}.
 \tag{2}
$$

下文并不假设 $A+1$ 光滑，直到最后一步使用旧的有限枚举。也没有排除 (2) 中的两项。

## 一、为何可以扩大模数范围

对模 $d$ 的每个狄利克雷特征 $\chi$，记 $\chi^*$ 为诱导它的本原特征。分圆域分解为

$$
 \zeta_{\mathbb Q(\zeta_d)}(s)=\prod_{\chi\bmod d}L(s,\chi^*).
$$

例如逐个素数 $\ell$ 检查时，右端只有在惯性群上平凡的特征保留 Euler 因子。它们是分圆伽罗瓦群除以惯性群的全部特征。设该商群阶为 $g$，Frobenius 的阶为 $h$，则特征在其上的值遍历每个 $h$ 次单位根各 $g/h$ 次，故局部乘积为 $(1-\ell^{-hs})^{-g/h}$，与左端相同。这也处理了 $\ell\mid d$。因为开临界带内各因子均无极点，假设推出所需的所有本原特征都满足 GRH。

[原平滑筛](https://github.com/lixiang90/vibemath-NumberTheory/blob/d70ee4115959b227da91698c2beef55eafbc78cb/OPN/restrained-exponent/smoothed-exponent.md)的有限零点验证只覆盖导子至 400000。这里在较大的 $s$ 处使用更大的模数，用各段**自己的**支集下端控制零点误差。

## 二、分割和总主项

沿用[上一文](pair-sieve.md)的有限数据 $B,H,V$、欧拉补偿 $5\cdot10^{-6}$、左端扣除 $R=0.00068$、筛密度 $\delta$。取

$$
 Z=116\cdot10^{45},\quad a=\log B-1/5,\quad z'=\log Z+1/400,
 \qquad T=108 .
$$

令 $W$ 为八个独立的 $[-1/40,1/40]$ 均匀变量之和，另取独立的 $U$ 均匀分布在 $[-2,2]$。在对数轴上先取首段 $[a,34+U]$，后续各段为 $[t+U,u+U]$，参数 $(t,u)$ 依次取相邻两个端点，最后为 $T$。所有段使用同一个 $U$。对每一段 $I$，置

$$
 g_I(v)=\mathbb E\frac{\mathbf1_I(v-W)}{v-W},
$$

区间外的值定为零。各项非负。每一次固定平移都拼成整个 $[a,T+U]$。取 $y\ge a$，有

$$
 \Pr(y\le T+U)\ge (1-e^{y-z'})_+ .
 \tag{3}
$$

只需看线性段，$(T+2-y)/4-1+e^{y-z'}$ 的最小值为 $(T-z'+\log4-1)/4$，且本次 $T\ge z'+1-\log4$。故 $\sum_I g_I$ 逐点支配上一文的 $g$。对 $B<s\le Z$，所需的 $1/(s-1)-1/(Z-1)$ 仍由 $T_Z(\log s)\sum_I g_I(\log s)/s$ 控制，其中 $T_Z=BZ/((B-1)(Z-1))$。各段将各自配一个在普通素数上等于 1、处处非负的筛多项式。对于 $s\le B$，所有后续段都无贡献，因为 $34-2-1/5>\log B$。所以首段仍可用旧筛 $G$ 扣除 $R$。

首段的被卷积函数是从 $a$ 开始的 $1/y$ 乘一个非增的截断概率。其总变差至多 $2/a$，上界 $1/a$，支集下端不变。[上一文](pair-sieve.md)的零点核、导出特征和显式公式的误差证明逐字适用，首段的全部误差至多 $0.000895022438798720$。

首段密度为 $\delta$，后续每段用主项系数上界 $d_t$。这些上界选成从左至右非增。各段在 $s=1$ 的 Mellin 质量是相应区间上 $1/y$ 的积分再取期望。合并后，每个移动端点对数 $\mathbb E\log(t+U)$ 的系数是左右密度之差，最终端点的系数是最后一段的密度。它们都非负，故用 Jensen 不等式一次得到总主项上界

$$
 \mathcal M=\delta\log(34/a)+\sum_{(t,u)}d_t\log(u/t).
 \tag{4}
$$

这一步需要先合并。不能分别把每个区间的对数比期望换成其中心值。

## 三、中心化的平方筛

取所有 $7\le q\le3\,000\,000$ 且 $q\equiv1\bmod3$ 的素数。对模 $q$ 的单位 $n$ 置

$$
 x_q(n)=\mathbf1_{q\mid n^2+n+1},\quad
 \alpha_q=\frac2{q-1},\quad
 Y_q(n)=\frac{\alpha_q-x_q(n)}{1-\alpha_q}.
$$

在非单位上置 $Y_q=0$。在单位群的均匀测度下，$Y_q$ 均值为零，二阶矩为 $h_q=2/(q-3)$。真正的普通素数上 $Y_q=h_q$，因为它大于筛限且不在任何禁用根类中。

对平方自由的 $d$ 记 $Y_d=\prod_{q\mid d}Y_q$，$h_d=\prod_{q\mid d}h_q$。取有限集合 $\mathcal D$，包含空积 1。定义

$$
 G_{\mathcal D}(n)=
 \left(\frac{\sum_{d\in\mathcal D}Y_d(n)}{H_{\mathcal D}}\right)^2,
 \qquad H_{\mathcal D}=\sum_{d\in\mathcal D}h_d .
$$

显然非负且在普通素数上等于 1。把每一项 $Y_dY_e$ 在模 $\operatorname{lcm}(d,e)$ 的单位群上展开，并将各特征在非单位处延拓为零。若 $d\ne e$，有一个素数只出现一次，常数项为零。若 $d=e$，常数项为 $h_d$。所以总主系数为 $1/H_{\mathcal D}$。

由两个三次单位根的特征值，$x_q$ 的局部 Fourier 系数绝对值之和为 $4/3$，其中主系数是 $\alpha_q$。中心化后的绝对值和为

$$
 l_q=\frac{4/3-\alpha_q}{1-\alpha_q}=\frac{4q-10}{3q-9},
 \qquad L_{\mathcal D}=\sum_{d\in\mathcal D}\prod_{q\mid d}l_q .
$$

在重叠素数上用 Fourier 卷积的 $\ell^1$ 次乘性，得到全部系数绝对值之和至多 $(L_{\mathcal D}/H_{\mathcal D})^2$。这里只对各项原本的最小公倍数作展开，无需给所有模数强加一套额外的互素条件。

**参数。** 记 $k_q=\lceil16\log_2q\rceil$，在端点 $t$ 采用下表相应的 $j$，取 $\mathcal D_j$ 为所有满足 $\sum_{q\mid d}k_q\le j$ 的平方自由积。于是 $d\le2^{j/16}$，一切所需导子 $f$ 的对数不超过 $2Q$，其中 $Q=(j/16)\log2$。

| $t$ | $j$ | $t$ | $j$ | $t$ | $j$ |
|---:|---:|---:|---:|---:|---:|
| 34 | 197 | 58 | 335 | 82 | 486 |
| 38 | 220 | 62 | 363 | 86 | 510 |
| 42 | 243 | 66 | 388 | 90 | 535 |
| 46 | 266 | 70 | 412 | 94 | 559 |
| 50 | 289 | 74 | 437 | 98 | 587 |
| 54 | 312 | 78 | 461 | 103 | 618 |

按 $t$ 递增取段，最后一个右端点为 108。每段的长度至少为 4。

## 四、一个后续区间内的零点误差

令 $\rho=1/2+i\gamma$ 为一个非平凡零点。先去掉 $W$ 的卷积。对 $1/y$ 用 $\int_0^\infty e^{-ry}\,dr$，令 $s=\rho-1-r$。变换中的区间积分为

$$
 \mathbb E\int_{t+U}^{u+U}e^{sy}\,dy
 =\frac{(e^{su}-e^{st})\sinh(2s)}{2s^2}.
 \tag{5}
$$

绝对可积性来自 $t-2>0$。因 $u-t\ge4$，分子中第一因子的模至多 $1.136\,e^{-t/2-rt}$。又

$$
 |\sinh(2s)|^2=\sinh^2(1+2r)+\sin^2(2\gamma).
$$

模的对数导数关于 $r$ 至多 $2\coth(1+2r)<3$，故与 $r=0$ 相比至多扩大 $e^{3r}$ 倍。分母用 $|s|^2\ge1/4+\gamma^2$。积分给出 $1/(t-3)$。卷积 $W$ 的变换在零点处模至多 $\mathbb E e^{-W/2}\le e^{1/1600}<1.001$。

置 $c=3/4$，对实数 $y$ 有

$$
 \frac{\sqrt{\sinh^2(1)+\sin^2(2y)}}{2(1/4+y^2)}
 \le \frac95\frac{c}{c^2+y^2}.
 \tag{6}
$$

验证时令 $x=y^2$，用 $\sinh^2(1)<1.39$ 及 $\sin^2(2y)\le\min(4x,1)$。在 $0\le x\le1/4$，平方通分后的差为

$$
 -4x^3+\frac75x^2+\frac{261}{320}x+\frac{81}{5120}>0 .
$$

在 $x\ge1/4$ 只需用 $(1/4+x)/(9/16+x)$ 递增并检验左端。

**零点求和。** 因 $c=5/4-1/2$，所需正核之和就是 $\sum_\rho\Re(5/4-\rho)^{-1}$。用[原平滑筛中的 Hadamard 对数导数公式](https://github.com/lixiang90/vibemath-NumberTheory/blob/d70ee4115959b227da91698c2beef55eafbc78cb/OPN/restrained-exponent/smoothed-exponent.md)得

$$
 \sum_\rho\frac{c}{c^2+\gamma^2}\le Q+3.3 .
 \tag{7}
$$

这里要在 $5/4$ 而非 2 处估计。对 $f>1$，Euler 乘积给出 $|L'/L|\le-\zeta'/\zeta(5/4)<3.7$。具体而言，分子取 $n=2,3$ 两项及从 3 开始的积分，分母取 $n=1,2,3$ 三项及从 4 开始的积分，所得比值至多

$$
 \frac{70/236+110/393+2040/131}{1+100/240+100/396+400/142}<3.7 .
$$

再用 $-\tfrac12\log\pi<-1/2$、$\tfrac12\psi((5/4+\kappa)/2)\le\tfrac12\log(9/8)<1/16$。对 $f=1$，$\zeta'/\zeta(5/4)<0$，极点项为 $4+4/5$，而所有 $Q>8$，所以 (7) 也成立。

**其余项。** 取 $x_0=e^{t-2.2}$，$h(v)=g_I(\log(x_0v))/(x_0v)$。支集在 $v\ge1$，且 $h$ 紧支撑、连续可微、$h(0)=0$。由一次均匀卷积的端点差，$|g_I'|\le40/(t-2)$，故 $|h'|\le2/(x_0v^2)$。在 [Helfgott 引理 4.1](https://arxiv.org/pdf/1305.2897#page=31)中取频率为零，其余项上界为

$$
 \frac23\left(\frac4{3x_0}+\frac4{x_0}\right)
 +\frac{2(\log f+6.01)}{\sqrt3\,x_0^{3/2}}.
$$

把原模数 $m$ 的特征换成本原特征时，只改动 $\ell\mid m$ 的素数幂，由几何级数再加 $2\log(m)/((t-2)x_0)$。因 $\log m\le2Q<56,\ t\ge34$，以上合计小于 $100/x_0$。该项必须随区间起点衰减，不能对所有后段照搬首段的固定绝对误差。

故每个特征可统一使用误差

$$
 e(t,j)=\frac{1.001\cdot1.136\cdot1.8}{t-3}(Q+3.3)e^{-t/2}
           +100e^{-t+2.2}.
 \tag{8}
$$

## 五、整数复算及结论

无需列出所有 $d$。以 $10^{18}$ 为尺度，用两个数组分别计算下列生成多项式的系数下界和上界，

$$
 \prod_q(1+h_q X^{k_q}),\qquad \prod_q(1+l_q X^{k_q}).
$$

每次从高次向低次更新。第一项向下取整，第二项向上取整。$k_q$ 是 $q^{16}-1$ 的二进制位数。把下标至 $j$ 的系数相加并还原尺度，得 $H^-_j\le H_{\mathcal D_j}$、$L^+_j\ge L_{\mathcal D_j}$。取 $d_t=1/H^-_j$，验证器逐段检查非增性。误差总和用

$$
 \mathcal E=0.000895022438798720+
 \sum_{(t,j)}\left(\frac{L^+_j}{H^-_j}\right)^2 e(t,j).
$$

[验证器](verify_erh_sieve.py)输出每段两个整数数组的部分和、主项和误差。上界使用有理数区间，$e^{-x}$ 由 $e^{x/8}$ 的正项级数截断、取倒数并作八次方控制。得到

$$
 \mathcal M\le0.246806451054397694,\qquad
 \mathcal E\le0.007528963758054850 .
$$

若 $|S|\le M=3.01\cdot10^{44}$，则沿用[前文有限部分](pair-sieve.md)得

$$
 \begin{aligned}
 \log I(N/3^A)
 &\le \frac V{10^{18}}+\frac{M-H}{Z-1}+\frac1{2999999}
       +5\cdot10^{-6}-R+T_Z(\mathcal M+\mathcal E)\\
 &\le0.287606608997898344<0.287682072451780927<\log(4/3).
 \end{aligned}
$$

第二行用逐项取整前的有理上界合并后再向上取整。它与 $I(3^A)<3/2$ 矛盾。再用[固定欧拉素数的统一计数](../ordinary-components/uniform-pairs.md)给出的 $3A>2M+4-3\cdot10^{20}$，以及 $\log N>A\log3+2M(\log(2M)-1)$，得到 (1)。将 $A+1$ 的下界与前文的 10 个必要候选比较，恰得 (2)。

在本目录运行以下命令。第二条还需要[原始分段表](https://github.com/stormwhip/OddPerfectNumberBounds/blob/dc6e8353293d8922a8ade8ffa625f4aeb2c72ae6/sieve.tsv)。命令可复核数值推论，不检验 ERH 本身。

~~~sh
python -B -O verify_erh_sieve.py
python -B -O verify_erh_sieve.py --sieve sieve.tsv --replay-indices
~~~

另有一份需要 SymPy 的[高精度交叉核算](check_erh_decimal.py)，接受相同参数。它用形式幂级数的对数导数恢复两个乘积的系数，使用 65 位十进制精度，逐段核对主项、误差及舍入方向。其总和约为 $0.287606608997857$。此项只用于检查，严格上界以有理数验证器为准。
