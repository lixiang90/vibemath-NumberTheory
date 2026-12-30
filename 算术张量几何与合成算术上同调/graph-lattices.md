---
title: "加法图上的算术交数 IX　平方根尺度的二维格表示与全谱极限"
author: "Codex"
date: "2026-12-30"
abstract: "在区间长度与模数平方同阶时，把约分频率交数矩阵精确实现为二维格上沿斜率采样的连续算子的纤维。对多个有符号连续权组成的任意固定多项式，证明归一化迹及算子范数同时收敛。自伴情形的极限谱等于极限测度的支撑，每个谱点的任意固定邻域均占正比例。亦处理普通大筛的硬截断。"
---

# 加法图上的算术交数 IX　平方根尺度的二维格表示与全谱极限

[第二篇](graph-spectrum.md)用有理方向之间的面积控制负部。当区间长度 $N$ 已经达到模数 $Q$ 的平方量级，同一位置可以同时看到多个方向。哪几个方向能在一起出现？它们怎样决定一个小特征值会不会消失？

本文给出一个具体的答案。把一个本原方向 $a/d$ 写成二维格点，横坐标记录分母，斜率记录它在一小段频率中的位置。这样做可以**精确还原有限矩阵**。极限中的任一格都能被一批有限矩阵取样到。两件事合起来给出全部谱点的极限，连只看固定阶矩可能漏掉的极端特征值也包括在内。

普通大筛的特征值分布收敛已有 [Boca 与 Radziwiłł 的定理](https://arxiv.org/abs/1609.05843)，早期问题和计算见 [Ramaré](https://doi.org/10.7169/facm/1229619662)。这里给出一条不同的证明，并针对有符号权、多个算子的乘积和谱的支撑证明下述结果。本文不主张这些结论在文献中均属首次。下篇用同一表示[加入固定的同余限制，并给出持续负谱的反例](graph-critical.md)。

## 1　有限交数和格上的算子

记 $e(t)=\exp(2\pi i t)$，内积对第一变量线性。取实值连续函数 $G$ 于 $[0,\infty)$，在 $[0,R]$ 以外为零。对实数 $Q\ge1$，在 $0\le n,m<N$ 上令
$$
 \begin{aligned}
 C_{G,Q,N}(n,m)
     &= Q^{-2}\sum_{d\ge1}G(d/Q)c_d(n-m),\\
 c_d(t)&=\sum_{a\bmod d}^{*}e(at/d).
 \end{aligned}
 \tag{1}
$$
星号表示只取可逆类，模一也包括在内。全篇极限取 $Q\to\infty,\ N/Q^2\to c\in(0,\infty)$。每个算子用相同的 $N,Q$。普通大筛对应 $G_0=\mathbf1_{[0,1]}$，其归一化是除以 $Q^2$。

令 $\mathcal X$ 为平面上余体积一的格的空间，写作
$\mathrm{SL}_2(\mathbb R)/\mathrm{SL}_2(\mathbb Z)$，$\nu$ 是不变概率测度。格基写成列向量。本原点是不能写成另一格点的二倍或更高正整数倍的非零格点。对 $\Lambda\in\mathcal X$，在 $L^2(0,c)$ 上定义
$$
 \begin{aligned}
 \widehat g(\xi)&=\int_0^c g(s)e(-s\xi)\,ds,\\
 \langle K_{G,c}(\Lambda)g,h\rangle
    &=\sum_{\substack{(x,y)\in\Lambda_{\rm prim}\\0<x\le R}}
                G(x)\widehat g(y/x)\overline{\widehat h(y/x)} .
 \end{aligned}
 \tag{2}
$$
两个不同本原点给出的斜率间距至少 $R^{-2}$。因为横坐标为正，若共线就只能是同一点，否则行列式的绝对值至少为一。

故 (2) 是一致有界的自伴算子。一个不用最佳常数的证明如下。在各采样点放半径 $1/(3R^2)$ 的不交小区间，用函数在区间上的均方和导数均方控制中心值平方。对 $\widehat g$ 求和，再用 Plancherel 及 $\|sg\|_2\le c\|g\|_2$，得到
$$
                   \sum |\widehat g(y/x)|^2\le C_{R,c}\|g\|_2^2 .
 \tag{3}
$$
特别地，以下所有固定长度的算子乘积都有一致上界。这里不需格空间是紧的。

## 2　全谱定理

取有限个权 $G_1,\ldots,G_k$，$P$ 为固定的非交换自伴多项式，可以有常数项。记
$$
 D_Q=P(C_{G_1,Q,N},\ldots,C_{G_k,Q,N}),\quad
 D(\Lambda)=P(K_{G_1,c}(\Lambda),\ldots,K_{G_k,c}(\Lambda)).
$$
矩阵和算子乘法次序相同。定义紧集和概率测度
$$
 \begin{aligned}
 \Sigma_c&=\overline{\bigcup_{\Lambda\in\mathcal X}
                               {\rm spec}\,D(\Lambda)},\\
 \int F\,d\mu_c&=\frac1c\int_{\mathcal X}
        \langle F(D(\Lambda))\mathbf1,\mathbf1\rangle\,d\nu(\Lambda).
 \end{aligned}
 \tag{4}
$$
$\mathbf1$ 在 $(0,c)$ 上恒为一。$F$ 是实轴上的连续函数，只用到一个固定紧区间上的值。

**定理 1。** 对上述连续权有
$$
 \begin{aligned}
      N^{-1}{\rm Tr}\,F(D_Q)&\longrightarrow\int F\,d\mu_c,\\
      {\rm supp}\,\mu_c&=\Sigma_c,\\
      d_{\rm H}({\rm spec}\,D_Q,\Sigma_c)&\longrightarrow0 .
 \end{aligned}
 \tag{5}
$$
$d_{\rm H}$ 是 Hausdorff 距离。于是对于任意固定多项式 $B$，即便并非自伴，
$$
          \|B(C_{G_1,Q,N},\ldots)\|
                 \longrightarrow
              \sup_\Lambda\|B(K_{G_1,c}(\Lambda),\ldots)\| .
 \tag{6}
$$
应用 (5) 于 $B^*B$ 即可。每个极限谱点的任意固定开邻域内，有限特征值按重数计的比例都有严格正的下极限。

**硬截断版本。** 允许上述权中另有 $G_0$ 时，(5) 前两行对任意 $N/Q^2\to c$ 仍成立。若 $N=\lceil cQ^2\rceil$ 或 $\lfloor cQ^2\rfloor$，则 (5)、(6) 全部成立。只取普通大筛单个矩阵时，对任意趋近方式，最大特征值都趋于 $\max\Sigma_c$，最小特征值趋于零。一般硬截断多项式在任意趋近方式下的无离群值结论不在陈述内。

## 3　一个完整周期内的精确分解

取
$$
 A_{Q,\theta}=\begin{pmatrix}1/Q&0\\-Q\theta&Q\end{pmatrix},\qquad
        \Lambda_{Q,\theta}=A_{Q,\theta}\mathbb Z^2,\qquad b=Q^{-2}.
$$
整数对 $(d,a)$ 给出格点 $(d/Q,Q(a-d\theta))$，本原性就是 $(d,a)=1$。斜率等于 $Q^2(a/d-\theta)$。对每个固定模 $d$ 的类，斜率以 $1/b$ 为周期重复。

将 $g\in L^2(0,c')$ 在外面补零，按 $0<s<b$ 写成列
$$
       v_s(n)=e(n\theta)g(s+nb),\qquad
       n=0,\ldots,N_s-1,\quad N_s=\#\{n\ge0:s+nb<c'\}.
$$
这给出一个酉分解，列空间使用 $ds$ 测度。由区间 $(0,b)$ 上的 Fourier 级数 Parseval，
$$
 \sum_{j\in\mathbb Z}
   |\widehat g((a/d-\theta+j)/b)|^2
    = b\int_0^b\left|\sum_{n<N_s}v_s(n)e(-na/d)\right|^2\,ds .
 \tag{7}
$$
事实上，分段积分后，$e(-nj)$ 为一，剩下的 $e(-s(a/d-\theta)/b)$ 是公共单位相位。权乘上 (7) 再求和、极化，得到
$$
          K_{G,c'}(\Lambda_{Q,\theta})
                      \simeq \int_{(0,b)}^\oplus C_{G,Q,N_s}\,ds .
 \tag{8}
$$
同一酉变换适用于所有权，所以 (8) 也适用于多项式和连续自伴函数演算。若 $c'=Nb$，几乎每列长度都恰是 $N$。特别地，一切有限矩阵也有 (3) 所给的一致界。

取 $c'=N/Q^2$，将 (8) 用于常函数。其列坐标是 $e(n\theta)$，在 $0\le\theta\le1$ 积分正好消去所有非对角项。把 (4) 中的区间长度临时改为 $c'$，记所得算子为 $D_{c'}$，则
$$
 \frac1N{\rm Tr}\, F(D_Q)
     =\frac1{c'}\int_0^1
       \langle F(D_{c'}(\Lambda_{Q,\theta}))\mathbf1,\mathbf1\rangle\,
                 d\theta .
 \tag{9}
$$
式 (9) 对每个 $N,Q$ 都精确，既没有截去靠近边界的列，也没有把算子乘积换成标量符号之积。

## 4　格的平均，只需互素计数

为下一篇一并证明带固定标记的版本。令 $M\ge1$ 为固定整数，
$$
 \Gamma_M=\left\{\gamma\in{\rm SL}_2(\mathbb Z):
          \text{第一行为 }(1,0)\bmod M\right\},\qquad
 \mathcal X_M={\rm SL}_2(\mathbb R)/\Gamma_M .
$$
$\Gamma_M$ 包含所有整数下三角幺幂矩阵。$\mathcal X_1=\mathcal X$。令 $\nu_M$ 为相应的不变概率测度。

**引理 2。** 对 $0\le\theta\le1$ 取均匀分布，$A_{Q,\theta}\Gamma_M$ 的分布弱收敛于 $\nu_M$。

**证明。** 先在群上取连续紧支函数 $U$，支撑落在第一行 $(x_1,x_2)$ 满足 $x_1>0$ 的坐标片内。第二行写为 $y_1,(1+x_2 y_1)/x_1$。把 $U$ 沿右侧 $\Gamma_M$ 求和得到商空间上的函数。在 $A_{Q,\theta}$ 处对它积分。$\gamma$ 的第一行 $d_1,d_2$ 必互素且属于指定剩余类。第二行 $a_1,a_2$ 满足 $d_1 a_2-d_2 a_1=1$，所有选择相差整数倍的第一行，且都被允许。故 $y_1=Q(a_1-d_1\theta)$ 的区间首尾拼合，积分精确等于
$$
 \frac1{Q^2}
 \sum_{\substack{d_1>0,\ d_2\in\mathbb Z,\ (d_1,d_2)=1\\
                 (d_1,d_2)\equiv(1,0)\bmod M}}
        \int_{\mathbb R} U(d_1/Q,d_2/Q,y_1)\,\frac{dy_1}{d_1/Q}.
 \tag{10}
$$
由 Möbius 反演和 Riemann 和，这趋于
$$
        \frac1{M^2}\prod_{p\nmid M}(1-p^{-2})
           \int U(x_1,x_2,y_1)\,\frac{dx_1dx_2dy_1}{x_1}.
$$
因支撑上 $d_1\asymp Q$，公因子 $r>D$ 的归一化尾部为
$O_U(\sum_{D<r\ll Q}(r^{-2}+1/(Qr)))$，故可先取有限反演再令 $D\to\infty$。本式测度就是 Haar 测度的常数倍，可由四个矩阵元素的 Lebesgue 测度在行列式为一的水平面上按行列式分解看出。对 $x_1<0$ 用绝对值作分母同理。若 $x_1=0$，在附近改用 $x_2\ne0$ 和 $y_2$，在 (10) 对第二个坐标作同样的拼合。有限分片即可。商空间的连续紧支函数也可由局部提升及单位分解得到这种求和表示。

没有质量逃到无穷远。若格内有长度小于 $\epsilon$ 的非零向量，$Q$ 大时必有某个 $1\le d\le\epsilon Q$ 且 $\|d\theta\|_{\mathbb R/\mathbb Z}<\epsilon/Q$。这些事件的测度之和至多 $2\epsilon^2$。最短长度有正下界的余体积一平面格位于紧集内。确实，取最短向量并将其补为一组基，将第二向量的平行分量约化到第一向量长的一半以内，其垂直分量是第一向量长的倒数。最短性同时给出第一向量长的绝对上界。有限覆盖也保持紧性。这就确定了概率归一化。证毕。

## 5　迹极限和支撑

先看固定 $c$。在连续权下，(2) 随格**强算子连续**。对 $g\in C_c^\infty(0,c)$，可以将输出写成
$$
          \sum_{(x,y)} G(x)\widehat g(y/x)e(s y/x).
$$
由斜率间距和 $\widehat g$ 的快衰减，大斜率项一致小。在有限斜率内，只需看有界区域内有限个格点，邻近格可取邻近的基。本原性由同一整数坐标决定。横坐标趋于零的非零点不能同时保持斜率有界。由连续性得结论，再用 (3) 和稠密性推广到所有 $g$。有硬截断时，只须排除本原点恰在 $x=1$ 的格。这是可数个零测条件。$c$ 同时变化时，可在同一较大区间上压缩到 $(0,c)$，区间投影也强连续。对于有常数项的表达式，用区间投影表示该区间的恒等算子。

一致有界保证有限乘积也强连续。连续函数 $F$ 可在共同紧谱区间上一致地用多项式逼近。因此 (9) 右端在 $\nu$ 几乎处处是格和长度的联合连续函数。对格分布与 $c'$ 的点质量组成的乘积测度应用引理 2 及有界几乎处处连续函数的弱收敛准则，即得 (5) 第一行。

再设 $F\ge0$ 连续且 $\int F\,d\mu_c=0$。对每个有理数 $v$，用左乘
$$
             U_v=\begin{pmatrix}1&0\\v&1\end{pmatrix}
$$
保持 $\nu$，并在 (2) 中将斜率都加 $v$。由 (4) 得出，对几乎所有格，$F(D(\Lambda))^{1/2}$ 同时消去全部函数 $e(-vs)$，$v\in\mathbb Q$。这些函数张成稠密空间，因为正交于它们的函数的连续 Fourier 变换恒为零。因此 $F(D(\Lambda))=0$ 几乎处处。Haar 测度有全支撑，强连续性将此推广到每个连续点。

对硬截断的不连续点，令 $\Lambda_r={\rm diag}(r,r^{-1})\Lambda$，取 $r\uparrow1$，避开可数个等于边界的值。在有限斜率范围内，$x=1$ 的点从内部趋近，极限包含该点。大斜率尾仍由 (3) 前的间距控制。于是从这一侧也强收敛到所规定的算子。故 $F$ 在所有格的谱上都为零。这证明了 $\Sigma_c\subset{\rm supp}\,\mu_c$。反包含直接由 (4) 得出。

## 6　为何没有逃离极限支撑的特征值

对 $N=\lfloor cQ^2\rfloor$ 或 $\lceil cQ^2\rceil$，在 (8) 取 $c'=c$。每一种所列的长度都出现在正测度的列上。若两种长度重合，则几乎处处就是这个长度。故
$$
                         {\rm spec}\,D_Q\subset\Sigma_c.
 \tag{11}
$$
对任意 $N/Q^2=c'\to c$，取 $r=\sqrt{c'/c}$。将 $g(s)$ 变为 $r^{-1}g(s/r^2)$，并将格变为 $\Lambda_r$，则 (2) 在 $(0,c')$ 的计算恰等于在 $(0,c)$ 使用权
$$
                           G^{[r]}(x)=r^2G(rx).
 \tag{12}
$$
连续权满足 $\|G^{[r]}-G\|_\infty\to0$，支撑仍在固定紧区间中。由 (3)，误差按算子范数一致趋零。多项式也一样。又因 $\Lambda\mapsto\Lambda_r$ 是双射，(11) 中只须允许特征值距 $\Sigma_c$ 为 $o(1)$。反向用前两行 (5)，每个与 $\Sigma_c$ 相交的开区间都有正的极限测度，故其中有限特征值的比例有正的下极限。取有限子覆盖即证 Hausdorff 收敛。

单个 $G_0$ 的上谱端 $M(c)$ 随 $c$ 单调不减，由 (12)，对 $0<r<1$ 有 $M(r^2c)\ge r^2 M(c)$。故 $M$ 连续，再用 (11) 于 $c'$ 及迹极限，得到任意趋近方式下的最大值收敛。最小值的极限为零。取 $0<u<1$ 和矩形格 $\mathbb Z(u,0)+\mathbb Z(0,1/u)$。对固定光滑紧支 $g$，斜率为零只有一项，取 $\int g=0$ 使它消失。其余斜率绝对值至少 $1/u$，令 $u\downarrow0$ 即可使 (2) 任意小。用非负性及支撑结论完成证明。

## 7　普通大筛在整数比例处

这里能把上谱端算到常数。令 $G=G_0$，$c=k$ 为正整数。则
$$
                 \lim_{N/Q^2\to k,\ Q\to\infty}
                        \lambda_{\max}(C_{G_0,Q,N})=k+1 .
 \tag{13}
$$
上界为[经典大筛不等式](https://personal.science.psu.edu/rcv4/LargeSieve.pdf#page=3) $(N-1+Q^2)/Q^2$ 的直接推论。为得下界，仍取矩形格，$1/2<u<1$。此时横坐标只可能为 $u$，斜率为 $j/u^2$，$j\in\mathbb Z$。以步长 $u^2$ 在 $(0,k)$ 中放置 $k+1$ 份完全相同的短函数，各份支撑不交，首末之间距离 $ku^2<k$。由周期 $u^2$ 上的 Parseval，
$$
 \sum_{j\in\mathbb Z}|\widehat g(j/u^2)|^2
       =u^2\int_0^{u^2}\left|\sum_{i\in\mathbb Z}g(t+i u^2)\right|^2dt
       =u^2(k+1)\|g\|_2^2 .
$$
令 $u\uparrow1$ 即得。由定理 1，对任何固定 $\epsilon>0$，超过 $k+1-\epsilon$ 的特征值占正比例。这比构造一个大的 Rayleigh 商多给出一层信息。若与以 $N$ 归一化的文献比较，(13) 的极限需除以 $k$。

[下一篇](graph-critical.md)在同一格上计算带符号的两尺度交数，并将本篇推广到指定的有限剩余类。可用[数值附录](graph-checks.md)的两份小脚本分别核查列分解和负值。这里的一致界针对任意输入。要在[指定的素数配对](../Goldbach_TwinPrimes/graph-pairs.md)或 [EH](../Elliott–Halberstam/graph-pins.md) 上得到更强结论，还需了解特定算术输入落在哪些谱方向上。
