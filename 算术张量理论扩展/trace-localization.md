---
title: "迹类剖面的统一采样定理与局部化"
author: "Codex"
date: "2027-01-01"
abstract: "在全标记塔上，对每个固定时间带把调和算子的迹范数双向比较到连续带权 Fourier 范数。常数与群型和层无关。由显式公式构造权，证明光滑柱截断和逐点乘积保持可容许性。"
---

# 迹类剖面的统一采样定理与局部化

## 一条边能否分成几份

一条图的剖面 $P$ 可以是连续函数，只要它在一次调和空间上的平均 $A(P)$ 是迹类。若剖面支撑落在两个开窗的并里，能否把它切成两份，各自仍是迹类？这正是[多条边共用同一位置对](repeated-support.md)时的一个困难。迹范数最初只控制一组离散频率，而截断在频率上是连续卷积。

下面证明一个对全塔一致的采样估计。所用算术输入是[曲线第 I 篇的显式公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L17605-L17639)及[第 IV 篇的谱块公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2976-L2989)。加权 Fourier 代数的通常背景可参见[紧群上的 Beurling–Fourier 代数](https://arxiv.org/abs/1103.4063)。这里要确定的是由这条曲线本身给出的权，并证明离散和连续两种读法等价。

## 一、主定理

写 $Z=\mathbb R\times K$，$P\in C_c(Z)$，取中心化 $F(x,g)=e^{x/2}P(x,g)$。用
$$
 F_\rho(t)=\int F(x,g)e^{itx}\rho(g)^{-1}\,dx\,dg,\qquad
 N_\rho=\sum_t m_\rho(t)\delta_t,\qquad d_\rho=\dim\rho .
$$
每个连续不可约群型 $\rho$ 在某个标记 Lie 层上读取。用原文的 $R_\rho$ 表示显式公式中的实密度，勿与运动倍率混淆。定义
$$
 A_\rho(t)=1+R_\rho(t)-2\Psi(1/2)
       =1+C_\rho+2\int_0^\infty
       (1-\Re(e^{-ity}v_\rho(y)))w(y)\,dy .
 \tag{1}
$$
此处 $A_\rho(t)$ 是正实数，和算子 $A(P)$ 用下标区分。$v_\rho$ 是紧群上共同概率律对归一化特征标的平均，$C_\rho$ 可用[零时间正测度的极限](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L17385-L17396)计算。这些量在时间分裂相容的提升下不变。也可直接由显式公式及接触律的相容性读取。

**定理 1。** 对每个 $T>0$，所有时间支撑在 $[-T,T]$ 中的连续紧支撑剖面都满足
$$
 \boxed{\displaystyle
  \|A(P)\|_1
      =\sum_\rho\int\|F_\rho(t)\|_1\,dN_\rho(t)
      \ \asymp_T\
       \sum_\rho d_\rho\int_\mathbb R
                   A_\rho(t)\|F_\rho(t)\|_1\,dt .}
 \tag{2}
$$
两边可同时无穷。矩阵范数为奇异值之和。常数与群型、维数和层无关。右侧除以 $2\pi$ 记作 $\|F\|_A$。

**推论 2。** 可容许剖面构成逐点乘法的代数。用任一光滑紧支撑柱函数相乘仍然可容许。对相对紧开集 $U$ 写
$$
 \mathcal V(U)=\{P:\|A(P)\|_1<\infty,\ P\in C_c(Z),\
                                     \operatorname{supp}P\subset U\}.
$$
则有限并取向量空间和，有限交取向量空间交。固定时间带时，迹范数控制一致范数。时间带允许稍作放大时，光滑柱剖面在迹范数中稠密。

## 二、算术权的三个估计

令 $\mu_\rho=N_\rho/d_\rho$。以下一切常数对 $\rho$ 一致。

**引理 3。** 有

（1）$A_\rho\ge1$ 且 $|A_\rho(t+u)-A_\rho(t)|\ll\log(2+|u|)$。

（2）对任意 $b>0$，存在 $c_b,M_b>0$，使 $A_\rho(t)\ge M_b$ 时
$$
       \mu_\rho((t-b,t+b))\ge c_b A_\rho(t).
 \tag{3}
$$
另有 $\mu_\rho([t-1,t+1])\ll A_\rho(t)$。

（3）$\log(2+|s-t|)\ll A_\rho(s)+A_\rho(t)$。

**证明。** 第一条为[密度变差界](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L17691-L17719)。由显式公式，对任一固定实 Schwartz 函数 $q$，其逆 Fourier 变换光滑紧支撑时，
$$
 \int q(u-t)\,d\mu_\rho(u)
        =\frac{A_\rho(t)}{2\pi}\int q(u)\,du+O_q(1).
 \tag{4}
$$
确实，平移频率只在时间上乘相位，极点项一致有界。素数项只有固定的有限项，归一化后每个特征标贡献的模至多一。密度积分的平移误差由第一条控制。取在 $[-1,1]$ 上大于一的非负平方测试得上界。作下界时取实偶光滑紧支撑函数的非零 Fourier 变换 $f$，以
$$
                    q(u)=(b^2-u^2)f(Lu)^2
$$
为测试。$L$ 足够大时其积分为正。除以正的最大值后 $q\le\mathbf1_{(-b,b)}$，得 (3)。

对第三条，令 $g$ 按 $v_\rho(y)$ 的共同概率律取值，使用归一化 Hilbert–Schmidt 范数。两个酉矩阵 $e^{-isy}\rho(g),e^{-ity}\rho(g)$ 之差的范数等于 $|1-e^{-i(s-t)y}|$。分别减单位后用平方三角不等式，积分得
$$
 2\int_0^\infty(1-\cos((s-t)y)) w(y)\,dy
                  \le 2(A_\rho(s)+A_\rho(t)).
$$
左边由[标量密度渐近](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L17721-L17730)为 $\log(2+|s-t|)+O(1)$。证毕。

因此即使某个群型有一段低密度区，这一段的直径也有只依赖于密度门槛的上界。我们无需它靠近频率零。

## 三、一个一致的采样引理

取任一有限维赋范空间值函数 $f$，它是时间支撑在 $[-T,T]$ 的有限测度的 Fourier 变换。以下记 $A=A_\rho,\ \mu=\mu_\rho$。

**引理 4。** 有
$$
                \int\|f\|\,d\mu\asymp_T\int A(t)\|f(t)\|\,dt .
 \tag{5}
$$
常数也与赋范空间无关。

**证明。** 选光滑紧支撑时间函数，在 $[-T,T]$ 的邻域恒为一。其 Fourier 变换除以 $2\pi$ 记为 $\phi$，则 $f=\phi*f$。引理 3 的单位区间上界和权的变差界给
$$
                 \int|\phi(t-u)|\,d\mu(t)\ll_T A(u).
$$
用 Fubini 即得 $\le$。

先证另一个方向允许一项局部误差。给 $L\ge1$，令
$$
   A_L(t)=A(t)(1+|t|/L)^{-3},\qquad I_L=\int A_L\|f\|.
$$
由于 $f$ 有界，$I_L$ 有限。$A_L(t)/A_L(u)\ll (1+|t-u|)^4$ 对 $L$ 一致。因此由 $f'=\phi'*f$，
$$
                  \int A_L\|f'\|\le C_T I_L .
$$
用长 $a\le1$ 的区间分割实轴。若区间 $J$ 的中心 $s$ 有 $A(s)\ge M_{a/2}$，则由 (3) 在区间内部按 $\mu$ 作概率平均，用基本微积分得
$$
      \int_J A_L\|f\|
       \le C_a\int_{\operatorname{int}J}\|f\|\,d\mu
                     + C a\int_J A_L\|f'\| .
$$
最后的 $C$ 为绝对常数，因为单位区间上的权相比有统一界。先取 $a$ 使 $C a C_T<1/2$。余下的区间上 $A\le M$，其中 $M$ 只依赖于 $T$。由引理 3，它们的并 $E$ 的直径有统一上界。求和、吸收、令 $L\to\infty$ 得
$$
         I=\int A\|f\|\le C'_T
                       \left(\int\|f\|\,d\mu+\sup_E\|f\|\right).
 \tag{6}
$$
空集上的上确界取零。特别地，离散读数有限时 $I$ 必有限。

若 (5) 的下界失效，取一列反例令 $I=1$ 且离散读数趋于零。由 (6) 可取 $s_j$ 使 $A_j(s_j)\le M$ 且 $\|f_j(s_j)\|\ge c_T>0$。取范数一的线性泛函 $\ell_j$ 在该点取到此范数，令 $g_j(z)=\ell_j f_j(z+s_j)$。由 $\int\|f_j\|\le1$，Fourier 反演使原时间测度有范数至多 $1/(2\pi)$ 的连续密度。于是
$$
                   |g_j(z)|\le (T/\pi)e^{T|\Im z|}.
$$
抽取局部一致收敛子列，极限 $g$ 是指数型整函数且 $g(0)\ne0$。

任取 $b>0$。由引理 3 的第三条，当 $|u|$ 超过只依赖 $b,T$ 的界后，$A_j(u+s_j)\ge M_b$。于是平移后的每个区间 $[u-b,u+b]$ 都有一致正的采样质量。若 $g$ 在该闭区间无零点，局部一致收敛就与离散读数趋零矛盾。因此每个这样的区间都有零点。在正半轴取互有间隙的这些区间，再让 $b$ 任意小，零点个数除以半径无界。另一方面在半径加倍的圆盘上用 Jensen 公式及上面的指数界，零点个数至多为半径的常数倍。矛盾，证毕。

逐个矩阵应用引理 4，由迹范数的谱块公式求和即证定理 1。这个证明没有把固定群型的频率渐近直接对所有群型求和。

## 四、乘法与切分

若 $\pi$ 是 $\rho\otimes\sigma$ 的不可约分量，则
$$
                  A_\pi(t+s)\le2(A_\rho(t)+A_\sigma(s)).
 \tag{7}
$$
这里需要对每个分量分别估计。对两个酉矩阵 $U,V$，正算子序下
$$
 |1-U\otimes V|^2\le
             2|1-U|^2\otimes1+2\,1\otimes|1-V|^2 .
$$
先对零时间的共同中心测度 $\eta_n/2$ 积分并取极限。再取 $U=e^{-ity}\rho(g),V=e^{-isy}\sigma(g)$，对共同概率及 $w(y)\,dy$ 积分。概率可先取共轭平均，不改变任何归一化特征标积分。两种积分在每个不可约群型上都是标量，限制到 $\pi$ 即得 (7)。此处使用的是[上游张量估计的正测度证明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L17732-L17738)，加上正算子的压缩。

由 Fourier 反演，$\|F\|_\infty\le\|F\|_A$。对有限多个群型、可积 Fourier 矩阵，展开
$$
 F(x,g)=\sum_\rho\frac{d_\rho}{2\pi}
            \int e^{-itx}\operatorname{Tr}(F_\rho(t)\rho(g))\,dt .
$$
两个矩阵系数相乘使用张量矩阵。按不可约分量取对角块后，各块的迹范数之和至多为原矩阵迹范数，因为删除非对角块可由对角符号共轭平均实现。同型各副本再求和也不增此界。由 (7)、$A\ge1$ 以及张量矩阵的迹范数乘法性得到
$$
                     \|FH\|_A\le4\|F\|_A\|H\|_A .
$$
用截断 Fourier 展开逼近，此式延至全部有限范数的函数。极限由一致收敛识别。对连续紧支撑输入，有限范数时反演由各个群型上的普通反演及 Peter–Weyl 唯一性给出。

说明每个光滑柱函数有有限范数。只需在定义它的一个紧 Lie 层上证明。取双不变 Laplace 算子，非负特征值记为 $\lambda_\rho$。在单位附近 $1-\Re z_\rho(g)\ll\lambda_\rho\,\operatorname{dist}(g,1)^2$，其中 $z_\rho$ 为归一化特征标。这由沿测地线积分及各李代数方向的导数平方和为 $\lambda_\rho$ 得到。群有多个连通分量时，在单位邻域外用界二。由[原点的二阶可积性和 Hessian 项](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L17374-L17387)得 $C_\rho\ll 1+\lambda_\rho$。非零时间积分在零附近也用同一二阶界，在远处用 $w$ 的可积尾部。因此
$$
                 A_\rho(t)\ll 1+\lambda_\rho+\log(2+|t|).
$$
这里在零附近用到[接触律的分解](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L17642-L17653)，即群上的平均乘 $w(y)\,dy$ 为非零时间接触的连续部分。

对光滑柱函数先施 $1+\Delta$，再对时间任意次分部积分。所得紧群卷积核的迹范数随频率快速衰减。具体地，在有限坐标片上用光滑分割把核写为紧支撑光滑核的有限和，吸收光滑体积密度后，逐片在两份坐标方盒上作 Fourier 展开。核系数绝对和受有限阶导数上界控制，每一项是迹范数有统一界的秩一算子。由紧群正则表示分解，此迹范数就是各矩阵迹范数乘 $d_\rho$ 的和。这证明所需可积性。

故任一光滑柱截断可乘到 $F$ 上。两份中心化的函数相乘后再乘一个在共同时间带上等于 $e^{-x/2}$ 的光滑截断，得到 $PQ$ 的中心化。对有限开覆盖，在紧支撑附近取光滑柱分割即可。可取有限多个支撑在各开集内的非负柱函数使其和在目标紧集上为正，再用一个光滑函数在此和的相应范围内实现倒数。由此得并交规则。最后用时间小支撑光滑近似单位及紧群上有限型非负近似单位卷积 $F$。各矩阵逐点收敛且迹范数受原矩阵控制，由支配收敛得 $A$ 范数收敛，去中心化并用 (2) 得所称稠密性。$\square$

[重边的最低支撑群](repeated-support.md) · [循环与动机导读](motives.md)
