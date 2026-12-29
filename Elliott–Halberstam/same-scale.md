---
title: "从素数分布到因子分拆 XIV　在原尺度用共同零点窗口检验 EH"
author: "Codex"
date: "2026-12-29"
abstract: "给出无 GRH 的双向转移，保持原有 X、端点最大值和模数上限，允许移动上限。给出逐模平凡界及稀疏检验所需的大筛二次矩。"
---

# 从素数分布到因子分拆 XIV　在原尺度用共同零点窗口检验 EH

[零点系列第十四篇](../zeros-exact-distribution/two-strip-weight.md)构造了一个 Mellin 变换，在两条带上有不同的上界。本篇证明如何把它用于 EH。受 [Pouly 的共同窗口预印本](https://hexagonmath.org/pdf/2612.05418v2) 启发，我们把所有模数、所有剩余类放在同一个高度窗口里。这里的条件专门为在原尺度上取最大端点而选，允许窗口半宽为 $O(\log\log X)$。证明不使用该预印本的定理。

## 1　要检验的有限和

令 $L=\log X,\ \ell=\log L$。取任意最终非降的模数上限 $Q_*(X)$，满足
$$
       \sqrt X\le Q_*\le Xe^{-\ell^2},
      \qquad D=\log(X/Q_*),\qquad Q_0=\sqrt X e^{-\ell^2}.
$$
固定 $C\ge10$，取零点系列第十四篇式 (1)–(3) 的 $F=F_{X,D,C}$、$W$ 及半宽度
$$
                     T=\frac1\pi\log\frac{1024 L}{\sqrt{D\ell}} .
$$
$W$ 为 $F$ 的逆 Mellin 变换。对固定 $B>0$，设 $\mathcal T_B=\{j/L:j\in\mathbb Z,\ |j|\le L^{B+1}\}$。各模 $q>Q_0$ 及 $t\in\mathcal T_B$ 上，定义
$$
 \begin{aligned}
     Z_\chi(t)&=-\sum_{|\gamma-t|\le T}X^\rho F(\rho-it),
                    &&\chi\bmod q\text{ 本原},\\
     Z_\chi(t)&=0,&&\chi\text{ 非本原},\\
     P_q(a,t)&=\frac1{\varphi(q)}\sum_{\chi\bmod q}
                                  \overline{\chi(a)} Z_\chi(t).
 \end{aligned}
 \tag{1}
$$
$\rho=\beta+i\gamma$ 为该特征的非平凡零点，按重数计，窗口两端都包括在内。没有预先限制 $\beta$。

**定理 1。** 下列条件等价。

**端点估计。** 对每个固定 $A>0$ 有
$$
       \sum_{q\le Q_*}\max_{(a,q)=1}\sup_{1\le y\le X}
            \left|\sum_{\substack{n\le y\\ n\equiv a\bmod q}}\Lambda(n)
                         -\frac y{\varphi(q)}\right|\ll_A XL^{-A}.
 \tag{2}
$$
**零点估计。** 对每个固定 $C\ge10,\ B,A>0$ 有
$$
    \boxed{\displaystyle
      \max_{t\in\mathcal T_B}
           \sum_{Q_0<q\le Q_*}\max_{(a,q)=1}|P_q(a,t)|
                            \ll_{A,B,C} XL^{-A}.}
 \tag{3}
$$

因此对 $Q_*=X^{1-\epsilon}$，任意固定 $0<\epsilon<1/2$，可以用半宽
$(\ell-\log\ell)/(2\pi)+O_\epsilon(1)$ 检验**同一指数**。也可取 $Q_*=Xe^{-\ell^2}$，此时 (2) 是强于普通 EH 的移动上限命题。固定一次所求精度后，只需一组充分大的有限参数。窗口中心的最大值放在模数和外面，类的最大值仍在里面。

## 2　真素数权的表示及两个上界

令 $g_q=\varphi(q)$，$q>1$，记
$$
   K_q(a,n)=\frac1{g_q}\sum_{\chi\bmod q}^*
                            \overline{\chi(a)}\chi(n)
    =\mathbf1_{(n,q)=1}\sum_{\substack{d\mid q\\n\equiv a\bmod d}}
                          \mu(q/d)\frac{\varphi(d)}{g_q}.
$$
记 $A_q(y,a)=\sum_{n\le y}\Lambda(n)K_q(a,n)$。直接按 $d$ 计数，对长度 $V$、右端点至多 $N$ 的正数区间 $\mathcal I$ 有
$$
    \max_a\sum_{n\in\mathcal I}\Lambda(n)|K_q(a,n)|
        \ll (1+V/q)\tau(q)L\log(2N).
 \tag{4}
$$
本原与全部特征的转移用[第五篇式 (10)](https://lixiang90.github.io/vibemath-NumberTheory/Elliott%E2%80%93Halberstam/articles/one-zero.html)。为明确量词，置 $A_1(y)=\psi(y)-y$，则 (2) 中的误差为
$\sum_{d\mid q}\varphi(d) A_d(y,a)/\varphi(q)+O(L^2)$，只需补上整除 $q$ 的素数幂。两向约数反演后，对模数求和只相差 $O(L)$ 的乘子和 $O(Q_*L^3)$ 的加性损失。$q\le Q_0$ 的最大误差之和由 Bombieri–Vinogradov 定理处理。因此 (2) 等价于大导子上 $\sum_q\max_{a,y}|A_q(y,a)|\ll_A XL^{-A}$，要求全部精度。

**引理 1。** 对 (1) 中的每个本原特征，
$$
       Z_\chi(t)=\sum_{n\ge1}\Lambda(n)\chi(n)
                    e^{-it\log(n/X)}W(n/X)+O_{B,C}(e^{D/4}).
 \tag{5}
$$
令 $Q/2<q\le Q,\ Q_0<q\le Q_*$，以下 $\sum_{q\sim Q}'$ 取此交集。某个只依赖固定参数的 $K$ 使
$$
 \begin{aligned}
      \max_{a,t}|P_q(a,t)|&\ll (X/q)\tau(q)L^K,\\
      \sum_{q\sim Q}'\frac1{g_q}\sum_{\chi\bmod q}
                         \max_{t\in\mathcal T_B}|Z_\chi(t)|^2
                     &\ll \frac{(Q^2+X)X}Q L^K .
 \end{aligned}\tag{6}
$$

**证明。** 右边的素数和是
$$
   \frac{X^{it}}{2\pi i}\int_{\Re s=1+\epsilon_0}
             -\frac{L'}{L}(s+it,\chi)X^s F(s)\,ds,\qquad
                        \epsilon_0=1/1000 .
$$
移至 $-\epsilon_0$。非平凡零点给出负号和 $X^\rho$，偶特征在零处另有 $O(e^{D/5})$。新线上函数方程和绝对收敛的 Euler 级数给对数导数界 $\ll_{\epsilon_0}\log(3q(2+|s+it|))$。由零点系列第十四篇式 (4) 末行，新线代价 $\ll X^{-3\epsilon_0/4}e^{D/5}O_B(L)$。可在距所有有关零点纵坐标至少为相应负二次对数的高度取水平边，局部零点计数及局部对数导数公式给至多对数幂增长，高斯因子使水平积分消失。窗口外的每个零点项至多 $X^{-2}\exp(-C\ell(\gamma-t)^2)$，按单位段计数即可。以上均能放入 (5) 的误差。

对于第一条 (6)，在 $N\le n<2N$ 上使用 (4) 与零点系列第十四篇式 (7)。当 $N\le X$，(4) 的常数一项用 $e^{D/5}$ 支付，$N/q$ 项用 $L^{C/4}\sqrt{X/N}$。在 $N>X$ 的各段上用
$$
             \sup_{n\sim N}|W(n/X)|\ll_{C,j}
                      (X/N)\ell^j(1+\log(N/X))^{-j}
$$
取 $j=6$ 即可收敛。因为 $X/q\ge e^D$，故 (5) 的误差也可支付。

对第二条 (6)，固定 $t$。由[本原特征大筛](https://kskedlaya.org/ant/chapter-18.html)，每个二倍段在未除 $g_q$ 前的平方和至多
$$
     \ll (Q^2+N)N\log^2(2N)\sup_{n\in[N,2N)} |W(n/X)|^2.
$$
按平方根求和。$N\le X$ 时只用临界线给的第二个界，$N>X$ 用上述 $j=6$ 的界。得到平方和 $\ll (Q^2+X)X L^{O_C(1)}$。再用 $g_q\gg Q/L$，(5) 中误差平方 $\ll e^{D/2}\le X$，网格点至多 $O(L^{B+1})$，即得 (6)。

## 3　分布估计推出共同窗口相消

假设 (2)。以 (5) 按特征重组，误差求和 $\ll Q_* e^{D/4}=Xe^{-3D/4}$。固定 $J$ 足够大。先舍弃 $n\le XL^{-J}$，逐段使用引理 1 的证明，全部导子上的代价至多
$$
          \ll Q_* e^{D/5}L^{O(1)}
                         + X L^{C/4-J/2+O(1)} .
$$
这一步允许按所求精度取 $J$。在 $XL^{-J}<n\le X$，权 $W(n/X)e^{-it\log(n/X)}$ 的上确界与总变差为固定对数幂，故用 $A_q$ 的分部求和即可。

在 $2^jX<n\le2^{j+1}X,\ j\ge0$，权及其总变差 $\ll_{B,C}2^{-j}L^{B+2}$，由第十四篇式 (7) 的第三条取一阶导数可得。对 $Y=2^{j+1}X$ 用 (2) 和本原投影反演，因 $Q_*(Y)\ge Q_*(X)$，所需模数都在内。求和只需
$$
          L^{B+2}\sum_{j\ge0}2^{-j}Y(\log Y)^{-E}
                              \ll_E X L^{B+3-E}
$$
其中 $E$ 任取大于一的常数。故得 (3)。非降性只在控制右尾时使用。

## 4　从有限网格取回所有端点

反过来假设 (3)。欲证明 (2) 的某个精度 $A$，取 $J>A+12,\ C>8(J+1)$。用 (4) 丢掉 $n\le 2XL^{-J}$ 的代价为 $O(XL^{-A})$，端点在此范围内直接处理。对更大的 $y\le X$，用光滑函数 $b_y(u)$ 代替 $\mathbf1_{[-J\ell,\log(y/X)]}(u)$，要求支撑仍在该区间、离边界 $L^{-J}$ 后为一且 $j$ 阶导数 $\ll_j L^{Jj}$。过渡区间总长按原坐标计 $O(XL^{-J})$，仍由 (4) 控制。

由第十四篇式 (7)、(8)，函数
$$
                     f_y(u)=b_y(u)/W(e^u)
$$
在支撑外置零后为光滑函数，其前两阶导数及本身一致为 $O(L^{K_1})$，$K_1$ 不依赖 $y$。以 $2\pi L$ 为周期延拓，记 Fourier 系数为 $c_j(y)$，基函数取 $e^{-iju/L}$。两次分部积分给
$$
             \sup_y |c_j(y)|\ll L^{K_1}\min(1,L^2/j^2)
$$
零项用第一种界。给任意 $E$，取固定 $B$ 足够大，截在 $|j|\le L^{B+1}$ 的一致误差 $\ll L^{-E}$。由 (4) 和引理 1 的第一条估计的证明，$\sum_q\max_a\sum_n\Lambda(n)|K_q(a,n)W(n/X)|\ll XL^{K_2}$，所以可先选 $E>A+K_2+2$，再选 $B$。

还须核对周期带来的副本。对 $n\ge1$ 有 $\log(n/X)\ge-L$，左副本没有贡献。右副本均在 $\log(n/X)\ge 2\pi L-J\ell$。在这些二倍段上对 (7) 第三条取任意高次幂，按 (4) 求和，所得 $O_{E'}(XL^{-E'})$ 可支付 $\sup_y|f_y|$ 的固定对数幂。故在允许的总误差内，平滑的本原投影为
$$
                   \sum_{|j|\le L^{B+1}} c_j(y)P_q(a,j/L).
$$
这里用 (5) 的代价只再乘固定对数幂。对每个系数单独取 $\sup_y$，绝对和至多 $L^{K_1+O(1)}$，故 (3) 给出全部端点和全部类的一致结论。由第 2 节转回 (2)，证明完成。

## 5　窗口内还要看多少特征

每个特征的窗口内只有 $O_B(L(1+T))=O_B(L\ell)$ 个零点，但直接求模平方仍可能出现约 $q^2$ 对特征。引理 1 的二次矩使我们能够在同一窗口内只取少量特征，并且限制它们的商。[下一篇](box-windows.md)将这一操作写成可定量核对的有限检验。这里得到的是双向转移，式 (3) 的相消仍未证明。

[加法系列的指定类模型](../Goldbach_TwinPrimes/parity-profile.md)只控制与一个给定平移相应的剩余类。此处 (2) 对每个模数取所有可逆类的最大值，不能将模型的检验替换成 (2)。
