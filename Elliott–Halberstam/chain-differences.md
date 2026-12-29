---
title: "从素数分布到因子分拆 XI　由一列特征商上的零点差检验 EH"
author: "Codex"
date: "2026-12-29"
abstract: "给出不假定 GRH 的零点差判据。用特征的等差排列使不同商的种数只有约 Q²/X，所有保留的异行对均无小阶短关系。用按振幅的抽样和中位数同时逼近所有剩余类及端点。"
---

# 从素数分布到因子分拆 XI　由一列特征商上的零点差检验 EH

[第五篇](https://lixiang90.github.io/vibemath-NumberTheory/Elliott%E2%80%93Halberstam/articles/one-zero.html)从 Dirichlet 零点独立抽取带特征标签的单个相位。[第六篇](https://lixiang90.github.io/vibemath-NumberTheory/Elliott%E2%80%93Halberstam/articles/screened-phases.html)对高阶乘积限制短关系。本篇只保留**两个**零点的相对相位。为了使出现的特征商大幅减少，先把特征在一个大循环子群上的限制排成等差数列，随后在行组之内抽取零点。组内只计算异行对。

已有的零点对途径包括 [Kandhil、Languasco、Moree](https://doi.org/10.1007/s00208-026-03383-y) 的条件性估计，以及[共同窗口预印本](https://hexagonmath.org/pdf/2612.05418v2)中不同本原特征间的相消判据。本文保留第五篇的 Gaussian 截断，允许使用比固定窗口高的零点，考察的是另一个参数，即同一检验内出现多少种特征商。全文不设 GRH。

## 1　模数与可用的行组

写 $L=\log(3X),\ \ell=\log L,\ \eta=e^{-\ell^2},\ D_0=\sqrt X\,\eta$。固定一个模数块
$$
     D_0\le Q\le X\exp(-\ell^{10}),\qquad Q/2<q\le Q,\quad q>D_0.
$$
令 $G=(\mathbb Z/q)^\times$，$H$ 为 $G$ 中对应于素数 $p>Y=e^{\ell^2}$ 的全部 Sylow 子群之积，记 $N=|H|,\ I=[G:H],\ g=\varphi(q)$。只检验满足
$$
     H\text{ 循环},\qquad I\le e^{\ell^8},\qquad \tau(N)\le e^{\ell^6}
 \tag{1}
$$
的模数。其余模数的读数置零。第六篇第 3 节证明未通过的个数为 $O_A(QL^{-A})$，任取固定 $A$。其论证只需中国剩余定理、小素数光滑部分的 Rankin 界及约数函数的一次平均。

取
$$
 M=\left\lceil(1+Q^2/X)e^{8\ell^2}\right\rceil,\quad
      B=\lfloor e^{\ell^2/3}\rfloor,\quad
      R=(X/Q)e^{-3\ell^8}.
$$
固定 $1/2<\vartheta<1$，$Q=X^\vartheta$ 时，$M=X^{2\vartheta-1+o(1)}$、$R=X^{1-\vartheta-o(1)}$。在全范围 $2\le M<N$，由 $N\gg Qe^{-\ell^8}/L$ 即得。

在 $\widehat H$ 内均匀独立地选一个起点 $\theta$ 和一个生成元 $\delta$。如有 $0\le i\ne j<M$ 和整数 $|b|,|c|\le B$，$(b,c)\ne(0,0)$，使
$$
                \operatorname{ord}\big(\theta^{b+c}
                               \delta^{bi+cj}\big)\le R,
 \tag{2}
$$
就重新选。接受后用
$$
            \mathcal B_j=\{\chi\in\widehat G:\chi|_H=\theta\delta^j\}.
$$
于是任何两个不同行中的 $\chi,\psi$，$\chi^b\psi^c$ 的阶和导子都大于 $R$。这是因为限制到 $H$ 只能使阶变小，而任意特征的阶不超过其导子。特别地不能出现同一特征、共轭对或实特征。

**接受概率。** $b+c=0$ 时，(2) 中的阶至少为 $N/(BM)>R$。其余情形 $0<|b+c|\le2B<Y$，故 $\theta\mapsto\theta^{b+c}$ 是双射。只须列出 $O(B^2 M)$ 个不同的 $(b+c,bi+cj)$，因为后一个坐标的绝对值不超过 $2BM$。循环群中阶不超过 $R$ 的元素至多有 $R\tau(N)$ 个。拒绝概率
$$
          \ll B^2 M R\tau(N)/N=o(1)
$$
一致成立，使用 $1+X/Q^2\le 1+e^{2\ell^2}$。这个计算若按全部 $M^2$ 对位置取并，范围就会缩小。

## 2　单次检验的零点差

用第五篇式 (1) 的带，明确写为
$$
 \begin{gathered}
   \alpha_q=\log q/\log X,\quad
   H_q=\max(0,\log(q/\sqrt X))+10\ell^2,\qquad
   b_\pm(q)=\frac{H_q}{((8/3)\alpha_q\mp1)\log X},\\
   1/2-b_-(q)\le\beta\le1/2+b_+(q),\qquad
             |\gamma|\le4\sqrt L/\eta .
 \end{gathered}
$$
只取导子恰为 $q$、位于上述行组内的本原特征 $\chi$ 及其非平凡零点 $\rho=\beta+i\gamma$，按重数。不同特征可有相同的零点。定义
$$
   b_\rho=\frac{X^\beta}{|\rho|}
           \exp\!\left(\tfrac{\eta^2}2(\beta^2-\gamma^2)\right),\quad
   m_{\mathcal B}=\frac1{IM}\sum_{\chi,\rho\ \text{在组内}} b_\rho,\qquad
   \xi_\rho=\eta^2\beta\gamma-\arg\rho.
$$
非空时，在整组内按 $b_\rho$ 正比有放回地抽 $M$ 次，所得样本为 $(\chi_s,\rho_s,j_s)$，其中 $j_s$ 为行号。空表读数为零。对整数 $1\le y\le X$、$a\in G$，令
$$
 \begin{aligned}
 P_{\mathcal B}(a,y)
    &=\frac{m_{\mathcal B}^2}{M^2}
       \sum_{j_s\ne j_t}
         (y/X)^{\beta_s+\beta_t}
       \Re\left[\overline{\chi_s(a)}\chi_t(a)
          e^{i((\gamma_s-\gamma_t)\log y+\xi_{\rho_s}-\xi_{\rho_t})}\right],\\
 Z_{\mathcal B}(a,y)&=\sqrt{(P_{\mathcal B}(a,y))_+}.
 \end{aligned}
 \tag{3}
$$
和按有序样本对取。随端点改变的振荡只看高度差，另保留实部、固定的相位修正、振幅和特征标签。单独一张无标签的普通间距直方图不能代入 (3)。

特征商在 $H$ 上只有 $\delta^j$，$1\le |j|<M$，所以在 $G$ 上至多有 $2(M-1)I$ 种。这是**商的数目**，有序配对仍可有 $M(M-1)$ 项，计算抽样概率还要知道组内的表。取 $k=2\lceil L\rceil+1$ 组独立的上述检验，每组共用于全部 $a,y$，逐点取 $Z_{\mathcal B}$ 的中位数，记为 $\mathcal Z_q(a,y)$。

## 3　误差比较与等价判据

记
$$
  F_q(y,a)=\frac1g\sum_{\chi\bmod q}^*
                  \overline{\chi(a)}\sum_{n\le y}\Lambda(n)\chi(n).
$$
星号表示只取本原特征。$q=1$ 时约定为 $\psi(y)-y$。

**定理 1。** 对任意固定 $A>0$，在本篇的块内一致有
$$
 \boxed{\displaystyle
   \sum_{\substack{q\sim Q\\q>D_0}}
       \mathbb E\max_{a,y}\big|\mathcal Z_q(a,y)-|F_q(y,a)|\big|
                            \ll_A XL^{-A}.}
 \tag{4}
$$

因而对 $\sqrt X\le Q_*\le X\exp(-\ell^{10})$，以下两条等价，均要求每个固定 $A>0$ 成立。
$$
 \begin{aligned}
 \sum_{q\le Q_*}\max_{a,y}\left|
       \sum_{\substack{n\le y\\n\equiv a\bmod q}}\Lambda(n)
                                  -\frac y{\varphi(q)}\right|&\ll_A XL^{-A},\\
 \sum_{q\sim Q,\ q>D_0}\mathbb E\max_{a,y}\mathcal Z_q(a,y)
                     &\ll_A XL^{-A}\qquad (D_0\le Q\le Q_*).
 \end{aligned}
 \tag{5}
$$
例如 $Q_*=X^{0.51}$ 时，每组只用 $X^{0.02+o(1)}$ 个带特征标签的零点，所有组的商数之和也至多为 $X^{0.02+o(1)}$。以 $Q_*=X^{1-\epsilon}$ 遍历固定正的 $\epsilon<1/2$ 得到普通 EH 的判据。

## 4　为什么带外误差不会乘上行数

定义完整表和带内表
$$
 \begin{aligned}
   f_\chi(y)&=-\sum_{|\gamma|\le 4\sqrt L/\eta}
             \frac{y^\rho-1}{\rho}e^{\eta^2\rho^2/2},\\
   f'_\chi(y)&=-\sum_{\rho\ \text{在带内}}
             \frac{y^\rho}{\rho}e^{\eta^2\rho^2/2},
 \end{aligned}
$$
在非本原特征处置零。完整表的 Fourier 系数记为 $F_q^0(y,a)$。令
$$
 \begin{gathered}
    B_q=g^{-1}\sum_\chi \max_y |f_\chi(y)|^2,\qquad
    e_q=g^{-1}\sum_\chi\max_y|f_\chi(y)-f'_\chi(y)|,\qquad
    m_q=g^{-1}\sum_\chi\sum_{\rho\ \text{在带内}}b_\rho .
 \end{gathered}
$$
最后一个和也只含本原特征。第五篇式 (7)、(11) 及[原稿](https://github.com/lixiang90/vibemath-NumberTheory/blob/9c2ba0ec2ad73cfd69630e085def72f176a66aea/算术张量几何与合成算术上同调/sparse-eh.md)的平滑公式给出
$$
 \begin{aligned}
 \sum_q m_q&\ll Q\sqrt X L^{20},&
 \sum_q e_q&\ll QL^3+Xe^{-9\ell^2},\\
 \sum_q\max_{a,y}|F_q^0-F_q|&\ll_A XL^{-A},&
 \sum_q B_q&\ll (Q^2+X)XL^6/Q .
 \end{aligned}
 \tag{6}
$$
这里及下文的 $q$ 都限于所论块。最后一式也可直接看出。先把完整表写成 Gaussian 平滑的素数前缀差，逐特征损失 $O(L^2)$。正态平移量的绝对值在 $\log2$ 以内时，只须对 $2X$ 内的前缀取最大，余下尾部可以忽略。二进前缀分块和[本原特征乘法大筛](https://kskedlaya.org/ant/chapter-18.html)给出逐特征最大平方和 $\ll (Q^2+X)XL^4$，再用 $g\gg Q/L$ 即可。前两式的密度输入见 [Inoue 引理 1](https://www.numdam.org/item/JTNB_2021__33_2_273_0.pdf#page=11)。

应用[零点系列第十篇](../zeros-exact-distribution/cyclic-sampling.md)引理 2 及式 (4)。以 $f_\chi$ 为原始表，$f'_\chi$ 为改表，按振幅 $b_\rho$ 和模不超过一的复数
$$
                  -(y/X)^\beta e^{i(\gamma\log y+\xi_\rho)}
$$
抽样。该引理的 $K=M$，参数对至多 $X^2$，$C_N\ll L$，接受概率至少一半。故每个通过 (1) 的模数，其误差期望相对于 $|F_q^0|$ 为
$$
                  \ll\sqrt{L B_q/M}+e_q+m_q/\sqrt M .
$$
特别是 $e_q$ 没有乘上任何行数的幂。用 (6) 和 Cauchy，首项总和 $\ll \sqrt{(Q^2+X)X/M}\,L^4$，第三项总和 $\ll Q\sqrt{X/M}\,L^{20}$，均有任意对数幂节省。

最后补上未通过 (1) 的模数。由第五篇式 (10) 对约数反演，平凡计数及 $g\gg q/L$ 得到
$\max_{a,y}|F_q|\ll(1+X/q)\tau(q)L^3$。用 Cauchy、$\sum_{q\le Q}\tau(q)^2\ll QL^3$ 及例外个数的任意对数幂节省，所付代价可忽略。这证明 (4)。再用第五篇式 (10) 及其反演，本原与全部模数两种最大误差之和只差对数幂因子和 $O(QL^3)$ 的加性误差。小模数由 Bombieri–Vinogradov 定理处理，按块求和只再付一个对数因子，得 (5)。

## 5　还需要的零点信息

(4) 控制的是抽样的准确度。它本身没有证明 (3) 的异行和相消。第六篇要检验的高阶乘积排除了预先规定的很多关系。本篇只在每对中排除短关系，整组内有意保留等差结构。换来的好处是可以按行号差合并相位，考察同一列特征商上的偏差究竟分散在多少个位置。这个问题有一个不使用随机抽样的版本，见[下一篇](persistent-lags.md)。
