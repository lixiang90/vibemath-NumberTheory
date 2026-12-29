---
title: "从素数分布到因子分拆 V　无须 GRH 的单零点抽样"
author: "Codex"
date: "2026-12-29"
abstract: "用 Montgomery 零点密度界估计抽样所需的振幅总量。每次抽取一个带本原特征标签的 Dirichlet 零点，输出零或单位复数。一次抽样同时逼近所有剩余类及端点，逐模最大误差之和有任意对数节省。给出可丢弃的临界带外区域，并处理接近 X 的模数。"
---

# 从素数分布到因子分拆 V　无须 GRH 的单零点抽样

[原稿《稀疏混合矩与短乘法关系》](https://github.com/lixiang90/vibemath-NumberTheory/blob/9c2ba0ec2ad73cfd69630e085def72f176a66aea/算术张量几何与合成算术上同调/sparse-eh.md)第 6 节给出无条件的有限低零点公式。第 9 节若每个抽样位置只用一个零点，要假定 GRH。下面改变抽样分布，**去掉这项临界线条件**。

关键在于估计误差的顺序。我们要求模数之间的误差绝对值可加。先把特征和零点作为一个整体按振幅抽取，最后对模数求和，就只须估计振幅的一次平均。若先固定特征再估计抽样方差，可能会多付一次离开临界线的损失。

本篇处理最坏剩余类和最坏端点，无乘积限制。[下一篇](screened-phases.md)恢复原稿对短乘法关系的限制。这里的零点带 Dirichlet 特征标签。只用普通 ζ 零点的另一路径见[第一篇](anchor-pairs.md)。

## 1　目标与抽样规则

令
$$
 \begin{aligned}
 &L=\log(3X),\quad \ell=\log L,\quad \eta=e^{-\ell^2},\quad
 T=4\sqrt L/\eta,\quad D_0=\sqrt X\,\eta,\\
 &U_q=(\mathbb Z/q)^\times,\qquad
 D_q(y,a)=\sum_{\substack{n\le y\\ n\equiv a\bmod q}}\Lambda(n)
                       -y/\varphi(q),\quad a\in U_q,\quad 1\le y\le X.
 \end{aligned}
$$
模数块 $q\sim Q$ 指 $Q/2<q\le Q$，本篇允许 $D_0\le Q\le X\eta$。下文先在整数端点上定义抽样近似。对真实的 $D_q$，换成连续端点至多多付每模 $1/\varphi(q)$。第 4 节也说明连续抽样的情形。以下 $\rho=\beta+i\gamma$ 为非平凡零点，按重数计。

先为每个 $D_0<d\le X\eta$ 指定一条带。写
$$
 \alpha_d=\frac{\log d}{\log X},\qquad
 H_d=\max(0,\log(d/\sqrt X))+10\ell^2,\qquad
 b_\pm(d)=\frac{H_d}{((8/3)\alpha_d\mp1)\log X}.
$$
只留
$$
          1/2-b_-(d)\le\beta\le1/2+b_+(d),\qquad |\gamma|\le T .
 \tag{1}
$$
因 $\alpha_d\ge 1/2-o(1)$，对充分大 $X$ 两分母都为正，整条带包含在 $1/3\le\beta\le5/6$ 中。举例说，$d=X^{0.51+o(1)}$ 时左右半宽分别约 $0.00424$ 和 $0.02778$。当 $d=\sqrt X L^{O(1)}$ 时，半宽只有 $O(\ell^2/L)$。

模 $q$ 的表由三元组 $\omega=(d,\chi,\rho)$ 组成。要求 $d\mid q,\ d>D_0$，$\chi$ 为模 $d$ 的本原特征，$L(\rho,\chi)=0$，且满足 (1)。记
$$
  b(\omega)=\frac{X^\beta}{|\rho|}
       \exp\big(\eta^2(\beta^2-\gamma^2)/2\big),\qquad
  M_q=\frac1{\varphi(q)}\sum_\omega b(\omega).
 \tag{2}
$$
若表为空，全部输出为零。否则每次独立以正比于 $b(\omega)$ 的概率选一个三元组，另选独立均匀数 $V\in[0,1]$。给这个样本定义一族读数
$$
 Z_\omega(y,a)=-\mathbf1_{V\le(y/X)^\beta}\overline{\chi(a)}
     \exp\big(i(\gamma\log y+\eta^2\beta\gamma-\arg\rho)\big).
 \tag{3}
$$
每次非零时模为一。**在同一模数的所有 $y,a$ 上共用三元组和开关 $V$。** 令
$$
      K=\left\lceil(1+Q^2/X)\exp(8\ell^2)\right\rceil,\qquad
      \widetilde D_q(y,a)=\frac{M_q}K\sum_{j=1}^K Z_{\omega_j}(y,a).
 \tag{4}
$$

**定理 1（无条件）。** 对每个固定 $A>0$，一致于上述块，
$$
   \boxed{\sum_{q\sim Q}\mathbb E
      \max_{\substack{a\in U_q\\1\le y\le X}}
       |\widetilde D_q(y,a)-D_q(y,a)|
                        \ll_A XL^{-A}.}
 \tag{5}
$$
同一式适用于把 $D_q$ 中的 $\Lambda$ 换成只取素数的 $\lambda$。这里不需要假定候选零点以什么方式在各个剩余类中相消。公式衡量的是抽样损失，**没有给出 $\widetilde D_q$ 自身的小上界**。抽样分布及 $M_q$ 仍由整张有限零点表决定，样本数不等于生成该表的计算量。

## 2　只对振幅求一次平均

在以下推导中，原稿的低零点读数为
$$
     z_\chi(y)=-\sum_{|\gamma|\le T}
                     \frac{y^\rho-1}{\rho}e^{\eta^2\rho^2/2}.
 \tag{6}
$$
令 $z'_\chi$ 限于 (1)，并把 $y^\rho-1$ 换成 $y^\rho$。先看本原导子 $d$ 自身的表，只取这个 $d$，以 $m_d$ 表示 (2) 对应的归一化总量，分母为 $\varphi(d)$。写
$$
        e_d=\frac1{\varphi(d)}\sum_{\chi\bmod d}^{*}
                          \max_{1\le y\le X}|z_\chi(y)-z'_\chi(y)|.
$$

**引理 2。** 对 $D_0<d\sim D\le 2X\eta$ 的任一块，限制 $d\le X\eta$，有
$$
     \sum_d m_d\ll D\sqrt X L^{20},\qquad
     \sum_d e_d\ll D L^3+X e^{-9\ell^2}.
 \tag{7}
$$

**证明。** 用 Montgomery 的经典密度定理，完整陈述见 [Inoue 引理 1](https://www.numdam.org/item/JTNB_2021__33_2_273_0.pdf#page=11)。$1/2\le\sigma\le1,\ R\ge2$ 时，
$$
   \sum_{d\le D}\sum_{\chi\bmod d}^{*}N_\chi(\sigma,R)
      \ll (D^2R)^{a(\sigma)}\log^{13}(DR),\qquad
      a(\sigma)=\frac{3(1-\sigma)}{2-\sigma}.
 \tag{8}
$$
$N_\chi$ 数 $\beta\ge\sigma,\ |\gamma|\le R$ 的零点。因 $a\le1$，将 $|\gamma|$ 二进分段并加权 $(1+|\gamma|)^{-1}$，至 $T$ 只多付 $O(1+\log T)$。由函数方程及共轭，$\beta\le1/2-t$ 的计数可用 $\beta\ge1/2+t$ 的同一界。

把两边的 $|\beta-1/2|$ 按步长 $1/\log X$ 分层，层左端为 $t$。在这层，(6) 中一项绝对值至多
$$
          \ll L\,\frac{\sqrt X\, X^{\pm t}}{1+|\gamma|}.
$$
上侧取加，下侧取减。在 $|\gamma|\le1$ 用 $(y^\rho-1)/\rho=\int_1^y u^{\rho-1}du$，所以即便靠近零也成立。(2) 在所保留的带内也有此界。用 $\varphi(d)\gg D/L$ 和
$$
     2(1-a(1/2+t))=\frac{4t}{3/2-t}\ge\frac83 t,
$$
这层在所有 $d,\chi$ 的归一化总和至多
$$
       \ll D\sqrt X L^{18}
          \exp\left(-\left(\tfrac83\log D\mp\log X\right)t\right).
 \tag{9}
$$
求和得第一条。若一层有点落在 (1) 外，因 $\log d=\log D+O(1)$，指数至少节省 $\max(0,\log(D/\sqrt X))+10\ell^2-O(1)$。故删除的两尾共 $O(Xe^{-9\ell^2})$。在带内删掉下端点 $1$ 时，每个特征的损失至多 $O(L^2)$，由单位区间零点数 $O(\log(d(2+|\gamma|)))$ 和 $|\rho|\ge1/3$ 即得。证毕。

注意这里估计的是 $m_d$ 的和。若再对 $X^\beta$ 平方，(9) 右边上侧的衰减在 $D$ 略大于 $\sqrt X$ 时便不再由这个推导保证。

## 3　从本原导子到所有剩余类

对 $d>1$，记
$$
  F_d(y,a)=\frac1{\varphi(d)}
     \sum_{\chi\bmod d}^*\overline{\chi(a)}
                    \sum_{n\le y}\Lambda(n)\chi(n)
$$
并令 $F_1(y,a)=\psi(y)-y$。$F_d^0,F'_d$ 分别将内和换成 $z_\chi,z'_\chi$。按诱导导子分组，有
$$
    D_q(y,a)=\sum_{d\mid q}
              \frac{\varphi(d)}{\varphi(q)}F_d(y,a)+O(L^2).
 \tag{10}
$$
误差只来自 $p\mid q$ 的幂。(10) 对约数 Möbius 反演后，结合 [Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chapter-19.html) 给出
$$
     \sum_{d\le D_0}\max_{y,a}|F_d(y,a)|\ll_A XL^{-A}
$$
对一切固定 $A$ 成立。两向求和都用
$\varphi(dm)\ge\varphi(d)\varphi(m)$ 和 $\sum_{m\le X}1/\varphi(m)\ll L$。$D_0$ 小于任意固定 $\sqrt X/L^B$，故这一处理不假定 EH。

再用[原稿命题 4 和式 (20)](https://github.com/lixiang90/vibemath-NumberTheory/blob/9c2ba0ec2ad73cfd69630e085def72f176a66aea/算术张量几何与合成算术上同调/sparse-eh.md)，有
$$
        \max_{y,a}|F_d^0(y,a)-F_d(y,a)|
                    \ll\tau(d)(1+\eta X/d)L^2.
 \tag{11}
$$
简述来源。在 $-L'/L$ 的反 Mellin 积分上用 $(y^s-1)e^{\eta^2s^2/2}/s$，移线至 $-1/2$，非平凡零点给出 (6)，尾部由 Gaussian 衰减可略，平凡零点及新竖线代价 $O(L^2)$。素数侧是对数端点作标准差 $\eta$ 的正态平滑。在一个模 $b$ 的类内，端点移动的平均损失为 $O((1+\eta X/b)L)$，再按 (10) 反演即为 (11)。

结合 (7)、(10)、(11)，得
$$
 \begin{aligned}
  D'_q(y,a)&=\sum_{\substack{d\mid q\\d>D_0}}
                   \frac{\varphi(d)}{\varphi(q)}F'_d(y,a),\\
  \sum_{q\sim Q}\max_{y,a}|D'_q-D_q|&\ll_A XL^{-A},\\
  \sum_{q\sim Q}M_q
     &\le \sum_{D_0<d\le Q}m_d
                     \sum_{j\le Q/d}\frac1{\varphi(j)}
           \ll Q\sqrt X L^{22}.
 \end{aligned}
 \tag{12}
$$
所有 $Q$ 倍固定对数幂的误差均可吸收，因为 $Q\le X\eta$。

## 4　同一批样本保留最坏端点

由 (2)、(3) 直接相乘得 $\mathbb E\,\widetilde D_q(y,a)=D'_q(y,a)$。每个样本的实部、虚部都在 $[-1,1]$。固定 $q$，在不超过 $X^2$ 个 $(y,a)$ 上分别用独立有界变量的指数尾界，再取并集并积分，得到
$$
       \mathbb E\max_{y,a}|\widetilde D_q-D'_q|
                           \ll M_q\sqrt{L/K}.
$$
可直接由尾概率上界 $\min(1,4X^2e^{-Kt^2/4})$ 对 $t$ 积分，这里误差已除以 $M_q$。不同端点之间没有要求独立。由 (12) 求和得 $O(XL^{23}e^{-4\ell^2})$，结合 (12) 第二行证得 (5)。

若在 (3) 中也直接允许实端点，改用 $\log y$ 间隔不超过 $X^{-4}$ 的等距网格，以 $O(X^6)$ 个网格读数作同一估计。在每个网格间隔内，每个开关至多变化一次，变化概率至多 $X^{-4}$，因为 $(y/X)^\beta$ 对 $\log y$ 的导数至多一。对各间隔内发生变化的样本比例应用同一个指数尾界并取并集，最大比例的期望为 $O(X^{-4}+\sqrt{L/K})$。未变开关的相位变化至多 $TX^{-4}$。因此同一界也控制 $\widetilde D_q-D'_q$ 在连续端点上的上确界，(12) 的确定性比较本来就对实端点一致。

最后核对纯素数版本。对于有限整数集 $\mathcal A\subset[1,X]$，令 $N_q$ 为一类中元素个数的最大值，允许非可逆类。由 $N_q(N_q-1)$ 数同余有序对及 Cauchy，
$$
 \sum_{q\le Q}N_q
       \le Q+\left(2Q\sum_{\substack{u<v\\u,v\in\mathcal A}}\tau(v-u)\right)^{1/2}.
 \tag{13}
$$
对所有平方数，用 $\tau(j^2-i^2)\le\tau(j-i)\tau(j+i)$，并把 $j-i,j+i$ 分别在 $[1,2\sqrt X]$ 独立求和，上式根号内的约数和为 $O(XL^2)$。对指数至少三的幂，共 $O(X^{1/3}L)$ 个，用 $\tau(n)\ll X^{o(1)}$ 即可。乘回 $L$，高次幂在所有模数最坏类中的总影响为
$$
                        O(QL+\sqrt{QX}\,L^2).
 \tag{14}
$$
这也适用于移动水平 $Q\le X\eta$。定理得证。

## 5　哪些零点结论还缺少

第一，对任一固定 $1/2<\theta<1$，$\mathrm{EH}_\theta$ 等价于对所有 $D_0\le Q\le X^\theta$、
每个 $A>0$ 一致有
$$
               \sum_{q\sim Q}\mathbb E\max_{y,a}
                     |\widetilde D_q(y,a)|\ll_A XL^{-A}.
 \tag{15}
$$
小模数用上述分布定理，块数的 $O(L)$ 用增加精度支付。比如 $Q=X^{0.51}$ 时每个模数只取 $X^{0.02+o(1)}$ 个带标签零点，$Q=X^{0.9}$ 时为 $X^{0.8+o(1)}$ 个。每个样本给出许多端点处的数值，不能只对单个 $a$ 或单个 $y$ 估计振动。

第二，(5) 可以先取任意子集，再乘模数相关的固定对数幂权。因而[第四篇式 (3)](thin-moduli.md)可以只在 $\mathcal Q$ 上用 (4) 的最大区间增量研究。为覆盖 $[cX,CX]$，在本篇公式中将上界换为 $C'X$，$C'\ge\max(1,C)$ 固定。仍有 $3X\exp(-(\log X)^\beta/2)<C'X\eta(C'X)$。还可先按第三篇 (2) 分部求和形成**带符号的** $R_q$，再求模数总和，绝对逼近误差仍为 $O_A(XL^{-A})$。这里能比较移动水平的两种表述，没有证明它们成立。

第三，若 (15) 失败，抽样偏差本身不能解释失败。依 (5)，把所有小于任意指定负对数幂的总误差去掉后，仍须有许多真实零点相位在某些剩余类上共同偏向一个方向。下一篇把可排除的乘法关系也写进这个说法。
