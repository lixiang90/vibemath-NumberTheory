---
title: "近邻 ζ 零点的中点相位 II　只用纵坐标的有符号统计"
author: "Codex"
date: "2026-12-29"
abstract: "在不假定 RH 的条件下消去零点横坐标。对距离权取二阶导数并加回一个常数倍，消去平均密度的干扰。由关于临界线的反射、Ingham 密度界和均方估计，得到实纵坐标上带中点相位的极限公式。"
---

# 近邻 ζ 零点的中点相位 II　只用纵坐标的有符号统计

[第一篇](twisted-pairs.md)的公式保留 $\beta+i\gamma$ 的两个坐标。若只知道纵坐标，直接把所有 $\beta$ 置为 $1/2$ 会带来误差。我们的做法是先利用反射对称性消去一阶项，再把零点的平均密度从乘积中分离。这样可以**只用实纵坐标，不假定 RH**。代价是直接保证逐整数高精度时所需的 $T$ 更大。

## 1　距离的二阶导数

用第一篇 (1) 的 $n,m,t,u,\epsilon$，其中 $2\le n,m\le X,\ (n,m)=1$。取固定的实偶 $h\in C_c^\infty(\mathbb R)$，支撑在 $1\le|d|\le 2$，非负，积分为一。记
$$
 \begin{aligned}
 H_a(d)&=a^{-1}h(d/a),&
        \mathcal D_t H_a&=H_a''+t^2 H_a,\\
 P&=\log T,&R&=\log P,\qquad V=T/R^2,\\
 g(y)&=\exp(-(y-T)^2/(2V^2)),&
 \mathcal J&=[T-T/R,T+T/R].
 \end{aligned}
$$
定义
$$
 \mathcal L_T(t,a)=
 \frac{2\pi^{3/2}}{V}
     \sum_{\gamma,\gamma'\in\mathcal J}
        g(\gamma)g(\gamma')\,(\mathcal D_t H_a)(\gamma-\gamma')
                    e^{it(\gamma+\gamma')}.
 \tag{1}
$$
每个纵坐标按该高度所有非平凡零点的总重数列入。求和有序，无需知道其中有几个在临界线上。相同高度的贡献为零。

**定理 1。** 固定 $0<\tau<\eta<2/11$，设
$$
             B=P^\eta,\qquad \log X\le B/8,\qquad
                   P^{-\eta+\tau}\le a\le1 .
$$
对充分大 $T$ 有
$$
 \boxed{\displaystyle
  \mathcal L_T(t,a)
    =\epsilon\,\log n\log m\,\widehat h(au)
           \frac{\Lambda(n)\Lambda(m)}{\sqrt{nm}}
         +O_{\eta,\tau,h}\left(\frac{B^{11/2}R^3}{P}\right).}
 \tag{2}
$$
Fourier 变换取 $\widehat h(v)=\int h(d)e^{-ivd}\,dd$。这里的 $O$ 为绝对误差。主项比误差小时，不断言能够分辨它的符号。

例如固定互素 $n,m>1$，取任意 $0<\xi<2/11$ 和 $a=P^{-\xi}$，上式的极限是
$$
              \epsilon\,\frac{\Lambda(n)\Lambda(m)\log n\log m}{\sqrt{nm}}.
$$
两种中点频率给出的极限刚好反号。即使两点间距趋于零，取样中仍要保留绝对高度信息。

**逐整数推论。** 固定 $A>0$，取 $P=X^{A+3}$、$a=1/(16\log X)$。选 $\eta=1/(11(A+3)),\ \tau=\eta/2$。则
$$
 \frac{\epsilon\sqrt{nm}\ \mathcal L_T(t,a)}
           {\log n\log m\,\widehat h(au)}
            =\Lambda(n)\Lambda(m)+O_A(X^{-A}).
 \tag{3}
$$
因为 $\widehat h(au)\ge\cos(1/8)$。$T=\exp(X^{A+3})$ 在这里仅用来给出一个简单的一致范围。若假设 RH，第一篇在更低高度就已只用纵坐标。

## 2　去掉横坐标的均方代价

沿用第一篇 (6) 的 $A_T,G_T,Q_T$，写
$$
     A_T^0(v)=\sum_{\rho}g(\gamma)e^{iv\gamma},\qquad
     E(v)=A_T(v)-A_T^0(v).
$$
本节证明
$$
        \int_{-B}^B |E(v)|^2\,dv\ll V B^5 R^6/P^2 .
 \tag{4}
$$

记 $\delta_\rho=|\beta-1/2|$。我们需要的第四次矩为
$$
 \sum_\rho \delta_\rho^4 e^{20B\delta_\rho}
       \exp(-(\gamma-T)^2/(2V^2))\log(3+|\gamma|)
                         \ll T R^4/P^2 .
 \tag{5}
$$
在 $|\gamma|\le 3T$ 内先取 $\delta_\rho\le 20R/P$，指数因子有界，零点个数为 $O(TP)$，故贡献满足 (5)。其余按[第一篇式 (12)](twisted-pairs.md)分部求和，$20B=o(P)$，总贡献至多 $O(TP^6e^{-20R})$。若 $|\gamma|>3T$，分成 $3\cdot2^j T<|\gamma|\le 3\cdot2^{j+1}T$。在每段上先用同一密度界和 $20B=o(P)$ 控制带指数的点数，再乘 Gaussian 的 $O(\exp(-c4^jR^4))$。例如忽略 $\delta_\rho^4$ 后每段至多 $O(2^jT(P+j)^6\exp(-c4^jR^4))$，足以相加。

取 $F_v(z)=g(z)e^{ivz}$。按函数方程和共轭对称性，同一高度处偏离临界线的点成对出现。于是
$$
 E(v)=-\frac12\sum_\rho\delta_\rho^2
             \int_{-1}^1(1-|b|)F_v''(\gamma+ib\delta_\rho)\,db .
 \tag{6}
$$
这是把两个方向的 Taylor 积分余项相加而得，二阶导数对 $z$ 求。保留 $\delta_\rho^2$ 很重要。若直接以一阶绝对值估计，下面的节约会消失。

给出 (6) 的均方细节。取固定光滑非负函数 $\omega$ 支撑在 $[-2,2]$ 上，在 $[-1,1]$ 上为一，积分加权 $\omega(v/B)$。去掉 $e^{iv\gamma}$ 后，每个 $F_v''$ 由
$$
     e^{-bv\delta_\rho}
       \big(g''(\gamma+ib\delta_\rho)+2ivg'(\gamma+ib\delta_\rho)
                         -v^2 g(\gamma+ib\delta_\rho)\big)
$$
给出。它与对 $v/B$ 的前两阶导数均为
$$
          O\!\left(B^2e^{5B\delta_\rho}
                      e^{-(\gamma-T)^2/(4V^2)}\right).
$$
平方展开后，对振荡 $e^{iv(\gamma-\gamma')}$ 作两次分部积分，结合不分部的界，得上界
$$
             O\!\left(B^5\sum_{\rho,\rho'}
                \frac{b_\rho b_{\rho'}}{(1+B|\gamma-\gamma'|)^2}\right),
 \quad b_\rho=\delta_\rho^2 e^{5B\delta_\rho}e^{-(\gamma-T)^2/(4V^2)}.
$$
由 $2b_\rho b_{\rho'}\le b_\rho^2+b_{\rho'}^2$ 及每单位区间的零点计数，内层核的行和为 $O(\log(3+|\gamma|))$。代入 (5) 并用 $T=VR^2$ 即得 (4)。

## 3　为什么要乘两个频率

以 $A_T^0$ 代入第一篇的反演式 (9)，把距离权改成 $\mathcal D_t H_a$。频率权是
$$
             J(v)=(t^2-v^2)\widehat h(av)
                   =(t+v)(t-v)\widehat h(av).
 \tag{7}
$$
固定 $a$ 和 $T$ 时这一步可对整个实轴作。为与 (1) 比较，先对高度不作截断。删去 $\mathcal J$ 外的点，因距离支撑长度至多四、$\|\mathcal D_t H_a\|_\infty\ll_h a^{-3}+B^2/a$，用单位区间零点数和 Gaussian 尾，归一化损失 $\ll_{h,N}P^{-N}$ 对每个固定 $N$ 成立。

同样可以在频率积分中只保留 $|v|\le B/2$。理由是对任意长度一的实区间 $J_0$，
$$
                   \int_{J_0}|A_T^0(v)|^2\,dv\ll V P^2.
$$
用第 2 节的光滑放大和两次分部积分，频差核的行和仍为 $O(\log(3+|\gamma|))$，而 $\sum_\rho g(\gamma)^2\log(3+|\gamma|)\ll VP^2$。区间的平移只改变系数相位。由 Cauchy 不等式和 $\widehat h$ 的快速衰减，频率尾部的归一化误差为
$$
                    O_{h,j}\big(P^2B^3(aB)^{-j}\big).
$$
因 $aB\ge P^\tau$，取充分大的固定 $j$ 即可。

在 $|v|\le B/2$ 上用
$$
              A_T^0=G_T-Q_T+R_T-E.
$$
以下对 $R_T$ 的二范数只取在 $[-3B/4,3B/4]$，覆盖所有 $t\pm v$ 且在第一篇 (7) 的适用范围内。其余二范数可取在 $[-B,B]$。由第一篇式 (7)，$\|R_T\|_2\ll \sqrt B(e^{B/2}+1)$，相对于 $\sqrt V$ 节约 $T$ 的固定幂。各项 $\|Q_T\|_2$ 的总估计为
$$
                       \|Q_T\|_2\ll \sqrt V B.
 \tag{8}
$$
因为不同的 $\pm\log j$ 间隔 $\gg e^{-B}$，两个不同 Gaussian 的乘积积分可忽略，平方系数之和用 $\sum_{j\le e^B}\Lambda(j)^2/j\ll B^2$，这是 Chebyshev 估计及分部求和的推论。

平均密度 $G_T$ 的未加权二范数可达 $\sqrt V P$ 的尺度。乘上自己的频率后，Plancherel 给出
$$
              \|vG_T(v)\|_2\ll 1+P/\sqrt V.
 \tag{9}
$$
事实上，显式公式中的括号函数 $\Omega(y)=\Re(\Gamma'/\Gamma)(1/4+iy/2)-\log\pi$ 及其导数分别为 $O(\log(3+|y|))$ 和 $O((1+|y|)^{-1})$。在 $(g\Omega)'$ 中，对 $g$ 求导的一项二范数为 $O(P/\sqrt V)$，另一项用 $\Omega'\in L^2$。

按照 (7)，每个 $G_T(t\pm v)$ 都分到自己的因子 $t\pm v$。因此所有含 $G_T$ 的项，由 (9)、(8)、(4) 和 Cauchy 不等式控制，归一化后小于任意固定负对数幂。对不含 $G_T$ 的项，用 $|J|\ll B^2$ 及 (4)、(8)，把 $A_T^0$ 的两个因子都替换成 $-Q_T$ 的总代价至多
$$
 O\left(\frac{B^2}V
             \left(\sqrt V B\,\|E\|_2+\|E\|_2^2\right)\right)
       +O(P^{-10})
        \ll \frac{B^{11/2}R^3}{P}.
$$
这就是保留距离权二阶导数的理由。若把 $G_T$ 和离散的素数频率放在一个未经处理的均方界中，会多付约 $P/B$ 的因子。

## 4　两个共振点

最后只剩两个 $Q_T$ 的乘积。第一篇第 3 节的计算适用，$J$ 在所用区间内与一阶导数均为 $O_h(B^2)$，两中心 $\pm u$ 到端点的距离大于一。由该篇式 (11)，主项为
$$
  \frac{\Lambda(n)\Lambda(m)}{\sqrt{nm}}J(u)
   =\frac{\Lambda(n)\Lambda(m)}{\sqrt{nm}}\,
                      \epsilon\log n\log m\,\widehat h(au).
$$
代入即得 (2)。式 (6) 的计算使用了横坐标的密度上界，最后供检验的 (1) 只含纵坐标。

**如何理解这个极限。** 在已知 $n,m$ 的情况下，可以反过来预测高处零点的一个带符号统计。例如 $n=3,m=5$ 时，取收缩的 $a$，乘积频率的极限是 $(\log3\log5)^2/\sqrt{15}$。改为 $n=6,m=5$，两个极限都为零。仅知两点间隔的分布并不能计算带有 $e^{it(\gamma+\gamma')}$ 的这个量。要解决加性问题，关键还在于对大量不同的 $t$ 同时作有方向的估计。分别计算每个相位后才判别相应整数是否为素数，并不能节省证明猜想所需的工作。
