---
title: "加法图上的算术交数 X　固定同余条件、临界负谱和非负反例"
author: "Codex"
date: "2026-12-30"
abstract: "将二维格极限扩展到多个固定有理相位和周期顶点权。对两尺度差权，在标准光滑权下证明从区间长度超过模数平方的四分之三起已有正比例的严格负谱。另证给定任意正比例和固定周期筛选，存在一个光滑权使两尺度交数即使在筛后非负输入上也有严格负值。"
---

# 加法图上的算术交数 X　固定同余条件、临界负谱和非负反例

[第二篇](graph-spectrum.md)给出的负部上界在 $N=o(Q^2)$ 时快速趋零。能否在 $N$ 与 $Q^2$ 同阶时仍把所有负值都归为有限尺寸误差？保留奇数、排除若干素因子、要求输入为非负数，能否使这条思路成立？

本篇先给出处理固定局部条件的全谱公式，再给出两个反例。第二个反例允许先规定有限个局部条件，再选择光滑权。所构造的输入与真素数权有很大区别。因此结论是对一种只用局部支撑和非负性的证明方法的限制。

## 1　同一个格上的有理相位

沿用[第九篇](graph-lattices.md)的记号。令 $m\ge1$ 固定，$M=m^2$。在 $0\le n<N$ 上记 $D_j f(n)=e(jn/m)f(n)$，$j$ 按模 $m$ 计。考虑一组矩阵
$$
         C_{G,j}=D_j C_{G,Q,N}D_j^* .
$$
允许从不同的实连续紧支权中取 $G$。记 $U_t=\left(\begin{smallmatrix}1&0\\ t&1\end{smallmatrix}\right)$。对 $A\Gamma_M\in\mathcal X_M$ 定义
$$
         K_{G,j}(A)=K_{G,c}(A U_{j/m}\mathbb Z^2).
 \tag{1}
$$
这些格必须共享同一个 $A$。单独抽取互不相关的格，一般会给出另一个答案。

**定理 1。** 令 $N/Q^2\to c>0$。第九篇定理 1 对 $C_{G,j}$ 组成的任意固定多项式仍成立，用 (1) 代替原算子，用 $\mathcal X_M,\nu_M$ 代替原格空间和测度。还能在原矩阵 $C_{G,Q,N}$ 之间插入任何固定的 $m$ 周期乘法算子。此时按下述替换计算极限，在 $m$ 个 $L^2(0,c)$ 的直和上取谱。
$$
 \begin{aligned}
 C_{G,Q,N}&\longmapsto {\rm diag}_{j\bmod m}\, K_{G,j}(A),\\
 D_r&\longmapsto S_r,\qquad (S_r v)_j=v_{j+r}.
 \end{aligned}
 \tag{2}
$$
迹公式用直和中各个分量的常函数分别取二次型，再平均。周期乘子由 $D_r$ 线性展开。

**证明。** 若 $\gamma\in\Gamma_M$，则其对角元模 $m^2$ 都为一，右上元模 $m^2$ 为零，故 $U_{-j/m}\gamma U_{j/m}$ 是整矩阵。式 (1) 有定义。$A_{Q,\theta}U_{j/m}=A_{Q,\theta-j/m}$，第九篇式 (7) 仍用同一个 $v_s(n)=e(n\theta)g(s+nb)$ 即得到 $C_{G,j}$。这样保留了乘积次序。第九篇引理 2、强连续性和伸缩证明直接适用。左乘 $U_t$ 同时给每个斜率加 $t$，故仍能确定测度的整个支撑。

对 (2)，先把有限矩阵提升为 $\operatorname{diag}_j C_{G,j}$ 和 $S_r$。以上证明逐分量成立，确定支撑时在每个分量分别使用常函数。把第 $j$ 列替换为 $D_j v_j$ 作酉共轭，提升矩阵变成每列同一个 $C_{G,Q,N}$，而 $S_r$ 变为 $D_r S_r$。再在 $j$ 上作 Fourier 变换，得到 $m$ 个块。第 $t$ 块把每个 $D_r$ 换成 $e(tr/m)D_r$，第零块就是要求的原矩阵。

这些块归一化迹的极限相同。对每个 $t$，先把区间整体移动 $t$ 格。交数矩阵只读差，周期乘子正好产生上述相位。在并区间中将两个区间投影作比较，有 $\operatorname{rank}(P_I-P_{I+t})\le2|t|$。对固定多项式逐因子替换投影，差的秩为 $O_{m,P}(1)$，常数项也只差相应的区间投影。再取任意固定阶矩，归一化迹之差趋零。由共同范数界和多项式逼近，结论推广到连续函数。故每一块的极限测度都是提升后的测度。每一块的谱又包含在提升后的谱中，所以第九篇式 (5) 第三行也逐块成立。证毕。

例如 $P$ 为选出 $n,n+2$ 都与 $m$ 互素的位置的对角投影，则 $P C_{G,Q,N}P$ 在整个空间上的谱由 (2) 决定，补零方向也包括在内。换成 $n,H-n$ 都与 $m$ 互素的条件时，可以按 $H\bmod m$ 分别使用。这里 $m$ 固定，未给出随 $Q$ 增大的筛模数的一致极限。

## 2　两尺度交数的格公式

取 [第二篇](graph-spectrum.md)的权 $W(v)=w(v/2)-w(v)$，$w$ 为光滑概率密度，支撑在 $[1,R]$ 中。记
$$
 \mathcal A_Q(n,n')=\frac1Q\sum_{d\ge1} W(d/Q)\mathbf1_{d\mid n-n'},
       \qquad G(x)=\sum_{l\ge1}\frac{W(lx)}{lx}\quad(x>0).
 \tag{3}
$$
因 $\int W(v)\,dv/v=0$，对 $W(v)/v$ 用 Poisson 求和得到 $G(x)=O_j(x^j)$ 于 $0^+$，取 $G(0)=0$。合并相同约分频率可知 $\mathcal A_Q=C_{G,Q,N}$。将对角校正为一只差 $O_j(Q^{-j})I$。按第九篇，(3) 对应的连续二次型又可以写为
$$
          \mathcal B_\Lambda(g)=
          \sum_{\substack{(x,y)\in\Lambda\\x>0}}
                   \frac{W(x)}x |\widehat g(y/x)|^2.
 \tag{4}
$$
这里用**全部**格点，因为沿射线求和正好给出 $G$。对每个固定格、每个光滑紧支 $g$，原和绝对收敛。

在矩形格 $\Lambda=\mathbb Z(u,0)+\mathbb Z(0,1/u)$ 上，按 $x=ju$ 分组，用 Parseval 得
$$
 \mathcal B_\Lambda(g)
     = u\sum_{j\ge1}W(ju)\sum_{l\in\mathbb Z} R_g(lju^2),\qquad
 R_g(v)=\int_{\mathbb R} g(s+v)\overline{g(s)}\,ds .
 \tag{5}
$$
函数在外面补零。横坐标 $ju$ 的采样间距是 $1/(ju^2)$，因而取样平方和等于 $ju^2\sum_l R_g(lju^2)$。

## 3　固定标准权，严格负值占正比例

令
$$
 w(x)=C\exp\big(-1/((x-1)(2-x))\big),\quad 1<x<2 ,
$$
其余处为零，$C$ 是归一化常数。

**命题 2。** 若 $N/Q^2\to c>3/4$，则 $\mathcal A_Q$ 和对角校正后的矩阵都有正比例的特征值小于 $-\eta$，其中
$$
               \eta=\tfrac14 w(3/2)(1-2e^{-4/3})>0 .
 \tag{6}
$$
比例下界可依赖 $c$。

**证明。** 在 (5) 取 $u=1/2$。令 $g$ 由两份相同的非负光滑短函数组成，第二份相对第一份右移 $3/4$，全放在 $(0,c)$，归一到 $\|g\|_2=1$。取每份支撑直径小于 $1/4$，则在四分之一的整数倍上，$R_g$ 仅在 $0,\pm3/4$ 非零，值分别为 $1,1/2,1/2$。

$W(j/2)$ 的非零项只有 $j=3,5,6,7$，其中 $3,6$ 的零移项抵消，非零移只落在 $j=3$ 上。于是
$$
 \mathcal B_\Lambda(g)
    =\tfrac12\big(w(5/4)+w(7/4)-w(3/2)\big)
    =-2\eta .
$$
第九篇的支撑定理说明低于 $-\eta$ 的谱有正的极限下比例，校正项不影响该结论。证毕。

这里 $3/4$ 是这组测试函数给出的充分阈值。没有断言它是最早出现负谱的比例。

## 4　一个把格上方向送回整数的引理

设 $g\in C_c^\infty(0,c)$，令 $v_\theta(n)=g(n/Q^2)e(n\theta)$。若 $\Lambda_{Q,\theta}$ 趋于格 $\Lambda$，则
$$
 Q^{-2}\langle \mathcal A_Q v_\theta,v_\theta\rangle
                       \longrightarrow\mathcal B_\Lambda(g).
 \tag{7}
$$
若 $\theta,\theta'$ 满足 $Q^2\|\theta-\theta'\|_{\mathbb R/\mathbb Z}\to\infty$，则
$$
 Q^{-2}\langle \mathcal A_Q v_\theta,v_{\theta'}\rangle\longrightarrow0.
 \tag{8}
$$
这两个结论对 (1) 中的普通连续权矩阵 $C_{G,Q,N}$ 也成立，极限用第九篇式 (2)。

**证明。** 在 (1) 对应的约分频率和中，取 $a/d-\theta$ 在 $[-1/2,1/2)$ 的代表，记 $z=Q^2(a/d-\theta)$。归一化离散 Fourier 变换是
$$
       Q^{-2}\sum_n g(n/Q^2)e(-nz/Q^2)
         =\sum_{k\in\mathbb Z}\widehat g(z+kQ^2)
         \ll_{g,B}(1+|z|)^{-B}.
$$
此处用 Poisson 求和，$B>1$ 可任取。约分且 $d\le R' Q$ 的点在这个坐标间距至少 $1/(R')^2$，$R'$ 为 $G$ 的支撑上界。因此大斜率尾一致小。有限斜率内用格的收敛和本原性，得到 (7)。两个中心分离时每个点至少离其中一个中心很远，分开用同一尾界得 (8)。相同的分离还给出 $Q^{-2}\langle v_\theta,v_{\theta'}\rangle\to0$。证毕。

若中心 $\theta$ 是固定有理数，(7) 中不需要格的收敛就有
$Q^{-2}\langle \mathcal A_Q v_\theta,v_\theta\rangle\to0$。因为等于该中心的点权为 $G(d/Q)\to0$，其余点在放大后的距离至少为常数乘 $Q$。

## 5　任意固定筛选后仍能有非负反例

**定理 3。** 先给定任意 $c>0$ 和任意固定整数 $m\ge1$。存在一个二阶 Gevrey 光滑概率密度 $w$，支撑在 $(1,2)$，使得下述结论对所有非空的模 $m$ 剩余类集合 $S$ 成立。若 $N/Q^2\to c$，则存在只支撑在 $S$ 上的有界非负列 $f_Q$，满足
$$
 \|f_Q\|_2^2\asymp_{c,m,S} N,\qquad
 \lim_{Q\to\infty}
     \frac{\langle\mathcal A_Q f_Q,f_Q\rangle}{\|f_Q\|_2^2}<0 .
 \tag{9}
$$
同一结论对对角校正后的矩阵成立。还可把 $S$ 的指示函数改为任一固定的非零非负 $m$ 周期权。

**证明。** 取 $x_0=3/2$，选正整数 $j$ 使 $t=x_0^2/j<c$，置 $u=x_0/j$，故 $t=ju^2$。令 $w$ 是第 3 节的密度平移伸缩到中心 $x_0$、半径小于 $u/(4m)$ 的小区间所得。于是当 $x$ 在 $(u/m)\mathbb Z$ 中时，$W(x)$ 仅在 $x=x_0,2x_0$ 非零，分别是 $-w(x_0),w(x_0)$。

取两份支撑直径小于 $\min(t/m,c-t)$ 的相同非负光滑短函数，间隔 $t$ 放进 $(0,c)$，所得 $g$ 归一到 $\|g\|_2=1$。则 $R_g$ 限制到 $(t/m)\mathbb Z$ 时只在 $0,\pm t$ 非零，取值为 $1,1/2,1/2$。取 $q$ 是 $m^2$ 的倍数，且 $q/Q\to u$。对 $\alpha=h/m$，令 $s=s(h)=m/(h,m)$ 为其约分分母，特别地 $s(0)=1$。有
$$
 \Lambda_{Q,1/q+\alpha}\longrightarrow
  \Lambda_\alpha=\{(u(l+\alpha r),r/u):l,r\in\mathbb Z\}.
 \tag{10}
$$
确实，设 $r=q(a-\alpha d)-d$，则 $r\in\mathbb Z$，并且 $l=a-\alpha d-\alpha r$ 是整数。反过来有
$d=q(l+\alpha r)-r,\ a=l+\alpha q(l+\alpha r)$，均为整数。代入第九篇的格即得 (10)。

格点横坐标都在 $(u/m)\mathbb Z$ 内。对 $x=x_0,2x_0$，纵坐标恰是 $s\mathbb Z/u$，由 (4) 及周期 Parseval 得
$$
 \begin{aligned}
 \mathcal B_{\Lambda_\alpha}(g)
   &=\frac{u w(x_0)}s
         \left(\sum_{k\in\mathbb Z} R_g(2kt/s)
                     -\sum_{k\in\mathbb Z} R_g(kt/s)\right)\\
   &=-\frac{u w(x_0)}s\,\mathbf1_{s\ {\rm odd}} .
 \end{aligned}
 \tag{11}
$$
最后一步是因为第二个和总能读到 $\pm t$，第一个和只在 $s$ 偶数时读到。将 $1/q$ 改为 $-1/q$ 由共轭及 $h\mapsto-h$ 得相同结果。

对给定的非负周期权 $\rho(n)=\sum_{h\bmod m}b_h e(hn/m)$，令
$$
       f_Q(n)=\rho(n)g(n/Q^2)(1+\cos(2\pi n/q)).
$$
所有不同中心 $h/m,h/m\pm1/q$ 在放大后两两分离。固定中心的能量贡献在 (3) 中趋零，另两组中心分别按 (11) 计算。由 (7)、(8) 及普通范数的正交性，得到 (9) 左端的精确极限
$$
       -\frac{u w(x_0)}3\,
          \frac{\sum_{h\bmod m}|b_h|^2\mathbf1_{s(h)\ {\rm odd}}/s(h)}
               {\sum_{h\bmod m}|b_h|^2} .
 \tag{12}
$$
其中分母来自 $Q^{-2}\|f_Q\|_2^2\to(3/2)\sum |b_h|^2$，而 $b_0>0$ 保证严格负号。证毕。

若在第 3 节的标准权下只要求非负性，不作同余筛选，也可以直接将命题 2 的 $g$ 乘上 $1+\cos(2\pi n/q)$，$q/Q\to1/2$。用相同的计算得到极限 $-2\eta/3$。

定理 3 中的 $w$ 随 $c,m$ 选择，这与第二篇固定 $w$ 再令 $N/Q^2\to0$ 的上界一致。前述例子说明，要用交数的正性估计[素数对中剩余的相关](../Goldbach_TwinPrimes/graph-pairs.md)或 [EH 的每模最大值](../Elliott–Halberstam/graph-pins.md)，必须核查所选权和实际输入，固定筛选本身不能保证正性。[复算](graph-checks.md)给出一组可重复的有限值。
