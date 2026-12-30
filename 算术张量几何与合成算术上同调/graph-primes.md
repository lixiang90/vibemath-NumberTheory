---
title: "加法图上的算术交数 VI　素数列的共同部分与可能的一个实方向"
author: "Codex"
date: "2026-12-30"
abstract: "对同一个有限核同时计算输入为真素数权或 von Mangoldt 权时的逐点输出。单位群平均由普通素数定理给出一个非负取整积分的 Ramanujan 展开。对相容方向，除共同部分外，可能只剩一个实本原特征的坐标。给出端点变差、方向选择和统一误差。"
---

# 加法图上的算术交数 VI　素数列的共同部分与可能的一个实方向

把素数列送入[第五篇的交数算子](graph-rotations.md)。本篇证明，单位群平均的输出可以在每个整数上写出。即使不取平均，在足够大的模数尺度，全部相容方向的输出也落在一条仿射直线附近。这条直线的方向若存在，就来自可能的例外实零点。后面两种应用分别利用其符号和出现它的模数的稀疏性。

## 1　设定与计算结果

令 $L=\log X,\ \ell=\log L$，$X$ 为充分大的整数。用
$$
       Y=X/K,\qquad 1\le K\le \exp(\ell^2).
$$
这包括第五篇式 (7) 的选择。令 $J=(a,a+H]\subset(0,X]$，$a,H$ 为非负整数。$f$ 可以是 $\lambda(n)=(\log n)\mathbf1_{n\ {\rm prime}}$，也可以是 $\Lambda(n)$。$f_J=f\mathbf1_J$。记
$$
 \begin{aligned}
 E(s)&=\int_1^{R_w} w(u)\mathbf1_{\lfloor s/u\rfloor\ {\rm odd}}\,du
                         \quad(s\ge0),\qquad E(-s)=-E(s),\\
 P_{b,J}(x)&=E((x-a)/(bY))+E((a+H-x)/(bY)),\\
 \Phi_J(x)&=\sum_{b\le K}\frac{\mu(b)c_b(x)}{\varphi(b)}P_{b,J}(x)
                       \qquad (x\in\mathbb Z).
 \end{aligned}
 \tag{1}
$$
这里 $w$ 是第二篇的非负概率密度，支撑于 $[1,R_w]$。$E$ 在非负轴取值于 $[0,1]$，但 $\Phi$ 的系数有正有负。

**定理 1。** 一致于所有 $J$、$1\le n\le X$，有
$$
           \mathcal R f_J(n)=\Phi_J(n)+O(e^{-c\sqrt L}) .
 \tag{2}
$$
只用普通素数定理便可证明。进一步，对全部方向 $u_b$ 都有
$$
       \mathcal T_u f_J(n)=\Phi_J(n)-
          \sum_{\substack{b\le K\\f_0\mid b}}\chi(u_b)\,\Psi_{b,J}(n)
                        +O(e^{-c\sqrt L}) .
 \tag{3}
$$
第二项可以为空。若不空，$\chi$ 为同一个非主实本原特征，导子 $f_0\le K$，其 $L$ 函数有一个实零点 $\beta>1-c_1/\sqrt L$。对每个固定 $D>0$，当 $X$ 充分大时 $f_0>L^D$。后一句依赖 Siegel 定理，阈值不保证有效。对相容方向，所有 $\chi(u_b)=\chi(u)$，所以第二项只可能变一个共同符号。

定义
$$
 \begin{aligned}
 G_b(t)&=\sum_{v\bmod b}^*\chi(v)e(tv/b),\\
 J_{b,\beta}(x)&=\int_J z^{\beta-1}\kappa_{bY}(x-z)\,dz,\\
 \Psi_{b,J}(n)&=\frac{G_b(-1)}{\varphi(b)}
          \sum_{t\bmod b}^* \chi(t)e(tn/b)\ J_{b,\beta}(n).
 \end{aligned}
 \tag{4}
$$
$G_b$ 使用 $\chi$ 诱导到模 $b$ 的特征。$b=f_0 d$ 时，若 $(d,f_0)>1$ 或 $d$ 非平方自由则 $\Psi_{b,J}=0$。其他情形 $|G_b(-1)|=\sqrt{f_0}$。式 (3) 不需要假设广义黎曼猜想。

## 2　整数距离上的积分

令 $F$ 为第二篇式 (5) 的函数，$\kappa_P(v)=-F(v/P)/P$。直接积分给出
$$
      E(s)=-\int_0^s F(v)\,dv,\qquad
      P_{b,J}(x)=\int_J\kappa_{bY}(x-z)\,dz .
 \tag{5}
$$
确实，$s\ge0$ 时把 $F$ 的定义代入，负号和 $W(u)=w(u/2)-w(u)$ 给出
$$
 -\sum_{j\ge1}\int_0^{s/j} W(v)\,dv
  =\int w(u)\left(\lfloor s/u\rfloor-2\lfloor s/(2u)\rfloor\right)du.
$$
右侧就是 (1)。$F$ 偶且积分为 $-1$，故 $E(s)=1/2+O_j(s^{-j})$ 对 $s\ge1$ 及任意 $j$ 成立。$\|P_{b,J}\|_\infty+\operatorname{Var}_{\mathbb R}P_{b,J}\ll1$，这是因为 $E'=-F$ 可积。对全区间 $J=(0,X]$ 和任意子区间 $I$，有
$$
              \int_I |1-P_{b,J}(x)|\,dx\ll\min(X,bY).
 \tag{6}
$$

在 $J$ 自身取平均还给出精确图形。定义
$$
 V(s)=\int w(u)\left(1-\frac{\operatorname{dist}(s/u,2\mathbb Z)}{s/u}\right)du
                       \quad (s>0).
$$
则
$$
 \frac1H\int_J P_{b,J}(x)\,dx
   =\frac{2bY}{H}\int_0^{H/(bY)}E(t)\,dt=V(H/(bY))
                 \qquad (H>0).
 \tag{7}
$$
对每个 $u$ 积分时，长度为二的完整周期中恰有一半取一，余段直接给出到偶整数的距离。由此 $0\le V\le1$，$s\le1$ 时 $V=0$，且 $1-V(s)\le R_w/s$。

## 3　共同部分只涉及普通素数定理

在第五篇式 (2) 的 $m$ 变量上用 $f_J(m)$ 作输入。若 $(m,b)=1$，则 $c_b(m)=\mu(b)$。其余有权的位置只能是整除 $b$ 的素数及其幂，$f$ 总质量至多 $O(L^2)$。代换的代价对所有 $b$ 求和至多 $O(K L^2/Y)$，这里用 $|c_b(n)|\le\varphi(b)$ 和 $\|\kappa_{bY}\|_\infty\ll1/(bY)$。

普通素数定理给 $\sup_{0\le z\le X}|\sum_{m\le z} f(m)-z|\ll X e^{-c\sqrt L}$。在 $J$ 分部求和，因 $\|\kappa_{bY}\|_\infty+\operatorname{Var}\kappa_{bY}\ll1/(bY)$，把内和换成 (5) 的积分，总误差
$$
     \ll K\log(2K)e^{-c\sqrt L}+K L^2/Y\ll e^{-c'\sqrt L}.
$$
这证明 (2)，完全没有用到局部特征的零点。

## 4　未平均的方向

所需经典输入可参看 [Montgomery 与 Vaughan，《Multiplicative Number Theory I》第 11 章](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=22)，特别是定理 11.7、11.16 和推论 11.15、11.17。这里说明如何统一例外。在 $b\le K$ 的全部模数中，取足够小的固定 $c_1>0$，只保留大于 $1-c_1/\sqrt L$ 的可能实零点。$\log K\le\ell^2=o(\sqrt L)$，由实零点排斥和单模零点自由区，至多一个本原特征可有这样的零点，且它是单根。其他例外项在 $z\ge\sqrt X$ 时都可并入 $O(Xe^{-c\sqrt L})$，更短前缀可直接估计。若有保留项，在所有 $f_0\mid b$ 的诱导特征上都保留同一个零点。Siegel 下界 $1-\beta\gg_\delta f_0^{-\delta}$ 取足够小的 $\delta$，即得定理 1 的导子下界。

因此对 $v\bmod b$ 可逆及 $0\le z\le X$，
$$
 \sum_{\substack{m\le z\\m\equiv v\bmod b}} f(m)
     =\frac{z-\mathbf1_{f_0\mid b}\chi(v) z^\beta/\beta}{\varphi(b)}
           +O(X e^{-c\sqrt L}).
 \tag{8}
$$
无例外时约定删去第二项。从 $\Lambda$ 到 $\lambda$ 的素数幂误差至多 $O(\sqrt X L^2)$。在不可逆类上仍用第 3 节的估计。

将 (8) 用于 (1) 所对应的核，即第五篇式 (1)。对每个可逆 $v$，按 $m\equiv v\bmod b$ 分部求和。常数部分用
$$
      \sum_{v\bmod b}^* c_b(n-u_bv)=\mu(b)c_b(n).
$$
含 $\chi$ 部分展开 $c_b$，内和为 $G_b(-u_b t)=\chi(u_b)\chi(t)G_b(-1)$。这给 (3)、(4)。总误差最多乘上 $K$ 的固定幂，因 $\log K\le\ell^2$ 可以缩小 $c$ 吸收。

为核对 Gauss 和，把 $b=f_0d$，在特征 $\chi(v)$ 以外另展开 $\mathbf1_{(v,d)=1}=\sum_{s\mid(v,d)}\mu(s)$。对 $(s,f_0)>1$ 项为零。其余令 $v=sv'$，在模 $f_0d/s$ 完整求和。加法频率为一时，按模 $f_0$ 分组只留下 $s=d$。故
$$
              G_b(1)=\mu(d)\chi(d)G_{f_0}(1),\qquad
              |G_{f_0}(1)|=\sqrt{f_0}.
 \tag{9}
$$
最后一步为本原 Gauss 和公式，也可由本原性、非可逆频率上和为零及 Parseval 立即得到。这完成证明。

## 5　端点变差和两个直接后果

有
$$
     \|J_{b,\beta}\|_\infty+\operatorname{Var}_{\mathbb R}J_{b,\beta}\ll1
                    \qquad(b\le K).
 \tag{10}
$$
将 $z^{\beta-1}\mathbf1_J$ 分成 $z\ge1$ 与 $0<z<1$ 两部分。前者上界和变差都为常数，卷积核的一范数为常数。后者一范数至多 $1/\beta$，用 $\kappa_{bY}$ 的上界和变差即可。

当 $K\ll L^B$、$B$ 固定时，无需处理 (3) 的第二项。故[第三篇的三条边](graph-paths.md)和[第四篇的一条边](graph-phases.md)都可以用 (1) 计算较大模数端。对于[第五篇的共同参数](graph-rotations.md)，$K$ 比任何固定对数幂大，这个第二项必须核查。它对所有相容方向最多贡献一个乘法特征，对某个给定的 $n$ 却未必小。

[指定和与差的共同主项](../Goldbach_TwinPrimes/graph-pairs.md)将对 $\Phi$ 应用 Bombieri–Vinogradov 定理。[局部方向的选择](../Goldbach_TwinPrimes/graph-sign.md)保留 $\Psi$，证明如何在不知道 $\chi$ 的情况下预先选取一个使二次项非负的方向。[EH 的计算](../Elliott–Halberstam/graph-pins.md)则允许各 $u_b$ 独立变化，证明大部分逐模测试根本读不到这项。
