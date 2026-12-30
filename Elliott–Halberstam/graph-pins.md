---
title: "加法图与 EH I　同一个剩余函数、全部端点和每模最坏类"
author: "Codex"
date: "2026-12-30"
abstract: "计算加法图比较函数在等差数列中的和。保留每个模数独立选择的端点和最坏可逆类。证明即使各个分母的有限处方向独立选择，非零位移部分仍在 EH 范数下给出完整主项。给出同一数列的本原加法频率检验和单步相位检验。"
---

# 加法图与 EH I　同一个剩余函数、全部端点和每模最坏类

[素数配对篇](../Goldbach_TwinPrimes/graph-pairs.md)从指定和与差中分离出同一列数 $r_X$ 的二点相关。本篇证明，**同一个 $r_X$** 在等差数列上的和正好保留 Elliott–Halberstam 问题的全部困难。在这里还可以对每个模数和剩余类各自改变图的有限处方向。

## 1　端点与模数范围

取充分大的整数 $X$，$L=\log X$，$\ell=\log L$，令
$$
    e^{\ell^2/2}/8\le K\le e^{\ell^2/2},\quad Y=X/K,\qquad
    1\le M\le X e^{-\ell^2}.
$$
对支撑于 $[1,X]$ 的数列 $v$，记
$$
 \begin{aligned}
     S_q(v;a,y)&=\sum_{\substack{1\le n\le y\\n\equiv a\bmod q}}v(n),\\
     \mathcal D_M(v)&=\sum_{q\le M}
              \max_{(a,q)=1}\sup_{0\le y\le X}|S_q(v;a,y)|,\\
     \mathcal E_M(v)&=\sum_{q\le M}\max_{(a,q)=1}\sup_{0\le y\le X}
                 |S_q(v;a,y)-y/\varphi(q)|.
 \end{aligned}
 \tag{1}
$$
令 $\lambda(n)=(\log n)\mathbf1_{n\ {\rm prime}}$，$f$ 为 $\lambda$ 或 $\Lambda$ 在此区间的限制。普通 EH 在这里指每个固定 $0<\theta<1,\ A>0$ 都有 $\mathcal E_{X^\theta}(\Lambda)\ll_{\theta,A} XL^{-A}$。我们的比较式也适用于更大的移动上限 $Xe^{-\ell^2}$。这样的比较没有假定该上限的 EH 成立。

使用[交数理论第六篇](../算术张量几何与合成算术上同调/graph-primes.md)的 $J=(0,X]$。写
$$
    P_b(t)=E(t/(bY))+E((X-t)/(bY)),\qquad
    \Phi(n)=\sum_{b\le K}\frac{\mu(b)c_b(n)}{\varphi(b)} P_b(n),
                  \qquad r_X=\lambda-\Phi .
 \tag{2}
$$
$E(s)$ 为 $\lfloor s/u\rfloor$ 取奇数的 $w(u)\,du$ 概率，$s\ge0$。$c_b$ 是 Ramanujan 和。此处所有函数均限制到 $[1,X]$。

**定理 1。** 一致于上述 $M$，任意固定 $A>0$ 都有
$$
 \begin{aligned}
   \mathcal E_M(\Phi)&\ll_A XL^{-A},\\
   |\mathcal E_M(f)-\mathcal D_M(r_X)|&\ll_A XL^{-A}.
 \end{aligned}
 \tag{3}
$$
更强地，用[第五篇式 (1)](../算术张量几何与合成算术上同调/graph-rotations.md)的零对角交数，有
$$
   \sum_{q\le M}\max_{(a,q)=1}\sup_{0\le y\le X}
     \sup_{(u_b,b)=1}
        |S_q(\mathcal T_u f;a,y)-y/\varphi(q)|
                       \ll_A XL^{-A}.
 \tag{4}
$$
内层上确界遍历全部 $b\le K$ 的单位选择，不要求相容。取 (4) 中的任一固定方向，或者单位群平均，均可在 (3) 第二行用 $f-\mathcal T_u f$ 或 $f-\mathcal R f$ 替换 $r_X$。第五篇给出的三步计算误差也可并入 (4)。

## 2　周期项与端点

设
$$
             V_b(n)=\sum_{t\bmod b}^* v_t e(tn/b),\qquad
                    |v_t|\le C/\varphi(b).
$$
对 $\|P\|_\infty+\operatorname{Var}_{[0,X]}P\ll1$，
$$
 S_q(V_bP;a,y)=\frac{\mathbf1_{b\mid q}V_b(a)}q\int_0^y P(t)\,dt
                           +O(CL^2).
 \tag{5}
$$
若 $b\mid q$，这是等距求和与积分的有界变差比较。否则令 $s=b/(b,q)>1$，沿等差数列的步频约分分母为 $s$。所有 $t\bmod b$ 的可逆类在约分后等重遍历模 $s$ 可逆类。几何级数及分部求和给误差上界
$$
       \ll\frac C{\varphi(s)}
               \sum_{j\bmod s}^*\frac1{\|j/s\|_{\mathbb R/\mathbb Z}}
                 \ll C \frac{s\log(2s)}{\varphi(s)}\ll CL^2 .
$$
这一步避免把每个周期的完整长度当成端点误差。

由第六篇的端点变差估计，在 $(a,q)=1$ 时，将 (5) 用于 (2) 得
$$
 S_q(\Phi;a,y)=
   \frac1q\sum_{\substack{b\mid q\\b\le K}}\frac{\mu^2(b)}{\varphi(b)}
                         \int_0^y P_b(t)\,dt+O(KL^2).
 \tag{6}
$$
因此这一主项在所有可逆类上相同。用
$$
          \sum_{b\mid q}\frac{\mu^2(b)}{\varphi(b)}
                         =q/\varphi(q),\qquad
          \int_0^X|1-P_b(t)|\,dt\ll \min(X,bY)
$$
可将 (6) 与 $y/\varphi(q)$ 的差逐模相加。记住 $b>K$ 时要补入整段主项。所得总代价至多
$$
 \begin{aligned}
  &\ll MKL^2+
     \sum_{b\le M}\frac{\mu^2(b)\min(X,bY)}{\varphi(b)}
                \sum_{\substack{q\le M\\b\mid q}}\frac1q\\
  &\ll MKL^2+ Y L^2 .
 \end{aligned}
 \tag{7}
$$
最后对 $b\le K$ 用 $\sum_{b\le K}\mu^2(b)/\varphi(b)\ll\log(2K)$，对 $b>K$ 用 $\sum_{b>K}\mu^2(b)/(b\varphi(b))\ll1/K$，这两式可由[素数配对篇第 5 节](../Goldbach_TwinPrimes/graph-pairs.md)的卷积计算得到。在本篇的 $M,K$ 下，(7) 小于任意固定负对数幂乘 $X$。这证明 (3) 第一行。

## 3　任意方向可能增加什么

使用交数理论第六篇式 (3)、(4)。逐点的 $O(e^{-c\sqrt L})$ 乘 $\sum_{q\le M}(1+X/q)$ 后仍可忽略。若出现例外特征，记导子为 $f_0$。在 $b=f_0d$ 上，(5) 的 $C$ 至多是 $\sqrt{f_0}$，乘 $J_{b,\beta}$ 时变差由第六篇式 (10) 控制。故每个模数上全部端点误差
$$
               \ll (K/f_0)\sqrt{f_0}L^2\le KL^2 .
$$
主项只在 $b\mid q$ 时出现。此时 $a$ 是模 $b$ 的单位，两个 Gauss 和的模长至多 $\sqrt{f_0}$，故主项绝对值之和
$$
     \ll \mathbf1_{f_0\mid q}\frac Xq
        \sum_{\substack{b\mid q\\f_0\mid b}}\frac{f_0}{\varphi(b)}
       \ll \mathbf1_{f_0\mid q}\frac Xq\tau(q)L .
$$
全部估计已经对各方向取绝对值。对模数相加，得到
$$
             \ll MKL^2+XL^3\tau(f_0)/f_0 \ll_A XL^{-A}.
 \tag{8}
$$
最后一步用 $f_0$ 比每个固定对数幂大，以及 $\tau(f_0)\le 2\sqrt{f_0}$。结合 (7) 得 (4)。

这里和[哥德巴赫的方向选择](../Goldbach_TwinPrimes/graph-sign.md)有一处量词差别。若只看一个固定偶数，它可以恰好被 $f_0$ 整除。对 EH 的模数和，$f_0$ 的倍数已经足够稀疏。

## 4　去掉素数幂仍保留移动上限

对平方项，模 $q$ 的可逆平方根个数至多 $2^{\omega(q)+1}$，由奇素数幂处至多两个、二幂处至多四个和中国剩余定理得到。因此总贡献至多
$$
             \ll L\sum_{q\le M}\tau(q)(1+\sqrt X/q)
                 \ll ML^2+\sqrt X L^3 .
$$
次数至少三的不同素数幂组成集合 $\mathcal H$，大小至多 $O(X^{1/3}L)$。若模 $q$ 某类有 $k$ 个点，则有 $k(k-1)$ 个非对角有序对，其差被 $q$ 整除。故最坏类的点数总和不超过
$$
 M+\sqrt{M}\left(
    \sum_{\substack{x,y\in\mathcal H\\x\ne y}}\tau(|x-y|)\right)^{1/2}
                 \le M+X^{5/6+o(1)} .
$$
用到标准约数界 $\max_{n\le X}\tau(n)=X^{o(1)}$，也可逐个小素数吸收常数证明。乘回 $L$ 足够。于是 $\mathcal D_M(\Lambda-\lambda)\ll_A XL^{-A}$。由三角不等式和 (7) 即得 (3) 第二行。证毕。

## 5　只保留本原加法分母

令
$$
 B_q(v;a,y)=\frac1q\sum_{n\le y} c_q(n-a)v(n).
$$
不含任何平均误差项的下列条件与 $\mathcal E_M(\Lambda)\ll_A XL^{-A}$ 对所有 $A$ 成立等价：
$$
      \boxed{\displaystyle
        \sum_{K<q\le M}\max_{(a,q)=1}\sup_{0\le y\le X}
                   |B_q(r_X;a,y)|\ll_A XL^{-A}\quad(\forall A>0).}
 \tag{9}
$$
也可以直接用 $\lambda$ 或 $\Lambda$ 替换 (9) 中的 $r_X$。

为证明，注意两个精确公式
$$
 S_q(v;a,y)=\sum_{d\mid q}\frac dq B_d(v;a,y),\qquad
 B_q(v;a,y)=\sum_{d\mid q}\mu(q/d)\frac dq S_d(v;a,y).
 \tag{10}
$$
两向求和均只损失 $O(L)$。小分母 $q\le K$，$r_X$ 的第一种读数由 (7) 及 Bombieri–Vinogradov 定理控制，第二种由 (10) 控制。对大分母 $q>K$，将 (6) 代入第二式。每个主项 $b\le K$ 的系数含 $\sum_{b\mid d\mid q}\mu(q/d)=0$。剩余误差相加至多 $O(MKL^3)$。再用第 4 节即得两种替换。这里保留的是最坏可逆类，加法本原投影与乘法本原投影的关系见[交数理论第一篇](../算术张量几何与合成算术上同调/graph-intersection.md)式 (12)–(14)。

## 6　进一步压缩到单个相位

本节单独取固定 $B>0$，$Q=X^{3/4},\,R=X^{1/4}/L^B$。按[第四篇](../算术张量几何与合成算术上同调/graph-phases.md)等概率选择 $r\in[R,2R]$ 中的素数和 $c\in[1,r-1]$。用零对角单步核
$$
     S(n)=e(-cn/r)T_Q(n),\qquad v_{r,c}=f-S*f
$$
并将输出限制到 $[1,X]$。则 EH 的同一上限估计对全部精度成立，等价于
$$
  \mathbb E_{r,c}\sum_{2L^B<q\le M}
  \max_{(a,q)=1}\sup_{0\le y\le X}
  \left|B_q(v_{r,c};a,y)-\frac{y\mu^2(q)}{q\varphi(q)}\right|
                    \ll_A XL^{-A}\qquad(\forall A>0).
 \tag{11}
$$
证明只需将第四篇的单步误差通过 (10) 传递，多损失一个 $O(L)$。较大模数 $rQ$ 的非零位移核对应 $K'=X/(rQ)\le L^B$。由交数理论第六篇，它作用在 $f$ 上给出 $K'$ 的 (2)，误差省任意对数幂。对 $q>2L^B$，(6) 的主项仍逐一消失，剩余总误差 $O(ML^{B+3})$。小分母由 Bombieri–Vinogradov 处理。最后将 $S_q(f)-y/\varphi(q)$ 代入 (10)，在每个素数幂上反演给出 (11) 中的本原主项。

**固定 $B$ 时不能删去 (11) 的中心项。** 若 $M\ge4L^B$，只取 $2L^B<q\le4L^B$ 的素数模和 $y=X$。由上面已经证明的单步误差估计以及小模数素数定理，这一段的中心化总误差在期望下省任意对数幂。中心项本身由素数定理求和至少为
$$
                  X\sum_{2L^B<p\le4L^B}\frac1{p(p-1)}
                        \gg_B \frac{X}{L^B\log L}.
 \tag{12}
$$
故未中心化的同一检验对全部精度必定失败。若每个所需精度重新选择足够大的 $B$，则中心项的总和至多 $O(X/L^B)$，此时可省去。(9) 的 $K$ 已超过所有对数幂，故从一开始就无需此项。

式 (3)、(4)、(9) 给出了未决部分的具体检验。要在平方根以上得到新的完整分布指数，仍须控制 (9) 的绝对值和。[分离模型](../算术张量几何与合成算术上同调/graph-models.md)说明即使已知每个非零偶差与每个偶数和的主项，在一般集合上也不能据此推出 (9)。
