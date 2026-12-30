---
title: "素数图与 EH I　两种倍率的三素数计数与起点例外"
author: "Codex"
date: "2026-12-30"
abstract: "对每个模数取最小不整除它的素数 g。固定一条起点列，要求两个素数之差 v−gu 或 v−g²u 除以模数后绝对值也为素数。两种计数具有相同主项。仅用大筛和经典平均定理，扣除少量模数后，每模可能失败的起点数至多是 q²/X 乘一个对数幂，端点可以移动。"
---

# 素数图与 EH I　两种倍率的三素数计数与起点例外

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

研究一条稀疏素数列，最省事的是读它的总量。若要从加法图上的交数恢复最坏剩余类的总量，能否完全避开同一列里的素数对？我们将分别在两条别的列上读数。一个特征是，连这两次读数也不必分开保存。

## 1　两种倍率与相同的中心

固定 $1/2<\theta<1$，令 $X$ 足够大，$L=\log X$。用真素数权 $\lambda(n)=(\log n)\mathbf1_{\mathbb P}(n)$，在零、负数和非整数处取零。对每个 $q$ 记
$$
 \begin{aligned}
 g=g(q)&=\min\{p\text{ 素数}:p\nmid q\},&
 N_q&=X/q, & \mu_q(y)&=y/\varphi(q),\\
 m_q(a,y)&=\sum_{u\le y,\ u\equiv a\bmod q}\lambda(u),&
 E_q&=\max_{a\bmod q}^{*}\sup_{0\le y\le X}|m_q(a,y)-\mu_q(y)|.
 \end{aligned}
$$
星号表示只取单位。以下基本范围为 $X^{1/3}\le q\le X^\theta$。素数定理给 $g\ll L$，因为全部小于 $g$ 的素数之积整除 $q$。对 $k=g,g^2$ 设
$$
 \begin{aligned}
 T_{q,k}(a,y)&=
   \sum_{\substack{1\le u,v\le y\\u\equiv a,\ v\equiv ka\bmod q}}
      \lambda(u)\lambda(v)\lambda(|v-ku|/q),\\
 U_q(a,y)&=\tfrac12(T_{q,g}(a,y)+T_{q,g^2}(a,y)),\\
 C_q&=\frac{g}{g-1}\prod_{p\nmid qg}\left(1-\frac1{(p-1)^2}\right).
 \end{aligned} \tag{1}
$$
三条列 $a,ga,g^2a$ 互异，因为 $q>g^2$。同一对 $(u,v)$ 也不会在两项中重复。辅助素数允许与端点素数相同。$2\mid qg$，故 $C_q$ 一致上下有界且为正。

**定理 1。** 对任意固定 $A>0$，在每段 $Q<q\le2Q$ 与基本范围的交集中，可先去掉 $O_{A,\theta}(Q L^{-A})$ 个模数。余下每模有一个例外集 $\mathcal B_q$，满足
$$
          |\mathcal B_q|\ll_{A,\theta}\frac{q^2}X L^{C(A,\theta)}.
 \tag{2}
$$
对每个不在例外集的单位 $a$，同时有
$$
 \begin{aligned}
 \sup_y |m_q(a,y)-\mu_q(y)|&\le N_q L^{-A},\\
 \max_{k=g,g^2}\sup_y|T_{q,k}(a,y)-C_q\mu_q(y)^2|
      &\le N_q^2 L^{-A}.
 \end{aligned} \tag{3}
$$
所有上确界均覆盖 $0\le y\le X$。在 $q\asymp X^{3/4}$ 处，每模仍可能有 $X^{1/2}$ 乘一个对数幂个例外起点。这是要继续处理的量级。

## 2　先把低分母从平方和里拿掉

先只证 (3) 第一行，允许任意固定精度。也允许模数上限换成 $X^{\theta'}$，其中 $\theta<\theta'<1$。下面给出细节，以免把适用于很大模数区间的均方估计直接套到所有 $Q$。

写 $e(t)=\exp(2\pi i t)$，$F_y(t)=\sum_{n\le y}\lambda(n)e(nt)$。对单位 $a$，按分母约分并作 Möbius 反演，得
$$
 \begin{aligned}
 q\,m_q(a,y)&=\sum_{d\mid q}B_d(a,y),\\
 B_d(a,y)&=\sum_{b\bmod d}^* e(-ab/d)F_y(b/d)
            =\sum_{r\mid d}\mu(d/r)\,r\,m_r(a,y).
 \end{aligned} \tag{4}
$$
将 $m_r$ 换成 $y/\varphi(r)$ 后，$B_d$ 变成 $b_d=y\mu(d)^2/\varphi(d)$。相加恰得 $q\mu_q(y)$。

取 $R=\sqrt X L^{-B}$，由带移动端点的 [Bombieri–Vinogradov 定理](https://people.math.harvard.edu/~landesman/assets/analytic-number-theory-notes.pdf#page=81)，对预先给定的任意 $J$ 可选定 $B$ 使 $\sum_{r\le R}E_r\ll_J XL^{-J}$。真素数权的转换见[交数与 EH 第一篇第 4 节](graph-pins.md)。于是
$$
 \sum_{Q<q\le2Q}\frac1q
   \sum_{\substack{d\mid q\\d\le R}}\sup_{a,y}^{*}|B_d-b_d|
 \ll \sum_{d\le R}\frac1d\sum_{r\mid d}rE_r
 \ll L\sum_{r\le R}E_r .                                  \tag{5}
$$
取 $J>2A+10$，用 Markov 不等式去掉 $O_A(Q L^{-A})$ 个模数。这一段在每条列中都可压到 $N_qL^{-A}/5$ 以内。高分母的中心项除以 $q$ 后一致至多 $O(N_q\tau(q)L/R)$，同样可以吸收。

余下的部分 $H_q(a,y)=q^{-1}\sum_{d\mid q,d>R}B_d(a,y)$ 在**全体类**上正交。固定 $y$，有
$$
 \begin{aligned}
 \sum_{Q<q\le2Q}\sum_{a\bmod q}|H_q(a,y)|^2
 &\ll \sum_{R<d\le2Q}\frac1d\sum_{b\bmod d}^* |F_y(b/d)|^2\\
 &\ll (Q+X/R)X L^2 \ll QX L^{2B+3}. 
 \end{aligned} \tag{6}
$$
第一步中 $\sum_{q\sim Q,d\mid q}q^{-1}\ll1/d$。第二步对每个二倍分母段 $d\sim D$ 用[加法大筛](https://personal.science.psu.edu/rcv4/LargeSieve.pdf#page=3)，该段贡献至多 $O((D+X/D)XL^2)$。最后一步可设 $2Q>R$，否则高分母部分为零。

把 $[0,X]$ 等分成 $\lceil L^{A+4}\rceil$ 段，在所有分点应用 (6)，再删去 $O_A(Q L^{-A})$ 个模数。余下每模在所有分点的平方和之和至多 $O_A(X L^{2B+2A+8})$。将超过 $N_qL^{-A}/5$ 的类全删掉，数目满足 (2)。网格间 $m_q$ 的变化不超过 $O(L(1+N_q L^{-A-4}))$，主项也足够平缓。这就得到第一行。

## 3　倍率进入 Fourier 估计的地方

给定 $D>0$，可取固定 $F$ 及 $R_1=\lfloor L^F\rfloor$，在 (1) 以
$$
       W(t)=\sum_{r\le R_1}\frac{\mu(r)}{\varphi(r)}c_r(t),
 \qquad c_r(t)=\sum_{b\bmod r}^*e(bt/r)                       \tag{7}
$$
替换 $\lambda(|t|)$，每个 $T$ 的误差为 $O_D(N_q^2L^{-D})$，对所有类、端点一致。确实，写 $u=a+qi,\ v=b+qj$，代表元从 $1$ 到 $q$，$b\equiv ka$，则 $t=j-ki+(b-ka)/q$。在 $|t|\le 3(k+1)N_q$ 上用[素数商恢复篇式 (3)](../算术张量几何与合成算术上同调/graph-prime-edges.md)，以 $(k+1)\lceil N_q\rceil$ 作长度参数。它仍在固定正幂与 $2X$ 之间。增大精度即可吸收 $k+1\ll L^2$。积分中第一列的 Fourier 变量成为 $k\alpha$，整数倍映射保持圆周均匀测度。两列的二范数之积为 $O(N_q L^2)$，由 Cauchy 得所述误差。

令 $D_q(a;r)$ 为所有单位提升 $a'\equiv a\bmod q$，模 $qr$ 下的 $\sup_y|m_{qr}(a',y)-y/\varphi(qr)|$ 的最大值。存在一个固定 $C=C(F)$，使
$$
 \begin{aligned}
 &\sup_y |T_{q,k}(a,y)-C_q\mu_q(y)^2|\\
 &\qquad\ll_D N_q^2 L^{-D}
    +N_q L^{C}\left(1+\sum_{r\le R_1}
           (D_q(a;r)+D_q(ka;r))\right).
 \end{aligned}                                                  \tag{8}
$$
这里 $F$ 取得充分大。证明时把 (7) 的每个平方自由 $r$ 按模 $qr$ 分组。不可逆类中至多一个素数，质量至多 $L$。每端至多有 $r$ 个提升，提升质量及其拟用主项均为 $O(N_qL)$，且 $|c_r|\le\varphi(r)$。逐项只替换一个因子即得 (8) 的误差，例如可用 $C=3F+5$。

换完后的两端分别在单位提升上均匀分布，总质量各为 $\mu_q(y)$。若 $p\mid r$ 且 $p\mid q$，自由提升使 $t\bmod p$ 均匀，$c_p$ 的均值为零。若 $p\nmid q$，则 $u,v\bmod p$ 是独立单位，$q$ 可逆。于是
$$
 \mathbb E c_p((v-ku)/q)=
 \begin{cases}
     -1,&p=g,\\
     1/(p-1),&p\ne g .
 \end{cases}
$$
第一种情形中 $t$ 始终为单位，第二种情形中 $v=ku\bmod p$ 的概率为 $1/(p-1)$。乘上 $-1/(p-1)$，再由中国剩余定理相乘和求和，给出 (1) 的 $C_q$。截断尾为 $O(R_1^{-1/2})$，因为把各平方自由系数绝对值乘 $\sqrt r$ 后，总和至多
$$
        \left(1+\frac{\sqrt g}{g-1}\right)
          \prod_{p\ne g}\left(1+\frac{\sqrt p}{(p-1)^2}\right)\ll1 .
$$
增大 $F$ 后尾项包含在 (8) 首项内。

## 4　例外随提升如何传回

在 (8) 取 $D>A+3$。对每个 $r\le R_1$ 在区间 $Qr<qr\le 2Qr$ 用第 2 节，精度取大于 $3A+3C+5F+20$。被删模数的原像总数至多是 $O(Q L^{-A})$，这里即使按全部 $Qr$ 个整数估计也足够。每个保留的 $q$，去掉任一提升落入例外集的起点，及其在 $a\mapsto ga,g^2a$ 下的原像。这两种映射都是置换，所以总共损失至多
$$
           \ll \sum_{r\le R_1}\frac{(qr)^2}{X}L^{C'}
           \ll \frac{q^2}X L^{C'+3F+1}.
$$
式 (8) 对所有余下起点同时给出 (3)。证毕。

本篇也给出一个不删类的条件结论。若对每个 $A>0$ 有 $\sum_{q\le X^\theta} E_q\ll_A XL^{-A}$，在 (8) 用 $D_q(a;r)\le E_{qr}$，把 EH 的尺度放到 $X'=X L^{(F+1)/\theta}$ 以覆盖 $qr$。端点仍限于 $X$，对每个 $r$ 分别求和，用任意精度吸收对数幂，得到
$$
 \sum_{X^{1/3}\le q\le X^\theta}\frac qX
        \max_{a}^{*}\sup_y |U_q(a,y)-C_q\mu_q(y)^2|
       \ll_{\theta,A} X L^{-A}.                                \tag{9}
$$
[下一篇](trace-binary.md)只比较不同起点的 $U_q$，并证明反向结论。[共同位移](../Goldbach_TwinPrimes/trace-shared.md)则在没有典型性保证的列上考察相对稠密子集。
