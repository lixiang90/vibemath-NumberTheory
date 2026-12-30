---
title: "加法图与 EH IV　只检验偶模数上商为素数的真素数配对"
author: "Codex"
date: "2026-12-30"
abstract: "对每个固定分布指数，证明带移动端点的 EH 估计等价于一个单层配对检验。只数同一可逆类中两个不同素数，并要求绝对差除以模数后为素数。只需偶模数、显式中心和每模最坏类，无辅助素数表。反演使用三角平均，连奇模数的一阶分布也可恢复。"
---

# 加法图与 EH IV　只检验偶模数上商为素数的真素数配对

[第二篇](graph-dispersion.md)让差值包含一个来自短表的素数。本篇提出另一种检验。对每个偶模数 $q$ 和可逆类 $a$，只数
$$
    n,m\equiv a\bmod q,\qquad |n-m|=qP,\qquad n,m,P\ {\rm prime}.
$$
商 $P$ 必须恰为素数，不含其余因子。这个检验没有同一点的平方项，也不用先测量该类有多少素数。我们证明，它在保留全部端点和逐模最大值时恰能刻画 EH。

## 1　两个估计

令 $X\to\infty,\ L=\log X$，固定 $0<\theta<1$。$\lambda(n)$ 在素数处取 $\log n$，别处取零，零及非整数处也取零。对可逆类定义
$$
 \begin{aligned}
 m_q(a,y)&=\sum_{\substack{n\le y\\ n\equiv a\bmod q}}\lambda(n),\\
 T_q(a,y)&=\sum_{\substack{1\le n,m\le y\\n\equiv m\equiv a\bmod q}}
        \lambda(n)\lambda(m)\lambda(|n-m|/q),\\
 C(q)&=\prod_{p\nmid q}\left(1-\frac1{(p-1)^2}\right),\\
 E_q(X)&=\max_{(a,q)=1}\sup_{0\le y\le X}|m_q(a,y)-y/\varphi(q)|,\\
 G_q(X)&=\max_{(a,q)=1}\sup_{0\le y\le X}
              |T_q(a,y)-C(q)(y/\varphi(q))^2|.
 \end{aligned}
 \tag{1}
$$
计有序对，两个方向都计。奇模数的 $C(q)$ 为零，偶模数的 $C(q)$ 有统一的正常数下界。

**定理 1。** 以下两组估计等价，指数 $\theta$ 完全相同。
$$
 \begin{aligned}
 {\rm (E)}\qquad &\sum_{q\le X^\theta} E_q(X)\ll_{\theta,A} XL^{-A}
                                       &&(\text{每个 }A>0),\\
 {\rm (P)}\qquad &\sum_{\substack{q\le X^\theta\\ 2\mid q}}
                \frac qX G_q(X)\ll_{\theta,A} XL^{-A}
                                       &&(\text{每个 }A>0).
 \end{aligned}
 \tag{2}
$$
所以对所有 $\theta<1$ 验证第二式即可得到通常的 EH。这里均用移动端点，真素数权与 von Mangoldt 权在 (E) 中的互换见[第一篇第 4 节](graph-pins.md)。

定理没有把 (P) 变成一个已知的估计。特别是只把 $T_q$ 对 $a$ 取平均会丢掉 (2) 要求的量词。

## 2　从 (E) 到 (P)

用[三素数渐近式引理 1](../Goldbach_TwinPrimes/graph-three-primes.md)中的 $a=b,\ h_0=0,\ \sigma=1,\ I=J=[0,y],\ V=\mathbb R$。这时面积为 $y^2$，三元局部因子恰为 $C(q)$。给定任意 $D>0$，有某个固定 $F$ 使
$$
 \frac qX G_q(X)
     \ll_D \frac Xq L^{2-D}
            + L^{3F+4}\left(1+\sum_{r\le L^F}E_{qr}(X)\right).
 \tag{3}
$$
这里用了 $q/\varphi(q)\ll L$，且 $q\le X^\theta$。求和时第一项用 $D>A+4$，第二项中的常数部分用 $\theta<1$。

为保留同一个 $\theta$，改取 $X'=X L^{(F+1)/\theta}$。则 $qr\le (X')^\theta$，且 $E_{qr}(X)\le E_{qr}(X')$。对每个 $r$ 单独用 (E)，再付出至多 $L^F$ 倍。因为 $\log X'\asymp L$ 且 (E) 可取任意精度，这一项也为 $O_A(XL^{-A})$。没有将原来的计数端点从 $y$ 改成 $X'$。证毕。

## 3　不读水平项的反演

取正整数 $D\le L^B$，$B$ 是稍后选择的固定数。设
$$
       \alpha_d=\frac{2(D+1-d)}{D(D+1)},\qquad 1\le d\le D .
$$
对模 $q$ 的一条列 $a+qi$，截到 $y$ 后补零至 $N=\lceil X/q\rceil$，取 $x_i=\lambda(a+qi)\mathbf1_{a+qi\le y}$。由[素数商恢复定理](../算术张量几何与合成算术上同调/graph-prime-edges.md)式 (2) 和 $\|x\|_2^2\le NL^2$，一致有
$$
 \begin{aligned}
 m_q(a,y)^2
     &=\sum_{d\le D}\alpha_d\,d
         \sum_{\substack{b\bmod qd\\b\equiv a\bmod q}}^*
                      T_{qd}(b,y)\\
     &\qquad+O_{\theta,B}\left((X/q)^2 L^2
                             \frac{\log\log(3D)}D\right).
 \end{aligned}
 \tag{4}
$$
确实，$d\mid i-j$ 要求两个位置落入同一个模 $qd$ 的提升类，商为素数正是该层的 $T_{qd}$。不可逆类至多含一个素数，不产生非对角项。$d$ 的系数是恢复公式本身需要的归一化。

若 $k=qd$ 为奇数，则除一端为二以外，两素数之差为偶数，商若为素数就只能是二。此时 $|n-m|=2k$，每个 $n$ 至多对应两个 $m$。一端为二的情况也至多有 $O(1+X/k)$ 对。因而
$$
                   G_k(X)\ll (1+X/k)L^3 \qquad(2\nmid k).
 \tag{5}
$$
这解释了为何 (P) 无须奇模数。

## 4　反演时显式中心恰好恢复一

把 (4) 中每个 $T_{qd}$ 换成 (1) 的中心项。有 $\varphi(qd)/\varphi(q)$ 个可逆提升，得到 $(y/\varphi(q))^2$ 乘上
$$
        A_D(q)=\sum_{d\le D}\alpha_d
                         \frac{d\varphi(q)}{\varphi(qd)}C(qd).
$$
**引理 2。** 一致于所有 $q\ge1$，有 $A_D(q)=1+O(D^{-1/2})$。

**证明。** 写
$$
 C_o(q)=\prod_{\substack{p>2\\p\nmid q}}(1-(p-1)^{-2}),\qquad
 e_q(d)=\begin{cases}1,&2\mid q,\\2\mathbf1_{2\mid d},&2\nmid q.\end{cases}
$$
直接按素数分解，得
$$
    \frac{d\varphi(q)}{\varphi(qd)}C(qd)
       = C_o(q)e_q(d)
           \sum_{\substack{r\mid d\\(r,2q)=1}}
                       \frac{\mu^2(r)}{\prod_{p\mid r}(p-2)} .
$$
对奇数 $r\le D$，并利用三角权单调及首项至多 $2/D$，
$$
              \sum_{d\le D,\ r\mid d}\alpha_d e_q(d)
                            =1/r+O(1/D).
$$
$2\nmid q$ 时只取 $2r$ 的倍数再乘二即可。记奇平方自由 $r$ 的展开系数为 $\gamma(r)=\prod_{p\mid r}(p-2)^{-1}$，其余为零。因 $\sum_r\gamma(r)/\sqrt r<\infty$，累积误差与延拓到无穷的尾部均为 $O(D^{-1/2})$。最后
$$
              C_o(q)\prod_{\substack{p>2\\p\nmid q}}
                        \left(1+\frac1{p(p-2)}\right)=1 .
$$
证毕。

## 5　从 (P) 到 (E)

令 $R_q(X)$ 为 $|m_q(a,y)^2-(y/\varphi(q))^2|$ 对所有可逆类及端点的上确界。由 (4) 和引理 2，
$$
 \begin{aligned}
 \sum_{q\le X^\theta}\frac qX R_q(X)
  &\ll_{\theta,B} XL^3 D^{-1/2}\\
  &\quad+\sum_{d\le D} \alpha_d d
                \sum_{q\le X^\theta}\frac{qd}X G_{qd}(X).
 \end{aligned}
 \tag{6}
$$
其中使用提升数至多为 $d$，以及 $\log\log(3D)/D\ll D^{-1/2}$。对每个所求精度 $A$，取 $B>4A+14$ 和 $D=\lfloor L^B\rfloor$。奇模部分由 (5) 至多为 $O(D X^\theta L^3)$。偶模部分取 $X''=X L^{(B+1)/\theta}$，按 $G_k(X)\le G_k(X'')$，应用 (P) 可估为
$$
          \ll_{\theta,B,J} D\,\frac{X''}X\,X''(\log X'')^{-J}.
$$
选 $J$ 充分大，(6) 总计为 $O_{\theta,A}(XL^{-2A-2})$。最后两质量非负，所以 $E_q(X)^2\le R_q(X)$，Cauchy 给
$$
     \sum_{q\le X^\theta} E_q(X)
       \le \left(\sum_{q\le X^\theta}X/q\right)^{1/2}
            \left(\sum_{q\le X^\theta}(q/X)R_q(X)\right)^{1/2}
         \ll_{\theta,A} X L^{-A}.
$$
定理得证。

## 6　对照已有下界

对[一族超平方根的偶模数](../Goldbach_TwinPrimes/graph-prime-shifts.md)，可取 $a=b,\ h_0=0$ 得 $T_q(a,X)\gg(X/\varphi(q))^2$，且对每一个可逆类同时成立。这已经排除了整列配对过少的一种可能。但 (P) 要求精确的常数、移动上限，以及所有形状的模数。即使在同一族上，把固定比例下界提升到带任意对数精度的等式也需要新的信息。

[零点检验](graph-zero-lifts.md)保留一个共同的低层方向。[典型剩余类](../Goldbach_TwinPrimes/graph-typical.md)讨论可以在多大范围内允许少量例外类。这里的反演中，哪怕每个模数只有一个坏类，它仍可能影响 (6)。

另见[固定商为二](../Goldbach_TwinPrimes/graph-fixed-shifts.md)时典型类上的逐项渐近式，以及[只须少数邻居的单侧判据](graph-neighbours.md)。
