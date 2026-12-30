---
title: "加法图上的素数配对 IV　平方根以外的三素数渐近式与小偏移"
author: "Codex"
date: "2026-12-30"
abstract: "对两条素数列，研究和或差偏离指定值恰为模数乘一个素数的加权计数。证明由小倍数层上的一阶分布推出三素数计数的显式公式。借助 Maynard 的三因子分布定理，在模数为 X 的 0.5001 次方量级的一族上实现这个公式，允许指定方向、端点和小至任意对数幂比例的偏移窗口。"
---

# 加法图上的素数配对 IV　平方根以外的三素数渐近式与小偏移

[第三篇](graph-prime-shifts.md)给出了全部可逆类上的下界，偏移可以同原来的数一样大。本篇把偏移限制在指定窗口内，允许预先指定它的正负号，并计算出渐近主项。代价在于选择剩余类和排除模数的先后次序。最重要的量词写在第 3 节。

## 1　由一级计数得到三级计数

令 $X$ 为充分大的整数，$L=\log X$，$q\le X^{1-\epsilon}$，$\epsilon>0$ 固定。设 $a,b$ 是模 $q$ 的可逆类，$\sigma=\pm1$，$|h_0|\le 3X$ 为整数，$b\equiv \sigma a+h_0\bmod q$。取实区间 $I,J\subset[0,X]$ 和 $V\subset\mathbb R$。令 $\lambda(n)$ 在素数上取 $\log n$，其余处取零。记
$$
 \begin{aligned}
 s(u,v)&=(v-\sigma u-h_0)/q,\\
 T&=\sum_{\substack{u\in I,\ v\in J\\u\equiv a,\ v\equiv b\bmod q\\
                   s(u,v)\in V}}
               \lambda(u)\lambda(v)\lambda(|s(u,v)|),\\
 \mathcal V&=\operatorname{area}\{(u,v)\in I\times J:s(u,v)\in V\},\\
 \mathfrak T_q(h_0)
    &=\prod_{\substack{p\nmid q\\p\mid h_0}}\left(1-\frac1{(p-1)^2}\right)
      \prod_{\substack{p\nmid q\\p\nmid h_0}}\left(1+\frac1{(p-1)^3}\right).
 \end{aligned}
 \tag{1}
$$
$T$ 对整数求和，$\mathcal V$ 用连续面积。$s=0$ 的项自动删去。$h_0=0$ 时每个素数都整除它。奇模且 $h_0$ 为偶数时乘积为零，对应第三个素数被迫为二的奇偶障碍，少数端点为二的情况也只进误差。

定义一级误差
$$
 \begin{aligned}
 E(q,a;R)=
 \max_{1\le r\le R}\ 
 \max_{\substack{a'\bmod qr,\ (a',qr)=1\\a'\equiv a\bmod q}}
 \sup_{0\le t\le X}
 \left|\sum_{\substack{n\le t\\n\equiv a'\bmod qr}}\lambda(n)
                                         -\frac t{\varphi(qr)}\right|.
 \end{aligned}
$$
**引理 1。** 对每个 $A>0$ 存在固定的 $F>0$，取 $R=L^F,\ U=X/\varphi(q)$。则
$$
 \left|T-\frac{\mathcal V}{\varphi(q)^2}\mathfrak T_q(h_0)\right|
 \ll_{A,\epsilon} U^2 L^{-A}
         + U L^{3F+3}\big(1+E(q,a;R)+E(q,b;R)\big).
 \tag{2}
$$
各个端点可独立变化。第一项由选择 $F$ 控制，第二项仍要用算术分布定理。

## 2　证明与局部常数

取 $1\le a,b\le q$，令 $u=a+qi,\ v=b+qj$，$N=\lceil X/q\rceil$。由[交数理论第十一篇](../算术张量几何与合成算术上同调/graph-prime-edges.md)式 (4)，允许 $s$ 在任意区间内，用
$$
        w_R(s)=\sum_{r\le R}\frac{\mu(r)}{\varphi(r)}c_r(s)
$$
代替 $\lambda(|s|)$ 的总误差为 $O_{A,\epsilon}(U^2L^{-A})$。这里两列二范数均不超过 $\sqrt N L$，应用 (4) 时多取三个对数幂。

对每个平方自由的 $r$，按 $i,j\bmod r$ 分组。若某个提升后的类不是单位类，则其中最多只有一个素数，质量至多 $L$。对两个可逆的提升类，先固定 $u$，允许的 $v$ 构成区间。以 $dv/\varphi(qr)$ 代替其素数权，误差至多 $2E(q,b;R)+O(L)$。所有 $u$ 的质量至多 $NL$。允许的 $v$ 区间长度作为 $u$ 的函数，最大值与总变差之和为 $O(X)$，因为它是固定区间与一个移动区间的交长，再限制到 $I$。故分部求和把另一端换成 $du/\varphi(qr)$，误差为 $O(U(1+E(q,a;R)))$，取开闭端点时可再加 $O(UL)$。每个类对的主项为 $\mathcal V/\varphi(qr)^2$。因 $|c_r(s)|\le\varphi(r)$，对所有 $r$ 求和的总误差不超过 (2) 的第二项。

每一端有 $\varphi(qr)/\varphi(q)$ 个可逆提升。剩下的是独立均匀选择这些提升时 $c_r(s)$ 的平均。若 $p\mid r,\ p\mid q$，则 $i,j\bmod p$ 均自由，$c_p(s)$ 平均为零。若 $p\mid r,\ p\nmid q$，则 $u,v\bmod p$ 独立均匀分布在非零类上。用 $c_p(s)=p\mathbf1_{p\mid s}-1$ 或展开加法特征，得平均为 $c_p(h_0)/(p-1)^2$。中国剩余定理给主项
$$
    \frac{\mathcal V}{\varphi(q)^2}
           \sum_{\substack{r\le R\\(r,q)=1}}
                       \frac{\mu(r)c_r(h_0)}{\varphi(r)^3}.
$$
尾部一致不超过 $\sum_{r>R}1/\varphi(r)^2\ll R^{-1/2}$，补全得到 (1)。这证明了引理 1。这里局部因子只涉及不整除 $q$ 的素数，不能再把 $p\mid q$ 的通常二元因子乘一遍。

## 3　超过平方根时的一组明确参数

取
$$
             D_1=X^{0.3941},\qquad D_2=X^{0.0300},
                      \qquad D_3=X^{0.0760}.
$$
令 $D_i/2<q_i\le D_i$，$q=q_1q_2q_3$，所以 $q\asymp X^{0.5001}$。允许重复素因子，本节按有序分解计数。

**定理 2。** 对每个固定 $A>0$，除至多 $O_A(D_1D_2 L^{-A})$ 个 $(q_1,q_2)$ 外，下面成立。

1. 先任取模 $q_1q_2$ 的两个可逆类 $a_0,b_0$。
2. 删去至多 $O_A(D_3 L^{-A})$ 个 $q_3$，这一步允许依赖 $a_0,b_0$。
3. 对其余每个 $q_3$，对 $a_0,b_0$ 的**所有**模 $q$ 可逆提升 $a,b$，以及第 1 节中全部相容的 $\sigma,h_0,I,J,V$，有

$$
             T=\frac{\mathcal V}{\varphi(q)^2}\mathfrak T_q(h_0)
                         +O_A\big((X/q)^2 L^{-A}\big).
 \tag{3}
$$
第 2 步的例外不能移到第 1 步之前。允许任意选择两类的[单层下界](graph-prime-shifts.md)使用的是另一条分布定理。

**证明。** 使用 [Maynard 的定理 1.2](https://arxiv.org/pdf/2006.08250#page=3)。为核实其适用范围，先说明任意固定 $F,B>0$ 时有
$$
 \sum_{q_1,q_2}\max_{a_0\bmod q_1q_2}^{*}
       \sum_{q_3}\ \max_{\substack{a\bmod q,\ (a,q)=1\\
                                 a\equiv a_0\bmod q_1q_2}}
                  E(q,a;L^F)\ll_{B,F} X L^{-B}.
 \tag{4}
$$
先在单个端点 $Y\in[X/L^D,X]$ 应用该文的素数个数版本，$D$ 为任意先固定的常数。取
$$
        \delta=0.0002,\qquad Q_2=D_2,\quad Q_3=D_3,\quad
           Q_1=Y^{1/2+\delta}/(D_2D_3).
$$
所需不等式为
$$
 Y^{40\delta}<Q_2<Y^{1/20-7\delta},\qquad
          Y^{1/10+12\delta}/Q_2<Q_3<Y^{1/10-4\delta}/Q_2^{3/5}.
$$
按 $X$ 的指数比较，两段分别为 $(0.008,0.0486)$ 和 $(0.0724,0.0812)$，都有固定余量，$Y$ 所带的对数幂不影响。$Q_1\ge D_1 L^F$ 最终成立。

对固定 $r\le L^F$，用 $rq_1$ 作为该定理的第一个因子。从一个 $a_0\bmod q_1q_2$ 出发，在模 $rq_1q_2$ 上最多有 $r$ 个提升。对每个提升应用该定理中位于 $q_3$ 求和**外**的最大值，代价至多 $r$。最后一个模 $rq$ 的类则可在 $q_3$ 求和内取最大值。对固定 $r$，$q_1\mapsto rq_1$ 是单射。将 $r$ 的最大值改成求和仍只损失 $O(L^{2F})$。

为了取得所有端点，在 $[0,X]$ 作间距至多 $X/L^D$ 的等距网格，端点零单独处理，其余点可取在 $X/(2L^D)$ 以上，所述范围仍有余量。每个网格点使用任意大精度的单点估计。网格间额外的个数误差对一个模数至多
$O(1+X/(qL^D)+X/(\varphi(q)L^D))$，用整数计数和主项的单调性即可。分部求和把素数个数换为 $\lambda$，最多再损失 $O(L)$，统一主项用普通素数定理换成实端点除以 $\varphi(rq)$。先取 $D$ 足够大，再取单点精度，证明 (4)。

记 $D_*=D_1D_2D_3$。在 (4) 先删掉外层和项超过 $D_3(X/D_*) L^{-B/2}$ 的 $(q_1,q_2)$，至多 $O(D_1D_2 L^{-B/2})$ 个。对剩余每对，给定 $a_0,b_0$ 后，把任一端内层最大误差超过 $(X/D_*)L^{-B/4}$ 的 $q_3$ 删去，至多 $O(D_3 L^{-B/4})$ 个。先按引理 1 以精度 $A+4$ 确定 $F$，再选 $B$ 充分大。因 $q/\varphi(q)\ll\log\log(3q)$，(2) 给出 (3)。证毕。

## 4　离指定等式还有多远

取 $q_1$ 偶，取固定 $T_0>0$，令
$$
      I=J=[X/4,3X/4],\qquad
      H=\frac{X}{q L^{T_0}},\qquad V=[H,2H]\quad\text{或}\quad[-2H,-H].
$$
对差二取 $\sigma=1,h_0=2$，对偶数和取 $\sigma=-1,h_0=X$。模 $q_1q_2$ 的两类先按目标选好，再按定理 2 取相容的模 $q$ 提升。每个素数处至多禁止两个类，二处只禁止一个，故可以提升。两种符号窗口都满足 $\mathcal V\asymp X^2/L^{T_0}$，因为每个 $s$ 的截线在 $u$ 坐标上有长度 $\asymp X$。式 (1) 的乘积有统一正常数下界。取 $A>T_0+5$，就对每个窗口得到正确量级的三素数总量。

还可把它分给许多不同的 $P$。将第三篇式 (10) 的 $P\le6N$ 换为 $H\le P\le2H$，同一证明以 $\sqrt H$ 分割约数，得 $\sum_P V_q(h_0\pm qP)^2\ll H/L$。偏移的大小在 $X/L^{T_0}$ 和 $2X/L^{T_0}$ 之间，故这两种应用均无 $h=0$ 项。以第三篇的 $B_q=(q/\varphi(q))^2$ 记号，若 $R_P$ 为窗口中固定一个符号和一个素数 $P$ 的无权配对数，(3) 和该篇式 (9) 分别给出
$$
            \sum_P R_P\gg \frac{H(X/q) B_q}{L^3},\qquad
            \sum_P R_P^2\ll \frac{H(X/q)^2 B_q^2}{L^5}.
$$
因此在每个指定窗口中，至少有常数乘 $H/L$ 个 $P$ 各有
$\gg (X/q) B_q/L^2$ 对真素数。反射时每个 $P$ 至多有一个 $u=v$ 的解，可以删除。用有限次并集还可使两种应用共用好的模数，未要求它们共用同一个 $P$。

$T_0$ 可以是任意固定常数。这把偏移与 $X$ 的比值压到任意固定负对数幂，偏移的绝对值仍然趋于无穷。对指定等式而言，零偏移仍是未估计的一项。

[EH 的素数商检验](../Elliott–Halberstam/graph-prime-test.md)使用 (2) 的一般形式，也证明逆向恢复。[一般大模数中的典型剩余类](graph-typical.md)进一步讨论何时能把对 $P$ 的平均去掉，代价是允许少量剩余类例外。
