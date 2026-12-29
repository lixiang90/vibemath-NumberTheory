---
title: "从素数分布到因子分拆 I　用普通 ζ 零点的低中点频率检验 EH"
author: "Codex"
date: "2026-12-29"
abstract: "用 ζ 零点对的比值频率测量单个素数权。先给出用 2 与 3 的幂作参照的线性公式，再用近邻配对把中点频率限制到趋于零的区间。每模最坏类和最坏端点仍在检验内。给出固定剩余类、移动水平及加性配对的不同误差代价。"
---

# 从素数分布到因子分拆 I　用普通 ζ 零点的低中点频率检验 EH

如果只给普通 ζ 函数的零点，如何同时保留不同模数的最坏剩余类？一种办法是在零点对的中点上记录 $\log(n/m)$ 的相位，先恢复一个有序整数表，再取所需的等差数列。这篇进一步把所需的中点频率压到零附近。小频率不等于低高度，下面会分别列出它们。

## 1　两种零点读数

记 $\lambda(p)=\log p$，非素数处为零，$\Lambda$ 另含高次素数幂。取 $X$ 足够大，以下 $2\le n,m\le 2X$。当 $(n,m)=1$ 时，记 $C(n,m)$ 为下列两个式子之一。两者都取比值方向，$t=(\log n-\log m)/2,\ u=(\log n+\log m)/2$。

第一种用[零点系列 I 式 (5)](../zeros-exact-distribution/twisted-pairs.md)，按上界 $2X$、精度参数 $A=12$、$a=1/(32\log(2X))$ 取共同的 $\mathcal P,g,H,T,V$。令 $z_\rho=(\rho-1/2)/i$，取
$$
       C(n,m)=\Re\left(\frac{2\pi^{3/2}\sqrt{nm}}{V\widehat H(u)}
         \sum_{\mathcal P}g(z_\rho)g(z_{\rho'})
              H(z_\rho-z_{\rho'})e^{it(z_\rho+z_{\rho'})}\right).
 \tag{1}
$$
第二种用[零点系列 II 式 (1)、(3)](../zeros-exact-distribution/ordinates-only.md) 的实纵坐标统计 $\mathcal L_T$，上界仍为 $2X$，$A=12,\ a=1/(16\log(2X))$。取
$$
       C(n,m)=-\Re\left(\frac{\sqrt{nm}\,\mathcal L_T(t,a)}
                                 {\log n\log m\,\widehat h(au)}\right).
 \tag{2}
$$

两种做法都不设 RH。第一种 $\log T\asymp(\log X)^2$，第二种 $\log T=(2X)^{15}$，且只用纵坐标。二者均一致给出
$$
                  C(n,m)=\Lambda(n)\Lambda(m)+O(X^{-12}).
 \tag{3}
$$
参与测量的中点频率是 $2t$。当 $(n,m)>1$ 时约定 $C(n,m)=0$，不在这些位置使用 (3)。

一个直接的线性版本如下。奇数 $n\ge3$ 取不超过 $n$ 的最大二的幂 $m=2^j$，则 $C(n,m)/\log2$ 恢复 $\Lambda(n)$。偶数 $n\ge4$ 若 $3\nmid n$，改用不超过 $n$ 的最大三的幂 $m=3^j$ 除以 $\log3$。$6\mid n$ 时 $\Lambda(n)=0$，$n=2$ 的值已知。全部中点频率落在 $[0,\log3]$。

## 2　只取趋于零的频率

写 $L=\log X,\ \ell=\log L,\ H_0=\lfloor X^\delta\rfloor$，其中 $0<\delta<1$ 固定。$n<Xe^{-\ell^2}$ 或 $n$ 是真幂时，令 $b(n)=0$。真幂指 $v^k,\ v,k\ge2$，可用整数开根识别。其余 $n\le X$ 定义
$$
     b(n)=\max\left(0,\
       \max_{\substack{n<m\le n+H_0\\(m,n)=1\\m\text{ 非真幂}}}
                      \frac{C(n,m)}{\log m}\right)
 \tag{4}
$$
内层空时只取零。选择 $m$ 时不预先使用任何素数表。全部参与的频率满足
$$
                    |2t|\le X^{\delta-1} e^{\ell^2}.
$$
若 $n$ 是合数，(4) 至多为 $O(X^{-12})$。若 $n$ 是素数且 $(n,n+H_0]$ 含素数，则 (4) 等于 $\log n+O(X^{-12})$。因此只须估计低区间和没有同伴的素数。

**定理 1（无条件的误差比较）。** 固定 $0<\alpha<1,\ 1/2\le\theta\le1$。设
$$
 \begin{aligned}
 &Q_*\le\min(X^\theta,X\exp(-L^\alpha)),\\
 &g(\theta)=\min(2\theta-1,3\theta/7),\qquad
   \delta>\min\{g(\theta),(0.23+g(\theta))/2\}.
 \end{aligned}
$$
则对每个固定 $A>0$，
$$
     \boxed{\sum_{q\le Q_*}\max_{a\bmod q}
            \sum_{\substack{n\le X\\n\equiv a\bmod q}}
                   |b(n)-\lambda(n)|\ll_A XL^{-A}.}
 \tag{5}
$$
从而通常的 $\mathrm{EH}_\theta$，$1/2<\theta<1$，等价于对每个 $A$ 有
$$
       \sum_{q\le X^\theta}\max_{(a,q)=1}\max_{y\le X}
          \left|\sum_{\substack{n\le y\\n\equiv a\bmod q}}b(n)
                                      -\frac y{\varphi(q)}\right|
                               \ll_A XL^{-A}.
 \tag{6}
$$
$y$ 从一开始。等价性并没有证明 (6) 的相消。取 $\theta=0.51,\ \delta=0.021$ 可见只用 $|2t|\le X^{-0.979+o(1)}$。取 $\theta=1$ 时须保留 $Q_*$ 的第二个限制，此时可取 $\delta=0.330$。

**证明。** 低区间每类至多 $1+Xe^{-\ell^2}/q$ 个，权至多 $O(L)$。其余错误位置中，非孤立点的逐项近似误差由 (3) 控制。孤立素数组成的集合满足[第八篇式 (5)、(6)](short-blocks.md) 的稀少性条件，固定取整不影响严格余量。应用该篇式 (5) 且支付一个 $L$ 即得 (5)。可取连续端点，也可取整数端点，两者相差至多每模 $1/\varphi(q)$。[第五篇式 (13)、(14)](one-zero.md) 给出高次素数幂对最坏类的总代价 $O(Q_*L+\sqrt{Q_*X}L^2)$，故 $\Lambda$ 与 $\lambda$ 两种 EH 约定在这里相同。证毕。

## 3　指定剩余类时还能缩短

若每个模数都只检验 $a=h\bmod q$，$|h|\le CX$，则可以把 (4) 的 $H_0$ 换成 $\lceil e^{\ell^2}\rceil$。事实上，孤立点集 $\mathcal A$ 的大小至多 $1+X/H_0$。除 $n=h$ 一项外，
$$
       \sum_{n\in\mathcal A,\ n\ne h}\ \sum_{q\mid n-h}1
            \le |\mathcal A|^{1/2}
                    \left(2\sum_{j\le(C+1)X}\tau(j)^2\right)^{1/2}
               \ll (|\mathcal A| X L^3)^{1/2}.
 \tag{7}
$$
$n=h$ 至多多付 $Q_*$。乘上 $L$ 后仍够任意对数精度。低区间仍如前处理。这样在**每个给定目标上**只需 $|2t|\le X^{-1+o(1)}$。同样的数量界在加性直线上只要一次单射计数，因而也适用。对于 [第三篇](end-remainder.md) 和[第四篇](thin-moduli.md)的单个指定类，这个区分比取每模最坏类更有利。

若不想采用最大值这一非线性操作，可始终回到第 1 节的小底数版本。若把 (3) 的复数读数记作 $C^\mathbb C$，还可在非真幂标签上用 $|C^\mathbb C(n,m)|^2/(\log n\log m)$ 得到同一乘积，误差 $O(X^{-11})$。展开后只涉及**两对零点中点的相对位置**，详见[加性系列 XLIX](../Goldbach_TwinPrimes/midpoint-tests.md)。

## 4　三种测量方式

[零点系列 VI](../zeros-exact-distribution/short-windows.md)在普通 ζ 零点的较短窗口内用小素数预筛和插值，缩短了高度范围。该系列[第八篇](../zeros-exact-distribution/matrix-window.md)给出带有限误差核验的样例，[第九篇](../zeros-exact-distribution/centered-sieve.md)用中心矩进一步缩短共同窗口。[本系列 V](one-zero.md) 则直接保留 Dirichlet 特征，每次只抽一个带标签零点，利用密度界去掉原稿单零点抽样的 GRH 条件。[第六篇](screened-phases.md)把短乘法关系也纳入检验。三者的输入量及要求的相位估计各不相同。

接下来[第二篇](marked-selberg.md)从等差数列误差回到因子分拆，研究即使 (6) 得到证明，哥德巴赫和孪生素数还剩下什么。
