---
title: "加法约束下的约数反射 LIX　允许看完素数表再选权的全层估计"
author: "Codex"
date: "2026-12-29"
abstract: "在指定剩余类 EH 条件下，将固定多项式与固定因子层的极限推广到曲率有界的所有二阶连续可微正性权。可以同时对全部层取绝对误差再求和，也允许根据素数表选权。关键是保留每个小素数的正弦因子，用其平均值 4/π 控制短余因子。"
---

# 加法约束下的约数反射 LIX　允许看完素数表再选权的全层估计

[第五十八篇](factor-law.md)的概率分布 $p_k$ 只依赖一个实函数。对真实素数，在指定类 EH 假设下，该篇证明了固定多项式的各层渐近式。若根据每个偶数的实际配对表另选一个函数，甚至让权在越来越多的层之间重新分配，原来的证明还能给出一致的限制吗？

本篇给出一个肯定范围。只要求零端曲率有统一上界，不要求三阶导数存在，没有预先指定最高次数。第 2 至 4 节的短余因子估计不使用 EH。

## 1　全部层上的一致结论

用[第五十篇](fragmentation.md)的区间 $I$、尺度 $X$ 和非零偶数 $h$，$n,m=h+\sigma n\asymp X$，$|I|\asymp X$，$\sigma=\pm1$。令 $L=\log X,\ \ell=\log L$，
$$
       S=|I|\mathfrak S(h),\qquad
       T_1=\sum_{n\in I}\lambda(n)\lambda(m).
$$
$\lambda$ 为仅在素数处取对数的权。固定 $C\ge6$，令 $\mathcal F_C$ 为下列全部实函数
$$
 \begin{gathered}
      f\in C^2[0,1],\qquad
      f(0)=f'(0)=f'(1)=0,\quad f(1)=1,\qquad f''(0)\le C,\\
      W_f(n)=\Lambda(n)-\mathcal L_f(n)\ge0\quad(n\ge2),\\
      \mathcal L_f(n)=J_n\sum_{d\mid n}\mu(d)f(\log(n/d)/J_n),
                        \qquad J_x=\log x.
 \end{gathered}
$$
对每个 $k\ge2$ 用第五十八篇式 (1) 定义 $W_{f,k}$ 为恰有 $k$ 个有序素数幂因子的那一项。写
$$
      Y_{f,k}=\sum_{n\in I}\lambda(m)W_{f,k}(n),\qquad
      p_k(f)=\int_{\Delta_k}w_{f,k}(x)\,dx.
$$
两者在偶数层都为零。条件 (E) 要求每个固定 $\theta<1$ 和固定 $A>0$ 有
$$
       \sum_{\substack{q\le X^\theta\\(q,h)=1}}
                         E_q(h)\ll_{\theta,A} XL^{-A},
$$
其中 $E_q(h)$ 为 [EH 系列 II 式 (1)](../Elliott–Halberstam/marked-selberg.md) 的指定类区间误差。若 $h$ 随 $X$ 变化则要求对所论目标族一致。

**定理 1（假定 E）。** 有
$$
 \boxed{\displaystyle
       \sup_{f\in\mathcal F_C}\ 
       \sum_{k\ge2}\left|
              \frac{Y_{f,k}}S-\frac{T_1}S p_k(f)
                   \right|=o_C(1).}
 \tag{1}
$$
特别地，对任意事后选取的层集 $D$，甚至对随 $X$ 变动的 $D$ 和 $f$ 同时选取，仍有
$$
       \sum_{k\in D}Y_{f,k}=T_1\sum_{k\in D}p_k(f)+o_C(S).
$$
这里没有用 $T_1$ 作分母。即使某条序列上 $T_1=0$，表述也有意义。

## 2　精确保留小素数的局部值

先给出短端估计中需要的改进。取 $3\ell\le U\le L/100$，$Y=e^U$，对实 $t$ 写
$$
      a_p=|1-e^{it\log p/U}|,\qquad
      Z_t(n)=\prod_{\substack{p\mid n\\p\le Y}}a_p .
$$

**引理 2（无条件）。** 存在固定 $D_0$，一致有
$$
        \sum_{n\in I}\lambda(m)Z_t(n)
         \ll \frac S U
               (2+\min(|t|,U))^{4/\pi}\log^{D_0}(3+|t|).
 \tag{2}
$$
若把所有大于一的因子一律换成二，最后的幂次可能过高，二阶光滑性就不够了。

**证明。** 先处理 $a_p>1$ 的部分。将每个因子写成 $1+(a_p-1)$ 并展开。对固定的 $n$，按展开权归一化后，各个 $p$ 被独立选入乘积 $j$ 的概率为 $(a_p-1)/a_p\le1/2$。用同一组均匀随机数耦合，它选出的乘积不大于以概率 $1/2$ 逐个选取的乘积。后一种选法按补集配对，至少一半的概率有 $j\le\sqrt n$。所以把展开限制到 $j\le\sqrt{C_1X}$，只需在外面乘二，这里 $C_1 X$ 为 $I$ 的上界。

固定 $j$ 写 $n=ju$。若 $(j,h)>1$，因 $j$ 小于 $m$，没有素数贡献。对 $a_p\le1$ 的素数，以概率 $1-a_p$ 独立附加禁令 $p\nmid u$。在 $p\le X^{1/100}$ 处还筛掉 $p\mid m$。用 [EH 系列 II 式 (4)](../Elliott–Halberstam/marked-selberg.md) 再取期望，有
$$
   \sum_{ju\in I}\lambda(h+\sigma ju)
                     \prod_{\substack{p\mid u,\ p\le Y\\a_p\le1}}a_p
      \ll \frac{S a(j)}j
               \prod_{\substack{p\le Y\\a_p\le1}}
                             (1+(a_p-1)/p),
      \qquad a(j)=\prod_{p\mid j,\ p>2}\frac{p-1}{p-2}.
$$
事实上对 $p\nmid jh$，平均因子 $1-(2-a_p)/p$ 不超过 $(1-1/p)(1+(a_p-1)/p)$。$p\mid h$ 处两类重合的修正可由 $\prod_{p\mid h}(1-1/p)^{-1}\ll\mathfrak S(h)$ 支付。$p\mid j$ 时只须去掉对 $m$ 的一次禁令，代价至多 $a(j)$。其余单类筛乘积 $O(1/L)$ 支付素数对数权。

乘回各个 $a_p-1$ 后对 $j$ 求和并放宽乘积大小限制。因 $a(p)=1+O(1/p)$ 对奇素数成立，修正产生的 $O(1/p^2)$ 可以相乘，二单独处理。于是
$$
      \sum_{n\in I}\lambda(m)Z_t(n)
              \ll S\prod_{p\le Y}(1+(a_p-1)/p)
              \ll \frac S U \exp\left(\sum_{p\le Y}a_p/p\right).
 \tag{3}
$$

## 3　正弦绝对值的平均

令 $\tau=|t|/U$，$A(v)=2|\sin(v/2)|$，其周期均值为 $4/\pi$。取 $v_0=C_2\log^2(3+\tau)$，$C_2$ 为充分大的绝对常数。$\log p\le v_0$ 的部分按 Mertens 估计至多 $O(1+\log\log(3+\tau))$。若 $v_0<U$，余下部分用[经典素数定理的指数误差](https://kskedlaya.org/ant/chapter-8.html)作分部求和，有
$$
      \sum_{e^{v_0}<p\le e^U}\frac{A(\tau\log p)}p
                     =\int_{v_0}^U A(\tau v)\frac{dv}{v}+O(1).
$$
例如在 $\pi(x)=\operatorname{Li}(x)+O(xe^{-c\sqrt{\log x}})$ 中，权的导数几乎处处至多 $(2+\tau)/x^2$，积分误差由
$(2+\tau)\int_{v_0}^\infty e^{-c\sqrt v}\,dv\ll1$ 控制。权局部绝对连续足够。

$\tau=0$ 时积分为零。其余令 $w=\tau v$。在 $w\le1$ 用 $A(w)\le w$，在 $w\ge1$ 用 $A(w)-4/\pi$ 有有界原函数。因而积分至多
$$
            \frac4\pi\log(2+\min(|t|,U))+O(1).
$$
确实，对数长度既不超过从 $1$ 到 $|t|$ 的正对数长度，也不超过 $\log(U/v_0)$。代入 (3) 即证 (2)。

## 4　变动函数的 Fourier 误差

记 $\chi$ 为 [EH 系列 III](../Elliott–Halberstam/end-remainder.md) 的光滑截断。设 $f(0)=f'(0)=0$，$\|f''\|_\infty\le C$。暂不要求正性。定义
$$
        D_f(n)=\sum_{e\mid n}\mu(n/e)J_n
                        f(\log e/J_n)\chi(\log e/U).
$$
**引理 3（无条件）。** 一致有
$$
                  \sum_{n\in I}\lambda(m)|D_f(n)|\ll_C S U/L.
 \tag{4}
$$

**证明。** 取包含所有 $J_n$ 的区间 $\mathcal J=[L-c_0,L+c_0]$，$c_0$ 固定。在负半轴按 $f''(0)x^2/2$ 延伸。令
$$
        F_J(x)=\frac{LJ}{U^2} f(Ux/J)\chi(x),\qquad J\in\mathcal J .
$$
支撑外取零。在支撑内的正自变量 $Ux/J$ 不超过一。对 $x$ 直接求导，有
$$
       \|F_J\|_{H^2(\mathbb R)}\ll_C1,\qquad
       \|\partial_J F_J\|_{H^1(\mathbb R)}\ll_C1/L.
 \tag{5}
$$
$H^j$ 范数包括直到 $j$ 阶的导数二范数。第二式用
$\partial_J F_J=(L/U^2)(f(y)-yf'(y))\chi(x)$，其中 $y=Ux/J$。括号是 $O_C(y^2)$，对 $y$ 的导数是 $-yf''(y)$，不需要第三阶导数。

取 $\widehat F(t)=\int F(x)e^{-itx}\,dx$。由微积分基本定理，
$$
       \sup_{J\in\mathcal J}|\widehat F_J(t)|
        \le |\widehat F_L(t)|
              +\int_{\mathcal J}|\widehat{\partial_J F_J}(t)|\,dJ.
$$
令 $B_U(t)=(2+\min(|t|,U))^{4/\pi}\log^{D_0}(3+|t|)$。由 $4/\pi<3/2$，
$$
 \left\|\frac{B_U(t)}{1+t^2}\right\|_2\ll1,\qquad
 \left\|\frac{B_U(t)}{\sqrt{1+t^2}}\right\|_2
                 \ll U^{4/\pi-1/2}\log^{D_0}(3+U).
$$
后式在 $U$ 处分段积分。故由 (5)、Plancherel 和 Cauchy，
$$
         \int_{\mathbb R} B_U(t)
                      \sup_{J\in\mathcal J}|\widehat F_J(t)|\,dt\ll_C1 .
 \tag{6}
$$
这里 $U\le L$，第二项还含有 $1/L$。保留 (2) 中对 $|t|$ 与 $U$ 的较小者至关重要。

反演前去掉 $e$ 中含有大于 $Y$ 的素数的项。按 [EH 系列 II 式 (7)](../Elliott–Halberstam/marked-selberg.md) 的分解，在每个 $p\le Y$ 上保留准确的模 $a_p$，于是
$$
      |D_f(n)|\le \frac{U^2}{2\pi L}
                  \int_{\mathbb R}\sup_J|\widehat F_J(t)|Z_t(n)\,dt .
$$
对 $n$ 求和，(2) 和 (6) 给出 (4)。证毕。

## 5　从指定类 EH 到一致的总量

回到 $\mathcal F_C$。令 $c=f''(0)$。第五十七篇给出 $f'(x)\ge0$，以及
$$
                 (1-x)f''(x)+2f'(x)\le(1-x)c.
$$
故 $f''(x)\le c$，由反射对称还有 $f''(x)\ge-c$。特别地，每个 $f\in\mathcal F_C$ 都有 (4)，不须另外控制一个函数族的高阶光滑常数。

固定 $0<\varepsilon<1/100$，取 $U=\varepsilon L$。对 $\mathcal L_f$ 删去 (4) 这部分。剩余模数 $q\le C_1 X e^{-U/2}$，每模在 $x\in I$ 上的权为
$$
      J_x f(v/J_x)(1-\chi(v/U)),\qquad v=\log(x/q)\ge0 ,
$$
$v<0$ 时取零。最大值加总变差为 $O_C(L)$，所以由 (E) 及分部求和可将素数和换成积分除以 $\varphi(q)$，所有误差之和为 $o_{\varepsilon,C}(X)$。$(q,h)>1$ 时实际和为零。

固定积分点 $x$，将上述权看作 $v$ 的函数。在 $v=J_x$ 处按二阶 Taylor 多项式向右延长。一阶导数在该点为零，二阶导数全局至多 $O_C(1/L)$，包括截断处，因为 $f(y)=O_C(y^2),\ f'(y)=O_C(y)$。按 EH 系列 II 式 (8) 取 $b=1$，积分的总主项至多 $O_C(X(1+\ell)^{D_1}/L)$，$D_1$ 固定。结合 (4)，先令 $X$ 增大，再令 $\varepsilon\downarrow0$，得
$$
       \sup_{f\in\mathcal F_C}\left|\sum_k Y_{f,k}-T_1\right|=o_C(S).
 \tag{7}
$$
这里 $\Lambda(n)$ 换为 $\lambda(n)$ 的代价至多 $O(\sqrt X L^3)$。整个过程没有对变动函数的每一项分别使用非一致的渐近式。

## 6　总量如何控制所有层的绝对误差

先固定奇数 $k\ge3$ 和 $\delta>0$。在 $\Delta_k$ 上乘一个取值在 $[0,1]$ 的连续函数 $\psi_\delta$，当 $\min x_i\le\delta$ 时为零，$\min x_i\ge2\delta$ 时为一。由 $f'$ 的一致上界，$\psi_\delta w_{f,k}$ 组成一致有界、等度连续的一族函数。故在一致范数下有任意精度的有限网。第五十篇定理 1 在网中逐个应用，利用该篇正测度的总质量有界，就对这族函数一致成立。

因权非负，可以只留下 $v_i$ 全为素数的部分。$J_n/\log X=1+O(1/L)$，得
$$
       \frac{Y_{f,k}}S\ge
         \frac{T_1}S\int_{\Delta_k}\psi_\delta w_{f,k}\,dx
                          -o_{k,\delta,C}(1).
$$
由第五十八篇第 2 节的可积上界 $2^{k-1}\|f'\|_\infty\min x_i/(k!\prod x_i)$，去掉 $\psi_\delta$ 的积分误差随 $\delta\downarrow0$ 一致趋零。由 $T_1/S=O(1)$ 得每个固定层的负偏差一致趋零。

再用第五十八篇式 (3) 的指数矩，
$$
        \sum_{k>K} p_k(f)\le(C+2)2^{-K}.
$$
设 $b_k=Y_{f,k}/S-p_k(f)T_1/S$。先取 $K$ 充分大，仅用 $Y_{f,k}\ge0$ 即可控制 $k>K$ 的全部负部。前 $K$ 项用固定层的下界。于是 $\sup_f\sum_k(-b_k)_+\to0$。最后
$$
                 \sum_k|b_k|=\sum_k b_k+2\sum_k(-b_k)_+ .
$$
第一项由 (7) 及 $\sum p_k=1$ 一致趋零。这就证明 (1)。整个证明没有对不断增长的 $k$ 直接使用 EH，也不需要对所有层同时估计高次素数幂的贡献。

## 7　对指定和与差的限制

例如 $C\le 15$ 时，对任何允许的选法，
$$
      Y_{f,3}\ge \tfrac58 T_1-o_C(S),\qquad
      \sum_{k\ge5}Y_{f,k}\le\tfrac38 T_1+o_C(S).
$$
常数由第五十八篇的五次多项式达到。对 $h=2,\sigma=1$ 和 $h=N,\sigma=-1$ 都可选择最有利于该目标的 $f$，但在 (E) 下，若某列目标满足 $T_1=o(S)$，则曲率有界的所有正性权在这些目标上的总量也同时为 $o(S)$。这意味着事后选权无法让这样一列失败目标的某个因子层单独产生正比例主项。

这个现象还给出一个反向检验。若能在真实素数上构造固定曲率界和一列允许的权，使 (1) 左端沿子列保持正的下界，就能否定相应的指定类 (E)。本文没有构造这样的序列。曲率随 $X$ 无界的族、允许部分负权的族以及只在指定加性直线上要求正性的权，都不在本定理内。[第六十篇](perm-cycles.md)用随机置换给出曲率增大时质量离开每个固定层的一个精确例子。
