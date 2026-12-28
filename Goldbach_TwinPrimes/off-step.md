---
title: "加法约束下的约数反射 XXV　删去当前位置后怎样辨认同一次配对"
author: "Codex"
date: "2026-12-29"
abstract: "对每一个观察位置，比较同一模数下的两列计数与分开抽取模数的计数。用截断 Ramanujan 和计算来自不同位移的相关，得到对任意有界测试同时成立的绝对误差估计。即使只在两端均为偶数、第一端恰为两倍素数的位置取样，也能读出原直线上的配对总数。"
---

# 加法约束下的约数反射 XXV　删去当前位置后怎样辨认同一次配对

设 $m_n=h+\sigma n$，$\sigma=\pm1$。给定偶数 $h$，在一个偶数位置 $n$ 查看两端所在余数类。这时 $n,m_n$ 都是偶数，充分大时都不可能是素数。如果两个类里都出现了素数，会有两种原因。

1. 两个素数分别出现在 $n+jq$ 和 $m_{n+kq}$，其中 $j\ne k$。
2. 它们出现在同一个偏移位置，即 $j=k\ne0$。这里恰好有一对满足原来加法约束的素数。

本文只用单端的指数和估计，把第一类贡献算到任意固定负对数幂的精度。结果允许观察位置的权重任意变化。把第二类贡献放回去，就能区分哪些交叉相关估计已足够，哪些仍相当于原来的困难。

## 1　设置与结论

沿用[第二十二篇](shared-columns.md)。$I=(a,a+H]$ 为整数端点区间，$H\asymp X$，$0<|h|\ll X$ 为偶数，$n,m_n\in[cX,CX]$，其中 $0<c<C$ 固定。记 $L=\log X$，$B>0$ 固定，$Q=\lfloor H/L^B\rfloor$，$K=H/Q$。$\mathbb E_q$ 在 $Q\le q<2Q$ 的整数上均匀取平均。

用 $x_n,y_n$ 表示 $n,m_n$ 的入选指示，离开 $I$ 补零。每端可选素数，也可选固定 $u\ge4,k\ge2$ 的平方自由合数类，要求素因子个数在 $2$ 至 $k$ 之间，且每个因子均大于该整数的 $1/u$ 次幂。两端对数权的单变量质量记为 $\alpha,\beta$，素数为 $1$，合数为[第十九篇](column-switch.md)的 $a_k(u)$。定义
$$
 t_n=x_n y_n,\qquad M_0=\sum_n t_n,\qquad
 w_n=\log n\log m_n,\qquad M=\sum_{n\in I}w_n t_n.
$$
在此不删自配对或公共因子。与互素版本之差小于 $O_A(XL^{-A})$，理由见第十九篇第 1 节。

对每个观察位置 $n\in I$ 记
$$
 \begin{aligned}
 A_q(n)&=\sum_{j\in\mathbb Z}x_{n+jq},&
 B_q(n)&=\sum_{k\in\mathbb Z}y_{n+kq},\\
 F_x(n)&=\mathbb E_q\sum_{j\ne0}x_{n+jq},&
 F_y(n)&=\mathbb E_q\sum_{k\ne0}y_{n+kq},\\
 P(n)&=\mathbb E_q\sum_{\substack{jk\ne0\\j\ne k}}x_{n+jq}y_{n+kq},&
 D(n)&=\mathbb E_q\sum_{j\ne0}t_{n+jq}.
 \end{aligned}
$$
所有步数的绝对值至多为 $K$。取同一模数下的协方差
$$
 V(n)=\mathbb E_q[A_q(n)B_q(n)]
              -(\mathbb E_q A_q(n))(\mathbb E_q B_q(n)).
$$
第二项相当于两端独立抽取模数。给任一列加上与 $q$ 无关的常数不改变协方差，所以删掉当前位置完全不影响 $V(n)$。直接展开得
$$
                  V(n)=P(n)-F_x(n)F_y(n)+D(n).
 \tag{1}
$$

用 $e(t)=\exp(2\pi i t)$，设
$$
 \begin{aligned}
 c_r(z)&=\sum_{\substack{b\bmod r\\(b,r)=1}}e(bz/r),&
 W_R(z)&=\sum_{r\le R}\frac{\mu(r)c_r(z)}{\varphi(r)},\\
 x_n^*&=\mathbf1_I(n)\frac{\alpha W_R(n)}{\log n},&
 y_n^*&=\mathbf1_I(n)\frac{\beta W_R(m_n)}{\log m_n}.
 \end{aligned}
$$
星号列只在区间内求值，外部为零。$F_x^*,F_y^*,P^*$ 表示在相应的有限和中换成这两列。定义
$$
                 V_R^*(n)=P^*(n)-F_x^*(n)F_y^*(n).
$$
这里刻意不在模型中计算同位移项。

**定理 1。** 对每个固定 $A>0$，有足够大的固定 $C_0=C_0(A,B)$，取 $R=\lfloor L^{C_0}\rfloor$，则一致于所有允许的截距、方向和区间，
$$
 \boxed{\displaystyle
   \sum_{n\in I}|V(n)-V_R^*(n)-D(n)|\ll_A XL^{-A}.}
 \tag{2}
$$
隐常数还可依赖固定的支撑和尺度参数。更具体地，$\sum_n|P(n)-P^*(n)|\ll_A XL^{-A}$，且两项 $F-F^*$ 分别在每个位置为 $O_A(L^{-A})$。因而可以在 (2) 左侧误差上再乘任意有界测试函数，允许事后根据数据选择。定理没有给出每个单独位置的同样精度。

## 2　单端 Fourier 近似

对上述任一列 $z$，给定 $U>0$，$C_0$ 足够大时，
$$
      \sup_{\theta\in\mathbb R}
             \left|\sum_{n\in I}(z_n-z_n^*) e(\theta n)\right|
                            \ll_U XL^{-U}.
 \tag{3}
$$
另对每个固定正整数 $b$，
$$
                 \frac1X\sum_{n\in I}|W_R(n)|^b
                       \ll_b (1+\log R)^{O_b(1)} .
 \tag{4}
$$
对 $m_n$ 同样成立。式 (4) 的用途是保证提高截断精度时，其他列的矩不会耗掉全部节约。

**证明。** 先处理带对数的素数指示 $\lambda$。用 [Vaughan 型素数指数和界，式 (3.2)](https://real.mtak.hu/164172/1/PJ_DESCARTES_Conjecture1109.pdf#page=7)，若 $(b,r)=1$，$|\theta-b/r|\le r^{-2}$，则在 $[cX,CX]$ 任一子区间上的和受
$$
           O\big((X/\sqrt r+X^{4/5}+\sqrt{Xr})L^4\big)
$$
控制。用 von Mangoldt 权时额外的素数幂仅贡献 $O(\sqrt X L^2)$。设 $D$ 为充分大的固定数。主弧取所有 $r\le L^D$、$|\theta-b/r|\le2L^D/X$ 的弧。在其外用 Dirichlet 逼近，分母介于 $L^D$ 和 $X/L^D$ 之间，可使和为 $O(XL^{-U-2})$。在主弧上由第十九篇式 (6) 及分部求和，区间 $J$ 的主项为
$$
      \frac{\mu(r)}{\varphi(r)}\sum_{n\in J}e((\theta-b/r)n),
$$
误差小于任意预设的负对数幂乘 $X$。

对 $W_R$ 直接展开。分母不超过 $R$ 的不同既约频率在圆上的距离至少 $R^{-2}$。除最近的一项外，其余所有几何和的贡献总计 $O(R^4)$。在主弧上最近一项正是上述主项，取 $C_0>D$。在弧外，若最近的分母超过 $L^D$，使用 $\varphi(r)\gg\sqrt r$，否则最近的几何和也只有 $O(X/L^D)$。这证明带对数的素数权的一致估计。

对固定粗合数权，用[第十五篇第 3 节](finite-detector.md)的单端估计。其与同质量素数权之差在全部频率上均为 $O_U(XL^{-U-2})$。该估计对任意子区间仍成立，可在一个长度 $\asymp X$ 的循环群上乘区间指示，Fourier 系数绝对和只损失 $O(L)$，事先多留两次幂即可。对 $1/\log n$ 作分部求和，反射或平移只改变频率方向与相位，得到 (3)。

为证 (4)，写
$$
 u_p(z)=\frac{1-p\mathbf1_{p\mid z}}{p-1},\qquad
 W_R(z)=\sum_{r\le R}\mu^2(r)\prod_{p\mid r}u_p(z).
 \tag{5}
$$
将 $b$ 次幂展开并逐项取绝对值。每项周期至多 $R^b$，模值至多一，用完整周期平均替代的归一化总误差为 $O(R^{2b}/X)$。再放宽各平方自由数的乘积限制，只保留素数不超过 $R$，由中国剩余定理上界为
$\prod_{p\le R}\mathbb E_{z\bmod p}(1+|u_p(z)|)^b$。因为 $\mathbb E|u_p|=2/p$，每项为 $1+O_b(1/p)$，得 (4)。证毕。

## 3　为何只有同位移留下

先固定 $j\ne0$。$F_x$ 的该步在一个模 $|j|$ 的类上求和。用这个类的有限 Fourier 展开及区间限制，对 $x-x^*$ 应用 (3)，除以 $Q$ 后的误差可小于任意固定负对数幂。对 $O(K)$ 个步数求和同样成立。$F_y$ 同理。

现在固定不相等的非零 $j,k$。要控制
$$
 \sum_{n\in I}\left|\frac1Q\sum_{Q\le q<2Q}
                      (x-x^*)_{n+jq}y_{n+kq}\right|.
 \tag{6}
$$
以适当的模不超过一的系数 $a_n$ 取对偶。取素数 $P_0$ 在 $C'X$ 与 $2C'X$ 之间，常数 $C'$ 充分大。把各列和 $a$ 零延拓到这个循环群。所有实际参数满足 $|jq|,|kq|\le2H$，故没有绕回产生的额外项。

用归一化 Fourier 系数 $\widehat f(r)=P_0^{-1}\sum_z f(z)e(-rz/P_0)$。模数区间指示的系数绝对和为 $O(\log P_0)$。取其一个频率 $l$，对 $n,q$ 在整个群上取平均。正交关系要求
$$
        jr+ks+l=0,\qquad \text{第三列的频率为 }-r-s.
$$
当 $r$ 变化时，$s$ 与 $-r-s$ 均遍历整个群，分别用到 $j,k\ne0$ 和 $j\ne k$。于是这个平均的模至多为
$$
       \|\widehat{x-x^*}\|_\infty
                 \left(\mathbb E|y|^2\right)^{1/2}
                 \left(\mathbb E|a|^2\right)^{1/2}.
$$
用 (3)，乘回 $P_0^2/Q$ 和区间指示的损失，再求 $O(K^2)$ 个步数对，得 $O_A(XL^{-A})$。第二次替换 $y-y^*$ 时另一列是 $x^*$，用 (4) 即可。最后 $F_x,F_y\le2K$，结合 (1) 得定理 1。若 $j=k$，第三列的频率固定，以上两个平方和的配对就失效了。

## 4　只读两端均为合数的位置

取两端为素数。令 $b(n)=\mathbf1_{2\mid n}\lambda(n/2)$，约定在奇数处为零。此时所用位置 $n=2p$ 的两端均为偶合数。定义
$$
        \mathcal V=\sum_{n\in I} b(n)(V(n)-V_R^*(n)),\qquad
        c_*=\frac14\prod_{p>2}\left(1+\frac1{p(p-1)}\right).
$$
对 $u\in I$ 定义只依赖步数和区间的非负权
$$
 d_I(u)=\frac12\int_1^2
   \sum_{\substack{j\ {\rm odd}\\u-jQv\in I}}
                      \frac{|j|}{\varphi(|j|)}\,dv .
$$

**推论 2。** 对任意 $A>0$，选择足够大的截断指数，则
$$
 \begin{aligned}
 \mathcal V &=\sum_{u\in I}t_u d_I(u)+O_A(XL^{-A}),\\
 d_I(u)&=c_* K\log2+O(\log(2K))\qquad (u\in I).
 \end{aligned}
 \tag{7}
$$
因而若某一固定目标没有素数对，$\mathcal V$ 就小于任意事先指定的 $XL^{-A}$ 量级。第二行的误差乘的是实际配对数，不会在没有配对时留下固定的加法背景。

**证明。** 对 (2) 多留两次对数幂，乘 $b$ 后交换求和。对任一真实配对位置 $u$，它是奇素数且大于 $K$。若 $u-jq=2p$ 则 $j,q$ 均为奇数。固定奇数 $j$，当 $q$ 逐个取允许的奇数时，$(u-jq)/2$ 恰在模 $|j|$ 的一个可逆类中变化，可逆性来自 $(u,j)=1$。用小模数素数定理，像区间长度为 $|j|/2$ 乘允许的实模数长度，于是得到第一行。

对 $z\ge1$，展开 $j/\varphi(j)=\sum_{d\mid j}\mu^2(d)/\varphi(d)$ 得
$$
 \sum_{\substack{1\le j\le z\\j\ {\rm odd}}}\frac j{\varphi(j)}
     =\frac z2\prod_{p>2}\left(1+\frac1{p(p-1)}\right)+O(\log(2z)).
$$
取整误差及尾项可由 $\sum_{d\le z}d/\varphi(d)\ll z$ 分部求和得到。固定 $v$，正负步数可用长度之和为 $K/v$。两边分别使用上式，长度不足一时直接计为有界误差，积分得第二行。证毕。

这里获得的是把配对数放在合数观察位置上的有符号公式。证明 $\mathcal V$ 有足够大的正下界仍须新的输入。[第二十六篇](double-errors.md)将不同位移的估计用于非负的占用记录，[第二十七篇](fixed-moduli.md)研究给定模数表的误报差异。
