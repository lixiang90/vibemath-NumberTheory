---
title: "分辨素因子奇偶性的算术交数 XIV　移动截点的平方差与指定小因子"
author: "Codex"
date: "2026-12-30"
abstract: "对一般次数的反射截断，证明小幅移动时各层平方差的统一指数界。用它控制固定任意一串小因子之后剩余的平方质量，为回到不预筛的平方自由整数作准备。"
---

# 分辨素因子奇偶性的算术交数 XIV　移动截点的平方差与指定小因子

在连续单纯形上删掉很小的因子，可以用[第八篇](omega-minimum.md)的尾界。要把它们放回真实整数却有另一个问题。例如最小素因子为三时，不能把这一项的素数求和替换为素数定理积分。这里先固定所有这样的因子，保留离散取值，只对其余坐标积分。

## 1　截点移动引理

记 $A_{\theta,r}(x)=\sum_{J\subseteq[l]}(-1)^{|J|}(\theta-x_J)_+^r$，其中 $x_J$ 为子集和，$l$ 是剩余的坐标数，$\sum_i x_i=1$。设 $r\ge1$ 整数，$\rho=r+1/2$。恒有 $H_r=2^r A_{1/2,r}$。

**定理 1。** 设 $0<a<1,\ 1/2<z<\rho-a/2$，则对每个 $l\ge1$ 和 $1/4\le\theta,\theta'\le3/4$，
$$
       \int |A_{\theta,r}-A_{\theta',r}|^2 d\nu_l
                    \ll_{r,a,z}|\theta-\theta'|^a z^{-l}.             \tag{1}
$$
幂次不要求最优。重要的是 $a$ 可趋零，而 $z$ 可到 $\rho-a/2$ 的任意左邻域。

对 $l\le r$，以 $e=|\theta-\theta'|$ 记位移。逐项 Lipschitz 界为 $O_r(e)$，按最小坐标作差分另得 $O_r(\min x_i)$。两者的平方可用 $O_r(e^a(\min x_i)^{2-a})$ 控制，积分有限。

对 $l>r$，仿[第十三篇](omega-integrability.md)作径向积分和 Fourier 展开。令
$$
 \begin{aligned}
 L_{\theta,\xi}(y)&=e^{i\theta\xi y}-e^{-i(1-\theta)\xi y},\\
 R_{\theta,\phi}&=\int_0^\infty
        L_{\theta,\xi}(y)L_{\phi,\eta}(y)e^{-y}\frac{dy}y .
 \end{aligned}
$$
两个截点的内积为
$$
  \frac{(r!)^2}{(2\pi)^2\Gamma(2r)l!}
    \int_{\mathbb R^2}\frac{R_{\theta,\phi}^{\,l}}
                          {(i\xi)^{r+1}(i\eta)^{r+1}}d\xi\,d\eta .     \tag{2}
$$
固定层的绝对可积性与第七篇一样，两个截点只改变相位。平方差是 (2) 在两个截点各作一次差。取绝对值前保留第一处差，第二处用三角不等式，因而只须一致控制 $\phi=\theta,\theta'$ 时的
$$
                         R_{\theta,\phi}^{\,l}-R_{\theta',\phi}^{\,l}.
$$

记 $M=\max(|\xi|,|\eta|),\ m=\min(|\xi|,|\eta|)$，$U=\max(|R_{\theta,\phi}|,|R_{\theta',\phi}|)$，$V=|R_{\theta,\phi}-R_{\theta',\phi}|$。由于 $L_{\theta,\xi}=e^{i\theta\xi y}(1-e^{-i\xi y})$，有
$$
 V\ll e M,\quad V\le2U,\qquad
       M\le1\ \Longrightarrow\ U\ll |\xi\eta|,\quad V\ll e|\xi\eta|.
$$
用幂差界，对 $l\ge r+1$ 以 $z^l/l!$ 相加不超过
$$
            z V\sum_{j\ge r}\frac{(z U)^j}{j!}
                  \ll_{r,z}V\min(1,U^r)e^{zU}.                        \tag{3}
$$

在 $M\le1$ 这已给所需积分界。在 $M\ge1,\ m\le M/10$，有 $U\ll\min(1,m)$。小 $m$ 用内积分，大 $m$ 用下面四个对数的相消。于是 (3) 至多是常数乘
$$
              e^a M^a\min(1,m)^{r+1-a}.
$$
除以 $(m M)^{r+1}$ 后可积，使用了 $a<1$。

最后设 $M\asymp m\asymp Y\ge1$。按第十三篇计算对数，四个实线性式是
$$
       (\theta-i)\xi+(\phi-j)\eta,\qquad i,j\in\{0,1\}.
$$
另取 $\theta'$ 时亦同。令 $d$ 为这八个式子的绝对值之最小值。各系数绝对值在 $[1/4,3/4]$，所以 $e^{zU}\ll_z ((1+Y)/(1+d))^{2z}$，在此段的积分为 $O_z(Y^{1+2z})$。同时 $U\ll\log(2Y)$，故 $V\ll e^a Y^a(\log(2Y))^{1-a}$。连同分母后每段的上界为
$$
          \ll e^a Y^{a+2z-2r-1}(\log(2Y))^{1-a}.
$$
按二进段求和收敛，由 $a+2z<2r+1$。这样证明了左侧平方差乘 $z^l$ 对所有 $l>r$ 的和为 $O(e^a)$，逐层即得 (1)。

## 2　固定小因子串

给定 $j\ge1$ 个正长度 $y_i$，总长 $s\le1/8$，最小者为 $y_*$。取剩余 $l\ge1$ 个归一化长度 $x$，从而 $(y,(1-s)x)$ 的总长为一。则
$$
         \int |H_r(y,(1-s)x)|^2d\nu_l(x)
                        \ll_{r,a,z}4^j y_*^a z^{-l}.                 \tag{4}
$$
对已选位置的子集 $J$ 展开，剩余的权是
$$
        [2(1-s)]^r A_{\theta_J,r}(x),\qquad
                \theta_J=\frac{1-2y_J}{2(1-s)}.
$$
所有截点均在定理 1 的范围内。将加入与不加入最小位置的项相配，每对截点距离为 $y_* /(1-s)$。用 (1) 和 $L^2$ 三角不等式，平方后得 (4)。这里允许 $j$ 改变，常数中不再藏有与 $j$ 有关的量。

## 3　为何得到同一个临界次数

令 $L=\log X,\ \ell=\log L$，固定 $\epsilon>0$。对
$$
                 k\le(2r+1-\epsilon)\ell
$$
可以选定 $a,z$，使某个 $\gamma>0$ 满足
$$
             L^{-a}(\rho/z)^k\le L^{-\gamma}.                        \tag{5}
$$
因为 $z$ 可取为 $\rho-a/2-a^2$，当 $a$ 很小时，
$$
  (2r+1-\epsilon)\log(\rho/z)
               =\left(1-\frac\epsilon{2r+1}\right)a+O_r(a^2)<a .
$$
在整数上若 $p\le\exp(\ell^4)$，对应 $y_*\ll \ell^4/L$。式 (5) 吸收 (4) 中的 $z^{-k}$ 相对于第七篇主项 $\rho^{-k}$ 的放大。其余固定因子的 $4^j z^j$ 需与倒数和一起求和。对平方自由小因子积，这一代价只有 $\ell$ 的固定次幂，见[应用第七篇](../Goldbach_TwinPrimes/omega-high-layers.md)。这解释了为什么定理在移动 $k$ 时仍能使用，也解释了为什么不能由这一步直接去掉平方自由条件。
