---
title: "分辨素因子奇偶性的算术交数 VII　中心反射权逐层的平方质量"
author: "Codex"
date: "2026-12-30"
abstract: "把高于多项式次数的各层化为两个频率的积分。给出每个非零层的精确公式、带余项的几何衰减率，以及一次权与平方权截然不同的层间抵消。"
---

# 分辨素因子奇偶性的算术交数 VII　中心反射权逐层的平方质量

[第二篇](omega-reflection.md)的 $H_r$ 在 $k>r$ 且 $k\equiv r\bmod 2$ 时恒为零。余下各层可能变号。要从中选出一批确实负载奇偶信息的表示，先要知道每层的平方质量。下面的计算还会给出[最小因子的位置](omega-minimum.md)和[大因子的联合分布](omega-partition.md)。

## 1　总长度固定为一

对正实数 $x_1,\ldots,x_k$，写 $T=\sum x_i,\ x_J=\sum_{i\in J}x_i$，把第二篇的函数作齐次延拓
$$
 H_r(x)=\sum_{J\subseteq[k]}(-1)^{|J|}(T-2x_J)_+^r .
$$
本篇起 $r\ge1$ 为固定整数。取[第三篇](omega-sieves.md)单纯形测度的第 $k$ 层
$$
 d\nu_k(x)=\frac1{k!}\frac{dx_1\cdots dx_{k-1}}{x_1\cdots x_k},
 \qquad x_i>0,\quad x_k=1-\sum_{i<k}x_i>0 .
$$
本篇下标 $k$ 表示因子数，总长度一不再写出。单点 $k=1$ 的质量为一。各层原测度可以无穷大。只要固定 $k$，$|H_r|\le C_r 2^k\min x_i$，将含有最小坐标的项和不含它的项配起来即可。用最大坐标作消元变量，按最小坐标分段，其余积分仅给对数幂，故一次和二次绝对矩均有限。

设
$$
 b_{k,r}=\int H_r\,d\nu_k,\qquad c_{k,r}=\int H_r^2\,d\nu_k,\qquad
 \rho=r+\tfrac12,\qquad J_r=\int_{\mathbb R}(1+v^2)^{-\rho}dv.
$$

**定理 1。** 对 $k>r$，若 $k-r$ 偶，则两数均为零。若 $k-r$ 奇，则
$$
 \begin{aligned}
 b_{k,r}
   &=\frac{(-1)^{(k-r-1)/2} r!}{\pi\,\Gamma(r) k!}
          \int_0^\infty (2\arctan \xi)^k\frac{d\xi}{\xi^{r+1}},\\
 c_{k,r}
   &=C_r\rho^{-k}\left(1+O_r\big((\rho/(\rho+1))^k\big)\right),\\
 C_r&=\frac{4^r(r!)^2J_r}{\pi^2\Gamma(2r)\rho}.
 \end{aligned}                                                       \tag{1}
$$
这里 $J_r=\sqrt\pi\,\Gamma(r)/\Gamma(r+1/2)$。特别地，
$$
 c_{k,1}=\frac{16}{3\pi^2}\left(\frac23\right)^k
               \big(1+O((3/5)^k)\big)\qquad(k\ge2\text{ 偶}).
$$
同一层的带符号质量却只有 $|b_{k,r}|\ll_r \pi^k/k!$，把第一式的积分分到 $(0,1)$ 和 $[1,\infty)$ 即得。大层内的正负抵消在一次矩里很强。只看一次矩，会低估这些层所能携带的变化。

## 2　把总长度放开

对次数为 $a>0$ 的齐次函数 $U$ 有
$$
 \int U\,d\nu_k=\frac1{k!\Gamma(a)}
        \int_{(0,\infty)^k} U(y)\prod_i e^{-y_i}\frac{dy_i}{y_i}.       \tag{2}
$$
这是换元 $y_i=T x_i$。在 $H_r^2$ 给出的概率下，可先按 $H_r^2d\nu_k/c_{k,r}$ 抽取 $x$，再独立取 $T$ 服从形状 $2r$、速率一的 Gamma 分布。$y=Tx$ 正好有右边归一化后的分布。下文称 $y$ 为未归一的坐标。

若 $k>r$，由 Fourier 反演
$$
 H_r(y)=\frac{r!}{2\pi}\int_{\mathbb R}
                \frac{\prod_i 2i\sin(\xi y_i)}{(i\xi)^{r+1}}d\xi .       \tag{3}
$$
可先把 $t_+^r$ 乘 $e^{-\varepsilon t}$，其 Fourier 变换是 $r!/(\varepsilon+i\xi)^{r+1}$。交错求和产生分子。零点附近由 $k>r$ 可积，无穷远由 $r\ge1$ 可积，令 $\varepsilon\downarrow0$ 即得。奇函数情形为零，其余情形可把 (3) 改成正半轴积分，取出因子 $(-1)^{(k-r-1)/2}r!/\pi$，各因子变为 $2\sin(\xi y_i)$。用
$$
           \int_0^\infty e^{-y}\frac{\sin(\xi y)}y\,dy=\arctan\xi
$$
就得 (1) 第一式。

设 $k-r$ 奇。对任意可测 $0\le g\le1$，定义
$$
 \begin{aligned}
 Q_g(\xi,\eta)&=4\int_0^\infty g(y)e^{-y}
                   \sin(\xi y)\sin(\eta y)\frac{dy}y,\\
 Z_{k,r}(g)&=\frac{(r!)^2}{\pi^2 k!\Gamma(2r)}
            \iint_{(0,\infty)^2}
            Q_g(\xi,\eta)^k\frac{d\xi\,d\eta}{(\xi\eta)^{r+1}}.
 \end{aligned}                                                       \tag{4}
$$
由 (2)、(3) 两次展开，
$$
        Z_{k,r}(1)=c_{k,r},\qquad
        Z_{k,r}(g)/c_{k,r}=\mathbb E\prod_i g(y_i).                    \tag{5}
$$
当 $k$ 奇时被积函数可取负值，使用概率的是 (5) 右端。上述交换积分均可取绝对值验证。单频的正弦绝对值积分在小频率下为 $O(\xi)$，在大频率下为 $O(1+\log \xi)$。双频时，两频均小时为 $O(\xi\eta)$，只有一频小时为该频率的 $O(1)$ 倍，两频均大时至多为 $O(1+\log\min(\xi,\eta))$。与分母配合即可。

## 3　两个频率的和与差

取 $g=1$，由余弦之差积分，
$$
 Q_1=\log\frac{1+(\xi+\eta)^2}{1+(\xi-\eta)^2}.
$$
置
$$
       u=\xi+\eta,\quad v=\xi-\eta,\quad
       t=\log\frac{1+u^2}{1+v^2}>0.
$$
反解得 $u=\sqrt{e^t(1+v^2)-1}$。计算行列式给出
$$
 \begin{aligned}
 \frac{d\xi\,d\eta}{(\xi\eta)^{r+1}}
     &=4^r e^{-\rho t}(1+v^2)^{-\rho}D_r(t,v)\,dt\,dv,\\
 D_r(t,v)&=(1-e^{-t})^{-r-1}
                   \left(1-\frac{e^{-t}}{1+v^2}\right)^{-1/2}. 
 \end{aligned}                                                       \tag{6}
$$
确实 $d\xi\,d\eta=du\,dv/2$，$\xi\eta=(u^2-v^2)/4$，$\partial_tu=e^t(1+v^2)/(2u)$。代回 (4) 是每个 $c_{k,r}$ 的精确公式。

当 $t\ge1$，$D_r=1+O_r(e^{-t})$，对 $v$ 一致。$0<t<1$ 的积分在 $k=r+1$ 已有限，之后一致有界。故把 $D_r$ 换成一，主项的积分为 $J_r k!/\rho^{k+1}$，误差为 $O_r(1+k!/(\rho+1)^{k+1})$。这证明定理 1。经归一化后，$(t,v)$ 的分布与下列独立分布的全变差距离为 $O_r((\rho/(\rho+1))^k)$，
$$
    t\sim {\rm Gamma}(k+1,\text{速率 }\rho),\qquad
    v\sim J_r^{-1}(1+v^2)^{-\rho}dv .                               \tag{7}
$$
(7) 只对 $g=1$ 的频率积分而言。不能在给定 $(t,v)$ 后把正弦乘积当作独立概率密度。

## 4　一次反射的数值与校验

$r=1$ 时在 (6) 上先积分 $v$。置 $z=v/\sqrt{1+v^2}$，得到
$$
 \int_{\mathbb R}
 \frac{(1+v^2)^{-3/2}}{\sqrt{1-e^{-t}/(1+v^2)}}\,dv
               =2 e^{t/2}\operatorname{arctanh}(e^{-t/2}).
$$
分别将 $(1-e^{-t})^{-2}$ 与反双曲正切展开为非负级数，逐项积分得到
$$
     c_{k,1}=\frac8{\pi^2}\sum_{n=1}^{\infty}\sum_{j=0}^{\infty}
        \frac{n}{(2j+1)(n+j+1/2)^{k+1}},\qquad k\ge2\text{ 偶}.          \tag{8}
$$

| $k$ | $b_{k,1}$ 约值 | $c_{k,1}$ 约值 |
|---:|---:|---:|
| 2 | 1.386294 | 0.772589 |
| 4 | −0.477277 | 0.137601 |
| 6 | 0.103597 | 0.051216 |
| 8 | −0.013756 | 0.021628 |
| 10 | 0.001214 | 0.009454 |
| 12 | −0.000076 | 0.004178 |

$k=2$ 还可直接用 $H_1=2\min(x_1,x_2)$ 得 $b_{2,1}=2\log 2,\ c_{2,1}=4\log 2-2$。表的[复算程序](omega_energy.py)同时核对首项和级数。后文会从另一条等距公式得到 $\sum_{k\ge2,\ k\ {\rm even}}c_{k,1}=1$。

[Wakid 的研究稿](https://hexagonmath.org/pdf/2612.07344v1)研究了 $r=1$ 的带符号合数权在二元配对中的作用和绝对矩。本篇计算的是单端因子单纯形上逐层的平方质量。它没有把两个端点当作独立样本。怎样用经典分布定理回到整数，见[应用第七篇](../Goldbach_TwinPrimes/omega-high-layers.md)。
