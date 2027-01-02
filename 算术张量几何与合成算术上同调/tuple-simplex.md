---
title: "素数元组的局部概率 III　截断坐标中的已知区域"
author: "Codex"
date: "2027-01-02"
abstract: "在总截断小于一的区域证明联合极限集中于原点。由此给出正实参数下趋向局部概率主项的指数误差界，区分可交换与尚不能交换的极限。"
---

# 素数元组的局部概率 III　截断坐标中的已知区域

设 $T_X$ 为[第一篇式 (6)](tuple-local.md)定义的联合截断约数和，$G_X$ 为其 Laplace 变换。对固定可容许元组 $\mathcal H$，本文用中国剩余定理和单变量素数定理确定 $T_X$ 在一块开区域中的极限。随后给出尺度与参数可以同时增长的估计。

## 1　在哪一部分已经可以证明独立预测

记 $|t|_1=t_1+\cdots+t_k$ 用于非负坐标，$\delta_0$ 为原点单位质量。

**定理 1。** 对[第二篇](tuple-compact.md)中任意子列极限 $T$，有
$$
           T=\delta_0+D,\qquad
       \operatorname{supp} D\subset
           \{t\in[0,1]^k:\ |t|_1\ge1\}.                            \tag{1}
$$
特别地，这确定了所有支撑严格落在总截断小于一的光滑检验，包括接触坐标面的检验。对于 $k=1$，由素数定理还能直接得到 $G_X(0)\to1$。

对正整数向量 $\mathbf d$，记 $\rho(\mathbf d)$ 为同余条件 $n\equiv-h_i\bmod d_i$ 的自然密度。它等于零或 $1/[d_1,\ldots,d_k]_{\rm lcm}$。令
$$
 M_X(t)=\frac{L^k}{\mathfrak S(\mathcal H)}
      \sum_{d_i\le e^{Lt_i}}\rho(\mathbf d)\prod_i\mu(d_i)
                            \qquad(t_i\ge0).
$$
在非负正交象限外设为零。把 $T_X$ 的实际类计数换成密度，在 $t_i\ge0,\ |t|_1\le1-\delta$，逐点密度差满足
$$
        |T_X(t)-M_X(t)|\ll_{\mathcal H}
                 L^k e^{(1-\delta)L}/X.                            \tag{2}
$$
这一步只用了每个相容同余类的计数误差至多一。

## 2　奇异级数恰是归一化常数

对 $\Re s_i>0$ 写
$$
    \sum_{\mathbf d}\rho(\mathbf d)\prod_i\frac{\mu(d_i)}{d_i^{s_i}}
              =C(\mathbf s)\prod_i\zeta(1+s_i)^{-1}.
$$
在素数 $p$ 处，按 $h_i\bmod p$ 的相同类把指标分为若干块 $B$。左侧局部因子为
$$
          1+\frac1p\sum_B\left(\prod_{i\in B}(1-p^{-s_i})-1\right).
$$
若 $p$ 不整除任何位移差，它就是 $1-\sum_i p^{-1-s_i}$。因此将 $C$ 展开成系数 $c(\mathbf b)$ 后，
$$
  \sum_{\mathbf b}|c(\mathbf b)|\prod_i b_i^{1/4}<\infty,\qquad
  \sum_{\mathbf b}c(\mathbf b)=\mathfrak S(\mathcal H).              \tag{3}
$$
确实，对通常素数，除以 $\prod_i(1-p^{-1-s_i})$ 后一次项相消，局部加权绝对和为 $1+O_k(p^{-3/2})$。例外素数只有有限个，几何级数仍收敛。零点取值直接给出 (3) 第二式。

定义
$$
       m(v)=\sum_{d\le e^v}\mu(d)/d\quad(v\ge0),\qquad m(v)=0\quad(v<0).
$$
用经典素数定理的 Möbius 余项形式，可得 $m(v)\ll_A(1+v)^{-A}$。由分部求和或 $\int_0^\infty m(v)e^{-sv}dv=1/(s\zeta(1+s))$ 令 $s\downarrow0$，有 $\int m=1$。所需估计也见[截断内积的计算](signed-gram.md)第 2 节。现在
$$
        M_X(t)=\frac1{\mathfrak S(\mathcal H)}
             \sum_{\mathbf b}c(\mathbf b)
                   \prod_{i=1}^k Lm(Lt_i-\log b_i).                \tag{4}
$$
故 $\|M_X\|_1\ll_{\mathcal H}1$，$\int M_X=1$，且
$$
                 \int_{t_i\ge0}|t|_1|M_X(t)|\,dt\ll_{\mathcal H}1/L .
$$
最后一式在每项中作平移与伸缩，使用 (3) 和 $\int v|m(v)|\,dv<\infty$。所以 $M_X$ 在 Lipschitz 检验下趋于 $\delta_0$。联立 (2) 即得 (1)。这里的 $L^1$ 界属于局部密度模型 $M_X$，没有把它转给全区间的 $T_X$。

## 3　正实参数端的无条件估计

**定理 2。** 设 $2\le m\le\sqrt L$ 为实数，$s$ 为[第二篇式 (8)](tuple-compact.md)的阶数。则
$$
 \boxed{\displaystyle
 |G_X(m,\ldots,m)-1|
  \ll_{\mathcal H} \frac mL+(1+m)^s e^{-m}
                           +L^k e^{-L/(2m)}.}                      \tag{5}
$$
特别地，在 $m\to\infty,\ m\le\sqrt L$ 时，无须对位移取平均，就能在真实整数上得到加权的局部概率主项。若 $m$ 以任意缓慢速度趋于无穷，结论仍适用。此时单端权在素数上的大小约为 $L/m$，不能把这些读数直接换成素数指标。

**证明。** 令 $u=t_1+\cdots+t_k$。取光滑函数 $\chi$ 在 $u\le1-1/m$ 为一，在 $u\ge1-1/(2m)$ 为零，$j$ 阶导数为 $O_j(m^j)$。把 $e^{-mu}$ 按 $\chi$ 和 $1-\chi$ 拆开。前者用 (2)，误差为 $O_{\mathcal H}(L^k e^{-L/(2m)})$。对 $M_X$ 补齐积分只差 $O_{\mathcal H}(e^{-m})$，补齐后由第一矩估计得 $1+O_{\mathcal H}(m/L)$。后者在整个支撑邻域可乘一个固定的光滑外截断，所有 $j\le s$ 阶导数至多 $O_s((1+m)^s e^{-m})$。用第二篇的广义函数估计即得 (5)。证毕。

同理，对 $m_i\ge2$ 固定，$M=\max m_i,\ m=\min m_i$，由 (1) 用同样的光滑外截断得到
$$
     \limsup_{X\to\infty}|G_X(m_1,\ldots,m_k)-1|
                     \ll_{\mathcal H}(1+M)^s e^{-m}.               \tag{6}
$$
为使导数界在立方体外也成立，可在每个坐标加一个从 $-1/(1+M)$ 到零过渡的光滑因子，在非负半轴恒为一。各负坐标的指数增长于是只付固定常数。由于所有子列极限满足统一的阶数界，(6) 对原序列成立。

## 4　缺口的精确位置

令 $D_\Sigma$ 为 $D$ 在 $t\mapsto t_1+\cdots+t_k$ 下的推前。它支撑于 $[1,k]$，且对同一子列的极限 $G$ 有
$$
                 G(z,\ldots,z)-1=\langle D_\Sigma,e^{-zu}\rangle .
$$
哈代–李特尔伍德的计数主项只需每个 $D_\Sigma$ 的总质量为零。证明每个 $D_\Sigma=0$ 是更强的研究目标，而确定整个 $D=0$ 还会识别不同坐标之间的依赖。

特别要注意，即使 $G_X(m,\ldots,m)$ 在所有趋于无穷的慢参数上都趋于一，仍可能有一个形如 $c e^{-km}$ 的遗漏项。它在 $m=0$ 时正好改变常数 $c$。[正测度模型](tuple-models.md)将实际构造这种现象对应的因子分拆模型。[奇偶判据](../Goldbach_TwinPrimes/tuple-parity.md)从指数的相反方向测量这个遗漏项。
