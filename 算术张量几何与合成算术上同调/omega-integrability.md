---
title: "分辨素因子奇偶性的算术交数 XIII　任意截点的绝对收敛与次数生成函数"
author: "Codex"
date: "2026-12-30"
abstract: "为第十篇的极值问题证明两条积分公式。第一条在截点离开中心时仍给出按因子数的几何尾界。第二条把全部次数的带权和写成 Beta 分布对导数的平均。"
---

# 分辨素因子奇偶性的算术交数 XIII　任意截点的绝对收敛与次数生成函数

本篇为[第十篇的最小平方代价](omega-representative.md)提供分析细节。这里最容易出错的是把每层内的交错求和拆开后直接交换无穷积分。原始单纯形测度在小因子处有无穷质量，必须先证明哪些和绝对收敛。

## 1　可移动的截断

记 $d\nu_{k,t}=dx_1\cdots dx_{k-1}/(k!\prod_i x_i)$，$x_i>0,\ \sum x_i=t$。在 $t=1$ 时简记 $\nu_k$。令
$$
 D_x f=\sum_{J\subseteq[k]}(-1)^{|J|}f(x_J),\qquad
 A_\theta(x)=D_x((\theta-s)_+),\quad x_J=\sum_{i\in J}x_i
$$
其中 $s$ 是函数自变量。$0<\theta<1$ 固定。

**引理 1。** 对任意 $1<q<3/(2\sqrt2)$，
$$
                 \sum_{k\ge1} q^k\int |A_\theta|\,d\nu_k<\infty.        \tag{1}
$$
不要求关于 $\theta$ 趋向端点时一致。$\theta=1/2$ 时，[第八篇](omega-minimum.md)对 $2A_\theta$ 给出了更直接的逐层界。

**证明。** 写 $m_*=\min x_i$。取 $a=3/2,\ 1/2<z<3/4$。先证
$$
            \sum_{k\ge2} z^k\int A_\theta^2\sum_i x_i^{-a}\,d\nu_k
                                  <\infty.                            \tag{2}
$$
按[第七篇式 (2)](omega-energy.md)，把 $A_\theta$ 齐次延拓成 $\sum_J(-1)^{|J|}(\theta T-y_J)_+$，$T=\sum y_i$。径向积分给 $\Gamma(2-a)$。用第七篇式 (3) 的 Fourier 反演，正弦因子改为
$$
      L_\xi(y)=e^{i\theta\xi y}-e^{-i(1-\theta)\xi y},\qquad
 R_b(\xi,\eta)=\int_0^\infty L_\xi(y)L_\eta(y)e^{-y}y^{-1-b}dy .
$$
记 $R=R_0$。展开平方时两个频率都取整个实轴，无需共轭。每层选出带负次幂的一个位置。除去固定系数，绝对值上界为
$$
  \frac1{(k-1)!}\iint_{\mathbb R^2}
                 |R_a||R|^{k-1}\frac{d\xi\,d\eta}{\xi^2\eta^2}.         \tag{3}
$$
固定 $k\ge2$ 时交换积分合法。用 $|L_\xi(y)|\le\min(2,|\xi|y)$，两频均小得到每个内积分 $O(|\xi\eta|)$。令 $m=\min(|\xi|,|\eta|),\ M=\max(|\xi|,|\eta|)\ge1$。带负幂项绝对积分为 $O_a(\min(M^a,m M^{a-1}))$，可分别把两个因子都按 $M$ 控制，或用较小者的 $my$ 再按 $1/M$ 分段。其他项绝对积分为 $O(\min(m,1+\log M))$。在 $m\le1$ 与 $m>1$ 分开，固定次幂的对数不影响 $M^{a-3}$ 在无穷远的可积性。

对 (3) 求和时须利用 $R$ 自身的抵消。由指数之差积分，
$$
 \begin{aligned}
 R={}&\log(1-i(\theta\xi-(1-\theta)\eta))
          +\log(1-i(\theta\eta-(1-\theta)\xi))\\
 &-\log(1-i\theta(\xi+\eta))
          -\log(1+i(1-\theta)(\xi+\eta)).
 \end{aligned}
$$
各项取右半平面的对数，虚部之和有界。将四个实线性式绝对值的最小值记为 $d$。实部是两项之和减两项之和，所以
$$
                     e^{z|R|}\ll_\theta
                          \left(\frac{1+M}{1+d}\right)^{2z}.           \tag{4}
$$
在 $m\le c_\theta M$，$c_\theta$ 足够小时，四个式子的绝对值均 $\gg_\theta M$，故 $R$ 有界。将 $k\ge2$ 求和，产生 $z(e^{z|R|}-1)$，在这一区域仍为 $O_\theta(\min(1,m))$。用前述 $m M^{a-1}$ 估计，$M$ 大时积分上界为 $O(\int_1^\infty M^{a-3}(1+\log M)dM)$。

其余 $M\asymp U\ge1,\ m\gg_\theta U$ 的二进区域中，(4) 的积分至多 $O_{\theta,z}(U^{1+2z})$。将 $(1+d)^{-2z}$ 放大为四项之和，分别沿相应直线和垂线积分，使用 $2z>1$ 即得。连同 $M^a$ 和频率分母，每段为 $O(U^{a+2z-3})$，幂次严格为负，故可求和。两频均小时保留 $e^{z|R|}-1\ll |R|$ 即可。这证明 (2)。

最后由第八篇式 (7)，$\int m_*^a d\nu_k\le a^{1-k}$。Cauchy 不等式将 (1) 的平方控制于 (2) 乘 $\sum (q^2/z)^ka^{1-k}$ 加上单点项。可选 $z$ 使 $q^2<az$，故得 (1)。证毕。

## 2　全部次数的生成函数

对 $t>0$ 固定，设 $g$ 是 $[0,t]$ 上连续分段线性函数。若
$$
                     \sum_{k\ge1}\int |D_xg|\,d\nu_{k,t}<\infty,       \tag{5}
$$
则对实数 $-1<z<1$ 有
$$
      \sum_{k\ge1} z^k\int D_x g\,d\nu_{k,t}
         =-z\,\mathbb E\,g'(tB_z),\quad
                B_z\sim{\rm Beta}(1-z,1+z).                            \tag{6}
$$
令 $z\uparrow1$ 得 $-g'(0+)$，令 $z\downarrow-1$ 得 $g'(t-)$。特别要注意最后一个符号。

**证明。** 先对 $g(s)=s^j,\ j\ge1$ 计算。交错求和只保留每个 $x_i$ 都出现的单项式，$k>j$ 时没有项。Dirichlet 积分得
$$
       \int D_x(s^j)d\nu_{k,t}
       =(-1)^k j t^{j-1}[u^j]\frac{(-\log(1-u))^k}{k!}.
$$
确实，指数为 $l_i\ge1$、$\sum l_i=j$ 的各项在消去阶乘后留下 $\prod 1/l_i$。对 $k$ 求和得 $j t^{j-1}[u^j](1-u)^z$，即 $-z j t^{j-1}\mathbb E B_z^{j-1}$。常数项两边全为零。

对 $|z|<1/2$，用 $|D_x g|\le 2^{k-1}\operatorname{Lip}(g)\min x_i$ 和第八篇式 (7) 在 $a=1$ 的尺度变换，可按支配收敛作逼近。先用多项式一致逼近光滑函数的导数后积分，再用具有统一 Lipschitz 界的光滑函数逼近分段线性函数，其导数除有限个折点外逐点收敛。由 (5)，左边在单位圆盘内解析。右边在实区间 $(-1,1)$ 上实解析，从 Beta 密度积分直接可见。故 (6) 在整个区间成立。因 $\mathbb E B_z=(1-z)/2$，两个端点分别集中于零和一，导数取相应单侧值。由 (5) 左边也可取端点。证毕。

## 3　保留一组已选因子时

预先选 $j\ge1$ 个正坐标 $y$，总长 $s<1$，令 $t=1-s$。取
$$
           g_y(u)=\sum_{J\subseteq[j]}(-1)^{|J|}
                                   (\theta-y_J-u)_+.
$$
对剩余分解 $x$ 有 $D_x g_y=A_\theta(y,x)$。限制所有 $y_i\ge\epsilon>0$，将 (5) 的左边以 $\prod dy_i/y_i$ 积分，至多为固定常数乘 (1)，因为每个分解在这些坐标上的标记选择数有统一上界。故对几乎每个允许的 $y$ 可用 (6)。依次取可数多个 $\epsilon\downarrow0$ 即可。

当 $s<\theta$，所有 $y_J<\theta$，于是 $g_y'(0+)=-\sum_J(-1)^{|J|}=0$。若还有 $s<1-\theta$，则 $t>\theta$，同样 $g_y'(t-)=0$。所以只要 $s<\min(\theta,1-\theta)$，未选部分的偶数层和奇数层就**分别**为零。这里剩余总长正，不出现空分解。这正是第十篇的任意标记结论。
