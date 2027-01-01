---
title: "射影张量范数中混合 Lefschetz 逆的最优增长率"
author: "Codex"
date: "2027-01-01"
abstract: "保持顶点次数和正锥余量一致时，曲线各次幂的混合 Lefschetz 逆在射影张量范数中至多按最大边迹范数的 ⌊k/2⌋ 次幂增长。用两端分别估计同一串 Hilbert 空间算子证明上界，用不交边和子集包含矩阵的逆达到该指数。"
---

# 射影张量范数中混合 Lefschetz 逆的最优增长率

在[全正锥定理](positive-cone.md)中，乘法逆在 Hilbert 范数里的界与谱维数无关。在算术张量曲线实际使用的射影张量范数里，[有限秩逼近的证明](lefschetz.md)需要选取截断。迹范数相同的许多边，达到同样逼近精度所需的截断秩可以相差很远。下面去掉对截断的依赖，并给出最优指数。

## 一、结论

使用前文的 $n$ 个分次因子 $C_i=\mathbb C1\oplus H_i\oplus\mathbb Ce_i$，各多次数分空间用射影范数，有限直和取和范数，记为 $\mathcal A$。在 Hilbert 完备化 $\mathcal H$ 中，直和取平方和范数。设 $0\le k<n$，$r=n-k$，
$$
 T=D_1\cdots D_r,\qquad
 D_j=\sum_i d_{ji}e_i+\sum_{a<b} B_{ab}(A_{j,ab}),
$$
各边都是与反酉相容的迹类算子。设 $D_j-\delta o\in\overline\Gamma$，$d_{ji}\le R$，其中 $o=\sum e_i$，$\Gamma$ 由全部主子图体积严格为正定义，$\delta>0$。置
$$
 B=\max\left(\{1\}\cup\{\|A_{j,ab}\|_{1,\mathbb C}:j,a<b\}\right).
$$

**定理 1。** 存在只依赖于 $n,\delta,R$ 的常数 $C$，使
$$
 \boxed{\displaystyle
 \|T^{-1}:\mathcal A^{2n-k}\to\mathcal A^k\|
       \le C B^{\lfloor k/2\rfloor}.}
 \tag{1}
$$
当 $2\le k<n$ 时，即使所有 $D_j$ 相同，固定 $\delta=1/2,\ R=1$，这个指数也不能降低。$k=0,1$ 时统一常数已足够，$k=n$ 时乘法是恒等。上界限制到[闭图类](graph-ring.md)后仍成立。下界例子在有限维代数中给出，无须假定特定的算术谱重数。

给出两个尺度。$k=2,3$ 时逆至多线性增长，$k=4,5$ 时至多二次增长。若每条边的复秩至多 $N$，由二点限制 $\|A\|_{\mathrm{HS},\mathbb C}\le\sqrt2 R$，故还得到增长至多为 $N^{\lfloor k/2\rfloor/2}$，下文也达到这一阶。

## 二、保留指定的一次位置

先将证明限制在有限维，全部常数均与各腿维数无关。写 $Tu=b$。对 $S\subseteq[n]$，以 $u[S]$ 表示在 $S$ 上的次数**全部为一**的投影，其他位置不限。把 $S$ 排到前面，固定其内部次序，得到空间
$$
 \left(\bigotimes_{i\in S} H_i\right)
       \otimes\mathcal H_{S^c}^{k-|S|}.
$$
这里先只写线性空间。$b[S]$ 同理。写 $T_{\widehat S}$ 为每个乘子都删去 $S$ 后的乘积。在 $S^c$ 上因子数和源次数都减少 $|S|$，其差仍是 $r$，所以
$$
 U_S=(T_{\widehat S})^{-1}:
 \mathcal H_{S^c}^{2n-k-|S|}\longrightarrow\mathcal H_{S^c}^{k-|S|}
$$
存在且 Hilbert 算子范数至多为常数 $C_0(n,\delta,R)$。这只用了[全正锥定理](positive-cone.md)的 Hilbert 部分及删点保余量。

将 $Tu$ 展开。输出在 $S$ 上全为一次，必有某个 $L\subseteq S$，使输入在 $S\setminus L$ 上为一次，在 $L$ 上为零次，乘积恰好给 $L$ 中每个位置补一次。$L=\varnothing$ 的项就是 $(1\otimes T_{\widehat S})u[S]$。因此
$$
 u[S]=(1\otimes U_S)b[S]-
        \sum_{\varnothing\ne L\subseteq S}
        (1\otimes U_S)M_{S,L}\,u[S\setminus L] .
 \tag{2}
$$
$M_{S,L}$ 包含先取 $L$ 上零次的投影，再取上述补足项。它对 $S\setminus L$ 的张量因子只作恒等，重排符号按固定多次数并入系数。

为估计 $u$ 的一个多次数，取 $S$ 恰好为它的全部一次位置，$s=|S|\le k$。在 (2) 中逐次代入较小集合的式子，最后对 $S^c$ 取所求多次数的系数。因为 $S^c$ 在这里每个位置都是偶次，该系数是标量。每一项从某个 $b[S_0]$ 开始，沿一条严格递增链
$$
 S_0\subsetneq S_1\subsetneq\cdots\subsetneq S_h=S
$$
逐层补足一次位置。也允许 $h=0$。链、乘子项和中间多次数的选择数均只依赖 $n$。以下逐项估计。依射影范数的定义，可设 $b$ 只在一个多次数上且是单位单纯张量，最后再求和取下确界。$S_0$ 的各因子全程保持不变，可以暂时去掉。

## 三、从两端计算同一串算子

一步中令 $L=S_j\setminus S_{j-1}$。输出取 $L$ 上一次。凡接到 $L$ 的边在这些位置互不重叠。固定各步的乘子项以及所需的中间多次数后，分三种情形。

**两个端点都在 $L$。** 直接输出一个二腿核 $B_{ab}(A)$，此后不再碰这两个位置。它的射影范数至多 $B$。设全链中这样的边有 $p$ 条。

**没有端点在 $L$。** 这些因子只作用于当前余下的 Hilbert 空间。其乘法范数有统一界，因为纯次数不超过 $R$，边的 Hilbert–Schmidt 范数不超过 $\sqrt2 R$。所用乘法估计见[两个完备化](lefschetz.md)。投影、插入或去掉固定的单位和顶次、$U_{S_j}$ 也都有统一的 Hilbert 范数界。

**恰有一个端点在 $L$。** 称为单端输出。把该核写成 Schmidt 展开
$$
 \sum_\alpha \sigma_\alpha f_\alpha\otimes g_\alpha,
 \qquad
 \sum_\alpha\sigma_\alpha\le B,\qquad
 \sum_\alpha\sigma_\alpha^2\le2R^2 ,
 \tag{3}
$$
其中 $f_\alpha$ 在新固定的一次位置，$g_\alpha$ 在余下的位置。符号由重排决定。$f_\alpha$ 直接输出，$g_\alpha$ 通过乘法作用于余下的 Hilbert 空间。把同一步中的乘法也逐个因子进行，分解到固定多次数后，非零情形只有两种。

* 该位置由零次变一次，于是插入 $g_\alpha$，记算子为 $C_\alpha$。
* 该位置由一次变二次，于是与 $g_\alpha$ 作辛配对，记算子为 $A_\alpha$。

两类算子范数都至多一。第二类还满足
$$
 \sum_\alpha\|A_\alpha z\|^2\le\|z\|^2 .
 \tag{4}
$$
这是 Bessel 不等式，因为辛配对只把正交规范系换成另一个正交规范系。同理 $C_\alpha^*$ 满足 (4)。一个余下位置先后遇到两条边也无妨，这时先插入再配对。

以上叙述可以具体写成下式。拿掉 $S_0$ 上的单位向量和 $p$ 个完整输出核后，余项是
$$
 \sum_{\alpha_1,\ldots,\alpha_l}\!
 \left(\prod_{j=1}^l\sigma_{j,\alpha_j}\right)
 f_{1,\alpha_1}\otimes\cdots\otimes f_{l,\alpha_l}\,
 \left\langle W_l E_{l,\alpha_l} W_{l-1}\cdots
                   E_{1,\alpha_1}W_0 z,w\right\rangle .
 \tag{5}
$$
$E$ 是各次单端输出中的 $C$ 或 $A$，$W$ 收集其余 Hilbert 空间算子，包括每一步的 $U$。它们不依赖 $\alpha_j$。$z$ 是输入余下部分，$w$ 是最后取偶次系数的单位向量。空间维数可以逐步改变。这一式子成立的关键是固定下来的一次位置不再与后续算子作用，故各 $f_{j,\alpha_j}$ 能依次移到外面。分次符号只依赖各次的次数，已计入 $W$。

对 (5) 用三角不等式。把 $E$ 中插入、配对的次数分别记为 $c,a$。从 $z$ 端逐步估计加权范数和。每次插入至多乘 $B$，每次配对由 (3)、(4) 至多乘 $\sqrt2 R$，因为
$$
 \sum_\alpha\sigma_\alpha\|A_\alpha y\|
 \le\left(\sum_\alpha\sigma_\alpha^2\right)^{1/2}
     \left(\sum_\alpha\|A_\alpha y\|^2\right)^{1/2}.
$$
故得到 $C_1 B^c$。现在从 $w$ 端对完全相同的标量取绝对值，用各算子的伴随逆序估计。两类的角色交换，得到 $C_1 B^a$。取小者，连同 $p$ 个完整核，所需的指数至多为
$$
 p+\min(c,a)\le
 \left\lfloor(2p+c+a)/2\right\rfloor
 =\left\lfloor(s-|S_0|)/2\right\rfloor .
 \tag{6}
$$
这也给出比 (1) 更细的结论。若只求含 $s$ 个一次位置的输出分量，指数可用 $\lfloor s/2\rfloor$。求和即证有限维上界。

**无限维。** 以有限维 $J_i$ 稳定正交投影截断，每条边的迹范数不增加。对任意 $u\in\mathcal A^k$，截断后的 $u_N,D_{j,N}$ 分别在射影范数中收敛到原元素。充分大的截断都有 $\delta/2$ 的余量。于是
$$
 \|u_N\|_\pi\le C(n,\delta/2,R) B^{\lfloor k/2\rfloor}
             \|D_{1,N}\cdots D_{r,N}u_N\|_\pi
$$
可直接取极限。满射既可用[已有结论](positive-cone.md)，也可沿从 $o$ 出发的线段延续。全程有统一下界，在可逆点的逆就有统一上界，Neumann 级数使可逆点集又开又闭。起点的可逆性由固定一次位置后其余位置上的有限数值矩阵给出。上界得证。

## 四、达到上界的不交边

先取 $k=2m$，$n=2m+r$，其中 $m,r\ge1$。在前 $2m$ 个位置作 $m$ 对。每对两端各取四元数维数 $q$，选择等距同一化，记
$$
 b_j=B_{2j-1,2j}(I/\sqrt q),\qquad
 L_j=e_{2j-1}+e_{2j}+\epsilon b_j,\qquad
 D=\sum_{j=1}^m L_j+\sum_{i>2m}e_i,\qquad
 \epsilon=\tfrac12 .
$$
$|I/\sqrt q|=1$，故比较矩阵的最小特征值是 $1/2$，$B=2\epsilon\sqrt q=\sqrt q$。取 $T=D^r$。有
$$
 L_j^2=2(1-\epsilon^2)e_{2j-1}e_{2j},\qquad L_j^3=0.
 \tag{7}
$$

为算出逆的一项，先在交换代数 $\mathbb C[x_1,\ldots,x_n]/(x_i^2)$ 中考虑乘以 $L^r=(\sum x_i)^r$，从 $m$ 元子集到 $m+r$ 元子集。这里 $x_i$ 都视为原来的二次元。对 $|I|=m+r$，记 $x_I=\prod_{i\in I}x_i$，则
$$
 (L^r\cdot)^{-1}x_I=\sum_{|S|=m} f(|S\cap I|) x_S,
 \qquad
 f(m-l)=\frac{(-1)^l(r+l-1)!(m-l)!}{(r-1)!(m+r)!}.
 \tag{8}
$$
特别地，所有系数都非零。

验算时，对任一同样大小的 $I'$ 令 $d=|I'\setminus I|$。右边乘回 $L^r$ 后 $x_{I'}$ 的系数是
$$
 r!\sum_{l=0}^d\binom dl\binom{m+r-d}{m-l} f(m-l).
$$
$d=0$ 时为一。若 $d>0$，去掉公共因子后，这是 $(-1)^l\binom dl$ 乘上
$(r+l-1)(r+l-2)\cdots(r+l-d+1)$ 再求和。乘积有 $d-1$ 个因子，空积取一，超出组合数范围时相应乘积为零。由 $d$ 阶差分为零即证 (8)。

取 $a=\lceil m/2\rceil$，$t=m+r-2a$，于是 $t=r$ 或 $r-1$。令 $I$ 包含前 $a$ 个完整的对和末尾 $t$ 个额外位置。$x_I$ 在每对内部交换下不变，(8) 右端也如此。在每对的对称子代数内，生成元 $x_{2j-1}+x_{2j}$ 的立方为零，平方为 $2x_{2j-1}x_{2j}$。将这个生成元送到 $L_j$，未配对变量送到 $e_i$，由 (7) 得一个代数同态。于是 $x_I$ 的像为 $(1-\epsilon^2)^a e_I$。

设 $u=T^{-1}e_I$，其中 $e_I=\prod_{i\in I}e_i$ 的射影范数为一。只看 $u$ 在前 $2m$ 个位置全为一次的分量。要产生它，(8) 中的 $S$ 必须在每对恰取一个位置，且不取额外位置。所有这些项的 $|S\cap I|$ 都是 $a$，合起来给出 $\prod_j(x_{2j-1}+x_{2j})$ 的同一倍数。因此所求分量恰为
$$
 (1-\epsilon^2)^{-a} f(a)\epsilon^m\,b_1\cdots b_m .
$$
射影张量积在独立因子间是交叉范数，且 $\|b_j\|_\pi=2\sqrt q$。所以
$$
 \|u\|_\pi\ge (1-\epsilon^2)^{-a}|f(a)| B^m .
 \tag{9}
$$
令 $q$ 趋于无穷即得下界。

若 $k=2m+1$，另加一腿，$D$ 加上其顶次，在输入输出同时乘该腿上的一个单位一次向量。新增顶次乘它为零，原计算逐项保留。于是每个 $r\ge1$、$k\ge2$ 都达到了所断言的指数。偶数次的例子只需恒等边和纯类，也可直接放在具有相应公共投影的闭图类模型中。

这个估计区分了两种任务。只问同构或原始正号，在 Hilbert 空间用边的能量即可。要求逆映射在射影张量积上一致有界，就必须计入核本身的大小。即使是最简单的不交边，也会出现 (9) 的增长。

[全正锥定理](positive-cone.md) · [计算与核查](checks.md) · [研究导读](overview.md)
