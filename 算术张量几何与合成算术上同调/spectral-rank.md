---
title: "从环相位到上同调消失判据与零点重数"
author: "Codex"
date: "2026-12-28"
abstract: "用分块行列式表示多轴欧拉多项式，证明其实稳定性。零宽度平衡二分图的中间上同调非零，等价于所有矩形子块上的谱秩不等式。重复同一接缝时，上同调长度给出奇异值的初等对称函数。"
---

# 从环相位到上同调消失判据与零点重数

给一张平衡二分图，每条边都有一个非零谱矩阵。若图没有完美匹配，零宽度的上同调消失。若有唯一的完美匹配，长度由匹配边的能量相乘得到。这两种情形见 [SAC I 的删点论证](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L9490-L9519)。当存在多个完美匹配时，矩阵的相位能使它们完全抵消。如何判断是否发生了这种抵消？

本文以[前篇的环公式](cycle-rr.md)为输入，给出一个只涉及矩阵秩的充要条件，并证明宽度多项式的实稳定性。所用算术框架、正插值和环公式均作为前提。以下为研究证明稿，未经独立同行评审或 Lean 形式化。

## 一、消失判据

采用 SAC I 的[单位归一化算术实现](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L827-L859)，长度忠实，$\lambda=1$。若换用一般框架且 $\lambda>0$，下文的非零判据指长度严格为正，长度公式的左端要除以 $\lambda$。

取左右各 $k\ge1$ 个顶点 $L,R$，所有调整宽度为零，同侧接缝的谱为零。用 $\omega=(\pi,\gamma)$ 表示一个**不同的**谱坐标，重数为 $m_\omega$。左右两侧的矩阵按从右到左的方向排成

$$
 B_\omega=(A_{ji}(\omega))_{i\in L,\,j\in R},\qquad
 A_{ji}(\omega)=\int e^{(1/2+i\gamma)t}p_{ji}(t,g)\pi(g)^{-1}\,dt\,dg .
$$

$dg$ 为概率测度，每块边长 $d_\omega=\dim\pi$。记 $B_\omega[I,J]$ 为保留整块行 $I\subset L$ 和整块列 $J\subset R$ 的矩阵。定义

$$
 r(I,J)=\frac12\sum_\omega m_\omega
                   \operatorname{rank}_{\mathbb C}B_\omega[I,J],
 \tag{1}
$$

允许取 $+\infty$，共轭坐标均计入。

**定理 1。** 上同调只可能在第 $k$ 次非零，且

$$
 H^k(D)\ne0
 \quad\Longleftrightarrow\quad
 r(I,J)\ge |I|+|J|-k
 \quad\text{对每一对 }I\subset L,\ J\subset R .
 \tag{2}
$$

集中性直接来自[惯性界](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L5743-L5772)，在独立集 $L$ 上同时用上下界。秩判据将在第四节证明。若 $J=R\setminus N(I)$，左边的秩为零，遂得 Hall 条件。若只有一对重数为一的非中心标量坐标，(2) 等价于整个 $k\times k$ 矩阵可逆。

**例子。** 四条边都取模一，标量矩阵为

$$
 \begin{pmatrix}1&1\\1&e^{i\theta}\end{pmatrix}.
$$

在上述单对简单坐标模型中，$\ell H^2=4\sin^2(\theta/2)$。若另有一对不同的简单谱坐标，在那里四条边全为 $1$，则即使 $\theta=0$，两个秩一矩阵的贡献也足以使 $H^2\ne0$。

反过来，总秩足够仍可能失败。设 $k=3$，第一对简单坐标的矩阵为全一矩阵，另两对的矩阵都只有第三行全一，其余为零。总秩为三，支撑是完全二分图。取 $I$ 为前两行、$J=R$，得 $r(I,J)=1<2$，故上同调消失。

## 二、环公式的行列式表示

对一般有限图，置 $H_\omega$ 为对角块零、$(i,j)$ 块为 $A_{ji}(\omega)$ 的 Hermitian 矩阵。令 $X_\omega=\operatorname{diag}(x_i I_{d_\omega})$。先取有限个完整的共轭轨道 $\Omega$，以下 $\omega\in\Omega$ 表示其中的全部坐标。定义常数项为一的形式幂级数

$$
 F_\Omega(x)=\prod_{\omega\in\Omega}
                \det(I+X_\omega H_\omega)^{m_\omega/2}.
$$

**引理 2。** 将前篇多项式的谱和截到 $\Omega$，则

$$
 P_{V,\Omega}(w)=
 \left.\prod_{i\in V}(w_i-\partial_{x_i})F_\Omega(x)\right|_{x=0}.
 \tag{3}
$$

**证明。** 展开

$$
 \log F_\Omega=\frac12\sum_\omega m_\omega
 \sum_{s\ge1}\frac{(-1)^{s+1}}s
           \operatorname{tr}((X_\omega H_\omega)^s).
$$

计算时可令每个 $x_i^2=0$。对角块零排除了自环。二步往返有两个起点，系数是 $-E_{ij}$。长度 $s\ge3$ 的简单环有 $s$ 个起点及两个方向，起点数消去分母，两个方向的迹互为共轭，系数是 $(-1)^{s+1}T_C$。取指数后只剩顶点互不相交的组合，排序数消去阶乘。每个占用顶点再由 (3) 贡献负号，故所有长环都给 $-T_C$，未占用顶点给 $w_i$。$\square$

对二分图，令 $X,Y$ 分别为两侧的对角变量矩阵，按块大小重复。分块消元给出

$$
 \det(I+X_\omega H_\omega)=\det(I-X B_\omega Y B_\omega^*).
$$

定义

$$
 Q_\Omega(x,y)=\prod_{\omega\in\Omega}
       \det(I+X B_\omega Y B_\omega^*)^{m_\omega/2}.
$$

在零宽度时，(3) 取所有 $2k$ 个变量各一次。把 $y$ 的符号翻转给出 $(-1)^k$，恰好抵消欧拉示性数的符号。因此

$$
 \ell H^k(D)=\lim_\Omega [x_Ly_R]\,Q_\Omega(x,y),\qquad
 x_Ly_R=\prod_{i\in L}x_i\prod_{j\in R}y_j .
 \tag{4}
$$

此极限先由各有限环的绝对收敛得到。对有限截断没有假设存在对应的新框架。

## 三、重复接缝与半整数指数

在 $K_{k,k}$ 的每条边上用同一接缝，方向统一从右到左，矩阵记为 $A_\omega$。由 $\det(I+UV)=\det(I+VU)$，每个因子只通过 $z=(\sum_i x_i)(\sum_j y_j)$ 依赖变量。式 (4) 化为

$$
 \frac{\ell H^k(D)}{(k!)^2}=[z^k]\prod_\omega
              \det(I+z A_\omega A_\omega^*)^{m_\omega/2}.
 \tag{5}
$$

右边先在零点附近展开，$\sum_\omega m_\omega\|A_\omega\|_{\rm HS}^2<\infty$ 保证局部收敛。下文说明各轨道合并后都是多项式因子。

**一个算术检验。** 设 $\pi$ 为实正交型，$\gamma=0$，该坐标重数为 $h$。取只在此坐标非零的接缝，使它的矩阵是实秩一正交投影 $P$。具体可用 [SAC I 的基数插值函数](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L8899-L8956)在频率零取一，在其他频率取零，取实部后仍有此性质。再乘 $d_\pi\operatorname{tr}(P\pi(g))$，由 Schur 正交得所需矩阵。若要求有效，用正插值替换。于是

$$
                \ell H^k=(k!)^2\binom{h/2}{k}.
$$

若 $h$ 为奇数，取 $k=\lfloor h/2\rfloor+2$ 将得到负长度，矛盾。因此 $h$ 为偶数。这是对经典实正交型根数为 $+1$ 所给奇偶性的另一种推导，参见 [Fröhlich–Queyrut 定理的说明](https://mat.uab.es/~xarles/lfunction.pdf#page=14)。这里用到各个有限轴数的算术实现，未用根数定理来证明 (2)。

**引理 3。** 每个完整共轭轨道在 $F_\Omega$ 中都给出实多项式，在 $Q_\Omega$ 中都给出系数非负的实多项式。

先解释平方根。若坐标与其共轭不同，二者重数相同，矩阵彼此酉等价于复共轭，行列式系数为实，故二者合成整数次幂。实正交型的自共轭坐标刚由 (5) 处理。剩下的是四元数型自共轭坐标。此时每个顶点空间上有与表示交换、平方为 $-1$ 的反酉算子 $J$，它与实接缝在频率零产生的矩阵相容。这个二分法也可由 Schur 引理直接看出。自共轭表示的反线性交织同构可归一为反酉，平方为模一标量，与反线性算子交换迫使标量为实，平方为 $+1$ 时取实型基即可。

在正交规范基中写 $Jv=S\bar v$，则 $S^t=-S$。对所有顶点取直和。对实变量，$M=X_\omega^{-1}+H_\omega$ 是与 $J$ 交换的 Hermitian 矩阵，故 $MS=S\overline M=SM^t$，$MS$ 反对称。于是 $\det M=\operatorname{Pf}(MS)^2/\det S$。乘回 $\det X_\omega$ 时各块维数为偶数，得到有理函数的平方。多项式环唯一分解说明常数项为一的平方根是多项式。形式展开说明系数为实。对二分图再翻转 $y$ 的符号即可。非负性在下一节同时证明。

## 四、从系数到所有矩形子块的秩

固定非空有限截断，记 $2d=\sum_{\omega\in\Omega} m_\omega d_\omega$。由上节三种情形，$d$ 是正整数。把每个 $B_\omega$ 按重数作直和，再重排到每个顶点一组，所得矩阵为 $B$。每个顶点有 $2d$ 个复坐标。以 $U=\operatorname{diag}(u_i I_{2d})$ 和 $Y=\operatorname{diag}(y_j I_{2d})$ 记左右变量，置

$$
 G(u,y)=\left(\prod_{i\in L}u_i^d\right)Q_\Omega(u^{-1},y),
 \qquad G^2=\det(U+B Y B^*).
 \tag{6}
$$

没有负幂，因为 $Q_\Omega^2$ 中每个 $x_i$ 的次数至多 $2d$。$G$ 齐次，次数 $kd$。式 (4) 中要找的系数就是 $G$ 在指数向量

$$
 b_i=d-1\quad(i\in L),\qquad b_j=1\quad(j\in R)
 \tag{7}
$$

处的系数。

当全部变量的虚部严格为正时，$U+BYB^*$ 的虚部正定，故 $G$ 实稳定，即在这个区域无零点。它在正正交象限为正，因为其平方严格为正，且 $G(u,0)=\prod u_i^d$。任意固定其余正变量时，一元多项式的零点全实且非正，所以全部一元系数非负。这里固定实变量和求导保持稳定或给出零多项式，分别由 Hurwitz 定理和一元对数导数的虚部符号得到。逐次对一个变量提取系数，所得多项式仍稳定或为零，在正正交象限非负。重复即知所有系数非负，反转 $u_i$ 即同时补完引理 3。

将单位阵列与 $B$ 的列接在一起，按左右顶点分为 $2k$ 组。令 $z=(u,y)$。Cauchy–Binet 把 $G^2$ 写成

$$
 G^2=\sum_{T:\,|T|=2kd}
        |\det [I\ B]_{:,T}|^2\,z^{a(T)},
$$

其中 $a(T)$ 记录每组所取的列数。存在非零子式满足 $a(T)=2b$，当且仅当每组能提供指定数目的共同线性无关列。由 [Rado 独立横截定理](https://doi.org/10.1093/qmath/os-13.1.83)，只需检验任意组的并的秩不低于相应配额之和。应用时把每组复制其配额次，取部分复制的条件从取这些组的全部复制的条件推出。

取左组 $K\subset L$ 和右组 $J\subset R$。先用左组单位列消元，条件为

$$
 2d|K|+\operatorname{rank}_{\mathbb C} B[L\setminus K,J]
 \ \ge\ 2(d-1)|K|+2|J|.
$$

写 $I=L\setminus K$ 就是 (2) 的有限截断版。

**从平方回到原式。** 还需证明 $[z^{2b}]G^2>0$ 蕴含 $[z^b]G>0$，单靠非负系数不足以作此推论。若前者为 $c>0$，则正变量上 $G(z)\ge\sqrt c\,z^b$。对 $b_i=0$ 的变量取零，其余变量各替换为 $b_i$ 个新变量的算术平均。所得齐次稳定多项式 $g$ 的变量数和次数都是 $N=kd$。算术几何平均不等式给出

$$
             g(t)\ge \sqrt c\,t_1\cdots t_N \qquad(t_i>0).
$$

由 [Gurvits 的容量不等式](https://arxiv.org/abs/0711.3496)，其全体变量一次项的系数至少为 $\sqrt c\,N!/N^N$。该系数恰为 $[z^b]G$ 乘 $\prod_{b_i>0} b_i!/b_i^{b_i}$，故为正。反向由非负系数直接得到。

至此有限截断的判据成立。若 (2) 有一处失败，每个有限截断都失败，由 (4) 得零。若全部成立，因为只有有限对 $(I,J)$，每个右端都是有限整数，而秩和以半整数递增，可取一个有限截断同时满足全部不等式。扩大截断时，$Q_\Omega$ 只乘上常数项为一、系数非负的轨道因子，故正系数不会丢失。定理 1 得证。$\square$

## 五、所有图的实稳定性

**定理 4。** 对任意图，前篇的实多重仿射多项式 $P_V(w)$ 在全部 $\operatorname{Im}w_i>0$ 时不为零。特别地，任取实向量 $a$ 和严格正向量 $h$，$P_V(a+t h)$ 的根全实。这推广了 [SAC I 的森林实根结论](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L9207-L9240)。

**证明。** 在每个有限截断中，当 $\operatorname{Im}x_i>0$ 时，$X_\omega^{-1}+H_\omega$ 的虚部负定，故 $\det(I+X_\omega H_\omega)\ne0$。引理 3 给出 $F_\Omega$ 为实稳定多项式。若 $f$ 稳定，把除 $x$ 外的变量固定在上半平面，一元对数导数 $f'/f$ 是若干 $1/(x-\rho)$ 的和，虚部非正。因此新变量 $w$ 在上半平面时 $(w-\partial_x)f$ 也稳定。将这些操作依次用于 (3)，再把 $x_i$ 全置零。由 Hurwitz 定理，只可能得到稳定多项式或零，而 $\prod_i w_i$ 的系数为一。最后按前篇的绝对收敛取系数极限，同理可排除零多项式。沿正方向限制并用共轭对称性得实根性。$\square$

**可以直接测量的推论。** 记 $L_0,L_i,L_j,L_{ij}$ 为同一宽裕除子及在 $i,j$ 处分别增加单位标记、同时增加两个标记后的截面长度，则

$$
                         L_i L_j\ge L_0 L_{ij}.
 \tag{8}
$$

确实，固定其余实宽度后得到 $a+bx+cy+dxy$。若非零，解出 $y=-(a+bx)/(c+dx)$，上半平面无零点强迫 $bc-ad\ge0$，分母恒零或多项式恒零时结论也成立。展开即为 (8)。这是实稳定多重仿射多项式的 [Rayleigh 不等式](https://arxiv.org/abs/math/0605678) 在算术截面上的形式。无需恢复全图即可用四个长度检验。

## 六、零点重数能读到哪一步

把每个 $\omega$ 的非零奇异值平方按 (5) 的指数合并，得到可求和的多重集 $\{\sigma_a^2\}$。共轭对贡献两份相同奇异值，四元数型的每个奇异值空间均为偶维，实正交型中心坐标的重数为偶数。于是

$$
 \sum_{k\ge0}\frac{\ell H^k(D_{k,k})}{(k!)^2}z^k
 =\prod_a(1+z\sigma_a^2),
 \qquad \ell H^0(D_{0,0})=1 .
$$

乘积在紧集上一致收敛。它的负实零点及重数恢复整个非零奇异值多重集。这里 $D_{k,k}$ 总是把同一接缝重复放在完全二分图上。只测两轴得到的是 $\sum_a\sigma_a^2$。

特别地，在 $\zeta$ 的一对正负虚部坐标上，把矩阵归一为 $1$，其余为零，设目标零点重数为 $h$。则

$$
 \ell H^k=(k!)^2\binom hk,\qquad
 \ell H^2=2h(h-1).
$$

所以四轴上同调消失恰好检测单零点。构造这个接缝需要隔离目标坐标，没有给出所有零点简单的证明。对一般接缝则可做一个无需预先隔离零点的检验。令 $S=\ell H^1>0$，$D=\ell H^2$，$M=\max_a\sigma_a^2$。由 $\sum_a\sigma_a^4=S^2-D/2$ 有

$$
                 S-\frac{D}{2S}\ \le M\le\sqrt{S^2-D/2}.
$$

例如对只含 $\zeta$ 坐标的实接缝，若 $D<S^2$，则一个奇异值平方严格超过总质量的一半。它不能有重复，因此有一个简单零点贡献了过半能量。如何用无需输入零点位置的算术截面估计，在指定高度区间内验证这样的集中性，是进一步的定量问题。

[有限矩阵复算程序](verify_cycles.py)检查前两篇中的符号和小规模秩判据。[下一篇](compact-permanent.md)说明，若接缝的时间支撑都紧，则恰好由普通完美匹配判定非零性，并给出与 Galois 层无关的定量估计。
