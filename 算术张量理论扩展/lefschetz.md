---
title: "算术张量曲线各次幂上图除子的混合 Hard Lefschetz 定理"
author: "Codex"
date: "2027-01-01"
abstract: "用每条边的 Hilbert–Schmidt 范数给出一个凸锥。在此锥内，任意混合乘法满足 Hard Lefschetz 同构和原始部分的 Hodge–Riemann 符号。证明先在能量范数中给出与谱维数无关的界，再回到曲线使用的射影张量范数。"
---

# 算术张量曲线各次幂上图除子的混合 Hard Lefschetz 定理

对于两个因子，最高交数是 $d_1d_2-|A|^2$。这里 $d_i$ 是纯次数，$|A|^2$ 是中间对应的能量。可以把这条二次不等式用到任意多因子上吗？答案是肯定的。把每个顶点的次数分给与它关联的边，只要每条边分到的两端次数之积不小于它的能量，且每个顶点还剩正数，就能得到所有次数上的混合 Lefschetz 同构。

本文先给出一个独立的分次代数定理。用于算术时，只采用[第 IV 篇给出的乘法](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2848-L2896)和[完备幂的 Künneth 同构](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11641-L11668)。下文的正锥由可核查的不等式定义。没有假定任何图类由代数簇上的丰沛线丛给出。

## 一、两个完备化和一个正锥

顶点 $i$ 上给复 Hilbert 空间 $H_i$，内积第一变量线性。$J_i$ 为反酉且 $J_i^2=-1$。允许 $H_i=0$。记
$$
 C_i=\mathbb C1\oplus H_i\oplus\mathbb C e_i,\quad
 uv=\omega_i(u,v)e_i,\qquad
 \omega_i(u,v)=\langle u,J_i^{-1}v\rangle .
$$
三项依次为次数 $0,1,2$，更高次为零，$\int_i e_i=1$，其余次数积分为零。把 $J_i$ 在偶次上扩为通常共轭。$n$ 个因子的分次张量积使用 Koszul 符号。记乘积反线性映射为 $J$，在第 $k$ 次上 $J^2=(-1)^k$。总积分 $\int$ 提取 $e_1\cdots e_n$ 的系数。

逐个多次数作张量积再取有限直和。用 Hilbert 张量积时得 $\mathcal H$，直和取平方和范数。用射影张量积时得 $\mathcal A$，直和取和范数。后者与第 IV 篇的范数等价。有限维正交截断在两者中都强收敛到恒等，故自然映射 $\mathcal A\to\mathcal H$ 连续单射。的确，若像为零，每个有限截断的像也为零，在有限维即得截断本身为零。

两个元素相乘在 $\mathcal H$ 上仍是连续双线性运算。对固定的两种多次数，把共同的一次因子排到一起，对这些位置作一次 Hilbert 空间配对。在其余位置保留张量积。展开共同位置的正交基后由 Cauchy–Schwarz 得到双线性范数至多一。多次数只有有限种。这个论证并不允许在**同一个任意张量**中作无界的对角收缩。

对与 $J$ 相容的复线性 $A:H_i\to H_j$ 写
$$
 |A|^2=\tfrac12\operatorname{Tr}_{\mathbb C}(A^*A),\qquad
 B_{ij}(A)=\sum_\alpha (J_i u_\alpha)_i(Au_\alpha)_j ,
 \tag{1}
$$
其中 $u_\alpha$ 是复正交规范基。与 $J$ 相容也称四元数线性。各非零奇异值的复重数为偶数，故 $\|A\|_{\rm op}\le |A|$。式 (1) 由对第一腿积分所得的算子 $A$ 唯一确定，$B_{ji}(A^*)=B_{ij}(A)$，$J B_{ij}(A)=B_{ij}(A)$。在 $\mathcal H$ 中要求 $A$ 为 Hilbert–Schmidt，核的范数为 $\sqrt2|A|$。在 $\mathcal A$ 中要求 $A$ 为迹类，核的射影范数为 $\|A\|_1$。后一等式也见[绝对核定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2996-L3071)。

下文称以下二次元为图除子，$d_i$ 为实数，
$$
 D=\sum_i d_i e_i+\sum_{i<j}B_{ij}(A_{ij}),\qquad
 M(D)_{ii}=d_i,\quad M(D)_{ij}=M(D)_{ji}=-|A_{ij}|.
 \tag{2}
$$
令 $\mathcal P$ 是 $M(D)$ 正定的除子集合。判别正定只须对分量非负的向量检验，因为取绝对值只会减小二次型。三角不等式随即给出 $\mathcal P$ 的凸性。

**引理 1（分配次数）。** $D\in\mathcal P$ 当且仅当它是正的单点余量 $\sum_i c_i e_i$（每个 $c_i>0$）与有限个正倍数的下列两点项之和，
$$
 E=a e_i+b e_j+B_{ij}(A),\qquad
 a,b>0,\quad a+b=1,\quad |A|^2\le ab .
 \tag{3}
$$
若 $M(D)\succeq\delta I$，可取 $c_i\ge\delta/2$。各项权数（包括单点）的总和为 $\sum_i d_i$。

**证明。** 反向用每个两点矩阵半正定及三角不等式。正向令 $N=M(D)-(\delta/2)I$，取 $\lambda>\|N\|_{\rm op}$。$I-N/\lambda$ 逐项非负且谱半径小于一，Neumann 级数给 $v=N^{-1}\mathbf1>0$。非零边 $ij$ 在两端分别分到
$|A_{ij}|v_j/v_i$ 和 $|A_{ij}|v_i/v_j$，它们的乘积为 $|A_{ij}|^2$。各点余量为 $\delta/2+1/v_i$。用分得的两数之和归一化即得 (3)。证毕。

## 二、主定理

令 $0\le k\le n,\ r=n-k$。在同一正锥任选 $D_0,D_1,\ldots,D_r$，允许相同。写 $T=D_1\cdots D_r$，空积为一。把乘以一个元素的算子也记作该元素。置
$$
 P^k=\ker(D_0 T|_{\mathcal H^k}),\qquad
 Q_T(u,v)=(-1)^{k(k-1)/2}\int u\,Jv\,T.
 \tag{4}
$$
$Q_T$ 是 Hermitian 型，由 $J^2=(-1)^k$ 和分次交换可验。

**定理 2。** 有如下结论。

**同构。** $T:\mathcal H^k\to\mathcal H^{2n-k}$ 是有界同构。存在直和分解 $\mathcal H^k=P^k\oplus D_0\mathcal H^{k-2}$，负次数按零计。两项关于 $Q_T$ 正交，$Q_T$ 在 $P^k$ 上正定。

**统一估计。** 若每个 $M(D_s)\succeq\delta I$ 且每个纯次数至多 $R$，则存在只依赖于 $n,\delta,R$ 的 $c>0$，使
$$
 \|Tu\|_{\mathcal H}\ge c\|u\|_{\mathcal H},\qquad
 Q_T(p,p)\ge c\|p\|_{\mathcal H}^2\quad(p\in P^k).
 \tag{5}
$$

**射影完备化。** 若所有边为迹类，上述同构和分解也在 $\mathcal A$ 上成立，原始部分的非零向量仍有严格正号。式 (5) 的范数仍指 Hilbert 范数。

**图类。** 当所有因子来自同一算术张量曲线且 $D_s$ 都在[闭图类代数](graph-ring.md)内时，射影范数中的同构、分解和正号限制到该代数。特别地，在 $k=2p$ 的原始部分，交型的符号是 $(-1)^p$。

这里所谓 Hodge–Riemann 符号专指 (4)。不在 $H_i$ 上另行假设纯 Hodge 分解。下文给出包括奇数次数在内的证明。经典混合 Lefschetz 理论的背景可参看 [Cattani](https://people.math.umass.edu/~cattani/cattani_imrn08.pdf)。

## 三、把一条边收成一个点

证明的关键是把每个 (3) 写成一个限制映射的积分。单点 $e_i$ 对应的映射是把第 $i$ 腿只保留常数，记为 $\pi_i$。两点项 $E$ 用下面的构造。

令 $S=A/\sqrt{ab}$，它是压缩算子。取 $H'=H_j\oplus H_i$，反酉用直和。写
$$
 Uv=(Sv,(1-S^*S)^{1/2}v),\qquad Vw=(w,0).
$$
$U,V$ 都是保持反酉结构的等距映射，$V^*U=S$。把 $i,j$ 两腿先按分次符号移至最前，在新的一腿上定义
$$
\begin{array}{ll}
 v_i\mapsto\sqrt b\,Uv,& e_i\mapsto b e',\\
 w_j\mapsto\sqrt a\,Vw,& e_j\mapsto a e'.
\end{array}
 \tag{6}
$$
取乘法延拓，其余腿不动，记为 $\rho_E$。各腿内部的乘法关系由等距性保证，跨腿关系由分次交换保证。

**引理 3。** $\rho_E$ 与 $J$ 相容，在 $\mathcal H$ 上范数至多一，且
$$
 \int E\,u=\int'\rho_E(u).
 \tag{7}
$$
此外若 $M(D)\succeq\delta I$ 且 $d_l\le R$，则
$$
 M(\rho_E D)\succeq\delta I,\qquad
 \max_l d'_l\le 2R.
 \tag{8}
$$
对 $\pi_i$ 也有同样结论。

**证明。** 一次部分的映射范数至多 $\sqrt{a+b}$。二次部分从三项 $e_i,e_j,H_i\otimes H_j$ 到一维，最后一项的泛函为
$$
 v_iw_j\longmapsto \sqrt{ab}\,\omega'(Uv,Vw)=\omega_j(Av,w).
$$
它的 Hilbert 张量对偶范数为 $\sqrt2|A|$。总平方范数为 $b^2+a^2+2|A|^2\le1$。三次及以上映到零。这里的有界性来自 $V^*U$ 的 Hilbert–Schmidt 条件，单凭两嵌入等距并不足够。式 (7) 检验两腿次数和为二的项即可。对 $v_iw_j$，式 (1) 中移过一个奇因子产生的负号恰被 $\omega_j(w,Av)=-\omega_j(Av,w)$ 抵消。

若 $D$ 在两腿间的算子是 $B$，新纯次数为
$$
 b d_i+a d_j-2(A,B),\qquad
 (A,B)=\tfrac12\operatorname{Re}\operatorname{Tr}_{\mathbb C}(A^*B).
$$
这由 (7) 或直接对核求和得到。它至少为 $b d_i+a d_j-2\sqrt{ab}|B|$，至多为 $2R$，后者使用 $|B|\le\sqrt{d_id_j}\le R$。从新顶点到 $l$ 的算子为 $\sqrt b\,A_{il}U^*+\sqrt a\,A_{jl}V^*$，反向时取伴随。因此其范数至多为原两范数的同一加权和。检验新矩阵的非负向量时，把新坐标 $s$ 换成 $\sqrt b\,s,\sqrt a\,s$，长度不变。旧二次型给新二次型的下界，即得 (8)。单点是取主子矩阵。证毕。

## 四、Hilbert 空间中的归纳

在任一次数 $k$，积分配对给 $\mathcal H^{2n-k}$ 与 $\mathcal H^k$ 的等距对偶。逐个多次数看，配对把 0 和 2 交换，一次位置用等距的辛对偶，另有一个分次符号。尤其
$$
 \|Tu\|=\sup_{\|v\|=1}|Q_T(u,v)|.
 \tag{9}
$$
乘以任意受定理控制的 $D$ 的算子范数至多 $n^2R$（$n\ge1$）。单点显然。边项在两个指定位置上从常数到核、从一次到三次、从二次到顶次的范数分别至多 $\sqrt2|A|,\|A\|_{\rm op},\sqrt2|A|$。由三角不等式即得。

对 $n$ 归纳，空积情形直接成立。假定 $n-1$ 个因子上的全部结论 (5) 成立。先对当前 $n$ **所有** $k$ 证明混合同构与第一条下界，再处理原始正号。$r=0$ 时同构是恒等。设 $r\ge1$，写 $T=T'D_r$，按引理 1 展开 $D_r=\sum_\lambda s_\lambda E_\lambda$，各 $s_\lambda>0$。用 $\rho$ 统一表示当前一项的限制。令
$$
 u'=\rho u,\quad L=\rho D_r,\quad W=\rho T',\qquad
 L W u'=\rho(Tu).
$$
在少一个因子的空间，$W$ 是第 $k$ 次的混合乘法。按归纳假设
$$
 u'=p+L v,\qquad
 v=(L^2 W)^{-1}\rho(Tu),\qquad LWp=0 .
$$
$k<2$ 时取 $v=0$，右侧 $\rho(Tu)$ 因次数过高为零。由 (8)、归纳的下界和乘法范数估计，$\|Lv\|\le C_1\|Tu\|$，常数与维数无关。正交性和归纳的正号给出
$$
 Q_W(u',u')\ \ge\ c_1\|p\|^2-C_2\|Lv\|^2
 \ \ge\ (c_1/2)\|u'\|^2-C_3\|Tu\|^2 .
 \tag{10}
$$
这里的 $Q_W$ 仍在次数 $k$，符号不变。由 (7) 加权相加。每个单点项权数至少 $\delta/2$，又因任一次数 $k$ 的多次数中至少有 $n-k$ 个零位置，
$$
 \sum_i\|\pi_i u\|^2\ge(n-k)\|u\|^2.
$$
所有权数之和至多 $nR$，所以
$$
 \|u\|\|Tu\|\ \ge\ Q_T(u,u)
 \ \ge\ c_2\|u\|^2-C_4\|Tu\|^2,\qquad c_2>0 .
 \tag{11}
$$
用 $\|u\|^2$ 除得定理要求的一致下界。由 (9)，$Q_T$ 对应的自伴算子有闭值域且核为零，故满射。这证明同构，整个论证不要求有限维。

## 五、原始正号和维数无关的界

现已知道当前 $n$ 上 $D_0^2T$ 在第 $k-2$ 次给出同构。故沿 $D_0\mathcal H^{k-2}$ 到 $P^k$ 的投影为
$$
 \mathsf P=1-D_0(D_0^2T)^{-1}D_0 T .
 \tag{12}
$$
当 $k<2$ 时投影为恒等。式 (12) 给出直和，积分公式给正交。由上节的界，投影范数受 $n,\delta,R$ 控制。对 $p\in P^k$，在 (9) 中用 $\mathsf P v$ 代替 $v$ 不改配对值，故限制到 $P^k$ 的 Hermitian 型仍满足
$$
 \sup_{v\in P^k,\ \|v\|=1}|Q_T(p,v)|\ge c_3\|p\|.
 \tag{13}
$$
零空间时正号结论平凡。只要证明限制型非负，由自伴算子的谱定理和 (13) 即得 (5) 的第二个界。

先取所有 $D_s=\sum_i e_i$。按一次位置集合 $S$ 分组，设 $s=|S|$，$m=n-s$，$k=s+2b$。该组的向量写成
$$
 \sum_{|I|=b} u_I e_I,\qquad
 u_I\in\widehat{\bigotimes}_{i\in S,2}H_i,\quad
 e_I=\prod_{i\in I}e_i,\quad I\subseteq S^c .
$$
式中的下标 2 表示 Hilbert 张量积。其余 $m$ 个位置是平方为零的偶元。原始条件是
$$
 f(B):=\sum_{I\cap B=\varnothing} u_I=0
 \qquad (|B|=b-1).
$$
这是把 $D_0T$ 展开后读补集 $B$ 的系数。若 $b>0$，对包含固定较小集合的 $B$ 求和，所得每个幸存项的重复数相同且为正，故 $|B|<b$ 时全为零。对 $|I|=b$ 用
$\sum_{B\subseteq I}(-1)^{|B|}f(B)=u_I$
得 $f(I)=(-1)^b u_I$。$b=0$ 也成立。一次位置的乘积给出 $(-1)^{s(s-1)/2}$。因 $k=s+2b$，这两个符号与 (4) 完全抵消，所得原始型为
$$
 (m-2b)!\sum_I\|u_I\|^2 .
$$
不同 $S$ 正交，得起点的正号。

最后将各 $D_s$ 沿线段从此起点移到给定值。凸性给出全程统一的 $\min(1,\delta)$ 和 $\max(1,R)$。乘法、投影 (12) 及各 Hermitian 型依算子范数连续。正号是闭条件，因为给定极限位置的原始向量，可以用邻点投影逼近，在极限得到非负，再用 (13)。正号也是开条件。如果某处正号成立，(13) 给一致正下界。邻近位置的每个原始单位向量投到该处只变动至多两投影的范数差，型值仍为正。沿线段得到结论，完成归纳。

## 六、回到射影张量积

Hilbert 同构本身不说明逆映射保持较小的 $\mathcal A$。以下利用迹类的尾项。

假设所有边皆为迹类。对因子数归纳，目标是证明 $T$ 在 $\mathcal A^k$ 上有界下方且满射。若 $k=0$，只需标量结论。若 $k=n$，乘法为恒等。其余情形下，在第 $i$ 个 $H_i$ 选有限维 $J_i$ 稳定子空间，令 $Q_i$ 为其正交补投影，并令它在 $1,e_i$ 上为零。在多重张量上沿第 $i$ 腿作用。把该腿按分次规则移至最前，在第 $i$ 腿为一次的空间上写
$$
 T_{\widehat i}=\prod_{s=1}^r \pi_i(D_s).
$$
这是剩余 $n-1$ 腿第 $k-1$ 次的混合乘法。由归纳假设和射影张量积的函子性，$1\otimes T_{\widehat i}$ 在这部分有有界逆，其范数与本次截断无关。

**尾项估计。** 给定 $\epsilon>0$，各截断可取得足够大，使
$$
 \|Q_i T u-(1\otimes T_{\widehat i})Q_i u\|_\pi
       \le\epsilon\|u\|_\pi .
 \tag{14}
$$
确实，把 $T$ 写成图项的有限和。不用第 $i$ 腿的乘子项已在两侧抵消。其余项若在该腿产生二次或更高次，则被 $Q_i$ 杀掉。唯一可能是 $u$ 在该腿为常数且仅有一个接到 $i$ 的混合核。将 $Q_i$ 直接作用在那个核上，其射影范数可任意小，因为每个核在射影范数中都可由有限秩核逼近。其余乘法有界。这也解释了 (14) 为何使用迹类。

于是 $\|Q_i u\|_\pi\le C_i(\|Tu\|_\pi+\epsilon\|u\|_\pi)$。令 $P=\prod_i(1-Q_i)$，选取 $\epsilon\sum C_i<1/2$。$P$ 的像有限维。固定截断之后，
$$
\begin{aligned}
 \|u\|_\pi
 &\le\|Pu\|_\pi+\sum_i\|Q_i u\|_\pi,\\
 \|Pu\|_\pi
 &\le C(P)\|u\|_{\mathcal H}
 \le C'(P)\|Tu\|_{\mathcal H}
 \le C'(P)\|Tu\|_\pi .
\end{aligned}
$$
第一行用望远镜展开和 $1-Q_i$ 的收缩性，第二行用有限维范数等价及 (5)。吸收尾项得到所需下界。此处射影范数的常数用到了具体的有限截断。[逆算子的最优增长率](trace-bounds.md)将这种依赖换成了边的迹范数上界，并说明它何时不能省去。

仍沿上一节线段移动。在纯对角起点，按 $S$ 分组，乘法是有限个可逆数值矩阵张量恒等。可逆性也可由上一节 Hilbert 结论看出。射影范数中可逆性开。在任一极限点上已经有该点的正下界，邻近算子的下界至少为它的一半，故若有可逆邻点趋来，逆范数一致有界，由 Neumann 级数知极限点可逆。这样可逆性也闭。式 (12) 因而在 $\mathcal A$ 上成立。单射 $\mathcal A\hookrightarrow\mathcal H$ 给出正号。

图类情形，按[不变量定理](graph-ring.md)取紧群不变量。算子及其唯一逆都等变，故限制为同构。若只使用当前因子的共同不变子空间，必须同时检查逆映射也保留它。用这里的群刻画就可完成这一步。

## 七、可直接使用的不等式

取 $n\ge2$，$\Theta=D_3\cdots D_n$，所有 $D_i\in\mathcal P$。在实图除子空间有
$$
 \left(\int D_1D_2\Theta\right)^2
 \ \ge\
 \left(\int D_1^2\Theta\right)
 \left(\int D_2^2\Theta\right).
 \tag{15}
$$
等号当且仅当 $D_1,D_2$ 成比例。由 $k=0$ 的结论所有混合顶交数为正。取
$x=D_2-(\int D_1D_2\Theta/\int D_1^2\Theta)D_1$。
这是以 $D_1$ 为额外因子的二次原始向量。$k=2$ 时 (4) 的负号即给 (15) 和严格性。于是固定两个除子的混合顶交数列对数凹。

还有一个几何后果。令 $V(D)=\int D^n/n!$。在正锥内写 $v=aD+x$，其中 $\int xD^{n-1}=0$。直接微分得
$$
 D^2_{\!v}(-\log V)=n a^2-n(n-1)
     \frac{\int x^2D^{n-2}}{\int D^n}>0\qquad(v\ne0).
$$
这给[曲率分类](curvature.md)里的度量提供了一个统一的正定区域。正锥只使用各边的能量。[相位与边界](cycle-volume.md)说明何时这一检验已经最优，何时具体矩阵允许走出这个区域。

[研究导读](overview.md) · [计算与核查](checks.md)
