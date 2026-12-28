---
title: "紧支撑接缝的完美匹配判据与积和式估计"
author: "Codex"
date: "2026-12-28"
abstract: "一般接缝的相位可能使完美匹配完全抵消。若每条接缝都在长度至多 L 的时间区间内有支撑，则中间上同调非零当且仅当存在完美匹配。其长度与能量矩阵的积和式双向可比，常数与有限 Galois 层无关。短区间内的相对误差可压到 k²L 除以 log log(1/L) 的量级。"
---

# 紧支撑接缝的完美匹配判据与积和式估计

在零宽度的四边形上，四条等能量的边可以给出零上同调，也可以给出正长度。[环公式](cycle-rr.md)中的反例用到了只在一对零点处非零的接缝。若每条边的相对时间只在有限窗口内变化，还会发生完全抵消吗？

本文给出否定答案。关键是把同一个时间窗口平移若干次，消去任意预先指定的几组频率，并保留原能量的一定比例。这样可以给匹配中的每条边分配不同的谱坐标。本篇的谱估计只用 SAC I 的显式公式与紧支撑下界。涉及上同调的结论另以前两篇的推导为前提，均为未经同行评审和形式化的研究稿。

## 一、结论

取左右各 $k\ge1$ 个顶点，调整宽度全零，同侧接缝的谱为零。跨侧接缝 $p_{ij}$ 是固定有限 Galois 层上的光滑实厚度，允许有符号。令 $f_{ij}(t,g)=e^{t/2}p_{ij}(t,g)$。各边可选不同时间区间，长度均至多 $L$，每条边的区间须容纳该边全部群标签的支撑。取 SAC I 的单位归一化。记

$$
 E_{ij}=Q(f_{ij}),\qquad
 W_\sigma=\prod_{i=1}^k E_{i,\sigma(i)},\qquad
 \operatorname{per}E=\sum_{\sigma\in S_k}W_\sigma,\qquad
 h_k=\ell H^k .
$$

这里 $\operatorname{per}$ 是积和式（permanent），即行列式展开去掉置换符号。$Q$ 为 [SAC I 定义的谱能量](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L1893-L1920)。

**定理 1。** 存在只依赖于 $k,L$ 的 $c(k,L)>0$，使

$$
 c(k,L)\operatorname{per} E\le h_k\le k!\operatorname{per} E .
 \tag{1}
$$

因此 $H^k\ne0$ 当且仅当非恒零接缝组成的二分图具有完美匹配。这里用到了长度忠实性。常数与层、导子、支撑中心以及接缝的导数大小无关。

**定理 2。** 存在绝对常数 $C,L_0>0$，当 $0<L\le L_0$，记 $T=\log\log(1/L)\ge1$ 时，

$$
 |h_k-\operatorname{per}E|
 \le \left(\prod_{j=0}^{k-1}(1+CjL/T)-1\right)\operatorname{per}E .
 \tag{2}
$$

特别地，当 $k^2L\le T$ 时，误差为 $O(k^2L/T)\operatorname{per}E$。若 $k$ 随层变化，只要 $k^2L/T\to0$，并且存在完美匹配，比值就趋于一。这里没有假定零点简单，也没有假定不同 Artin 函数没有共同零点。

## 二、平移的交叉项

记 $\tau_s f(t,g)=f(t-s,g)$，$Q(f,h)$ 为实极化，满足 $2Q(f,h)=Q(f+h)-Q(f)-Q(h)$。平移在频率 $\gamma$ 处只乘 $e^{i\gamma s}$，故保持 $Q$。下文 $\|\cdot\|_2$ 使用 $dt$ 和群上的概率测度。

**引理 3。** 若两个实平衡函数 $f,h$ 的时间支撑相距至少 $\rho>0$，各自区间长度至多 $L$，合在一起的跨度至多 $T$，则

$$
 |Q(f,h)|\le C_T(1+L/\rho)\|f\|_2\|h\|_2 .
 \tag{3}
$$

若 $T<\log 2$，可把右边改为 $C(L+L/\rho)\|f\|_2\|h\|_2$，其中 $C$ 绝对。

**证明。** 同时平移到 $[0,T]$ 内，使用 [SAC I 的分离支撑公式](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L8476-L8537)，厚度为 $e^{-t/2}f$、$e^{-t/2}h$。由双线性该公式适用于有符号光滑函数。具体可在两支撑不交的邻域内各选光滑非负上界，写成两个非负函数之差，最后仍对原函数作估计。

两项质量乘积由 Cauchy–Schwarz 控制为 $O_T(L)\|f\|_2\|h\|_2$。无穷处核的同号分母 $|e^{-t}-e^{-y}|$ 至少为 $e^{-T}\rho$，异号分母至少为 $2e^{-T}$。在群变量上平移等距，再对两个时间变量取 $L^1$ 范数，给出 $O_T(L+L/\rho)$ 的因子。有限处没有等时项。仅有 $0<|r|\log q\le T$ 的素数幂平移，每次对时间和群变量同时用 Cauchy–Schwarz，惯性陪集和上方各地方取的都是概率平均，故常数与层无关。$T<\log2$ 时此项为空。$\square$

## 三、删去有限多个频率后还剩多少能量

把所有满足 $|\gamma|=a$ 的谱坐标合在一起，记能量为 $E_a(f)$，包括不同表示和所有重数。于是 $Q(f)=\sum_{a\ge0} E_a(f)$。

**引理 4。** 对每个整数 $r\ge0$ 和 $L>0$，存在 $\delta_r(L)>0$，使任意支撑于长度 $L$ 区间的实平衡函数和任意至多 $r$ 个绝对频率组成的集合 $A$ 满足

$$
              \sum_{a\notin A}E_a(f)\ \ge\ \delta_r(L) Q(f).
 \tag{4}
$$

可取 $\delta_0=1$。对 $r>0$ 令 $N=2r+1$、$s=L+1$，选实数 $b_0,\ldots,b_{N-1}$ 使

$$
 \sum_j b_j^2=1,\qquad
 M(a)=\sum_{j=0}^{N-1} b_j e^{iajs}=0\quad(a\in A).
$$

这是至多 $2r$ 个实齐次线性条件。令 $F=\sum_j b_j\tau_{js}f$，平移支撑两两分离，故 $\|F\|_2=\|f\|_2$。设 $T=L+(N-1)s$。由 [SAC I 与层无关的紧支撑下界](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2024-L2035)，$Q(F)\ge c_T\|f\|_2^2$，$c_T>0$。另一方面，引理 3 和 $\sum b_j^2=1$ 给出

$$
 Q(F)\ge Q(f)-B_{r,L}\|f\|_2^2 .
$$

消去范数即得 $Q(F)\ge c_T Q(f)/(c_T+B_{r,L})$。由于 $|M(a)|^2\le N$，且 $M(-a)=\overline{M(a)}$，又有 $Q(F)\le N\sum_{a\notin A}E_a(f)$，从而 (4) 成立。$\square$

**引理 5。** 当 $L$ 充分小时，置 $T=\log\log(1/L)$，对每个 $a\ge0$ 一致地有

$$
             \sum_{|b-a|\le1/(4T)} E_b(f)\le C\frac{L}{T} Q(f).
 \tag{5}
$$

先证 $Q(f)\gg\log(1/L)\|f\|_2^2$。将支撑放在单位区间，使用 [SAC I 由显式公式得到的对数权估计](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2043-L2059)

$$
 \int_G\int_{\mathbb R}\log(2+|u|)|\widehat f(u,g)|^2
                  \frac{du}{2\pi}\,dg
 \ll Q(f)+\|f\|_2^2 .
$$

这里 $\widehat f$ 只对时间作 Fourier 变换。对每个 $g$ 用 Cauchy–Schwarz，得 $|u|\le L^{-1/2}$ 内的无权积分至多为 $\sqrt L\|f\|_2^2/\pi$。由 Plancherel，外部至少有一半质量，得到所需下界。

现在取 $s=2L$、$N=\lfloor T/(2L)\rfloor$，支撑总跨度至多 $T$。对任意实单位向量 $(b_i)$，如上构造 $F$。相隔 $j$ 步的支撑距离至少为 $(2j-1)L$。为了允许 $T$ 增长，细算引理 3 中的常数。下列各项已除以 $\|f\|_2^2$，零函数可直接略去。

* 第 $j$ 个间隔的质量乘积至多为 $O(L e^{(2j+1)L/2})$，对 $j$ 求和为 $O(e^{T/2})$。
* 无穷处核换回平衡函数后，同号与异号分母分别正比于 $|\sinh((t-y)/2)|$ 与 $\cosh((t-y)/2)$，故每个间隔贡献 $O(1/j)$。
* 有限处平移 $r\log q$ 的权为 $(\log q)q^{-|r|/2}$，由 $e^{\min(t,y)-(t+y)/2}=e^{-|t-y|/2}$ 得到。只有 $\big||r|\log q-2jL\big|\le L$ 才会相交，每个固定素数幂至多命中两个正整数 $j$。用 $\sum_{2\le n\le e^T}(\log n)n^{-1/2}\ll T e^{T/2}$ 即可，不需要素数定理。

利用 $\sum_i |b_i b_{i+j}|\le1$，合并得到

$$
 Q(F)\le Q(f)+C\left(\log(2N)+T e^{T/2}\right)\|f\|_2^2
     \ll Q(f).
$$

最后一步用了 $\log(2N)+T e^{T/2}\ll\log(1/L)$。固定 $a$，向量 $(e^{iajs})_{0\le j<N}$ 的实部与虚部的平方范数之和为 $N$。选较长者归一化为 $(b_i)$，则 $|M(a)|\ge\sqrt{N/2}$。当 $|b-a|\le1/(4T)$ 时，由 $js\le T$ 和 $\sum_j |b_j|\le\sqrt N$ 有 $|M(b)-M(a)|\le\sqrt N/4$。所以整个频带中 $|M(b)|^2\gg N$，而 $Q(F)=\sum_b|M(b)|^2 E_b(f)$，这就给出 (5)。$\square$

## 四、给匹配边分配不同的谱坐标

按共轭轨道 $o$ 把每条边的能量写成 $E_e=\sum_o E_{e,o}$。一个轨道是 $(\pi,\gamma)$ 和 $(\bar\pi,-\gamma)$ 的并，两者重合时只算一次。由[前篇的系数公式及非负性](spectral-rank.md)，$h_k$ 是一族轨道多项式之积中全体左右变量各一次的系数。每个因子的常数项为一，$x_i y_j$ 的系数为 $E_{ij,o}$。

只选择每个轨道至多使用一次、且使用时只取一个 $x_i y_j$ 的项。这些项对应完美匹配及其边到轨道的单射。不同指派对应不同的展开选择，故

$$
 h_k\ge
 \sum_{\sigma\in S_k}\ 
 \sum_{o_1,\ldots,o_k\ \text{互异}}
       \prod_{i=1}^k E_{i,\sigma(i),o_i}.
 \tag{6}
$$

先对有限轨道展开，再由非负性取极限。给定前 $j$ 条边用过的轨道，甚至可把它们涉及的至多 $j$ 个绝对频率全部删去。由 (4)，下一条边仍有至少 $\delta_j(L)$ 倍自身能量可用。从最后一条边向前求和，得到 (1) 的下界，其中

$$
                 c(k,L)=\prod_{j=0}^{k-1}\delta_j(L).
$$

任意非零紧支撑接缝的能量严格为正，同样来自 SAC I 的紧支撑下界。没有完美匹配时，上同调消失也可由 (1) 的上界推出。

## 五、长环的总代价

以下上界不要求紧支撑。令

$$
 \eta=\sup_{e:\,E_e>0,\ o}\frac{E_{e,o}}{E_e},
$$

全零时取零。对每个长度 $2s\ge4$ 的简单环，

$$
                  |T_C|\le 2\eta^{s-1}\prod_{e\in C}\sqrt{E_e}.
 \tag{7}
$$

先在一个轨道内证明 $|T_{C,o}|\le2\prod_{e\in C}\sqrt{E_{e,o}}$。一对不同的共轭坐标，设重数为 $m$，能量为 $m\|A\|_{\rm HS}^2$，迹前系数为 $2m$，由 $m\le m^s$ 即得。实正交型中心坐标用前篇的偶重数，把 $m$ 换成 $m/2$。四元数型中心坐标有 $\|A\|_{\rm op}\le\|A\|_{\rm HS}/\sqrt2$，因为 $A^*A$ 的非零特征空间有与之相容的平方为负一的反酉结构。用两份 Hilbert–Schmidt 范数和其余 $2s-2$ 份算子范数控制迹，得到系数 $m\,2^{1-s}\le 2(m/2)^s$，恰好够用。最后对轨道求和，两条边用 Cauchy–Schwarz，另外 $2s-2$ 条边用占比上界，得到 (7)。

在零宽度二分图上，[环公式](cycle-rr.md)只有单边和偶环。纯匹配项对 $h_k$ 的贡献为 $\operatorname{per}E$。其余各项可按两份有序匹配 $(\sigma,\tau)$ 分组。两匹配重合的边给出单边，每个交替长环有两种交替着色，恰好吸收 (7) 中的因子二。若 $c(\rho)$ 为置换的循环数，含不动点，则

$$
 |h_k-\operatorname{per}E|
 \le\sum_{\sigma\ne\tau}
 \eta^{k-c(\sigma^{-1}\tau)}\sqrt{W_\sigma W_\tau}.
$$

以算术平均控制平方根，所得每行的权重和相同。把新元素单列为一圈或插入已有圈的任一位置，递推即得

$$
 \sum_{\rho\in S_k}\eta^{k-c(\rho)}
     =\prod_{j=0}^{k-1}(1+j\eta).
$$

所以

$$
 |h_k-\operatorname{per}E|\le
 \left(\prod_{j=0}^{k-1}(1+j\eta)-1\right)\operatorname{per}E.
 \tag{8}
$$

取 $\eta\le1$ 得 (1) 的上界。由引理 5，短支撑时 $\eta\le CL/T$，得到 (2)。用 $\prod(1+CjL/T)\le\exp(C k(k-1)L/(2T))$ 即得所述误差。$\square$

## 六、边界与下一步

固定 $L$ 时，下界使用了 SAC I 由紧性给出的常数 $c_T$，这里没有给出可直接代数值的下界。短支撑估计则说明，即便所有边都取同一个接缝，只要 $k^2 L$ 很小，仍有 $h_k$ 接近 $k! E^k$。与之相对，若把谱真正隔离到一个重数为一的非中心标量共轭对，重复接缝在 $k\ge2$ 时给出零。两种结论相容，因为能隔离这一对的非零接缝不可能有紧支撑。

还有一个定量问题。对 $k=2$ 的重复接缝，用前篇记号有 $2E^2-h_2=2\sum_a\sigma_a^4$，这里 $a$ 枚举合并后的奇异值。若只考察单个绝对频率，能否把 (5) 的 $O(L/\log\log(1/L))$ 进一步改进，或在有限范围的导子和高度下给出显式常数？当前估计对素数幂的贡献取了绝对值。不同特征的零点相关仍需额外的算术信息。

有限矩阵部分可用[复算程序](verify_cycles.py)检验。程序不涉及无限谱的极限。
