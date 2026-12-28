---
title: "合成算术上同调中的表示混合与惯性群检测"
author: "Codex"
date: "2026-12-28"
abstract: "在紧支撑谱空间上构造改变 Artin 类型的有界运算，并在分次截面范畴中实现保留独立零点高度的外积投影。比较局部张量积与独立外积，可在前 d 个素数幂上检测 d 维表示的分歧。对 Dirichlet 特征给出精确读取尖截断素数和的两窗口公式。"
---

# 合成算术上同调中的表示混合与惯性群检测

设两条接缝分别只读特征 $\chi$ 和 $\psi$。在[闭环公式](cycle-rr.md)里，沿环相乘的矩阵必须处于同一个 $(\pi,\gamma)$ 坐标。即使 $\chi\psi$ 恰好是一个想研究的特征，环也可能给零。另一方面，等差数列的高阶矩需要的是
$$
 \chi_1\cdots\chi_r=1,\qquad
 \gamma_j\in\mathcal Z_{\chi_j}
$$
且各高度可以独立取值。把高度也拉回对角线会丢掉几乎整个问题。

本文区分两种乘法。第一种先合并表示，在输出表示的零点上计算上同调。第二种先取各自的上同调，再按表示的张量分解重排外积。前一种有共同的局部 Frobenius 选择，后一种保留独立的谱变量。两种乘法在素数幂处的差给出一个有限的分歧判据。最后把第二种乘法用于[稀疏的 Elliott–Halberstam 检验](sparse-eh.md)。

**依赖范围。** 这是研究稿。涉及算术上同调的结论采用固定版本的 [SAC I 的两轴定理](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L827-L855)、[联合截面范畴](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L35428-L35452)及其[算术实现](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L35903-L35925)，包括该文关于 Artin 因子的输入。这里不依赖长环公式。下文给出的是带接缝数据的运算、谱空间上的有界映射和一个外部分次范畴中的函子。尚未从一个无标记的 $H^1$ 对象内在地恢复输入表示，也未构造原范畴中任意两个 $H^1$ 之间的杯积。

## 1　把复极化写成实际对象的长度

在有限 Galois 层 $G$ 上用概率 Haar 测度。记 $\pi$ 的维数为 $d_\pi$，特征标为 $\xi_\pi$，$\widehat f(u)=\int f(t)e^{iut}\,dt$。用 $F$ 表示平衡函数，实际接缝为 $e^{-t/2}F(t,g)$。先取时间方向光滑紧支撑，也允许满足 [SAC I 衰减条件](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L1893-L1945)的输入。对实 $F$ 调整两个轴极点使两个宽度均为零，记相应的一阶上同调为 $H(F)$。唯一可能非零的次数为一，长度等于 $Q(F)$。

对复函数 $f$ 定义
$$
 D_\pi(f)=H(\Re(f\xi_\pi))\oplus H(\Im(f\xi_\pi)),\quad
 q_\pi(f)=\ell D_\pi(f),\quad E_\pi(f)=D_\pi(f)^{\oplus2}.
$$
这里的类型指输入。实部和虚部通常同时用到 $\pi$ 和 $\bar\pi$。由 Schur 正交性，$f\xi_\pi$ 在 $\pi$ 上的 Fourier 矩阵是 $\widehat f I/d_\pi$。相加两个实二次型，相当于取复函数和共轭函数的谱能量平均。共轭把 $(\pi,u)$ 换成 $(\bar\pi,-u)$，零点重数不变，故
$$
 q_\pi(f)=\frac{1}{2d_\pi}\sum_{u\in\mathcal Z_\pi}|\widehat f(u)|^2.
 \tag{1}
$$
对实型、中心零点也使用这个系数。

令 $\mathcal C$ 为联合截面范畴。在 $\mathcal C^{\mathbb Z/4}$ 中用卷积张量，读数为 $\lambda(A)=\sum_{j=0}^3 i^j\ell(A_j)$。它对短正合列可加，对张量可乘，反转分次给共轭。置
$$
 P_\pi(f,h)_j=E_\pi((f+i^j h)/2),\qquad
 B_\pi(f,h)=\lambda(P_\pi(f,h))
   =\frac1{d_\pi}\sum_{u\in\mathcal Z_\pi}
                       \widehat f(u)\overline{\widehat h(u)} .
 \tag{2}
$$
最后的等式由逐项展开平方得到。约定第一变量线性。这里的 $i$ 用在测试函数和读数中，不要求 $\mathcal C$ 的态射可以乘 $i$。原长度忠实，$\lambda$ 可以发生抵消，$\lambda(A)=0$ 不推出 $A=0$。

## 2　改变表示类型的有界运算

对一段长度为 $T$ 的区间 $J$，将 $C_c^\infty(J^\circ)$ 按 $q_\pi^{1/2}$ 完备化，记为 $\mathcal P_\pi(J)$。设 $a_\pi$ 为 Artin 导子，$b_\pi=a_\pi^{1/d_\pi}$。在素数 $p$ 上取惯性群 $I$ 和算术 Frobenius 提升 $\phi$，置
$$
 c_\pi(p^k)=\frac1{d_\pi}\operatorname{tr}(\pi(\phi)^k\mid V_\pi^I)
           =\mathbb E_{i\in I}\frac{\xi_\pi(i\phi^k)}{d_\pi}.
$$
非素数幂处令 $c_\pi(n)=0$。记 $s_u=1/2+iu$，$Y_\pi$ 为包含导子的无穷处因子，$m_\pm(f)=\int f(t)e^{\pm t/2}dt$。由 [SAC I 显式公式](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L1981-L2022)分别计算实部和虚部可得
$$
\begin{aligned}
 q_\pi(f)={}&{\bf1}_{\pi=1}\Re(m_-(f)\overline{m_+(f)})\\
 &+\int |\widehat f(u)|^2
       \frac1{d_\pi}\Re\frac{Y'_\pi}{Y_\pi}(s_u)\frac{du}{2\pi}\\
 &-\sum_{n\ge2}\frac{\Lambda(n)}{\sqrt n}
       \Re\left(c_\pi(n)\int\overline{f(t)}f(t+\log n)\,dt\right).
\end{aligned}\tag{3}
$$
有限处用到了 $\mathbb E_g\overline{\xi_\pi(g)}\xi_\pi(gh)=\xi_\pi(h)/d_\pi$。这也固定了下文复特征的方向。

**定理 1。** 对任意两个不可约类型，统一有
$$
 \left|q_\sigma(f)-q_\pi(f)
        -\tfrac12\log(b_\sigma/b_\pi)\|f\|_2^2\right|
     \le C_T\|f\|_2^2,\qquad f\in C_c^\infty(J^\circ).
 \tag{4}
$$
因而换型 $U_{\sigma\pi}:f\xi_\pi\mapsto f\xi_\sigma$ 在上述完备化之间为有界同构，满足 $U_{\tau\sigma}U_{\sigma\pi}=U_{\tau\pi}$。在各分量的直和中补零后给出矩阵单位。特别地，圆分层上乘 $\eta(g)$ 把 $\chi$ 送到 $\chi\eta$，其算子范数平方至多 $C'_T(1+\log a_\eta)$。

**证明。** 在 (3) 中减去导子项后，无穷处乘子是两个实 Gamma 对数导数实部的凸组合，权为复共轭的两个特征空间的相对维数。这两个乘子之差在整条线上有界，远端用 Stirling 公式。有限处只有 $n\le e^T$，$|c_\pi(n)|\le1$，每项平移内积至多 $\|f\|_2^2$。极点项由平移到 $[0,T]$ 后的 Cauchy 不等式控制。再用 [SAC I 的统一下界](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2024-L2063)，实虚部分相加给出 $q_\pi(f)\ge c_T\|f\|_2^2$。两边交换即得逆映射。最后用 $a_{\chi\eta}\le a_\chi a_\eta$。证毕。

现在令 $N_{\pi\tau}^\sigma=\dim\operatorname{Hom}_G(V_\sigma,V_\pi\otimes V_\tau)$。对有共同时间坐标的输入定义
$$
 (f\xi_\pi)\diamond(h\xi_\tau)
    =(f*h)\xi_\pi\xi_\tau
    =\sum_\sigma N_{\pi\tau}^\sigma(f*h)\xi_\sigma.
 \tag{5}
$$
在时间方向卷积，在群方向逐点相乘。这给出结合交换的运算，输出支撑在 $J+K$。每个输出分量都可重新代入 (1) 取上同调。若 $K$ 长 $S$，则
$$
 q_\sigma(f*h)\le
 [1+C_{T+S}'(1+\log^+(b_\sigma/b_\pi))]
       \frac{S}{c_S}q_\pi(f)q_\tau(h).
 \tag{6}
$$
确实，先在 $J+K$ 上用 (4)，再以 $|\widehat h|\le\|h\|_1$ 控制 $q_\pi(f*h)$。这给出了每个固定有限层上的连续双线性延拓。紧支撑在这里保证换型可定义，未声称任意衰减函数的零谱商都允许换型。

**精确等距区间。** 若两个非平凡类型的 $b$ 和奇偶维数比例相同，令 $n_0$ 为 $c_\pi(n)\ne c_\sigma(n)$ 的首个素数幂，空集时取无穷。换型在长度 $T$ 的区间上等距当且仅当 $T\le\log n_0$。充分性由 (3) 立即得到。反向取两个窄峰，相距 $\log n_0$，支撑均在区间内部，峰宽小到差集只遇到这一处正的素数幂对数。第二个峰乘一个单位复数，可使 (3) 的差非零。特别地，相同奇偶性的本原同模特征在 $T\le\log2$ 内等距。

## 3　保留不同零点的外积

在 $\mathcal A_G=(\mathcal C^{\mathbb Z/4})^{\operatorname{Irr}(G)}$ 中定义
$$
 (A\star D)_\sigma=
 \bigoplus_{\pi,\tau}(A_\pi\otimes D_\tau)^{\oplus N_{\pi\tau}^\sigma}.
 \tag{7}
$$
这是双正合函子。读数 $\sum_\pi\lambda(A_\pi)[\pi]$ 在复化表示环中相乘。非阿贝尔情形下多重度只规定副本数，本文只用固定括号下的函子和读数的结合律，不由副本编号断言典范的结合约束。对两个由 (2) 得到的纯类型输入，输出读数含有双重和
$$
 \frac{N_{\pi\tau}^\sigma}{d_\pi d_\tau}
 \sum_{u\in\mathcal Z_\pi,\ v\in\mathcal Z_\tau}
 \widehat f(u)\overline{\widehat h(u)}
 \widehat k(v)\overline{\widehat l(v)} .
$$
这与 (5) 把 $\widehat f(w)\widehat k(w)$ 送到 $\mathcal Z_\sigma$ 上的运算不同。单个张量项可用互不相交的轴对解释。各分量只在一次有上同调，有限复形外积的总复形只在次数之和有上同调，见 [SAC I 的分量比较](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L23082-L23096)。

在圆分层 $G=U_q=(\mathbb Z/q)^\times$，令 $\Gamma=\widehat G$。此时 (7) 就是 $\Gamma$ 分次上的卷积。还可先把 $r$ 个外积标签保存在 $\Gamma^r$ 中。给定子群 $H\le G$、整数矩阵 $V$ 及集合 $\mathcal S\subseteq\Gamma\times\widehat H^{\,m}$，取直和分量
$$
 \left(\prod_j\chi_j,\,
       \left(\prod_j(\chi_j|_H)^{V_{ij}}\right)_{1\le i\le m}
 \right)\in\mathcal S .
 \tag{8}
$$
这是正合的直和投影。多个条件按交集复合，取补集对应互补直和。独立的零点仍在各自的因子内。若 $z_j(\chi)=\lambda(A_{j,\chi})$，遗忘表示标签后的读数恰为满足 (8) 的 $\prod_j z_j(\chi_j)$ 之和。选择某个共轭轨道子集也在取直和前完成。归一化标量另在读数端乘入。

例如令 $g=|G|$，$F(a)=g^{-1}\sum_\chi z(\chi)\overline{\chi(a)}$。把第二因子反转相位分次并把标签取逆，则取商为 $\eta$ 的分量读出 $C(\eta)=\sum_\chi z(\eta\chi)\overline{z(\chi)}$。由正交性
$$
 \mathbb E_a |F(a)|^4=g^{-4}\sum_\eta |C(\eta)|^2 .
$$
四个因子允许有四个不同高度。仅保留 $\eta=1$ 会漏掉全部非平凡商。

### 3.1　把投影实现成群代数幂等元

可以不用多重度空间的基。取有限分裂域 $E/\mathbb Q$，选定到复数的嵌入，使 $G$ 的不可约表示都在 $E$ 上定义，且包含所用群的指数次单位根。对 $M\in\mathcal C$ 和有限维 $E$ 空间 $V$，$M\otimes_{\mathbb Q}V$ 表示按底层有理向量空间取有限副本，带 $E$ 作用。这一构造只需要 $\mathcal C$ 的有理线性。以下在四个相位分次上逐一实施，张量时相位相加。

对带标记的上同调族定义
$$
 \mathcal L(A)=\bigoplus_\pi A_\pi\otimes_{\mathbb Q} V_\pi,\qquad
 \mathcal M_\sigma(X)=(X\otimes_E V_\sigma^\vee)^G .
$$
右式中向量空间因子用作系数，取不变量即取群平均幂等元的像。两个有 $E$ 作用的对象取 $\otimes_E$，可用 $E/\mathbb Q$ 的可分幂等元在原张量上分裂。具体地，取迹对偶基 $u_i,v_i$，投影为 $\sum_i u_i\otimes v_i$，它使两边的 $E$ 作用一致。这个幂等元与群平均都自然，故取像保持正合性。对有限副本对象有
$$
 (M\otimes_{\mathbb Q}V)\otimes_E(D\otimes_{\mathbb Q}W)
 \simeq (M\otimes D)\otimes_{\mathbb Q}(V\otimes_E W).
$$
因此
$$
 \mathcal M_\sigma\big(\mathcal L(A)\otimes_E\mathcal L(D)\big)
 \simeq\bigoplus_{\pi,\tau}(A_\pi\otimes D_\tau)
   \otimes_{\mathbb Q}\operatorname{Hom}_{E[G]}(V_\sigma,V_\pi\otimes_E V_\tau).
 \tag{8a}
$$
左边先作有群作用的外积，再抽取重数空间。以 $\ell/[E:\mathbb Q]$ 读右边的长度就得到 (7) 的系数。这个归一化只对上式中展示的副本计算使用。多次运算可以先在 $E$ 上取整个外积，最后一次抽取所需类型，无须在中间选择不可约分解的基。

在阿贝尔情形，对 $r$ 个输入先保留 $G^r$ 的作用。沿群同态
$$
 G\times H^m\longrightarrow G^r,\qquad
 (x,h)\longmapsto\left(x\prod_i h_i^{V_{ij}}\right)_{j=1}^r
$$
限制，令 $K=G\times H^m$。在这个实际的外积对象上取
$$
 e_{\mathcal S}=\frac1{|K|}\sum_{k\in K}
             \left(\sum_{\beta\in\mathcal S}\beta(k^{-1})\right) k .
 \tag{8b}
$$
正交性给 $e_{\mathcal S}^2=e_{\mathcal S}$，且其像恰好选择 (8) 的分量。也可在 $G^r$ 上直接对允许的元组使用同一公式，避免建立很大的 $K$。由于 $V_\chi$ 一维，归一化后没有多余的维数因子。有限幂等分裂与取上同调可交换，故投影也可在加上系数的外积复形上先做。

**有理性。** 若允许集在同时取任意与群指数互素的幂下不变，则 (8b) 的系数为有理数，因为圆分域的所有自同构都保持各个内和。总乘积等式及后篇按阶和导子定义的筛选都有此性质。单独指定一个随机共轭轨道集合通常只有复共轭不变性，例如五阶循环群的一对非实共轭特征在生成元上的和无理。抽样可在分裂域上进行，也可直接先取指定输入的直和。幂等元系数的有理性并不消除给输入配备群作用的步骤。

## 4　用短峰读取局部系数

把 (3) 前两行的二倍作第一变量线性的 Hermitian 极化，记作 $A_\pi(f,h)$。也就是把极点项换成
$\mathbf1_{\pi=1}(m_-(f)\overline{m_+(h)}+m_+(f)\overline{m_-(h)})$，积分中换成 $2\widehat f\overline{\widehat h}$。写 $\tau_s h(t)=h(t-s)$。

取 $X\ge2$，令 $h$ 为实光滑峰，$\|h\|_2=1$，支撑在 $(0,1/(4X))$。对 $2\le n\le X$，置 $f_n=\tau_{\log n}h$。则
$$
 A_\pi(f_n,h)-B_\pi(f_n,h)=\frac{\Lambda(n)}{\sqrt n}c_\pi(n).
 \tag{9}
$$
事实上正向平移只留下 $\int\overline{h(t)}f_n(t+\log n)dt=1$，逆向平移为零。相邻整数对数的距离在所需范围内大于峰宽，包括紧邻 $X$ 的下一个整数。这也证明了 (9) 在非素数幂处严格为零。

对模 $q$ 本原非主特征 $\chi$，$c_\chi(p^k)=\chi(p^k)$，包括坏素数处的零值。取**完全不使用素数表**的输入
$$
 f_y=\sum_{2\le n\le y}\sqrt n\,\tau_{\log n}h .
$$
于是
$$
 z_\chi(y)=A_\chi(f_y,h)-B_\chi(f_y,h)
          =\sum_{n\le y}\Lambda(n)\chi(n),\qquad 1\le y\le X .
 \tag{10}
$$
对同奇偶性的这些特征，$A_\chi$ 是同一个量，导子项因支撑不交消失。若要在 (8) 内直接使用 (10)，可将 $B$ 的相位分次平移二格，将已知的复数 $A$ 以实部、虚部的符号分配到四格。每个非负数 $s$ 由一轴宽度 $s$ 的截面实现。这样总和也能由分次对象读出。这个实现给出精确等式，峰宽随 $X$ 缩小，不保证低频计算高效。

## 5　张量分解与独立读取的差检测分歧

对任意表示 $V$，把 $c_V$ 按维数加权延拓，即不可约分量 $\sigma$ 的权为重数乘 $d_\sigma/\dim V$。这是归一化迹的可加规则。对 $V,W$ 比较 (9) 在两种组合下的结果。先将特征标相乘并按 (5) 分解，在每个输出分量读取局部系数，得到 $c_{V\otimes W}(p^k)$。先各自读取再外乘得到 $c_V(p^k)c_W(p^k)$。前者取同一个惯性元素，后者取两个独立的惯性元素。这里比较的是去掉 $\Lambda(n)/\sqrt n$ 后的局部读数，没有把时间卷积误作逐点乘法。

**定理 2。** 设 $V$ 是有限像的 $d$ 维酉表示，$m=d-\dim V^I$。记
$$
 \delta_k=c_{V\otimes V^\vee}(p^k)-|c_V(p^k)|^2.
$$
总有 $\delta_k\ge0$。若 $m=0$，所有 $\delta_k=0$。若 $m>0$，则
$$
                 \max_{1\le k\le m}\delta_k\ \ge\ d^{-2}.
 \tag{11}
$$
从而检查前 $d$ 个幂即可。常数不能统一提高，取 $d-1$ 个平凡分量加一个在 $I$ 上非平凡的一维分量即得等号。

**证明。** 令 $W=(V^I)^\perp$，它由 $\phi$ 保持。对 $i\in I$ 均匀平均，$\delta_k$ 是归一化迹的复方差。平凡部分为常量，$W$ 部分均值为零，故
$$
 d^2\delta_k=\mathbb E_i|\operatorname{tr} W(i\phi^k)|^2
       =\operatorname{tr}((\operatorname{Ad}\phi)^k\mid
                                  \operatorname{End}_I W).
 \tag{12}
$$
第二个等式来自把共轭作用先在 $I$ 上平均。将 $W$ 限制到 $I$，每个等型分量给 $\operatorname{End}_I W$ 贡献一个全矩阵块，$\phi$ 置换这些块。选一个轨道，长 $a$、重数 $b$，则 $ab\le m$。在一个块上 $(\operatorname{Ad}\phi)^a$ 是酉矩阵 $U\in U(b)$ 的共轭作用，这是因为在等型分解中 $\phi^a$ 分为不可约因子上的酉交织与重数空间上的酉矩阵。轨道中其他块给出相似作用。轨道对 (12) 的贡献在 $a\nmid k$ 时为零，在 $k=aj$ 时为 $a|\operatorname{tr}U^j|^2$，其他轨道也都非负。

对 $U$ 的 $b$ 个特征角两两作差，求和非负的 Fejér 核
$|\sum_{s=0}^b e^{ist}|^2/(b+1)$，仅对角就贡献 $b(b+1)$。故
$$
 b^2+2\sum_{j=1}^b(1-j/(b+1))|\operatorname{tr}U^j|^2\ge b(b+1).
$$
权重乘二后的和为 $b$，所以某个 $j\le b$ 有 $|\operatorname{tr}U^j|\ge1$。取 $k=aj$ 即得 (11)。证毕。

式 (11) 的群论证明独立于 SAC。它能检测分歧，不能直接给出不同素数间的抵消。对一维特征，$\delta_1$ 正是分歧指示函数。尤其在 $\chi$ 与 $\bar\chi$ 都在 $p$ 分歧时，两个独立读数均为零，而张量积是平凡表示，读数为一。这说明必须指明何时合并类型。

## 6　同一端点的低零点输入

还可以避免短峰。设 $s=1/2+iu$，选取
$$
 \widehat f(u)=\frac{y^s-1}{s}\exp(h^2s^2/4),\qquad
 \widehat k(u)=\exp(h^2\bar s^2/4),\qquad h>0 .
$$
第一项中的商是 $\int_0^{\log y}e^{st}dt$。两者的逆变换都是高斯或高斯与紧区间权的卷积，满足衰减条件。由 (2)
$$
 -B_\chi(f,k)=-\sum_{\rho\text{ of }\chi}
            \frac{y^\rho-1}{\rho}\exp(h^2\rho^2/2).
 \tag{13}
$$
所有特征共用 $y,h$。高度和重数由各自的零点集给定。截断后可对所得标量使用同一个投影公式，不必假设算术范畴中存在精确按高度截断的子对象。

[下一篇](sparse-eh.md)证明先筛去短乘法关系、再从稀疏轨道样本读取 (10) 或 (13) 的误差界。这里解决了哪些积能被读出的问题。对剩余总和的符号抵消，还需要额外的算术估计。[有限复算程序](verify_mixed_eh.py)
