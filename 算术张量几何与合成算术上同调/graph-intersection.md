---
title: "加法图上的算术交数 I　从局部长度到带相位的图配对"
author: "Codex"
date: "2026-12-30"
abstract: "在带平移与反射的整数图上分开水平相等、有限处长度和多重同余接触。给出混合素数幂层的可解性、核大小与可逆解密度公式，处理素数二的跨层障碍。用同一个图配对表示素数对与剩余类误差，计算加法本原投影压到单位群后的完整谱。"
---

# 加法图上的算术交数 I　从局部长度到带相位的图配对

固定偶数 $N$。整数点 $(n,m)$ 与直线 $m=N-n$ 在模 $q$ 下相交，可能因为 $m+n=N$，也可能因为 $m+n=N+jq$ 且 $j\ne0$。要研究哥德巴赫问题，需要保留前者并算清后者。换成 $m=n+2$ 就遇到相同的分离问题。把一个端点钉在剩余类上，则要估计素数在等差数列中的误差。

本系列建立一个能在这三种读法之间运算的交数。第一篇说明何时相交、有多少个局部解、可以怎样合成。第二篇构造能分离尺度的带符号交数。第三篇证明短路径可以实现一次更大模数的运算。两篇应用见[指定的和与差](../Goldbach_TwinPrimes/graph-pairs.md)及[逐模最坏剩余类](../Elliott–Halberstam/graph-pins.md)。

这里采用初等的整数图、有限群和调和分析。术语“交数”在下文有具体的定义。它部分来自真正的有限处交长，另外保留了一个整数相等的坐标和一组同余层。本文没有构造一般算术簇的交理论，也没有假定某一未审定的零点猜想。

## 全组导读

这组研究稿给出可单独复核的证明和程序，未经同行评审或形式化验证。所引文献中有预印本。**强哥德巴赫猜想、孪生素数猜想和完整的 Elliott–Halberstam 猜想仍未解决。** 读者若先想看最接近这三个问题的结果，可以从下表后四行开始。

| 问题 | 文章及结论 |
|---|---|
| 如何合成同余条件 | 本篇计算混合深度及两种本原投影。[II 两尺度差](graph-spectrum.md)控制符号，[III 相位路径](graph-paths.md)作算子近似，[IV 单步相位](graph-phases.md)处理所有端点。 |
| 哪个方向能给出素数主项 | [V 单位方向](graph-rotations.md)及 [VI 素数列](graph-primes.md)构造共同部分。[单端与双端替换](../Goldbach_TwinPrimes/graph-pairs.md)分离剩余相关，[实特征符号](../Goldbach_TwinPrimes/graph-sign.md)处理可能的例外零点。 |
| 正性和一致性还缺什么 | [VII 四个无限集合](graph-models.md)区分指定直线与最坏剩余类。[IX 格与谱](graph-lattices.md)给出临界尺度的极限，[X 非负反例](graph-critical.md)说明为何不能直接扔掉负部。 |
| 能否恢复总质量 | [VIII 稀疏素数表](graph-sparse.md)用少量大素数层恢复平方。[XI 素数商](graph-prime-edges.md)只允许商为素数。[XII 立方体](graph-boxes.md)把高阶一致性传给典型的长同余列。 |
| 和或差偏移后能数到多少真素数 | [指定因子的偶模数](../Goldbach_TwinPrimes/graph-prime-shifts.md)上不删可逆类。[三因子情形](../Goldbach_TwinPrimes/graph-three-primes.md)算出三素数主项。[滑动窗口](../Goldbach_TwinPrimes/graph-typical.md)允许典型的任意两类。 |
| 能否事先点名辅助素数 | [固定小倍数](../Goldbach_TwinPrimes/graph-fixed-shifts.md)在较高模数上允许直接取二。[对数幂窗口](../Goldbach_TwinPrimes/graph-log-shifts.md)降低模数门槛，给出许多有利的辅助素数。[零点密度与短块](../Goldbach_TwinPrimes/graph-zero-density.md)进一步把所需的总窗口尺度降至 $X^{2/15+\epsilon}$。三篇的偏移都非零。 |
| 能否把同一批素数组成不交的小组 | [XIII 树形配对](graph-trees.md)与[XIV 逐点估计](graph-row-model.md)给出两端度数。[五元组](../Goldbach_TwinPrimes/graph-prime-trees.md)让四个目标共用端点。[逐项估计](../Goldbach_TwinPrimes/graph-common-labels.md)及[八元组](../Goldbach_TwinPrimes/graph-prime-octuples.md)改为共用辅助素数。[XV 混合阶数](graph-mixed-forms.md)与[两标号五元组](../Goldbach_TwinPrimes/graph-two-labels.md)同时保留共同端点和同号共用标号。 |
| EH 还要检验什么 | [剩余函数](../Elliott–Halberstam/graph-pins.md)、[列内配对](../Elliott–Halberstam/graph-dispersion.md)、[零点提升](../Elliott–Halberstam/graph-zero-lifts.md)给出三种检验。[偶模数素数商](../Elliott–Halberstam/graph-prime-test.md)及[少数邻居](../Elliott–Halberstam/graph-neighbours.md)给出同指数等价条件。[短位移](../Elliott–Halberstam/graph-short-tests.md)得到单侧充分条件，保留异常起点。[共同终点列](../Elliott–Halberstam/graph-anchors.md)用短素数表恢复每个起点，给出双向判据。 |

[复算附录及六份程序](graph-checks.md)列出有限恒等式、谱的数值对照和真素数计数，包含出现空类的例子。

## 1　一次相交记录什么

取有限有向多重图 $\Gamma=(V,E)$，允许环。每边 $e:u\to v$ 带一个整数 $h_e$ 和一个方向 $\sigma_e\in\{1,-1\}$。令
$$
 D_e(x)=x_v-\sigma_e x_u-h_e,\qquad x\in\mathbb Z^V .
$$
翻转边时改用逆仿射变换，$D_e$ 变成 $-\sigma_e D_e$。先看一条边。把整数点给出的截面拉回方程 $D_e=0$，得到两项复形
$$
             \mathbb Z\xrightarrow{\ D_e(x)\ }\mathbb Z .
$$
若 $D_e(x)\ne0$，余核在 $p$ 处的长度是
$$
 \ell_p(D)=v_p(D)=\sum_{k\ge1}\mathbf1_{p^k\mid D},
 \qquad \sum_p\ell_p(D)\log p=\log|D| .
 \tag{1}
$$
若 $D=0$，核与余核都秩一。把这个情形单列为水平坐标 $C_\infty(D)=\mathbf1_{D=0}$。下标 $\infty$ 在此仅表示整数上完全相等。对 $q\ge1$ 置
$$
 C_q(D)=\mathbf1_{q\mid D},\qquad C_q^\circ(D)=C_q(D)-C_\infty(D).
$$
式 (1) 用 $C_{p^k}^\circ$ 表示时，在水平部分给出有限处贡献零。$C_q$ 是同时达到各个 $p^{v_p(q)}$ 深度的指示量。$C_q(0)=1$。当 $q>|D|$ 时，$C_q(D)=C_\infty(D)$。

**为何保留每条边。** 若把 $m\ge2$ 个方程的上述复形直接张量起来，且 $D_1,\ldots,D_m$ 不全为零，整数可逆换基把方程变成 $(g,0,\ldots,0)$，其中 $g=\gcd(|D_1|,\ldots,|D_m|)$。所得 Koszul 复形第 $i$ 个同调为 $(\mathbb Z/g)^{\binom{m-1}i}$。交错局部长为零。仅记录这个数会把全部共同整除信息丢掉。

**定义 1。** 取有限支撑顶点权 $f_v:\mathbb Z\to\mathbb C$，边层 $q_e\in\mathbb N_{\ge1}\cup\{\infty\}$，相位 $t_e\in\mathbb R/\mathbb Z$，写 $e(z)=\exp(2\pi i z)$。定义图的带权交数为
$$
 \mathcal I_\Gamma(f;q,t)=
 \sum_{x\in\mathbb Z^V}
      \prod_{v\in V} f_v(x_v)
      \prod_{e\in E} C_{q_e}(D_e(x))\,e(t_e D_e(x)).
 \tag{2}
$$
边权取线性组合，式 (2) 按各边分别线性延拓。例如把 $C_q$ 换为 $C_q^\circ$ 就只允许非零位移。需要 Hermitian 配对时，明确把第二列权取共轭。反向边相位取 $-\sigma_e t_e$，使数值不变。固定顶点可由点质量实现。

## 2　局部上同调和对偶公式

本节 $q_e$ 均有限。取所有 $q_e$ 的公倍数 $M$，记 $A=(\mathbb Z/M)^V$，$B=\bigoplus_e\mathbb Z/q_e$。考虑两项复形
$$
 A\xrightarrow{\ \partial\ } B,\qquad
            (\partial x)_e=x_v-\sigma_e x_u\pmod {q_e}.
$$
写 $H^0=\ker\partial,\ H^1=\operatorname{coker}\partial$。$h$ 在 $H^1$ 的类是相交障碍。其为零时，解集是 $H^0$ 的一个平移，且
$$
 \frac{|H^0|}{|H^1|}=\frac{M^{|V|}}{\prod_e q_e}.
 \tag{3}
$$
这个上同调直接来自有限群同态。把模数换成素数幂分量，复形和障碍都按中国剩余定理分解。

在频率端，对边坐标 $z$ 置
$$
 (\partial^\vee z)_v=
      \sum_{e:\,\mathrm{end}(e)=v} z_e-
      \sum_{e:\,\mathrm{start}(e)=v}\sigma_e z_e,\qquad
 S_f(\theta)=\sum_{n\in\mathbb Z} f(n)e(n\theta).
$$
在每一条边用有限几何级数，得
$$
 \mathcal I_\Gamma(f;q,t)=\frac1{\prod_e q_e}
 \sum_{k_e\bmod q_e}
 e\left(-\sum_e h_e z_e\right)
 \prod_{v\in V} S_{f_v}((\partial^\vee z)_v),\qquad
 z_e=t_e+k_e/q_e .
 \tag{4}
$$
特别地，取 $t=0$ 以及各顶点模 $M$ 的完整代表系，只有 $\partial^\vee z=0$ 模一的流留下。它们构成 $H^1$ 的对偶群。对任何一条这样的流都须有 $\sum h_e z_e=0$ 模一，且这个条件也充分。式 (4) 保留每条边的相位和每个顶点各自的频率。

## 3　混合深度的计数，特别是反射和素数二

固定 $p$，写 $p^a\Vert M,\ k_e=v_p(q_e)$。第 $j$ 层图 $G_j$ 保留全部顶点和 $k_e\ge j$ 的边，$1\le j\le a$。令 $G_{a+1}$ 无边。环路的符号是所经边的 $\sigma_e$ 之积。一个连通分支若含负环路，称其为不平衡分支。遍历边时使用第 1 节的逆变换。

对 $G_j$ 的每个分支 $C$ 选根和一棵生成树，把顶点写成
$$
             x_v=s_v z+d_v\pmod {p^j},\qquad s_v\in\{1,-1\}.
 \tag{5}
$$
这里 $z$ 是根值。其余边给出两类条件，正环路要求某个常数模 $p^j$ 为零，负环路要求 $2z=b$ 模 $p^j$。先检验各正环路，所有负环路的 $b$ 必须相同，且 $p=2$ 时该值须为偶数。无负环路时 $z$ 任取。称这些为本层检验。

**定理 1。** 除本层检验外，只有 $p=2$ 还要做如下检验。对 $G_j$ 中每个分支 $C$，看 $G_{j+1}$ 中包含在 $C$ 内的不平衡分支。每个这样的子分支把自己的根值确定到模 $2^j$。用 (5) 换回 $C$ 的根值，所有这些要求必须相同。通过所有检验当且仅当有解。

记 $c_j$ 为 $G_j$ 的分支数，孤点也计入。奇素数时令 $u_j$ 为 $G_j$ 的不平衡分支数。$p=2$ 时令 $u_j$ 为 $G_j$ 中**含有至少一个下一层不平衡分支**的分支数。若有解，模 $p^a$ 的解数为
$$
               p^{\,\sum_{j=1}^a(c_j-u_j)} .
 \tag{6}
$$

**证明。** 必要性由各根值的限制直接得出。逐级从模 $1$ 开始提升。一个分支的根已有模 $p^{j-1}$ 的取值，新增一位，树上其余值随之确定，并与上一层相合。若分支平衡，有 $p$ 种提升，且其子分支一定平衡。奇素数的不平衡分支只允许一种提升，因同一负环路在上一层已经满足，指定值约化后正好是原值。

在 $p=2$ 的不平衡分支，$2z=b\bmod 2^j$ 只规定 $z\bmod 2^{j-1}$。当 $j=1$ 时只需 $b$ 偶。更高层时，这个规定已经在上一层的跨层检验中落实。若有下一层的不平衡子分支，本层的最高位必须提前选定，检验使它唯一。这一选择约化后与原值相合，因为子分支的负环路也在本层。若没有这种子分支，两种最高位均可保留。每层各分支独立作上述提升，后续分支数目和可选位数均不依赖此前自由位的值。相乘即 (6)。证毕。

例如要求
$$
     x=-x\pmod4,\qquad y=2-y\pmod4,\qquad x=y\pmod2 .
$$
第一层单看有解，第二层单看也有解。但两个子分支分别要求偶根和奇根，无法通过相连的第一层。若把第二个方程改成 $y=-y$，则有四组解。

**可逆解。** 素数权还要求顶点避开模 $p$ 的零类。在第一层的自由分支 $C$，令 $\nu_C$ 为 $-s_v d_v$ 模 $p$ 所占的不同值数。在第一层的受限分支，检查指定的根是否命中这些值，若命中则可逆解数为零。否则把 (6) 乘以
$$
                      \prod_{C\ \text{free}}(1-\nu_C/p)
 \tag{7}
$$
即为可逆解数。因为每个可行的自由根值拥有完全相同的提升数。分支受限的判别须按 (6) 的 $u_1$，尤其在 $p=2$ 不能只看第一层的负环路。

取单边 $m=h+\sigma n$，给定 $n\bmod p$ 后 $m$ 唯一。相交条件下两点可逆的比例与独立可逆比例之比为
$$
 \mathfrak S_p(h)=
     \frac{1-(2-\mathbf1_{p\mid h})/p}{(1-1/p)^2}.
 \tag{8}
$$
对非零偶数 $h$，这些数的积 $\mathfrak S(h)$ 正且收敛。对奇数 $h$，在 $2$ 处已为零。局部比值给出比较尺度，尚无任何结论说指定和或差上的真实交数达到此尺度。

## 4　并置、串联与正性

先把第二列按 $m=h+\sigma n$ 重编号。两个平行条件作用于同一个差 $x-y$，逐项相乘给出
$$
                C_q C_r=C_{[q,r]} .
 \tag{9}
$$
若 $[q,r]$ 大于点集直径，并置就得到精确相等。相反，把两条边串联，对中间点在模 $M$ 上取均值，$q,r\mid M$ 时得到
$$
 \frac1M\sum_{z\bmod M} C_q(x-z)C_r(z-y)
        =\frac1{[q,r]}C_{(q,r)}(x-y) .
 \tag{10}
$$
这里 $(q,r)$ 与 $[q,r]$ 分别为最大公因数和最小公倍数。(10) 来自两个剩余类有公共点的充要条件。一般仿射边先作坐标代换，再按路径合成仿射变换。若用整数区间替代完整周期，(10) 有边界项，不能照抄。后文专门处理有限长的串联。

在有限支撑序列上写内积 $\langle f,g\rangle=\sum_n f(n)\overline{g(n)}$，按第一列线性。定义折叠
$$
       (R_q f)(a)=\sum_{n\equiv a\bmod q}f(n).
$$
于是核 $C_q(x-y)$ 的配对等于 $\langle R_q f,R_q g\rangle$。减去常数方向后的核 $C_q-1/q$ 仍半正定。加上相位 $e(t(x-y))$ 等于把两列同时乘同一酉因子，也保留半正定性。正性给出混合项的绝对值上界。它不规定混合项的正负，例如 $f=\delta_0,g=\delta_1$ 在 $q>1$ 的去常数配对等于 $-1/q$。

以下在 $\mathbb Z/M$ 上用均匀概率测度。让 $P_q$ 为核 $qC_q$ 的算子。由 (10) 有 $P_qP_r=P_{(q,r)}$。这是一族可交换的正交投影。按除数反演，
$$
   E_d^+=\sum_{q\mid d}\mu(d/q)P_q,\qquad P_q=\sum_{d\mid q}E_d^+ .
$$
$E_d^+$ 投影到加法频率约分后分母恰为 $d$ 的空间。不同 $d$ 的投影彼此正交。这可以直接作用在 $e(an/M)$ 上核对。在 $M=d$ 时改用计数测度，其矩阵为 $c_d(x-y)/d$，其中
$$
 c_d(t)=\sum_{a\bmod d}^{*}e(at/d)
       =\sum_{b\mid(d,t)} b\mu(d/b).
 \tag{11}
$$
星号表示可逆类。

## 5　加法本原层怎样读出乘法本原层

取 $M=q$，令 $U$ 表示乘以 $\mathbf1_{(x,q)=1}$。将单位群上的函数在其余点延为零，取计数测度。两次限制后的算子为
$$
                 B_q=U E_q^+ U .
$$
设 $E_\chi$ 是到 Dirichlet 特征 $\chi\bmod q$ 所张成直线的正交投影，$f_\chi$ 是其本原导子，$m_\chi=q/f_\chi$。

**定理 2。** 在单位群上有
$$
          B_q=\sum_{\chi\bmod q}
          \frac{\mu^2(m_\chi)\mathbf1_{(m_\chi,f_\chi)=1}}{m_\chi}
                       E_\chi .
 \tag{12}
$$
所以特征值为一的空间恰是乘法本原空间。按算子范数，
$$
  \left\|B_q^k-\sum_{\chi\bmod q}^{*}E_\chi\right\|_{2\to2}\le 2^{-k},
                        \qquad k\ge1 .
 \tag{13}
$$
左边也可以保留零延拓。若 $q$ 奇，可将 $2$ 换为 $3$。

**证明。** 由中国剩余定理，单位群、可逆加法频率和相应投影按素数幂张量分解。在模 $p$ 上，限制到单位群后矩阵为 $I-J/p$，$J$ 是 $(p-1)$ 阶全一矩阵。常数方向的值为 $1/p$，其余为一。在模 $p^a,\ a\ge2$ 上，$E_{p^a}^+$ 是恒等减去沿模 $p^{a-1}$ 的纤维平均。每条纤维要么全是单位，要么全不是单位。平均项在来自低层的特征上为一，在导子恰为 $p^a$ 的特征上为零。各处相乘得 (12)，其余非零特征值最多为 $1/2$，从而得 (13)。证毕。

**一次有限多项式也能完全投影。** 设 $\mathcal P_1(q)=\{p:v_p(q)=1\}$。在单位群上令 $J_p$ 是只在第 $p$ 个中国剩余坐标上取均值的算子。则
$$
       \sum_{\chi\bmod q}^{*}E_\chi
       =B_q\prod_{p\in\mathcal P_1(q)}(I-J_p).
 \tag{14}
$$
这从局部证明立即得到。在已经全由高次素数幂组成的模数上，一次压缩就足够。若 $2\Vert q$，右边为零，与没有本原特征吻合。逐模最大范数和算子二范数的损失不同，不能仅凭 (13) 就宣称证明了 EH。

## 6　两个问题族共用的量

用 $\lambda(n)=(\log n)\mathbf1_{n\ \text{prime}}$，在非正整数处取零。整数区间 $I$ 上，把第一列取为 $\mathbf1_I(n)\lambda(n)$，第二列在原坐标取为 $\mathbf1_{h+\sigma I}(m)\lambda(m)$。单边的水平交数为
$$
                 M_h^\sigma=\sum_{n\in I}\lambda(n)\lambda(h+\sigma n).
$$
取 $\sigma=1,h=2$ 检验孪生素数，取 $\sigma=-1,h=N$ 检验哥德巴赫。把第二端改成一个点 $a$ 并取恒等方向，则有限层就是 $R_q(\lambda\mathbf1_I)(a)$。把点权改为
$\delta_a-\mathbf1_{(\cdot,q)=1}/\varphi(q)$，在模 $q$ 的代表系上放置它，得到对可逆类平均中心化后的剩余类误差。还可用 (14) 只取本原部分。

下一步要解决符号。以 $C_q^\circ$ 为边的路径排除了每一步的零位移，却允许若干步后回到原点。真正有用的公式应给出全部回路的代价，并在区间裁剪下保持逐点精度。[第二篇的两尺度减法](graph-spectrum.md)和[第三篇的相位串联](graph-paths.md)将分别完成这两步。

## 7　和已有工作的关系

本系列沿用[先前的表示混合](https://github.com/lixiang90/vibemath-NumberTheory/blob/4dcb39bbf2b47257af3089361edafaeb6e4b30b9/算术张量几何与合成算术上同调/mixed-types.md)中区分共同条件与独立外积的思路。这里 (9) 共享一个差，(10) 对中间坐标积分，(12) 在同一层内切换表示类型。这些公式有直接的有限群证明，未使用从一般合成算术上同调到整数图的比较定理。

另一个动机来自 [constantterm/gln 中带显式代价的符号条件](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/GaussianModel/AllRanks/Toric/Defs.lean#L37-L47)。下篇将给出本问题自己的代价估计。引用该处仅为说明问题的来源，本系列不依赖该仓库声称的任何数学结论。

[有限复算](graph-checks.md)包括混合深度、反射环路和 (12) 的检验。
