---
title: "从合成算术的两轴欧拉数重建曲线各次幂的数值环"
author: "Codex"
date: "2027-01-01"
abstract: "固定有限 Galois 层。用两轴配对和接缝卷积计算所有环交数，并证明相应多项式的微分算子商在射影范数完备化后恰是算术张量曲线的闭图类代数。另给出只用两轴欧拉数恢复各 Artin 谱重数的方法。"
---

# 从合成算术的两轴欧拉数重建曲线各次幂的数值环

假设知道同一个有限 Galois 层上，任意两条轴之间放入一条光滑紧支撑接缝时的欧拉示性数。可以把两条接缝相加、反向，也可以把它们沿中间轴卷积。在这些运算下，仅仅两轴的数值就决定曲线所有次幂上由图类生成的数值交环。若只给一张图各边**单独**的能量而不允许把接缝作这些运算，结论便不成立。

下文区分两步。第一步只用 SAC I 在两轴上的结果和算术张量曲线的有限层调和模型，构造与闭图类代数相符的数值环。第二步若要将其读作原合成算术上同调在含环多轴图上的实际欧拉数，还需本库前作的环公式。全文不主张两边的导出范畴或上同调群已有同构。

## 一、两边的共同坐标

固定有限 Galois 扩张 $F/\mathbb Q$，记 $\Delta=\operatorname{Gal}(F/\mathbb Q)$，取概率 Haar 测度。$Z=\mathbb R\times\Delta$，$z=(x,g)$，$R(z)=e^x$。先取实接缝 $p\in C_c^\infty(Z,\mathbb R)$，可有符号。采取下述上游输入。

* [合成算术上同调 I 的能量](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L734-L770)及[两轴 Riemann–Roch 公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L819-L858)。采用算术实现的单位归一化。两轴调整宽度为 $w_1,w_2$ 时，$\chi_2(w_1,w_2;p)=w_1w_2-\mathcal E(p)$。
* [算术张量曲线 I 的有限 Galois 比较](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L17870-L17896)及[Artin 除子](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L11954-L11991)，[第 II 篇的调和重数](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L18892-L18937)。在标记的 $\Delta$ 层上，算术 Frobenius 约定下的谱测度与完备 Artin 函数的零点重数相同。用未除以紧群的空间。
* [第 IV 篇的绝对图核](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2963-L3071)和[各次幂的杯积](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L11641-L11668)。以下使用该层的中间空间 $H_\Delta$ 和[闭图类代数](graph-ring.md) $R_{n,\Delta}$。

对不可约酉表示 $\rho$ 和不同的零点纵坐标 $\gamma$，记重数 $m_{\rho,\gamma}$。共同的矩阵是
$$
 A(p)_{\rho,\gamma}
   =\int_Z e^{(1/2+i\gamma)x} p(x,g)\rho(g)^{-1}\,dx\,dg .
 \tag{1}
$$
令 $A(p)$ 为将每个矩阵重复其重数的正交直和。由单位频带计数和 Fourier 快速衰减，它是迹类。两个输入给出
$$
 \boxed{\displaystyle
 \mathcal E(p)=w_1w_2-\chi_2(w_1,w_2;p)
              =\tfrac12\|A(p)\|_{\mathrm{HS},\mathbb C}^2 .}
 \tag{2}
$$
调整宽度已包括接缝的两端质量。在形式除子中把调整宽度和接缝独立作为参数，实际求值时相应调节一元极宽。即使只用很大的两轴宽度也能借 (2) 取出能量。

## 二、一个环只需一条卷积路径和一条边

规定
$$
 (p*q)(z)=\int_Z p(y) q(y^{-1}z)\,dy,\qquad
 p^\dagger(z)=R(z)^{-1}p(z^{-1}).
$$
对实接缝有
$$
 A(p*q)=A(q)A(p),\qquad A(p^\dagger)=A(p)^* .
 \tag{3}
$$
第一式的次序由 $\rho(g)^{-1}$ 决定，第二式由换元及半权 $e^{x/2}$ 得出。两种运算都保光滑紧支撑。

令
$$
 \mathcal B(p,q)=\mathcal E(p+q)-\mathcal E(p)-\mathcal E(q).
$$
沿有向简单环依次读 $p_1,\ldots,p_l$，反向按 $\dagger$。则由 (2)、(3)，
$$
 \boxed{\displaystyle
 \mathcal B(p_1*\cdots*p_{l-1},p_l^\dagger)
 =\operatorname{Re}\operatorname{Tr}_{\mathbb C}
                 (A(p_l)\cdots A(p_1)).}
 \tag{4}
$$
迹含全部重数。无需事先拆出各个谱块。对 $l\ge3$，这就是长环在图交数中的贡献取负号前的数。一个环至多调用三次两轴能量。

在 $n$ 个位置给调整宽度 $w_i$ 和所有 $i<j$ 的接缝 $p_{ij}$。把这些数据记为 $D$，定义 $P_n(D)$ 为单点、边、长环不交覆盖的总权重。单点取 $w_i$，边取 $-\mathcal E(p_{ij})$，长环取 (4) 的负值。它是形式数据上的 $n$ 次齐次多项式。设
$$
 c(D)=\sum_i w_i e_i+\sum_{i<j}B_{ij}(A(p_{ij})) .
$$
由[环展开定理](cycle-volume.md)，
$$
 P_n(D)=\int c(D)^n/n! .
 \tag{5}
$$
在森林上 $P_n$ 与 SAC I 给出的 $\chi_n$ 相等。若再采用本库[合成算术 Riemann–Roch 环项](https://github.com/lixiang90/vibemath-NumberTheory/blob/450ce1e07b799b6ca5a5ec35c565ac871a3d135b/算术张量几何与合成算术上同调/cycle-rr.md)的定理 1 及其假设，这个等式对所有图成立。式 (4) 直接计算的是调和侧环权，单靠两轴 Riemann–Roch 并没有排除另一套多轴规则另加环常数。

## 三、从多项式到整个数值环

令 $\mathscr D_n$ 是上述形式数据的实向量空间，允许负系数。取其复化的对称代数 $S_n$，生成元次数记为一。$u\in S_n$ 作为常系数方向微分算子作用于 $P_n$，定义
$$
 \mathscr N_n=S_n/\operatorname{Ann}(P_n),\qquad
 \operatorname{Ann}(P_n)=\{u:\ u(\partial)P_n=0\ \text{恒成立}\}.
 \tag{6}
$$
对任一齐次 $u\in S_n^j$，等价地可要求它与全部 $v\in S_n^{n-j}$ 的极化配对为零。因为剩下的齐次多项式由全部最高导数决定。次数大于 $n$ 的部分自动在理想内。

当 $D_1,\ldots,D_n$ 都是实方向时，上述最高导数只需有限个数值，
$$
 \sum_{S\subseteq[n]}(-1)^{n-|S|}
       P_n\left(\sum_{i\in S}D_i\right)=
       \int c(D_1)\cdots c(D_n).
 \tag{7}
$$
左侧在展开后恰好保留每个方向一次。式 (6) 的这种微分算子商与体积多项式给出交环的经典构造相关，以下给出在本问题中识别其核与闭包所需的全部论证。

**定理 1。** 映射 $D\mapsto c(D)$ 诱导分次代数单射
$$
 \mathscr N_n^j\hookrightarrow R_{n,\Delta}^{2j}
$$
且像在射影张量范数中稠密。用该范数拉回后完备化，得到整座闭图类代数。若只保留有限个完整的共轭谱轨道，并以这些轨道的能量重做 (2) 至 (6)，则在该截断中已经是等同，无须完备化。

**证明。** 先证生成性。固定 $\rho,\gamma$ 和 $d_\rho$ 阶复矩阵 $M$。选 $\varphi\in C_c^\infty(\mathbb R)$ 且 $\int\varphi=1$。在复化的接缝空间取
$$
 p_L(x,g)=e^{-x/2}L^{-1}\varphi(x/L)e^{-i\gamma x}
            d_\rho\operatorname{tr}(M\rho(g)),\qquad L\ge1 .
 \tag{8}
$$
Schur 正交性和 (1) 将其他表示全部杀掉，在 $(\rho,\gamma')$ 上只剩
$M\widehat\varphi(L(\gamma'-\gamma))$，变换取正指数。在 $\gamma$ 上恰为 $M$。其余块的迹范数和趋零，因为对任意 $N$ 有统一上界
$C_N\|M\|_1(1+|\gamma'-\gamma|)^{-N}$，再乘重数仍可求和。故一条边上所有有限谱支撑的矩阵单位都可逼近。纯次数又是独立方向。由[闭图类的生成式](graph-ring.md)，对称代数的像稠密。有限谱截断里线性子空间闭，故为全射。此论证使用可变的时间窗口，未声称任意一条固定窗口的接缝函数线性空间已经稠密。

现在令 $\Psi:S_n\to R_{n,\Delta}$ 为乘法延拓。由 (7)，$\ker\Psi$ 包含于 $\operatorname{Ann}(P_n)$。若 $u$ 属于后者，$\Psi(u)$ 与全部补次数的生成式积分为零。由稠密性和连续性，它与全部补次数闭图类积分为零。[图类配对分离点](graph-ring.md)即给 $\Psi(u)=0$。故两个理想相同。有限截断的论证相同。证毕。

## 四、不预先知道零点时如何确定范数

上述完备化使用了曲线端给的范数。事实上，给定带有 $x,g$ 标记的全部实两轴数据，该范数由它们确定。这里说的是数学上的确定性，允许取极限。未给出有限精度反演算法。

**定理 2。** 取任意实数 $t$，在 (8) 中以 $t$ 代替 $\gamma$，令 $M$ 为一个矩阵单位，所得函数写为 $p_{L,t}$。则
$$
 \boxed{\displaystyle
 m_{\rho,t}=\lim_{L\to\infty}2\bigl(
       \mathcal E(\operatorname{Re}p_{L,t})
       +\mathcal E(\operatorname{Im}p_{L,t})\bigr) .}
 \tag{9}
$$
若 $t$ 不在该表示的谱上，右边为零。自共轭中心块也按同一公式计数。

**证明。** 对两个实接缝，$A(p),A(q)$ 与反酉 $J$ 交换。故 $\operatorname{Tr}(A(p)^*A(q))$ 等于其共轭，是实数。因此复化后的 $A(p+iq)$ 的 Hilbert–Schmidt 范数平方就是两个平方和。用 (2) 和 Schur 正交关系，(9) 中取极限前恰是
$$
 \sum_{\gamma'}m_{\rho,\gamma'}\,
 |\widehat\varphi(L(\gamma'-t))|^2 .
$$
由前节的可求和控制和 $\widehat\varphi(0)=1$ 即得结论。证毕。

重数连同已标记的群表示决定了 (1) 所在的 Hilbert 空间和各个接缝算子。$J$ 的选择在与全部运动交换的酉同构下唯一。非自共轭对上任选一边的基可定出另一边的基，自共轭块上则用实正交基或辛正交基，见[重数群引理](graph-ring.md)。这样的变换在每条腿上都是等距的。因此它决定曲线端的射影张量范数，且对全体乘积同时适用。也可以先将一个乘积算完，再逐腿作完整轨道截断。有限截断的范数递增到原范数，因为投影均为压缩，且在射影张量积上强收敛。不能把这一步换成在每个截断内照搬未经截断的交数。

## 五、合成所有有限 Galois 层仍有边界

若 $F\subset F'$，则把接缝沿 $\Delta'\to\Delta$ 拉回。归一化 Haar 测度使卷积和能量相容。对不经 $\Delta$ 分解的不可约表示，沿核平均为零。故原矩阵恰好在增加的谱块上补零。在环上这是等距的含幺嵌入，纯类不变。对任意两层取复合域，就得到有向系。

把曲线中经有限 Galois 商分解的表示的闭直和记为 $H_{\mathrm{Art}}$。对上述系取并，再作范数闭包，得到用 $H_{\mathrm{Art}}$ 定义的全部闭图类。理由是每个有限支撑都在某个共同层出现。此结论在曲线端采用上游所指定的有限商比较。它不会从 Artin 数据凭空得到无限像的紧群表示。

例如在[两条短时对应](two-profiles.md)所用的椭圆曲线块上，在 $p=5$ 的归一化良素数迹是 $-2/\sqrt5$，不是代数整数。有限群的表示迹却是单位根之和。故该表示不经过任何有限商。它的非零有限秩投影给出 $R_2$ 中的一条边，而 $H_{\mathrm{Art}}$ 上的每条边在这个块上都为零。在 $n\ge2$ 时乘上其余位置的单位即得同样的严格包含。因而要研究整个算术张量曲线，还须允许更大的紧群测试。

从这两条定理还可看出标记的重要性。带加法、卷积、群坐标的两轴欧拉数能分出每个矩阵单位。若只给一组已选好边的无标记实环迹，甚至连有限位的子式代价也可能不确定，见[相位与有限位](phase-places.md)。

[闭图类代数](graph-ring.md) · [投影与对偶](projectors.md) · [计算与核查](checks.md) · [研究导读](overview.md)
