---
title: "两条短时对应生成算术张量曲线的图对应代数"
author: "Codex"
date: "2027-01-01"
abstract: "在第 IV 篇的调和模型中，构造两条任意短时、逐点非负的实平均。第一条的循环交数确定谱重数，两条合用在迹范数中生成所有允许的矩阵块。二维四元数型中心块使一条对应必然失败。导子 37 的椭圆曲线给出这个障碍。"
---

# 两条短时对应生成算术张量曲线的图对应代数

一个算子可以有互不相同的特征值，却只能通过多项式产生对角矩阵。这个区别在算术张量曲线上有具体后果。上游[第 IV 篇的短时定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L335-L365)从**一条**对应的循环交数恢复所有谱重数。这里改问，若还要在每个表示空间上得到全部矩阵，最少须给几条对应？

答案取决于准许的运算。本文只用复线性组合、复合、交换两端和迹范数极限。对含有通常椭圆曲线标记的整座塔，答案为**两条**。构造上甚至无须交换两端。若把每个紧群元素在任一端的作用也免费给出，答案会变，见第六节。

## 一、结果和输入

固定 [OpenAI 第 389 组](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/guide/README.md)中未除去紧群的 $Y$。用[第 IV 篇的符号约定](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2849-L2995)。以下也可直接把数据当作假设，从而得到一条算子代数定理。

**谱。** $K$ 是紧可度量群，取概率 Haar 测度。运动群是 $\mathbb R\times K$。中间调和空间为正交直和
$$
 H=\widehat{\bigoplus}_{b=(\rho,t)} V_\rho\otimes M_b,\qquad
 D_{x,k}|_b=e^{(1/2+it)x}\rho(k)^{-1}\otimes 1 .
 \tag{1}
$$
只列 $m_b=\dim M_b>0$ 的块，$d_\rho=\dim V_\rho$。反酉 $J$ 与运动交换且 $J^2=-1$，它交换 $b$ 与 $\bar b=(\bar\rho,-t)$。每个固定 $\rho$ 在单位频带中的总重数是 $O_\rho(\log(2+|t|))$，见[原文](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L490-L524)。

**核。** 对连续紧支撑密度 $P$，令
$$
 A(P)_b=\int P(x,k)e^{(1/2+it)x}\rho(k)^{-1}\,dx\,dk .
 \tag{2}
$$
当 $A(P)$ 为迹类，采用第 IV 篇给出的图支撑类及其遗忘支撑的像。其符号为 $(\mu,\nu,A)$，前两项是 $P$ 与 $e^xP$ 的积分。纯项对应两个点类，允许事先取出。中间项复合是矩阵乘法，沿路后经过者在左。交换两端给出 $A^\omega=JA^*J^{-1}$。循环交数为
$$
 I_r(P)=\mu^r+\nu^r-\operatorname{Tr} A(P)^r .
 \tag{3}
$$
参看[绝对核与复合](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2996-L3176)、[支撑条件](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L267-L293)及[循环交数](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L12571-L12670)。

**相位。** 用[严格递增相位引理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L12854-L12943)。给定 $a>0$，有非负光滑概率密度 $h$，支撑为 $(-a,a)$ 内闭区间 $I$，在内部为正。其 Fourier 变换 $L(t)=\int h(x)e^{itx}dx$ 处处非零，连续辐角 $\theta(t)$ 从 $-\pi/8$ 严格增到 $\pi/8$，$\theta(0)=0$。

定义非含幺的中间对应代数
$$
 \mathcal B=\left\{\bigoplus_b B_b\otimes 1_{M_b}:
 B_b\in\operatorname{End}(V_\rho),\
 \sum_b m_b\|B_b\|_1<\infty\right\}.
 \tag{4}
$$
$\|\cdot\|_1$ 是复迹范数。所有式 (2) 的迹类平均都属于 $\mathcal B$。

**定理 1。** 可取两个实密度 $P,Q$，支撑同为 $I\times K$，紧群平均同为 $e^{-x/2}h(x)$，在内部处处为正，满足以下结论。

1. $A(P)$ 正规，$A(P), A(Q)$ 都是迹类。给定密度与标记，式 (3) 在 $r\ge2$ 的精确值确定每个 $m_b$。
2. 两者生成的无常数项复多项式代数在迹范数中的闭包等于 $\mathcal B$。这里多项式允许不交换的变量。因而 (4) 也是所有图平均的中间算子生成的闭代数。
3. 若存在 $t=0$ 的二维四元数型 $\rho$ 且 $m_{\rho}(0)>0$，一条对应连同它的转置仍不够。这个下界允许密度为复值。

只对原始两条对应限制支撑。复合会增大时间范围，取极限后可能不再有紧支撑密度。全文的算术解读以上述上游输入为条件。

## 二、在一个谱块内分行

选酉基。对非自共轭的 $\rho,\bar\rho$ 使用互为复共轭的矩阵。自共轭时，若为实型则取实基，若为四元数型则取基使得不变反酉为各对坐标上的
$$
 (u,v)\longmapsto(\bar v,-\bar u).
$$
这是由不可约性和 Schur 引理得到的实型与四元数型二分。后一种 $d_\rho$ 为偶数，每一对坐标视为一组。其余类型每个坐标单独成组，非自共轭的两边共用编号。

给每组一个正数 $c_{\rho j}$。分配规则如下，表中两角按坐标顺序使用。

| 紧群类型 | 同组的坐标数 | 对角元的辐角 $\phi$ |
|---|---:|---|
| 平凡及其余实型 | 1 | $0$ |
| 非自共轭的一对 | 各 1 | 选定的一边 $\pi/2$，另一边 $-\pi/2$ |
| 四元数型 | 2 | $\pi/4,\ -\pi/4$ |

取对角矩阵 $C_\rho$，上述坐标上的元素为 $c_{\rho j}e^{i\phi}$。另取矩阵 $F_\rho$，实型及复型用全一矩阵的正倍数，四元数型把每个 $2\times2$ 块都取成同一个矩阵的正倍数
$$
 \begin{pmatrix}1&1\\-1&1\end{pmatrix}.
$$
所以 $F_\rho$ 每个矩阵元都非零。两类矩阵都满足实密度所需的共轭相容性。平凡型取 $C_{\mathbf1}=F_{\mathbf1}=1$。

**尺度的选取。** 非平凡型按共轭轨道枚举。每个 $c_{\rho j}$ 取不同的 $2^{-N}$，仅表中同组共享。$F_\rho$ 的倍数在共轭轨道内相同。对 $G=C,F$ 同时要求
$$
 \sum_{\rho\ne\mathbf1} d_\rho\|G_\rho\|_1\le\tfrac14,\qquad
 \sum_\rho S_\rho\|G_\rho\|_1<\infty,\quad
 S_\rho=\sum_t m_\rho(t)|L(t)|.
 \tag{5}
$$
每个 $S_\rho$ 都有限，因为 $h$ 光滑紧支撑且有单位频带上界。在第 $j$ 个非平凡轨道使两项贡献分别至多 $2^{-j-2}$ 即可。可用[第 IV 篇由截面度数校准的上界](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L12741-L12852)替代 $S_\rho$。恢复时只需知道已分配的系数，不用知道如何选出的上界。

置
$$
 f_G(k)=\sum_\rho d_\rho\operatorname{tr}(G_\rho\rho(k)),\qquad
 (P,Q)(x,k)=e^{-x/2}h(x)(f_C(k),f_F(k)).
 \tag{6}
$$
非自共轭项成对共轭。自共轭项在不变反酉下不变，迹实。由 (5) 一致收敛，$3/4\le f_G\le5/4$。平凡项给积分一。Schur 正交关系逐项给出
$$
 X_b:=A(P)_b=L(t)C_\rho,\qquad
 Y_b:=A(Q)_b=L(t)F_\rho .
 \tag{7}
$$
式 (5) 的第二项保证迹范数收敛。每个紧群截断都可经过一个紧 Lie 商，极限有 (6) 所述支撑。

## 三、先读谱，再造矩阵单位

每个 $X$ 的非零特征值为 $\lambda=c_{\rho j}e^{i\phi}L(t)$。五个开角区间 $\phi+(-\pi/8,\pi/8)$ 两两不交。故先读出 $\phi$，再用 $\theta^{-1}$ 读出 $t$，由 $|\lambda|/|L(t)|$ 读出组，最后由 $\phi$ 在组内定位。每条坐标线上的特征值仅重复 $m_b$ 次。

由 (3) 知道 $b_r=\operatorname{Tr}X^r$。沿用[第 IV 篇的亚纯恢复](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L12682-L12737)，
$$
 \sum_{r\ge2} b_r z^{r-2}
   =\sum_{\lambda}\frac{m_{b(\lambda)}\lambda^2}{1-z\lambda}.
$$
右边除去有限项后在任一给定闭圆盘上一致收敛。极点 $p=1/\lambda$ 的留数乘 $-p$ 正好给 $m_{b(\lambda)}$。由于每一行的特征值都分开了，此处不用再除以 $d_\rho$。

固定一个特征值 $\lambda$。令 $F$ 为所有满足 $|\mu|\ge|\lambda|$ 的不同非零特征值之集。它有限。写
$$
 f(z)=\prod_{\mu\in F\setminus\{\lambda\}}\frac{z-\mu}{\lambda-\mu},\qquad
 p_N(z)=(z/\lambda)^N f(z),\quad N\ge1 .
$$
设 $u$ 为其余谱的最大模与 $|\lambda|$ 之比，无其余非零谱则取零。紧性给 $u<1$。记 $E_\lambda$ 为该行连同全部重数的正交投影。按正规对角谱求和，
$$
 \|p_N(X)-E_\lambda\|_1
 \le \frac{\|X\|_1}{|\lambda|}
       \max_{|z|\le|\lambda|}|f(z)|\,u^{N-1}.
 \tag{8}
$$
$N=1$ 时最后一因子按一计。式 (8) 给定谱后的逼近界不控制带误差的亚纯延拓。

在同一块中记行投影为 $E_i,E_j$。由 (7)，
$$
 E_i Y E_j=L(t)(F_\rho)_{ij}\,e_{ij}\otimes1_{M_b}.
 \tag{9}
$$
系数非零。式 (8) 和 $\|AB\|_1\le\|A\|_1\|B\|_1$ 让两侧投影可同时取极限。式 (9) 因而给出每块的矩阵单位。有限块支撑的元素在 (4) 中稠密，完成上界证明。

## 四、为什么有时一条绝对不够

在假设中的中心块上，取 $V=\mathbb C^2$ 为四元数型表示。$J$ 由 $V$ 的标准四元数结构和重数空间的实结构张成。可直接用 Schur 引理看这一点，将 $J$ 在重数基下写成矩阵，每一项都是同一个不变反线性映射的标量倍数。于是任一中间块 $B\otimes 1$ 的转置在 $V$ 上为
$$
 B^\omega=\begin{pmatrix}d&-b\\-c&a\end{pmatrix}
     =(\operatorname{tr}B)1-B,\qquad
 B=\begin{pmatrix}a&b\\c&d\end{pmatrix}.
 \tag{10}
$$
它和 $B$ 生成的代数包含在 $\operatorname{span}\{1,B\}$ 中。限制到这个块连续，极限不能给出 $M_2(\mathbb C)$。即使允许把一条对应拉到任意多轴上，作杯积、重排、合并坐标及沿坐标积分，最后取回两轴中间分量，也没有帮助。展开后每个中间顶点至多容纳两个一次因子。保留两个一次端点的项由一条路径和若干闭环组成，闭环只贡献标量。路径上只有 $B$ 与 $B^\omega$，仍受 (10) 限制。

### 一个确实发生的块

取 [37.a1](https://www.lmfdb.org/EllipticCurve/Q/37/a/1)
$$
 E:\quad y^2+y=x^3-x .
$$
有 $\Delta=37,\ c_4=48,\ c_6=-216$，故 $j=110592/37$ 非整，排除复乘。唯一坏素数 37 处为乘法约化，$-c_6\equiv-6\bmod37$ 为非平方，故不分裂。由[半稳定根数公式，推论 2.5](https://arxiv.org/abs/2303.07883)，总根数为 $-1$。由[半稳定模性定理](https://doi.org/10.2307/2118559)，经典归一化的 $L(E,s)$ 在 $s=1$ 至少一阶消失。这已足够得到下界。

为在[对称域的算例](shimura.md)中确定矩阵块的大小，下面再验它恰好是一阶。令
$$
 c=2\pi/\sqrt{37},\qquad r=e^{-c}<3/8,\qquad
 I_m=\int_1^\infty e^{-cmy}\log y\,dy .
$$
把权二新形式的 Mellin 积分在 $y=1$ 分开，使用符号为负的 Fricke 函数方程。若 $\Lambda_E(s)=c^{-s}\Gamma(s)L(E,s)$，则
$$
 \Lambda_E(s)=\int_1^\infty
       \sum_{m\ge1}a_m e^{-cmy}(y^s-y^{2-s})\,\frac{dy}{y},
 \qquad \Lambda_E'(1)=2\sum_{m\ge1}a_m I_m .
$$
指数衰减允许逐项微分。代 $y=1+u/m$ 后用 $\log(1+u/m)\le\log(1+u)$ 得 $I_m/I_1\le r^{m-1}/m$。$a_1=1$。模 2 有五个点，故 $a_2=-2$。由 Hasse 界和 Euler 因子展开，$|a_m|\le\tau(m)\sqrt m\le2m$，$\tau(m)$ 是约数个数。于是
$$
 \sum_{m\ge2}|a_m|I_m/I_1\le r+2r^2/(1-r)<1 .
 \tag{11}
$$
首项不被抵消，得到简单零点。这个经典算例不需要 BSD 或任何秩比较。

以下一步才用上游的算术标记。[第 I 篇的椭圆曲线标记](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L31112-L31180)给出 $K$ 到 $\mathrm{SU}(2)$ 的满商。取标准二重态 $\rho$，这是四元数型。酉归一化将 $s=1$ 移到 $1/2$，删除有限个 Euler 因子不改变该处阶数。按[第 I 篇的除子公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L19545-L19562)及[第 II 篇的调和重数公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex#L18892-L18937)，
$$
 m_\rho(0)=1 .
$$
这里重数为一，表示维数为二。进入完整 $Y$ 后同一紧群型的重数不变，因为它整块都被该商的核固定。由此得出定理 1 在这座塔上的最小数目。

## 五、没有这个障碍时

**定理 2。** 设 (1) 的中间空间非零。允许交换两端时，一条非负实平均生成 (4) 的充要条件是没有定理 1 第 3 项的块。平均可取在任意给定的 $(-a,a)\times K$ 内。

必要性已证。这里给出存在性证明，单条平均不要求有定理 1 的显式解码性质。

选一条光滑时间密度，在一段闭子区间 $I_0$ 上严格正，紧群方向取常数。以它为中心，只作支撑在 $I_0\times K$ 的实扰动 $p$，用范数 $\|p\|_\infty+\|A(p)\|_1$。这是完备空间，因一致收敛给出算子范数收敛，故迹范数极限必须是该一致极限的算子。取足够小的开球保持总密度非负。

**有限插值。** 任给对共轭封闭的有限块集，扰动到其矩阵值的映射满到满足 $J$ 相容性的实向量空间。先不管实性。Schur 正交性分离有限多个紧群型的各矩阵元。再用 $I_0$ 内部的光滑函数指定有限个不同时间频率的积分值，满射来自不同指数函数在任何开区间上线性无关。乘 $e^{-x/2}$ 抵消实权。所得扰动为迹类，因只用有限个紧群型且时间 Fourier 变换快速衰减。最后和复共轭函数取平均即可命中相容的目标值。上述有限维映射有连续线性右逆。

**逐块可生成。** 实平均使转置等于伴随。在非自共轭块的一边任取复矩阵，另一边随之确定。在自共轭块要求实型矩阵为实，四元数型矩阵与标准不变反酉交换。一个矩阵及其伴随生成全矩阵代数且该矩阵可逆，是实多项式的开条件。确切地说，可逆由行列式检验，生成性由至多 $d_\rho^2$ 次的含幺字的张成秩检验，维数一旦停止增长就已稳定。只要存在一个例子，好集合就开稠密。

在复型、实型情形，给不同非零实特征值，取特征向量的 Gram 矩阵为对角一、非对角同为小正数的实矩阵。在四元数型 $2s\ge4$ 时，给不同的共轭成对非实特征值。取 Gram 矩阵的对角块为 $I_2$，非对角块为 $\epsilon I_2$，再将每个上三角非对角块改为
$$
 \epsilon\begin{pmatrix}1&1\\-1&1\end{pmatrix}
$$
并使下三角与之互为伴随。小 $\epsilon>0$ 使之正定且与四元数结构交换。用正平方根的列作特征向量，得到允许的矩阵。上述例子中，特征向量按内积非零连边所得图都连通，四元数型时靠不同对之间的边连通。每个谱幂等元乘自己的伴随后，按比例给出对应特征线的正交投影。沿连通图相乘得到任意两条特征线之间的秩一算子，故生成全矩阵代数。

**不同块分离。** 维数相同时再要求不同块的矩阵迹不同。对不共轭的块可独立变动。共轭的不同块可让一边的迹非实。这些也是开稠密条件。块集可数。在小开球中用有限插值和 Baire 定理，同时满足所有条件。记得到的算子为 $T$。

**从有限块到迹闭包。** 在任意有限块集上，$T,T^*$ 生成全直和。确实，限制后的 $T$ 可逆，故由 Cayley–Hamilton 公式可无常数项地得到单位。各不可约表示因维数或迹而互不等价。交换子代数只有各块上的标量（此处暂去掉重数空间），有限维双交换子定理给结论。

要单取某一块 $b$，令 $D=T^*T$，取 $\eta>0$ 小于 $D_b$ 的最小特征值并避开 $D$ 的谱。有限秩投影 $p=1_{[\eta,\infty)}(D)$ 在迹闭包内。理由是在谱上把该函数写成 $xg(x)$，$g$ 连续，再一致多项式逼近 $g$，迹误差至多为一致误差乘 $\|D\|_1$。$p$ 只涉及有限个块且 $p_b=1$。在所涉及的块上指定所需矩阵及其余零块，取相应字的线性组合，两边再乘 $p$。这就得到单块，稠密性如前。证毕。

## 六、运算范围与局限

若允许对一端施加任意紧群平移，式 (8) 的行投影夹住 $X$ 的平移就足以产生式 (9) 的矩阵单位。因为 $\rho$ 不可约，任意指定元素位置总有某个 $\rho(k)$ 在那里非零。这里额外给了整族外部运算。只给若干经过固定紧 Lie 商的原始密度又会遇到另一限制，它们漏掉整批表示，见[第 IV 篇的有限层反例](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2791-L2819)。

有限支撑的谱投影本身也不应称为紧时间图。对同一紧群型，若一个紧时间密度只作用在有限多个频率，则其矩阵元的整函数在其余频率全为零。[第 IV 篇的窗口计数与 Jensen 论证](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex#L2734-L2789)表明它恒为零。闭包这一步确实扩充了对象。后文[不变量定理](graph-ring.md)描述这个扩充在所有次幂上的意义。

[研究导读](overview.md) · [有限模型与证明核查](checks.md)
