---
title: "全实域与 CM 域之后的 ERH：相对分裂素数与 Weil 限制的迹核"
date: "2026-11-30"
abstract: "对任意有限伽罗瓦数域，以其最大的全实或 CM 子域为参照，给出单侧分裂素数判据及删去素数平方的首项。构造椭圆曲线 Weil 限制的迹核，在其截面的首个非零齐次项中以整数左逆读出 Frobenius 标记，并证明单取截面幂不能放大该秩。计算判别式 −23 与 3136 两例的局部 Smith 标准形及仍待证明的全高度估计。"
---

# 全实域与 CM 域之后的 ERH：相对分裂素数与 Weil 限制的迹核

Axiom Math 的定理给出了全实域、CM 域的 Dedekind ζ 函数在 $\Re s>1/2$ 的去极点无零性。对其余数域，有两个问题可以先解决：哪些有理素数还须区分，哪种全局几何对象能同时记录这些素数的 Frobenius？下文给出一个适用于任意正规闭包的答案，并把尚缺的估计划到一个具体的行列式上。[上游定理](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/main.lean#L35-L74) · [上游报告 §6.4](https://hexagonmath.org/2611.01389v1) · [此前对提升链的研读](axiom-erh-method-cm229.md)

## 把已知域取到最大

取数域的正规闭包 $M\subset\mathbb C$，写 $G=\mathrm{Gal}(M/\mathbb Q)$，$c$ 为复共轭。令

$$
 R=\langle c_g:g\in G\rangle,\qquad
 D=\langle c_g c_h:g,h\in G\rangle,\qquad
 c_g=gcg^{-1},\qquad F=M^R,\quad T=M^D .
$$

$F$ 是 $M$ 中最大的全实子域。$G/D$ 中所有复共轭相等，故其共同像居中；像平凡时 $T$ 全实，否则 $T$ 是其全实固定域的虚二次扩张。反过来，对于 $M$ 中任一全实域或 CM 域 $K$，每个 $c_g$ 都在 $K$ 上诱导同一个内在共轭，因此每个 $c_gc_h$ 都逐点固定 $K$。这就证明 $T$ 的最大性。对任意中间域 $K$，$M/K$ 伽罗瓦，Aramata–Brauer 定理保证 $\zeta_M/\zeta_K$ 为整函数。因而只要处理所有这样的 $M$ 即可覆盖一般数域。[Aramata–Brauer 定理及证明](https://doi.org/10.1007/s00605-025-02060-7)

另一个有用的中间域是 $M^{[R,R]}$。它在 $F$ 上的群由互相交换的对合生成，是初等阿贝尔 $2$ 群。凡是 $M$ 内全实域 $F_0$ 上的二次扩张 $L/F_0$，都有 $R\subseteq\mathrm{Gal}(M/F_0)$，所以 $[R,R]$ 在 $L$ 上作用平凡。反过来，$M^{[R,R]}$ 自身由 $F$ 上的二次扩张生成。于是，若能把全实基上的二次 Hecke 特征从同号推广到混合符号，就能借阿贝尔因子分解解决整个 $M^{[R,R]}$ 及其子域。该层何时已经等于 $M$，可以直接从群计算。[全实同号特征定理](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/main.lean#L49-L59) · [Artin 形式论及阿贝尔分解](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 一组素数的单侧判据

写 $n=|G|$、$d=|D|$，以下只需考虑 $d>1$。令 $C=D\setminus\{1\}$。在 $M$ 未分歧的有理素数 $p$ 满足 $\mathrm{Frob}_p\in C$，恰当且仅当 $p$ 在 $T$ 完全分裂，而在 $M$ 没有完全分裂。设

$$
 S_C(x)=\sum_{\substack{p\le x,\;p\text{ 未分歧}\\\mathrm{Frob}_p\in C}}
       \log p\left(\frac1p-\frac1x\right),\qquad
 \delta_C=\frac{d-1}{n}.
$$

**判据。** 存在下面式（3）给出的域常数 $b_C$。在已知的 $T$ 上 ERH 下，$M$ 满足 ERH 当且仅当对每个 $\varepsilon>0$，所有充分大的 $x$ 都满足

$$
 S_C(x)\ \ge\ \delta_C\log x+b_C-O_{M,\varepsilon}(x^{-1/2+\varepsilon}). \tag{1}
$$

若另知 $\zeta_M$ 在实区间 $(1/2,1)$ 无零，则指数相同的**单侧上界**也分别与 ERH 等价。两例已有的实轴证书允许选择与 Axiom Math 行列式同向的上界。这里的尺度量词是所有充分大的 $x$。

**证明。** 定义 $\Lambda_H(m)$ 为 $-\zeta'_H/\zeta_H$ 的 Dirichlet 系数，置 $a(m)=d\Lambda_T(m)-\Lambda_M(m)$。在 $T$ 的有限素位 $v$ 上，写 $e_v,f_v$ 为 $M/T$ 的分歧指数、剩余次数。$v$ 在 $m=(Nv)^j$ 的贡献为
$(d-(d/e_v)\mathbf1_{f_v\mid j})\log Nv$，因而 $a(m)\ge0$。在未分歧有理素数 $p$ 处，取 $g=\mathrm{Frob}_p$，便有

$$
 a(p^j)=n\log p\,\mathbf1_{g^j\in C}. \tag{2}
$$

令 $\gamma_H$ 为 $\zeta'_H/\zeta_H$ 在 $1$ 处的 Laurent 常数项，设

$$
 B=\gamma_M-d\gamma_T-(d-1),\qquad
 H_0=\sum_{\substack{p\ {\rm prime},\ j\ge1\\p\mid\mathrm{disc}(M)\ \text{或}\ j\ge2}}
                  \frac{a(p^j)}{p^j},\qquad b_C=\frac{B-H_0}{n}.
 \tag{3}
$$

这里 $H_0$ 绝对收敛，每个素数幂只算一次。令 $R(x)=\sum_{m\le x}a(m)(1/m-1/x)-(d-1)\log x-B$。逐项积分给出

$$
 \int_1^\infty R(x)x^{-s}\,dx
 =\frac{-d\zeta_T'(s)/\zeta_T(s)+\zeta_M'(s)/\zeta_M(s)}{s(s-1)}
       -\frac{d-1}{(s-1)^2}-\frac{B}{s-1}\qquad(\Re s>1).
 \tag{4}
$$

式（3）使 $s=1$ 成为可去奇点。在 $\Re\rho>1/2$ 且 $\rho\ne1$，式（4）的留数为 $-\mathrm{ord}_\rho(\zeta_M)/(\rho(1-\rho))$，因为 $\zeta_T$ 已知无零。由下一节的素数幂估计，式（1）蕴涵 $R(x)\ge -K_\varepsilon x^{-1/2+\varepsilon}$。取 $\alpha=1/2+\varepsilon<1$，函数 $R(x)+K_\varepsilon x^{\alpha-1}$ 最终非负。若其 Mellin 积分的收敛横坐标大于 $\alpha$，Landau 定理要求它在那里有实奇点。由（4）只能是简单极点，非负性要求留数为正，而该实区间上可能的留数均为负。故收敛横坐标至多是 $\alpha$，积分在其右侧全纯，排除了那里所有候选零点。若实区间已无零，对 $-R(x)+K_\varepsilon x^{\alpha-1}$ 也能用同一论证，因为此时没有实奇点。反向在 $M,T$ 的 ERH 下用素理想定理，$\sum_{m\le t}a(m)=(d-1)t+O_M(\sqrt t\log^2(2t))$；用 $dt/t^2$ 积分得到 $R(x)=O_M(x^{-1/2}\log^2(2x))$。积分常数由（4）在 $1$ 处的展开确定。[上游使用的 Landau 引理](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/Lib/Analytic/Landau.lean#L223-L243) · [素理想显式公式与 GRH 误差](https://arxiv.org/abs/1312.4463)

## 素数平方留下多大的修正

写 $P_C(x)=S_C(x)-\delta_C\log x-b_C$，再设
$\kappa_2=|\{g\in G:g^2\in C\}|/n$。无需假设 $M$ 的 ERH 就有

$$
 R(x)=nP_C(x)-2n\kappa_2\,x^{-1/2}+o_M(x^{-1/2}). \tag{5}
$$

当 $\kappa_2=0$ 时，误差可取 $O_M(x^{-2/3}\log^2(2x))$。事实上，减掉（3）中的常数后，平方项除以 $n$ 恰为
$-\theta_2(\sqrt x)/x-\sum_{p>\sqrt x,\;g_p^2\in C}(\log p)/p^2$，均略去分歧素数。普通 Chebotarev 定理给出 $\theta_2(y)=\kappa_2 y+o(y)$；分部积分后两项各贡献 $-\kappa_2/\sqrt x$。若该群元素集合为空，这两项都严格为零。三次及以上素数幂的对数权计数是 $O(t^{1/3}\log^2(2t))$，分部积分给出所示误差。有限个分歧素数的剩余代价为 $O_M(\log(2x)/x)$。[Chebotarev 定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

| 正规闭包 | 最大已知子域 $T$ | 待估计的素数 $C$ | $\delta_C$ | 式（5）的平方项 |
|---|---|---|---:|---:|
| 判别式 $-23$ 的三次域，$G=S_3$ | $\mathbb Q(\sqrt{-23})$，$D=C_3$ | $X^3-X-1$ 模 $p$ 不可约 | $1/3$ | $-4/\sqrt x$ |
| 判别式 $3136$ 的四次域，$G=A_4$ | $\mathbb Q(\zeta_7)^+$，$D=V_4$ | $X^4-2X^3+2X^2+2$ 模 $p$ 为两个不可约二次式的乘积 | $1/4$ | $0$ |

第一例中 $C$ 为两个三循环，其平方仍为三循环。在 $T$ 上剩一个三阶类特征 $\psi$，$\zeta_M=\zeta_T L_T(s,\psi)^2$。第二例的 $C$ 为三个双换位，$A_4$ 中没有元素的平方是双换位。在 $T$ 上剩一个二次特征 $\eta$ 及其两个共轭，三者的 $L$ 函数相同，$\zeta_M=\zeta_T L_T(s,\eta)^3$。取 $r^3-r^2-2r+1=0$，$\eta$ 对应 $T(\sqrt{2r-1})/T$；$2r-1$ 在三个实嵌入上的符号为两个负、一个正。两例均已排除新增因子在 $(1/2,1)$ 的实零点。未分歧素数 $2,59$ 在第一例分别给出三循环、恒等元；$13,167$ 在第二例都等于 $-1\bmod7$，却分别给出双换位、恒等元。[三次域因子与实轴证书](cubic23-zeros.md) · [四次域因子、二次剩余与实轴证书](tetra3136-prime-bias.md)

两例需要的发展也不同。对 $A_4$，$R=V_4$ 已交换，所以全实基域上的混合符号二次特征就足够。对 $S_3$，$R=S_3$、$[R,R]=A_3$，这一步只到达虚二次域；还需探测三阶类特征。更一般地，若 $G=A_5$ 且 $c$ 是双换位，则 $R=[R,R]=D=A_5$；反复对这一子群取交换商不会越过 $\mathbb Q$。[群、平方项及以下整数格的复核程序](verify_relative_erh_trace.py)

## 用一个带极化的阿贝尔簇读取有限位权重

取椭圆曲线 $A:y^2=x^3-x$，基变换到 $T$。在 $T$ 上构造

$$
 P=\ker\!\left(\mathrm{Tr}:\mathrm{Res}_{M/T}(A_M)\longrightarrow A_T\right).
$$

在 $M$ 上，迹就是 $A^d$ 的坐标和，故 $P_M\simeq A^{d-1}$，特别地核连通。令 $I_D=\ker(\mathbb Z[D]\xrightarrow{\sum}\mathbb Z)$。每个 $m=(m_g)\in I_D$ 给出一个具体态射 $a\mapsto([m_g]a)_{g\in D}$。这些态射形成 Galois 稳定的整数格，$D$ 以正则置换作用；取 Tate 模同样得到 $T_\ell P\simeq T_\ell A\otimes I_D$。这是有限群整数格扭转阿贝尔簇的一个标准构造，在此可从坐标和直接验证。[Mazur–Rubin–Silverberg 的张量扭转构造](https://arxiv.org/abs/math/0609066)

乘积极化在基 $e_i-e_d$ 上的 Gram 矩阵为 $I_{d-1}+\mathbf1\mathbf1^{\mathsf t}$，行列式为 $d$，极化类型为 $(1,\ldots,1,d)$。其特征值为 $d$ 一次及 $1$ 共 $d-2$ 次，均与素数截断 $x$ 无关。椭圆曲线的原点除子有标准截面 $s$，其外张量积在置换各坐标下不变，故可下降到 $T$。在 $P_M$ 上它写作 $\prod_{i<d}s(x_i)\,s(-\sum_{i<d}x_i)$，由于每个坐标投影都满射，这个限制截面非零。[Serre 张量构造与极化](https://arxiv.org/abs/1507.07607)

在未分歧相对素位处，令 $h$ 为相对 Frobenius 的第 $j$ 次幂，$U_h$ 为它在 $I_D$ 上的作用。采用上述内积，平方 Hilbert–Schmidt 范数给出**精确**权重

$$
 \frac12\|1-U_h\|_{\mathrm{HS}}^2=d\,\mathbf1_{h\ne1}.
 \tag{6}
$$

在 $\mathbb R[D]$ 的标准正交基上，非恒等左平移移动全部 $d$ 个基向量，每个差向量长度平方为 $2$。去掉常数线并不改变此和。还有一项整数信息。若 $h$ 的阶为 $e$，则

$$
 \mathrm{coker}\big((1-U_h)|I_D\big)
 \simeq\mathbb Z^{d/e-1}\oplus\mathbb Z/e\mathbb Z . \tag{7}
$$

证明是把 $\mathbb Z[D]$ 的 $d/e$ 条置换轨道分别折叠。记 $J=(1-U_h)\mathbb Z[D]$，则 $I_D/J$ 自由，秩为 $d/e-1$。同时 $J/(1-U_h)I_D$ 同构于 $\mathbb Z[D]/(I_D+\mathbb Z[D]^h)$。每条轨道和的增广值为 $e$，故最后的商是 $\mathbb Z/e\mathbb Z$，而自由商使短正合列分裂。在两例的非恒等相对 Frobenius 处，非零秩均为 $2$，Smith 对角元分别为 $(1,3)$ 和 $(1,2,0)$；有限位的整数代价可逐项识别。[整数矩阵与子式复核](verify_relative_erh_trace.py)

## 在有限域上分解实际的 Frobenius

设 $v$ 在 $M/T$ 不分歧，$A$ 在 $v$ 良约化，$q=Nv$，剩余特征为 $p$。记 $\Pi_v$ 为 $P_v$ 的 $q$ 次幂 Frobenius，$\pi_q$ 为 $A_v$ 的 $q$ 次幂 Frobenius。逐坐标施行 $\pi_q$ 在迹核上给出一个 $k_v$ 上的同源映射 $\pi_q^{\rm diag}$。存在唯一的 $k_v$ 上的自同构 $u_v$ 满足

$$
 \Pi_v=\pi_q^{\rm diag}\circ u_v,\qquad
 \mathrm{rank}_{k_v}(1-\mathrm{d}(u_v^j))
       =d-d/e_j-\mathbf1_{p\mid e_j},\quad
 e_j=\operatorname{ord}_{D}(\mathrm{Frob}_v^j). \tag{8}
$$

在剩余域的代数闭包上按嵌入标出 $d$ 个坐标。$\Pi_v$ 把 $(x_\tau)$ 送至 $(\pi_q(x_{\sigma^{-1}\tau}))_\tau$，其中 $\sigma$ 在嵌入集上作用为相对 Frobenius。坐标置换与该下降作用交换，因而本身下降为 $u_v$，保持迹核、乘积极化及上节的截面。同源映射 $\pi_q^{\rm diag}$ 的核有限，故在阿贝尔簇的态射中这个分解唯一。现在 $\mathrm{Lie}(P_v)$ 在分裂后是 $\mathrm{Lie}(A_v)\otimes I_D$，把式（7）的整数矩阵模 $p$ 约化便得秩公式。该论证对普通和超奇异的良约化都成立。当 $D$ 阿贝尔时，左右平移相同，因此各 $u_v$ 还来自原数域上有限多个覆盖自同构的约化，取逆只涉及 Frobenius 的约定。[Weil 限制与 Galois 作用的张量描述](https://arxiv.org/abs/math/0609066)

在 $3136$ 的例子里，$13$ 与 $181$ 同余于 $13\bmod 28$，均在 $T$ 完全分裂，椭圆曲线 $A$ 在两处均普通。四次多项式在 $13$ 模下无根，在 $181$ 模下有四个根 $26,28,33,96$。故两处迹核具有相同的几何 Newton 斜率，$\mathrm{rank}(1-\mathrm du_v)$ 却分别为 $2$ 和 $0$。在 $-23$ 的例子里，$101,193$ 同余于 $9\bmod92$；三次多项式在 $101$ 模下完全分裂，在 $193$ 模下不可约，切空间秩分别为 $0,2$。两对素数的普通性也可直接由 $p\equiv1\bmod4$ 时 $[X^{p-1}](X^3-X)^{(p-1)/2}=\pm\binom{(p-1)/2}{(p-1)/4}\not\equiv0\bmod p$ 核验。另有一个整性例外：在判别式 $-23$ 的三次例中，$p=3$ 处的相对阶为 $3$，矩阵 $(1,3)$ 的第二个不变量在切空间中消失，秩降为 $1$。[多项式与整数矩阵核验](verify_relative_erh_trace.py)

还能在 $3136$ 例直接数出两个约化迹核的点。逐个平方剩余计数得 $\#A(\mathbb F_{13})=8$、$\#A(\mathbb F_{181})=200$。在 $13$ 处 $u_v$ 在增广格上的特征值是 $1,-1,-1$，故 $\det(1-t\Pi_v)=(1-6t+13t^2)(1+6t+13t^2)^2$，得到 $\#P_v(\mathbb F_{13})=3200$。在 $181$ 处置换平凡，$\#P_v(\mathbb F_{181})=200^3=8000000$。程序也按相对剩余次数，从 Weil 限制的点数独立计算这两个值。[点数与局部秩复核](verify_relative_erh_trace.py)

## 在截面的首个非零系数中读出标记

设 $d\ge3$，$r=d-1$。在 $A$ 的原点取整局部参数及原点除子线丛的平凡化，使 $s$ 的一次项为该参数。在分裂坐标中，迹核的前 $r$ 个参数是 $x_1,\ldots,x_r$，最后一个参数的一次项为 $-\sum x_i$。因此上节下降截面在原点的消失阶恰为 $d$，首个非零齐次项为

$$
 H(x)=-x_1\cdots x_r(x_1+\cdots+x_r).
$$

对切方向 $y=(y_1,\ldots,y_r)$ 取该齐次项的方向导数 $J(y)=\partial_y H$。对每个 $b$ 任选 $a\ne b$，有逐项恢复公式

$$
 \left[x_a^2\!\!\prod_{i\ne a,b}x_i\right]J(y)=-y_b. \tag{9}
$$

该单项式只能由原多项式中 $x_a$ 出现两次的那一项对 $x_b$ 求导得到。故 $J$ 是带整数左逆的线性嵌入，在所有剩余特征下仍然单射。$H$ 是 $d$ 个坐标线性式之积，保持于全部坐标置换，故 $u_v^*J(y)=J(u_v^{-1}y)$。于是式（8）的秩也就是 $1-(u_v^*)^j$ 在这组**具体的标记导数**上的秩。特别是 $13$ 与 $181$ 的秩差，已出现在同一个四次齐次项 $-xyz(x+y+z)$ 的三次系数中。

这里还能检验一种放大方法。把截面改成它的 $m$ 次幂，有

$$
 \big(1-(u_v^*)^j\big)\partial_y(H^m)
       =mH^{m-1}J\big((1-u_v^{-j})y\big). \tag{10}
$$

当 $p\nmid m$，乘以 $mH^{m-1}$ 是多项式空间上的单射，式（10）的秩与 $m=1$ 完全相同。$p\mid m$ 时额外的整数因子 $m$ 对所有分裂类型都相同。直接取高次幂无法把区分 Frobenius 的秩放大 $m$ 倍。[式（9）的整数系数与秩复核](verify_relative_erh_trace.py)

## 距离无零定理还差哪一步

判别式 $3136$ 是检验几何方法的较短路径。只需控制一个二次剩余符号的 Galois 轨道，式（5）没有平方项，式（7）的扭结只涉及 $2$。对这个域及判别式 $-23$ 的域，一个充分的几何目标都是：对每个充分大的 $x$，用同一组全局整列比较有限位整除量与无穷位余体积，得到 $mR(x)\le x^{o(1)}$，其中 $m\asymp\sqrt x$。由式（1）之后的实轴论证，这就排除该例的全部偏线零点。对于尚无实轴证书的一般 $M$，式（1）给出无需实零点假设的下界方向。

式（8）和（9）已把局部 Frobenius 实现在同一极化格和同一截面的标记系数中。尚缺的是构造随 $m$ 增长的提升列，证明这些局部整除量累积 $m$ 次，并在同一组列上取得足以抵消主项的余体积下界。良约化的几何 Newton 斜率只读到 $A^{d-1}$ 的斜率；算术 Frobenius 在标记上的作用才区分所需素数。式（10）说明单取截面幂会保留原秩，固定极化的行列式 $d$ 也无法给出这项随 $m$ 的估计。两个例子的全高度 ERH 仍然开放。[上游对同一组列的比较](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/MainInequality.lean#L269-L309) · [原三阶特征的 theta 模型](cubic23-regular-theta-packet.md)
