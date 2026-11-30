---
title: "从单侧素理想和到 ERH：Axiom Math 的证明与判别式 229 的辅助 CM 域"
date: "2026-11-30"
abstract: "沿公开 Lean 主定理追踪辅助二次特征、同一组 theta 提升列的余体积比较，以及单侧界排除零点的 Landau 判据。对判别式 229 的全实三次域给出一个素范数辅助元，证明它把 24 个带标记 CM 型合为一个 Galois 轨道，并与原六次 CM 域的三个轨道作比较。"
---

# 从单侧素理想和到 ERH：Axiom Math 的证明与判别式 229 的辅助 CM 域

Axiom Math 的证明有两个可以分别检验的问题。给定一个辅助二次特征，几何部分要对一个素理想幂和给出上界。给定一个假想的偏线零点，解析部分要选出一个特征，使这个零点必然违反该上界。这两个方向合在一起，才给出全实域 $k$ 上每个有理 Dirichlet 特征的范数拉回在 $\Re s>1/2$ 无零。下文依照 2026 年 11 月 29 日的提交 c578e9b，研究其中的单侧界，再给出可复算的三次域例子。[原报告，特别是 §§2、4–6](https://hexagonmath.org/2611.01389v1) · [Lean 主定理](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/main.lean#L35-L74)

## 证明要估计哪个素数和

取含有目标模数、并满足上游辅助整除条件的模数 $Q$。取全正的 $\delta\in\mathcal O_k$，使 $(\delta)$ 的范数是与 $\mathrm{disc}(k)$ 互素的素数，且 $\delta\equiv Q/2-1\bmod Q\mathcal O_k$。记 $F_\delta=k(\sqrt{-\delta})$，$\eta$ 为 $F_\delta/k$ 的二次 Hecke 特征。若 $v$ 是 $k$ 的有限素位，写 $Nv$ 为其范数，并把 $\eta(v)$ 在分歧处延为零。源码采用的权重是

$$
 \lambda_Q(n)=\mathbf 1_{n\equiv1\bmod Q}
 \sum_v\ \sum_{\substack{j\ge1\\(Nv)^j=n}}
          (1-\eta(v)^j)\log Nv ,
 \qquad h_Q=[k(\zeta_Q):k].
$$

这里求和遍历有限素位 $v$ 和正整数 $j$。惰性素位的奇次幂权重为 $2\log Nv$，偶次幂权重为零；分裂素位的所有幂权重为零。写 $\psi_k=\psi\circ N_{k/\mathbb Q}$，$\mathcal L(s,\xi)$ 表示主特征去掉极点后的 Hecke 函数，$\ell_\xi=\mathcal L'(\cdot,\xi)/\mathcal L(\cdot,\xi)$。令

$$
 G_Q(s)=\frac{\sum_{\psi\bmod Q}(\ell_{\psi_k\eta}(s)-\ell_{\psi_k}(s))
                 -[k\cap\mathbb Q(\zeta_Q):\mathbb Q]}{\varphi(Q)} .
$$

几何部分要证明，对每个固定的合格参数和每个 $\varepsilon>0$，所有充分大的实数 $x$ 都满足

$$
 R_Q(x)=\sum_{n\le x}\lambda_Q(n)\left(\frac1n-\frac1x\right)
       -\frac{\log x}{h_Q}-\Re G_Q(1)
 \ \le\ x^{-1/2+\varepsilon}. \tag{1}
$$

式（1）只约束正向偏差。此前 $x/48$ 窗口统计固定有理素数集上的双惰性平均，所用的素数集、平滑核和主项都与式（1）不同。[权重与常数的定义](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/Zeros/PrimeError.lean#L2584-L2607) · [实数尺度上的定理](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/OneSidedBound.lean#L466-L476) · [原来的两个窗口](real-cm-erh-consequences.md)

## 平方根从同一组列的两次估计中出现

在 $E_j=F_\delta(\zeta_{q_1(j)})$ 上作 $m$ 次酉群 theta 提升，取 $\sqrt{x}\le m\le2\sqrt{x}$。在 $k$ 的一个实嵌入对应的那一行，分圆坐标中的两组位置 $\Phi_a,\Phi_b$ 分别承载微分阶 $a=xb$ 和权重 $b$。在 $v\mid p$ 处，Frobenius 走 $r$ 步回到原行恰要求剩余次数 $f_v\mid r$。与分圆坐标和二次特征合计，这把 theta 截面导数的局部整除量变成了上式的素理想幂权重。[原报告 §2.2 及命题 5.5](https://hexagonmath.org/pdf/2611.01389v1)

对同一组线性无关的提升列，上界使用有限位整除性、乘积公式和共轭周期的平均高度。袁新意与张寿武的平均 Colmez 定理在这里给出周期项。之所以能从平均值走到一个指定微分方向，是因为作者特选的 $F_\delta$ 使所有带标记 CM 型 $(\Phi,\tau)$ 彼此共轭，再用标记高度分解。下界则用 theta 提升的内积与周期恒等式、取得指定局部整除阶的系数，以及对同余指数的控制。Dasgupta–Kakde 的定理用于奇素数部分，Dasgupta–Kakde–Silliman–Wang 的单位公式用于素数 $2$ 的部分。三项文献结果在 Lean 中各有一个显式外部声明。[标记高度恒等式](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/Zeros/HeckeThetaFold.lean#L5407-L5421) · [三项声明和原始文献](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/external.lean#L18-L88)

两侧使用同一组列及同一标量归一化，才有同一个余体积和同一个主项可消去。写 $L=\log b$，$f$ 为 $E_j$ 的无穷位数，$\Delta_D$ 为该组参数的总余项。消去之后，Lean 中的结论是 $m\Delta_D\le faL^5$。再写 $n_k=[k:\mathbb Q]$、$A=|\Phi_a|$、$B=|\Phi_b|$，报告式（5.13）给出精确关系

$$
 \Delta_D=a\left\{\frac{B}{n_k}\big(R_Q(x)-R_Q(x_1)\big)+A R_0(x_1)\right\}.
$$

$R_0$ 是比较 $k$ 与 $\mathbb Q$ 的另一素数余项。取足够远的第二截断 $x_1$，已有的 $31/32$ 无零区使两项尾部都达到 $O(x^{-2})$。由于 $f=n_kAh_Q$、$B\ge A/L$，解出 $R_Q(x)$ 的主要误差至多为 $n_k^2h_Q L^6/m$。固定参数时 $L^6=x^{o(1)}$，而 $m\ge\sqrt{x}$。这给出了式（1）的指数，也解释了为何远端的已知准 ERH 已足够启动论证。[同一组列的比较](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/MainInequality.lean#L269-L309) · [消元后的显式不等式](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/OneSidedBound.lean#L32-L44) · [原报告式（5.13）–（5.14）](https://hexagonmath.org/pdf/2611.01389v1)

从主文件往下读，全实范数扭转先进入 `main_of_thetaModel_cubicalSections`。这里把整除性、共轭高度和局部下界接在同一族几何模型上。下一层 `main_of_brumerStark` 用 Brumer–Stark 输入给出类群负部所需的界，再调用 `ERH.main`；后者把式（1）送入解析判据。[几何模型的组装](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/EndpointInputs.lean#L339-L349) · [类群负部的接入](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/BlockOddClasses.lean#L3435-L3452) · [单侧界通往解析判据的入口](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/OneSidedBound.lean#L571-L611)

## 单侧界怎样排除复零点

设 $U(s)$ 是所有 $\mathcal L(s,\psi_k)$ 在 $s$ 的零点重数之和，$T_\delta(s)$ 是相应的 $\mathcal L(s,\psi_k\eta)$ 的重数之和。平滑核允许显式计算变换。在 $\Re s>1$ 有

$$
 \int_0^\infty R_Q(e^v)e^{(1-s)v}\,dv
   =\frac{G_Q(s)/s-\Re G_Q(1)}{s-1}.
$$

右侧延拓后在 $1$ 的奇点可去，在 $s\ne1$、$\Re s>0$ 的留数为
$(U(s)-T_\delta(s))/(\varphi(Q)s(1-s))$。因此两个族在同一点的零点可能互相抵消。[原报告式（5.15）–（5.16）](https://hexagonmath.org/pdf/2611.01389v1) · [Lean 的极点判据](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/Zeros/Criterion.lean#L34-L68)

假定 $\rho$ 是未扭转族的零点且 $1/2<\Re\rho<1$。作者对二次特征族使用 theta 反射和二次符号的二阶矩，取得有幂次节省的例外集估计，因而可以**针对 $\rho$** 选 $\delta$，同时满足 $T_\delta(\rho)=0$ 及对 $\Re\rho\le t<1$ 的每个实数 $t$ 有 $T_\delta(t)\le U(t)$。后一条件规定了实轴留数的符号。利用零点孤立性把符号条件延至 $\Re\rho$ 略左，再对 $R_Q(e^v)$ 运用式（1）和 Landau 判据，可得 $U(\rho)=T_\delta(\rho)=0$，与假设矛盾。源码先对每个固定的合格 $\delta$ 证明（1），再为每个候选零点选 $\delta$；这个量词顺序允许式（1）的起始尺度依赖于 $\delta$。[辅助元的两个解析条件](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Targets.lean#L76-L94) · [theta 反射的入口](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/Zeros/HeckeThetaFold.lean#L4205-L4225) · [留数相等到无零的最后一步](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/Zeros/Criterion.lean#L183-L219)

## 判别式 229 的两种 CM 域

令 $k=\mathbb Q(u)$，$u^3-4u+1=0$，$N$ 为其正规闭包。三次多项式无有理根，判别式为素数 $229$，故 $k$ 的判别式也是 $229$，且 $\mathrm{Gal}(N/\mathbb Q)=S_3$。$k$ 的最大阿贝尔子域为 $\mathbb Q$。对主特征取

$$
 Q=18480\cdot229=4231920,\qquad
 \delta=31739399+4231920u=Q(7+u)+Q/2-1.
$$

三个实根分别在 $(-3,-2),(0,1),(1,2)$，所以 $\delta$ 全正。写 $a_0=31739399$，由 $u$ 的三次方程直接得到

$$
 d=N_{k/\mathbb Q}(\delta)=a_0^3-4a_0Q^2-Q^3=29624443354430819155799.
$$

$d$ 是素数。可从试除确认的素数 $183161221$ 出发，用底数 $2$ 依次给出 $38725044311147$ 及 $d$ 的 Pocklington 证书。每步的前一素数 $q$ 都整除后一整数 $n-1$ 且 $q^2>n$，并有 $2^{n-1}\equiv1\bmod n$ 和 $\gcd(2^{(n-1)/q}-1,n)=1$。故 $(\delta)$ 是剩余次数一的素理想，且 $d\nmid229Q$。[素性与轨道的复核脚本](verify_cm229_auxiliary_orbits.py)

**固定域 $k(i)$。** 其正规闭包 $N(i)$ 的群是 $S_3\times C_2$。用三个正负号指定 CM 型，再标出三个位置之一，共 $3\cdot2^3=24$ 个标记。$S_3$ 置换位置，$C_2$ 同时翻转三个符号。由此得到三个轨道：全同号型的标记有 $6$ 个，混合型标在少数符号处有 $6$ 个，标在多数符号处有 $12$ 个。一个总平均和 Galois 不变性只给出这三个轨道值的加权组合。[前篇对固定域的 CM 型和 Frobenius 的计算](cm229-frobenius-and-heights.md)

**辅助域 $F_\delta$。** 写 $\delta_i=a_0+Qu_i$，其中 $u_i$ 遍历三个根。对 $N$ 中任一 $d$ 上方素理想，$\prod_i\delta_i=d$，而 $d$ 在 $N$ 中不分歧。归一化赋值之和为 $1$，因而恰有一项赋值为 $1$，其余为零。共轭置换三个下标，故对每个 $i$ 都有一处只检出 $\delta_i$ 的奇赋值。于是 $-\delta_1,-\delta_2,-\delta_3$ 在 $N^\times/N^{\times2}$ 中线性无关。由 Kummer 理论，正规闭包在 $N$ 上次数为 $8$。它忠实作用在三个带符号的根对上，阶数 $8\cdot6=48$ 等于整个带符号置换群的阶，故群为 $C_2^3\rtimes S_3$。三个方向都可以独立变号，24 个标记成为一个轨道。这给出了上游“平均高度确定指定方向高度”这一步在本例中的具体实现。这个 $\delta$ 核验了几何条件；随候选零点变化的两个解析条件由上一节的选取定理提供。[上游的带标记传递性定理](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/Zeros/HeckeThetaFold.lean#L5297-L5305)

## CM 结论怎样传递，哪里还缺输入

给定 CM 域 $K/k$，写 $K=k(\sqrt{-a})$，$k$ 全实，$a$ 全正。令 $\epsilon=\chi_{-4}\circ N_{k/\mathbb Q}$。若 $a$ 在 $k$ 中非平方，$J=k(\sqrt a)$ 是全实域，记 $\nu$ 为 $J/k$ 的二次特征。则 $\eta_{K/k}=\epsilon\nu$，本原因子满足

$$
 L_J(s,\epsilon\circ N_{J/k})=L_k(s,\epsilon)L_k(s,\eta_{K/k}),
 \qquad \zeta_K(s)=\zeta_k(s)L_k(s,\eta_{K/k}).
$$

第一式左边是已经覆盖的全实域范数扭转；右边两个非平凡特征的函数全纯，因此 $L_k(s,\eta_{K/k})$ 在同一半平面无零。若 $a$ 为平方，则 $K=k(i)$，直接有 $\eta_{K/k}=\epsilon$。对一般有理特征 $\chi\bmod q$，源码统一提升到模 $4q$ 以容纳 $\chi_{-4}$，并处理有限个 Euler 因子。全实域上无穷位处处同奇或同偶的有限阶特征另由类域论归约得到。[CM 归约及模数提升](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/OneSidedBound.lean#L1261-L1299) · [同号特征归约](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/lean/New/Reduction/UniformSign.lean#L2980-L3003)

判别式 $-23$ 的混合签名三次域展示了这个结论的边界。令 $B=\mathbb Q(\sqrt{-23})$，$\psi$ 为其理想类群的非平凡三阶特征。复共轭 $c$ 在类群上取逆，因为 $\mathfrak a\overline{\mathfrak a}$ 是主理想。因此 $\psi^c=\psi^{-1}\ne\psi$，而每个 $\chi\circ N_{B/\mathbb Q}$ 都在 $c$ 下不变。尽管 $B$ 本身是 CM 域，主定理的 CM 范数扭转入口仍不能直接给出这个 $\psi$ 的无零性；它恰是该三次域 Dedekind ζ 相对于 $\zeta$ 的因子。[判别式 −23 的类特征分解](cubic23-class-character-mean-square.md) · [上游 CM 入口的量词](https://github.com/AxiomMath/erh-totally-real/blob/c578e9b1b80b7d649bde82eb8f0ff02d176ae301/main.lean#L60-L73)

本文核对了固定提交的定理陈述、证明调用和报告公式，独立验证了判别式 $229$ 的素性证书与轨道计数。整项 Lean 工程的内核重编译未在本次进行。
