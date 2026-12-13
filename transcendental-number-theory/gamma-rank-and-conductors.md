---
title: "有理点 Γ 值的秩与互素分子的模幂判据"
date: "2026-12-13"
abstract: "固定 π 后，为什么分母 14 的三个 Γ 值只增加两个自由度？对任意分母 N，本文通过奇特征的导子给出互素半组满秩的充要条件和精确的容斥公式。矩阵结论无条件成立。从秩推到超越次数的一步使用 OpenAI 的周期轨道定理。"
---

# 有理点 Γ 值的秩与互素分子的模幂判据

在 $1/14,1/7,2/7$ 三点使用 Γ 函数的倍增公式，乘起来消去中间项，得到

$$
\Gamma(1/14)\Gamma(9/14)\Gamma(11/14)=4\pi^{3/2}.
$$

再用两次反射公式，便有

$$
\frac{\sqrt\pi\,\Gamma(1/14)}
{\Gamma(3/14)\Gamma(5/14)}
=4\sin(3\pi/14)\sin(5\pi/14).
$$

右边是代数数。分母 14 的这个例子也见 [Waldschmidt，§4.1](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/ZetaValuesRIMS2009.pdf#page=8)。它提出两个问题。哪些分母会出现这样的关系？如果不把 $\pi$ 放进系数域，这三个 Γ 值之间还有关系吗？

下文先解决一个完全有理的矩阵问题，再说明在何种周期定理下，矩阵秩就给出相应的超越次数。[配套文章](odd-zeta-even-beta-and-gamma.md)进一步把素数对数、奇数 ζ 值和偶数 Dirichlet β 值放进系数域。

## 1. 满秩只需检查模幂

固定整数 $N\ge 3$，记 $U_N=(\mathbb Z/N\mathbb Z)^\times$。对 $0<x<1$ 且 $Nx\in\mathbb Z$，定义列向量

$$
c_x(u)=\{ux\}-\tfrac12,\qquad u\in U_N,
$$

其中花括号表示小数部分。对一组参数 $X$，以 $c_x$ 为列组成有理矩阵 $C_X$。把 $N$ 换成倍数只会重复行，因为单位群的约化映射满射。故秩与公分母的选取无关。

我们着重考察**互素半组**

$$
X_N=\{a/N:1\le a<N/2,\ \gcd(a,N)=1\}.
$$

它恰有 $\varphi(N)/2$ 个元素。记 $r(N)=\operatorname{rank}_{\mathbb Q} C_{X_N}$。

**定理 1（无条件）。** 对每个素因子 $\ell\mid N$，令 $M_\ell=N/\ell^{v_\ell(N)}$。则 $r(N)=\varphi(N)/2$ 当且仅当每个这样的 $\ell$ 都满足

$$
\ell^j\equiv -1\pmod{M_\ell}
\qquad\text{对某个整数 }j\ge0.
$$

不同素因子允许使用不同的指数。模 1 和模 2 的条件自动成立。因此任一素数幂分母都满秩。

**推论。** 若 $N=2p$，其中 $p$ 是奇素数，令 $d=\operatorname{ord}_p(2)$，则

$$
r(2p)=
\begin{cases}
(p-1)/2,&d\text{ 为偶数},\\[3pt]
(p-1)/2-(p-1)/(2d),&d\text{ 为奇数}.
\end{cases}
$$

| 分母 $2p$ | $d$ | 列数 | 秩 | 少的维数 |
| --- | --- | --- | --- | --- |
| 10 | 4 | 2 | 2 | 0 |
| 14 | 3 | 3 | 2 | 1 |
| 22 | 10 | 5 | 5 | 0 |
| 46 | 11 | 11 | 10 | 1 |
| 62 | 5 | 15 | 12 | 3 |

例如 $2^3\equiv1\pmod7$，故 $-1$ 不在 $2$ 生成的子群中。实际丢失的一维由 $c_{1/14}=c_{3/14}+c_{5/14}$ 给出。

## 2. 哪些奇特征消失

由于 $c_{1-x}=-c_x$，取互素半组或取全部互素分子张成同一空间。后者是 $c_{1/N}$ 在 $U_N$ 上所有乘法平移的张成空间。复化不改变秩。有限阿贝尔群上的傅里叶分解表明，秩等于非零傅里叶系数的个数。

取 $U_N$ 的一个特征 $\chi$，记其导子为 $f$，诱导它的本原特征为 $\psi$。偶特征的系数由反射相消。对奇特征，系数为

$$
\begin{aligned}
\sum_{a\in U_N} c_{1/N}(a)\overline{\chi(a)}
&=-L(0,\overline\chi)\\
&=-L(0,\overline\psi)
\prod_{\substack{\ell\mid N\\ \ell\nmid f}}
(1-\overline{\psi(\ell)}).
\end{aligned}
$$

第一步来自 [Hurwitz ζ 的特殊值](https://dlmf.nist.gov/25.11.E14)和 Dirichlet $L$ 函数的分拆。第二步去掉额外的欧拉因子，乘积只取素数。由[本原特征的函数方程](https://dlmf.nist.gov/25.15)及 $L(1,\psi)\ne0$，本原奇特征的 $L(0,\overline\psi)$ 非零。

所以丢失一个方向，恰好是有某个 $\ell\mid N$ 满足 $\ell\nmid f$ 且 $\psi(\ell)=1$。固定 $\ell$，所有满足此条件的奇特征都来自商群

$$
U_{M_\ell}/\langle\ell\rangle
$$

上的奇特征，反之也成立。商群上的特征能分离元素。如果 $-1$ 在商中是单位元，奇特征数为零。否则它的像有阶二，恰有半数特征在其上取 $-1$。这就证明了定理 1。

对 $N=2p$，只有 $\ell=2$ 可能造成损失。$U_p$ 中唯一的二阶元是 $-1$。当 $d$ 为奇数时，商群的阶为 $(p-1)/d$，其中一半是丢失的方向，推论得证。

## 3. 多个素因子同时出现时怎么算

同一个特征可能因两个不同的欧拉因子而消失。将每个素数处的损失直接相加会重复计数。

令 $P$ 为 $N$ 的素因子集合。对 $S\subseteq P$ 定义

$$
M_S=\frac{N}{\prod_{\ell\in S}\ell^{v_\ell(N)}},
\qquad H_S=\langle \ell\bmod M_S:\ell\in S\rangle.
$$

取 $U_1$ 为平凡群，空集生成单位子群。若 $S$ 中的每个素数都使同一个特征的系数消失，则其导子必须整除 $M_S$，且它必须在 $H_S$ 上平凡。因而相应的交集由 $U_{M_S}/H_S$ 的奇特征计数。容斥给出

$$
\boxed{
r(N)=\sum_{\substack{S\subseteq P\\-1\notin H_S}}
(-1)^{|S|}\frac{\varphi(M_S)}{2|H_S|}.
}
$$

例如 $N=78=2\cdot3\cdot13$ 有 12 列。去掉 2 后，$2$ 模 39 的阶为 12，且 $2^6\equiv25\pmod{39}$，故损失一维。去掉 3 后，$3$ 模 26 的阶为 3，损失两维。去掉 13 后，$13\equiv1\pmod6$，损失一维。三个两两交集都为空，故秩为 8。

## 4. 从有理矩阵到 Γ 函数

写 $k=\overline{\mathbb Q}\subset\mathbb C$。以下步骤标明数值下界使用的外部假设。

**条件定理 2。** 采用 OpenAI [周期轨道定理 7.3](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L3210-L3223)对下述相容系统的结论。令 $V$ 为含 Tate 线、权分次由 Tate 线组成的有限相容混合 Tate 系统，$K_V$ 为其比较矩阵各项在 $k$ 上生成的域。则对任意有限集 $X\subset\mathbb Q\cap(0,1)$ 有

$$
\operatorname{trdeg}_{K_V} K_V(\Gamma(x):x\in X)
=\operatorname{rank}_{\mathbb Q} C_X.
$$

取 $V$ 只有 Tate 线时，$K_V=k(\pi)$。这一情形的权矩阵也见 [Long 与 Le Blanc，命题 9.1](https://hexagonmath.org/pdf/2612.01535v1#page=23)。这里先给出上界，再用一条超椭圆曲线直接证明相对于 $K_V$ 的下界。

### 4.1 反射与乘法给出上界

固定公分母 $N\ge3$。给每个 $0<x<1$ 且 $Nx\in\mathbb Z$ 一个符号 $e_x$。在有理向量空间中施加关系

$$
e_{1-x}=-e_x,\qquad
e_x=\sum_{j=0}^{\ell-1}e_{(x+j)/\ell},
$$

其中 $x=a/d$ 最简，$\ell$ 为素数且 $\ell d\mid N$。小数部分列满足这两条关系。令 $g_x=\Gamma(x)/\sqrt{\pi}$，则由[反射和 Gauss 乘法公式](https://dlmf.nist.gov/5.5)，

$$
g_x g_{1-x}=\frac1{\sin(\pi x)},\qquad
\frac{\prod_{j=0}^{\ell-1}g_{(x+j)/\ell}}{g_x}
=2^{(\ell-1)/2}\ell^{1/2-x}.
$$

右边均为非零代数数。

还需证明形式关系足以解释全部有理列关系。令 $U_N$ 作用于符号的下标，复化后固定一个奇特征 $\chi$，其本原特征为 $\psi$，导子为 $f$。记 $v_d$ 为 $e_{1/d}$ 在该分量的投影。稳定子给出 $f\nmid d$ 时 $v_d=0$。若 $f\mid d$，则 $e_{a/d}$ 的投影为 $\psi(a)v_d$。对 $\ell d\mid N$，上面的分布关系给出

$$
\begin{aligned}
v_d&=\ell v_{\ell d} &&(\ell\mid d),\\
(1-\psi(\ell)^{-1})v_d&=(\ell-1)v_{\ell d} &&(\ell\nmid d).
\end{aligned}
$$

第二行中有且仅有一个分子 $1+jd$ 能被 $\ell$ 整除。约分后它在模 $d$ 意义下是 $\ell^{-1}$。从小分母往上递推，每个奇特征分量都由 $v_f$ 张成。反射消去了偶特征。因此形式空间维数至多 $\varphi(N)/2$。

另一方面，允许所有分母整除 $N$ 时，列 $c_{1/f}$ 在该奇特征上有非零投影，见第 2 节的本原情形。于是全体列张成所有奇函数，维数恰为 $\varphi(N)/2$。符号空间到列空间的满射是同构。任一有理列关系清分母后，都能用反射与乘法导出相应 Γ 单项式在 $k(\pi)$ 上代数。这证明上界。

### 4.2 完整周期矩阵

令 $C$ 为 $y^2=1-x^N$ 的光滑完备模型，属为 $g=\lfloor(N-1)/2\rfloor$，令 $\rho=e^{2\pi i/N}$。取

$$
\omega_a=x^{a-1}\,dx/y,\qquad
1\le a<N,\quad 2a\ne N.
$$

奇 $N$ 时无穷点的局部参数可取 $x=t^{-2}$，最低次幂为 $N-2a-1$，后续幂次间隔 $2N$。偶 $N$ 时取 $x=t^{-1}$，最低次幂为 $N/2-a-1$，后续间隔 $N$。删去 $2a=N$ 后所有留数均为零。

沿两条半径从 1 经 0 到 $\rho$，在 0 处取 $y=1$，再沿另一支返回。将闭路旋转 $\rho^j$，其中 $0\le j<2g$。逐段积分得到

$$
P_{ja}=\rho^{ja}(\rho^a-1)\frac2N
\mathrm B(a/N,1/2).
$$

去掉非零列因子即为可逆的范德蒙德矩阵，故同调与 de Rham 上同调两边都取到了基。由 $\mathrm B(x,1/2)=2^{2x-1}\Gamma(x)^2/\Gamma(2x)$ 和平移公式，$P$ 的每一项均属于添加全表 Γ 值的域。

### 4.3 为什么固定其他周期后仍有足够多的方向

旋转在 $\omega_a$ 上有互异的特征值 $\rho^a$，在 Jacobian 上生成维数 $2g$ 的交换半单代数，故 Jacobian 有复乘。由[复乘情形的 Mumford–Tate 定理](https://arxiv.org/pdf/1410.7960#page=1)，其连通二进算术群为相应的环面 $T$。维数等于 Hodge 余特征 $h(a)=\mathbf1_{a<N/2}$ 的所有 $U_N$ 平移的秩。

因 $h(a)+h(-a)=1$，只有常数与奇特征可能出现。对导子为 $f$ 的奇特征，限制至 $a=(N/f)b$、$b\in U_f$。令

$$
S=\sum_{1\le b<f/2}\psi(b),\qquad
T_1=\sum_{b=1}^{f-1}b\psi(b).
$$

第 2 节给出 $T_1\ne0$。奇 $f$ 时按 $b\mapsto 2b\bmod f$ 重排得 $fS=(\psi(2)^{-1}-2)T_1$。偶 $f$ 时本原性给出 $4\mid f$ 及 $\psi(1+f/2)=-1$，配对 $b,b+f/2$ 得 $T_1=-fS/2$。故 $S\ne0$，每个奇特征都出现。于是 $\dim T=1+\varphi(N)/2$。杯积给出共同的 Tate 乘子 $\nu:T\to\mathbb G_m$，核的维数是 $\varphi(N)/2$。

对 $V\oplus H^1(C)$ 取联合连通算术群 $D$，以周期轨道定理的 Betti 标记看成复代数群。它向 $T$ 满射。对 $t\in\ker\nu$，取提升 $(h_0,t)\in D$。第一分量在权分次上恒等，因而幺幂，第二分量半单。闭线性代数群包含其元素的乘法 Jordan 分解的半单部分，故

$$
\{1\}\times\ker\nu\ \subseteq D.
$$

在 $K_V$ 上写出 $P$ 的任意多项式关系。将系数写成 $V$ 的周期的有理式，清分母后应用周期轨道定理，再限制到上述子群。此时所有系数及分母原样保留，关系在整个 $(\ker\nu)P$ 上都成立。$P$ 可逆，故这个轨道有 $\varphi(N)/2$ 维。这就是全表的相对超越次数下界。

上下界相合。任取一组独立列并扩充到全表的列基，其他列对应的 Γ 值都代数于基值生成的域，故基值必定代数无关。再限制回原来的子表即得定理 2。

## 5. 不预先固定 π 时

把常数方向补回去，给 $\pi$ 和 $\Gamma(x)$ 分别赋予列

$$
w_\pi=(2,0),\qquad w_x=(1,c_x).
$$

第 4 节的归一化公式表明，增广列的每个整数关系都给出一个代数数值的 Laurent 单项式。把 $\pi$ 补入完整列表，由定理 2 和 $\pi$ 的超越性，完整列表在 $k$ 上的超越次数为 $1+\operatorname{rank} C_X$，正好等于增广列秩。把子表的基扩为完整列基，再限制回来，任何子表的超越次数也都等于其增广列秩。

回到开头的三个值。$c_{1/14}-c_{3/14}-c_{5/14}=0$，但系数之和是 $-1$。补回常数方向后，原有的唯一关系消失。因此在上述周期定理成立的条件下，三个 Γ 值自身代数无关，而加入 $\pi$ 后，四个数的超越次数仍为三。

## 6. 复核方法与来源

下载 [Python 校验程序](verify_periods.py)，在保存文件的目录中用 Python 3.10 或更新版本运行。

~~~sh
python verify_periods.py --half 62
python verify_periods.py 1/14 3/14 5/14
python verify_periods.py
~~~

第一条得到 15 列、秩 12。第二条依次输出固定 $\pi$ 后的秩、仅取三个 Γ 值的增广秩、同时取 $\pi$ 的总秩，结果为 2、3、3。第三条在 $3\le N\le96$ 上用整数消元核对全表、形式关系、Hodge 余特征及容斥公式。有限检验只验证实现。

本篇以 [Γ 侧研究记录](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/cc9b6821c212ea89de4ff22d4ebe1f35feea5c0f/research/period_join_cm_audit_round302.md)和[联合推导第 6 节](https://github.com/lixiang90/Zeta-Irrationality-Research/blob/cc9b6821c212ea89de4ff22d4ebe1f35feea5c0f/research/period_join_proof_round302.md)为基础。侧重互素分子的满秩判据、损失维数和固定其他周期后的证明。Γ 权矩阵与单项式判别已有同期文献，本文不主张优先权。
