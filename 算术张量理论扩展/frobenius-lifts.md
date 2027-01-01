---
title: "Frobenius 旋转的有理提升与 Hecke 同余层的精确界"
author: "Codex"
date: "2027-01-01"
abstract: "区分有理射影旋转、保留 Euler 多项式的提升和有限层双陪集。一个四元数坐标可能放不下指定的局部因子，两份坐标总能做到。在 Hamilton 模型中求出仍会混淆两个不同迹的最大主同余模数。"
---

# Frobenius 旋转的有理提升与 Hecke 同余层的精确界

以 $E:y^2+y=x^3-x$ 为例。模 107 时有 120 个点，故 $a_{107}=-12$。若要用一个有理 Hamilton 四元数实现多项式 $T^2+12T+107$，它的实部必须是 $-6$，虚部平方长度必须是 71。$71\equiv7\bmod8$，即使允许有理坐标，三个平方也做不到。改用两份坐标就有
$$
 \beta=\begin{pmatrix}
 -6+7\mathbf i+3\mathbf j+3\mathbf k & 2\\
 -2 & -6-7\mathbf i-3\mathbf j-3\mathbf k
 \end{pmatrix}.
 \tag{1}
$$
它满足 $\beta+\beta^*=-12I,\ \beta^*\beta=107I$。偏离单份模型的原因可以精确定位。还有另一个问题，即使实现成功，普通 Hecke 双陪集能否分辨迹？

## 一、有理旋转的判据

令 $B$ 是正定有理四元数代数，固定 $B_{\mathbb R}\simeq\mathbb H$。用[厄米管域的 Shimura 数据](shimura.md)，$r\ge3$，$\operatorname{Herm}_r(B)$ 为有理结构。对 $u_j\in\mathrm{Sp}(1)$，令 $U=\operatorname{diag}(u_j)$。先问实运动
$$
 Z\longmapsto U Z U^*
 \tag{2}
$$
是否由该 Shimura 数据中一个正相似比的有理群元给出。这是问域上的具体分支，不把所有实等距映射都叫做 Hecke 对应。

**命题 1。** (2) 满足要求当且仅当存在同一个实数 $c>0$ 使 $b_j=c u_j\in B^\times$ 对所有 $j$ 都成立。这些 $b_j$ 的约化范数同为 $c^2\in\mathbb Q$。

**证明。** 若存在，取 $L=\operatorname{diag}(b_j)$，在辛空间的两半都用 $L$，相似比为 $c^2$。所得元素在代数单位分支，因为实正伸缩和各单位四元数都在实单位连通分支。分式线性作用为 $LZL^{-1}=UZU^*$。

反之，有理分式线性变换把 $X+iI$（$X$ 为有理厄米矩阵）送到实部、虚部仍有理的点。这里外部的 $i$ 只用于复化，求逆在有理代数的 $\mathbb Q(i)$ 扩张中进行。因此对任意 $j\ne k$ 有 $u_j B\bar u_k\subset B$。取元素 1 得 $w_j=u_j\bar u_1\in B$，约定 $w_1=1$。再取一般元素，得 $b\mapsto u_1 b\bar u_1$ 给 $B$ 的有理自同构 $\varphi$。方程 $t b=\varphi(b)t$ 只须对有理基写出，是有理线性方程组。实解空间为 $\mathbb R u_1$，因 $\mathbb H$ 的中心是 $\mathbb R$。所以有非零有理解，调符号得 $c u_1\in B$，再乘 $w_j$ 即可。证毕。

令 $p$ 为素数，$a$ 为整数，$a^2<4p$。取 $u\in\mathrm{Sp}(1)$，使约化迹 $\operatorname{trd}(u)=a/\sqrt p$。对椭圆曲线取 $a=a_p$，这是[上游椭圆二重态的角度](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L31139-L31174)，只指定共轭类。由命题 1 有以下区别。

* 若只转动一腿，其他腿固定，则 $a\ne0$ 时不可能。固定腿使 $c$ 有理，而动腿的约化迹无理。事实上这个线性作用在实厄米空间上的迹为整数加 $(r-1)2a/\sqrt p$，连更换该空间的有理基也不能使之有理。
* 若每腿同时用同一个 $u$，且 $a\ne0$，则存在可行的共轭代表当且仅当 $\mathbb Q(\sqrt{a^2-4p})$ 嵌入 $B$。因为 $ca/\sqrt p$ 有理迫使 $c/\sqrt p$ 有理。于是 $\sqrt p\,u$ 自身就须属于 $B$，反向用二次域中的根即可。
* 若 $a=0$，只要求同时旋转的射影作用，可把 $B$ 中任一非零纯虚元素归一化。这未必保留范数 $p$。以下改用更强、也适用于零迹的定义。

## 二、保留局部因子的最小份数

**定义。** 一个 $m$ 份提升是 $\beta\in M_m(B)$ 满足
$$
 \beta+\beta^*=a I,\qquad \beta^*\beta=pI .
 \tag{3}
$$
星表示共轭转置。把每条腿改为 $m$ 份，取 $r$ 个 $\beta$ 的块对角，在辛空间两半同时作用。这给[前篇](shimura.md)中 $rm$ 阶模型的有理群元。$m>1$ 时参数空间已扩大，不能把这一操作当成原 $r$ 阶域上的同一有理变换。

式 (3) 等价于 $\beta$ 在实处由四元数酉变换共轭到 $\sqrt p\,u I_m$。确实，$2\beta-a I$ 为反厄米且平方为 $-(4p-a^2)I$。在复表示上其两个特征空间由四元数反酉互换，在一边取正交规范基再取另一边的配对基即可。特别地，在 $2m$ 维复表示中
$$
 \det_{\mathbb C}(1-T\beta)=(1-aT+pT^2)^m .
$$
记 $t_0=2,t_1=a,t_{j+1}=a t_j-p t_{j-1}$，则
$\beta^j+(\beta^*)^j=t_j I$。这些 $t_j$ 是两个 Frobenius 根的幂和，用于 Euler 因子的对数。不要把它们与逆多项式展开的第 $j$ 个系数混用。

**定理 2。** 若 $K=\mathbb Q(\sqrt{a^2-4p})$ 嵌入 $B$，每个 $m\ge1$ 都有提升。若不嵌入，恰好偶数 $m$ 有提升。两份的构造可以显式给出。对 $B=(-1,-1)_{\mathbb Q}$，所有这些可行的提升都可以选在 Hurwitz 整环的矩阵中。

**证明。** 嵌入情形把一个根沿对角重复即可。反之，(3) 给 $K\hookrightarrow M_m(B)$。若 $K$ 不嵌入 $B$，由[四元数局部嵌入准则](https://jvoight.github.io/quat/quat-book.pdf)有某个有限分歧处 $\ell$ 使 $K$ 分裂。此处 $B_\ell$ 是除代数。两个局部根给出两个幂等元，其像为右 $B_\ell$ 向量空间。约化特征多项式为 $(T^2-aT+p)^m$，故每个幂等元在分裂矩阵表示中的秩为 $m$。一个右 $B_\ell$ 维数 $j$ 的像在分裂后给秩 $2j$，所以 $m$ 偶。

写 $D=4p-a^2$。由 [Hasse–Schilling 范数定理，§14.7](https://jvoight.github.io/quat/quat-book.pdf)，每个正有理数都是 $B^\times$ 的约化范数。故可取 $s\in\mathbb Q$ 和纯虚 $v\in B$ 使 $s^2+v\bar v=D$。令
$$
 R=\begin{pmatrix}v&s\\-s&-v\end{pmatrix},\qquad
 \beta=(aI+R)/2 .
 \tag{4}
$$
有 $R^*=-R,\ R^2=-D I$，得到 (3)。作直和即得每个偶数。

在 Hamilton 情形记
$$
 \mathcal O=\mathbb Z^4\ \cup\ (\mathbb Z+\tfrac12)^4
$$
为基 $1,\mathbf i,\mathbf j,\mathbf k$ 下的 Hurwitz 极大整环。若 $a$ 偶，先将 $D/4$ 写为四平方和再把四个坐标乘二。若 $a$ 奇，$D\equiv3\bmod4$，四平方表示中恰有三个奇数、一个偶数。将偶数用作 $s$，其余作 $v$ 的三个坐标。Lagrange 四平方定理给出所需表示，(4) 的元素均在 $\mathcal O$。

对单份，所需条件恰为 $D=x^2+y^2+z^2$ 有整数解。此时
$(a+x\mathbf i+y\mathbf j+z\mathbf k)/2\in\mathcal O$
由模 4 自动保证。由三平方定理，障碍恰为 $D=4^j(8h+7)$，也就是 $-D$ 在 $\mathbb Q_2$ 中为平方。Hamilton 代数的有限分歧集仅有 2，所以这正好与有理嵌入判据一致。有关三平方和 Hurwitz 整环参见 [Voight，第 30 章](https://jvoight.github.io/quat/quat-book.pdf)。证毕。

式 (1) 就是将 $71=7^2+3^2+3^2+2^2$ 代入这个算法。对[上一文的 Serre 曲线](frobenius-fields.md)，指定 Hamilton 模型，恰有密度 $1/6$ 的好素数至少要两份。各处可分别选择实酉共轭，下一篇将单独处理[固定一套基](joint-frames.md)的情形。

## 三、标准有限层会遗忘什么

以下固定 Hamilton 模型。在 $N=rm$ 个四元数坐标的辛空间两半取格 $\mathcal O^N$。令 $K_f$ 为这对格在前述有理群的有限阿代尔稳定子，$K_f(L)$ 为对格模 $L$ 作用平凡的子群。观察的是指定有理群元 $g_\beta$ 的双陪集 $K_f(L)g_\beta K_f(L)$，不再除去中心。

**引理 3。** 设 $p$ 为奇素数，$(L,p)=1$。对同一 $m$、同一范数 $p$ 的两个整提升 $\beta,\gamma$，它们的上述双陪集相同当且仅当
$$
 \beta\equiv\gamma\pmod{L M_m(\mathcal O)} .
 \tag{5}
$$
特别地，$L=1$ 时连迹也看不见。

**证明。** 在 $\ell\ne p$，两矩阵及其逆都整，故群元在格稳定子内。在 $\ell\mid L$ 主同余子群正规，双陪集相同等价于作用在商格上一样。应用于各个标准向量就得到 (5)。

在 $p$ 处，$\mathcal O_p\simeq M_2(\mathbb Z_p)$，四元数共轭为标准辛伴随。于是 $\beta$ 变为 $2m$ 阶整辛相似矩阵，相似比 $p$。设标准辛格为 $\Lambda$，则
$$
 p\Lambda\subseteq\beta\Lambda\subseteq\Lambda,\qquad
 \beta\Lambda/p\Lambda\ \text{为 Lagrange 子空间}.
$$
第一项由 $p\beta^{-1}=\beta^*$ 得到。相似比给各向同性，行列式的估值 $m$ 给出一半维数。整辛群在这些子空间上传递，可先将模 $p$ 的基补成辛基，再用整辛基提升。故左乘一个整辛矩阵后，两个像格相同。再右乘整辛矩阵就使两算子相同。把左右矩阵分别在 $r$ 个位置和辛空间两半重复，即得所需的当地左右因子。它们属于所取单位分支，因为这个嵌入来自连通的辛群。$p\nmid L$ 保证当地没有附加层限制。各处合并得证。

## 四、最后一个仍会混淆迹的模数

考虑固定奇素数 $p$ 的全部整候选，允许 $a$ 取遍 $a^2<4p$ 的整数。判别对象是不同可能的局部因子，未给一个固定曲线的同一个好素数安上多个迹。

**定理 4。** 若 $L>2\sqrt p$ 且 $(L,p)=1$，则双陪集确定整个整矩阵 $\beta$。对单份和 $p\ge13$，写 $M=\lfloor2\sqrt p\rfloor$，则仍可能混淆**绝对值不同**的两个迹的最大模数为
$$
 L_{\max}=
 \begin{cases}
 M,&4p-M^2\ \text{为三平方和},\\
 M-1,&\text{否则}.
 \end{cases}
 \tag{6}
$$
这里讨论的是最大失败模数，未假定所有更小的模数都失败。

**证明。** 由 (3) 每个矩阵元的四元数长度至多 $\sqrt p$，而 $\mathcal O$ 的非零元素长度至少一。故 (5) 在 $L>2\sqrt p$ 时迫使逐项相等。

现在 $m=1$。当 $L>\sqrt{2p}$ 时，若两个不同候选同余，写 $\beta-\gamma=L u$。则 $0<\operatorname{nrd}(u)<2$，所以 $u$ 是整单位。右乘 $\bar u$，两数相差实数 $L$ 且等长。它们必为
$$
 (L+v)/2,\quad(-L+v)/2,\qquad
 |v|^2=4p-L^2
$$
其中 $v$ 是三坐标为整数的纯虚四元数。反过来，若有这样的 $v$，取其坐标非负，由奇偶性得到两个整元素。再同时右乘 $u=(1+\mathbf i+\mathbf j+\mathbf k)/2$，二者的差仍在 $L\mathcal O$ 中。两个约化迹之差为 $L$，和为 $-(v_1+v_2+v_3)\ne0$，故绝对值也不同。范数为素数排除了实有理标量的可能。

当 $p\ge13$ 时 $M-1>\sqrt{2p}$，且 $M<p$。$M,M-1$ 中的奇数 $L$ 总使 $4p-L^2\equiv3\bmod8$，三平方表示必存在。由此得到 (6)。例如 $p=107$ 时 $4p-20^2=28=4\cdot7$，最后的失败模数为 19。证毕。

这里检测的是选定矩阵的整格作用。由双陪集恢复一条曲线、从整个 Shimura 塔上同调中分出它的谱投影，仍需额外的比较。尤其不能从 (6) 推出一般自守表示的层界。

[共同选基和三重迹](joint-frames.md) · [计算与核查](checks.md) · [研究导读](overview.md)
