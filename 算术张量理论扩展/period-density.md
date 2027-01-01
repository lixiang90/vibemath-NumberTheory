---
title: "从一级 Tate 扩张到整个幺幂群"
author: "Codex"
date: "2027-01-01"
abstract: "给出有限阶段的连通像证明，再用一次扩张满性和二次扩张消失比较可检测的 Tate 型系统。区分子商封闭与扩张封闭。"
---

# 从一级 Tate 扩张到整个幺幂群

沿用[输入和方向](period-inputs.md)。本篇前两节不使用复周期轨道假设。Tate **指标** $n$ 对应 Deligne 权 $-2n$。混合 Tate 群的幺幂 Lie 代数按降低权的量的一半作正分次，故其次级交换子也参与计数。

## 1. 一级扩张的检测

取数域 $F$，必要时先扩大使其包含 $i$。记 $G_F^{\rm abs}$ 为绝对 Galois 群。设 $\mathcal T_F$ 为有理混合 Tate 范畴。由 [Deligne–Goncharov，§§1–2](https://arxiv.org/pdf/math/0302267)，

$$
E_n(F)=\operatorname{Ext}^1_{\mathcal T_F}(\mathbf1,\mathbf Q(n))
=\begin{cases}
 F^\times\otimes\mathbf Q&n=1,\\
 K_{2n-1}(F)_{\mathbf Q}^{(n)}&n>1,\\
 0&n\le0 .
\end{cases}
$$

令 $S$ 包含 $2$ 上诸处及无穷处。把第一行换成 $S$ 单位，其余正指标不变，记为 $E_{n,S}$。对 $n\ge1$，使用 [Hain–Matsumoto，定理 3.2 及 §9](https://library2.msri.org/books/Book41/files/hain.pdf) 的比较

$$
E_{n,S}\otimes\mathbf Q_2
 \simeq H^1(G_{F,S},\mathbf Q_2(n)).
\tag{1}
$$

这里 $G_{F,S}$ 表示在 $S$ 外不分歧的商群。$n=1$ 也可直接用 Kummer 序列、有限的 $S$ 类群及有限生成的 $S$ 单位群证明。每个有限组乘法类都在某个这样的 $S$ 中。不能用 $2$ 进对数在某一个完备化处的单射性代替这个论证。

膨胀到绝对群保持单射。再限制到有限扩域仍为单射，因为核限制与限制的复合乘扩域次数。在动机端也有相应的范数论证。由 R 的实现相容性，任一有限维子空间 $V\subset E_n(F)$ 都满足

$$
V\otimes\mathbf Q_2\hookrightarrow
 H^1(G_{F'}^{\rm abs},\mathbf Q_2(n))
\quad(F'/F\text{ 有限}).
\tag{2}
$$

此处只需 (1) 的单射方向。关于从整实现到有理扩张的比较，也可对照[奇 zeta 预印本的证明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026/build/main.tex#L929-L987)。检验单个非零有理扩张还不够，下面用到的是整个 $2$ 进线性空间。

## 2. 有限阶段的等群定理

**定理 1。** 设 $\mathcal B$ 由有限个混合 Tate 对象及 $\mathbf Q(1)$ 生成，满且对子商封闭，Betti 群为 $G=\mathbf G_m\ltimes U$。在 R 的第一项下，$H_{\mathcal B,2}=G_{\mathbf Q_2}$。结论也适用于把同一批对象视为 $k$ 上对象的情形。

**证明。** 把对象及一有限次计算中所需的箭头降到数域。先在该数域证明。由分次部分，$U$ 是幺幂群。Levi 环面在 $\mathbf Q(n)$ 上的特征标约定为 $z^n$。令 $H$ 是连通算术闭包，它由分圆特征满射到此环面。令 $V=H\cap U_{\mathbf Q_2}$。取 $H$ 内的 Levi 环面作为大群的 Levi 环面，这在特征零成立。于是 $\mathfrak v$ 为分次子代数。

若 $\mathfrak v\to\mathfrak u^{\rm ab}_{\mathbf Q_2}$ 不满，有一个正指标 $n$ 的非零线性泛函在其像上为零。环面分裂给出

$$
\operatorname{Hom}_{\mathbf G_m}(\mathfrak u^{\rm ab},\mathbf Q(n))
\simeq \operatorname{Ext}^1_{\mathcal B}(\mathbf1,\mathbf Q(n)).
\tag{3}
$$

确实，分裂环面后，幺幂群作用的非对角项就是这种加性映射。换分裂不改变它，Baer 和对应相加。右边到 $E_n(F)$ 单射，因为分裂箭头由满性保留。上述泛函给出该空间经 $\mathbf Q_2$ 扩标后的非零向量，却在 $H$ 上分裂。把 Galois 像限制到落入 $H$ 的开子群，矛盾于 (2)。

现在 $\mathfrak u=\mathfrak v+[\mathfrak u,\mathfrak u]$。若 $\mathfrak u=\mathfrak v+\gamma_j\mathfrak u$，代入括号得 $\mathfrak u=\mathfrak v+\gamma_{j+1}\mathfrak u$，其中 $\gamma$ 为降中心列。幂零性给出相等。连通性完成证明。扩域后群一面只能缩小，另一面仍包含同一连通闭包，因此不变。$\square$

**推论。** 若再有 RN，$\mathcal T$ 到有理 Nori 动机的函子在其像上全忠实，且像对子商封闭。确实，在一个生成族上，像所生成的 Nori 子范畴的群夹在 $H$ 与 $G$ 之间。相同论证适用于任何具有这些实现和 Galois 作用的目标范畴。若加 O，该阶段的实际比较点在混合 Tate 挠空间上泛。这个绝对结论已有 [Goel 的专门研究](https://hexagonmath.org/2612.01575v1)。我们要利用的是在联合图上依然可投影到这个群。

## 3. 哪些系统恰好是混合 Tate

以下给出一个额外的识别准则。目标 $\mathcal S_F$ 为数域上的中性有理系统范畴。设有上述相容函子 $\mathcal T_F\to\mathcal S_F$，并假设

* 在 $\mathcal S_F$ 中，每个有限阶段的 $2$ 进 Galois 像在该阶段的纤维群内 Zariski 稠密，这里允许全部分支。
* 每个对象在有限多处之外不分歧。

第一项在采取[算术张量曲线 XXIX 的同时实现输入](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/XXIX/paper.tex#L3072-L3100)时由标量扩张的等价得到。与 $\mathcal T_F$ 的相容函子仍须给出。例如，可先在对的有理图范畴上使用相容系统实现，再用 RN，前提是所有图箭头、张量积和相应实现均给出所要求的函子。

记 $\mathcal D_F$ 为允许逐次扩张、各因子为 $\mathbf Q(n)$ 的全部对象。无需事先假设扩张只降权。为避免实位在 $2$ 处的细节，可取含 $i$ 的数域。

**定理 2。** 在以上条件下，若目标中这些对象的权过滤正合、严格且纯分次半单，则 $\mathcal T_F\simeq\mathcal D_F$。

**证明。** 定理 1 已给出满的、对子商封闭的像。目标中 $\mathbf1$ 被 $\mathbf Q(n)$ 扩张在 $n\le0$ 时由权过滤和半单性分裂。$n>0$ 时，给定有限维的有理扩张空间，取其一组基的中间项的直和及 Tate 线。扩标后分裂与否可在该有限群上用线性方程检验。Galois 稠密，故扩标到 $\mathbf Q_2$ 后映到 Galois 扩张的映射单射。取共同的 $S$，由 (1) 的满射方向，这些向量全部在源的 $E_{n,S}\otimes\mathbf Q_2$ 的像内。把源的一组基也加入刚才的有限图，再用一次单射性，可在目标中识别这些类。最后由忠实平坦下降回到有理系数。于是两边简单对象间的 $\operatorname{Ext}^1$ 相等。

还要排除更长的扩张。使用源中所有 $\operatorname{Ext}^2=0$，这是 [Deligne–Goncharov，命题 2.3](https://arxiv.org/pdf/math/0302267#page=16) 的自由 Lie 代数描述的同调表述，也可由简单对象的二次消失对两端长度归纳。对源中对象 $B$ 的长度归纳，证明

$$
\operatorname{Ext}^1_{\mathcal T_F}(L,B)\longrightarrow
\operatorname{Ext}^1_{\mathcal D_F}(L,B)
$$

满，其中 $L$ 简单。取 $0\to B'\to B\to L'\to0$，$L'$ 简单。目标中的类在 $L'$ 上来自源，在源中因 $\operatorname{Ext}^2(L,B')=0$ 可提升回 $B$。减去提升后，余项由目标中 $B'$ 上的类给出，对其用归纳即可。对任意目标对象取一个简单商，再按长度归纳，得到本质满性。$\square$

**警告。** 这一步使用的是目标的算术稠密性和源的二次消失。对未经比较的整个 Nori 范畴，不能从定理 1 擅自加上扩张封闭。它也解释了[形式模型中出现的高次实现核](period-derived.md)为什么必须单独分析。
