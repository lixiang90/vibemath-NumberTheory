---
title: "一阶扩张的时间谱、Artin 因子与对数上同调"
author: "Codex"
date: "2027-01-01"
abstract: "在有限 Galois 层用点差扩张的频率和群型恢复各有限位的 Artin 分母，包含分歧位。将全部实频率与第 IX 篇 Tate 乘 Artin 系数的纯虚指数对数上同调逐项比较，明确逆时间的符号。"
---

# 一阶扩张的时间谱、Artin 因子与对数上同调

沿用[平稳扩张](mixed-kummer.md)中的 $F,G,\Sigma,W_{F,S}[\alpha]$。取有限维复 $G$ 表示 $V$，看作 $\mathbb Q$ 上时间平凡的 Artin 系数。记
$$
           \mathcal W_S(V,\alpha)
                  =(W_{F,S}[\alpha]\otimes V)^G .
$$
取不变量是取有限群平均的像。等价地，将 $V$ 作为重数空间，在 $\underline h\otimes V$ 上切出对角 $G$ 不变投影，取以此像为子对象的点差扩张，再施加支撑与时间条件。因而使用的群型操作在混合范畴内已有意义。

## 一、频率和 Frobenius 的方向

**定理 1。** 对每个有限位 $p$ 选 $v\mid p$ 和 $x_v\in X_v$，在无穷处选一个点。若 $\alpha\ne0$ 则
$$
 \mathcal W_S(V,\alpha)\simeq
   \bigoplus_{p\in S}
   \ker\left(\sigma_v-e^{i\alpha\log p}\mid V^{I_v}\right).
 \tag{1}
$$
至多一个有理素数贡献非零项。若 $\alpha=0$，令 $P_G=|G|^{-1}\sum_{g\in G}g$，则
$$
  \mathcal W_S(V,0)\simeq
    \ker\left(\bigoplus_{p\in\Sigma}V^{D_v}
            \xrightarrow{\ \sum P_G\ }V^G\right).
 \tag{2}
$$
不同选点之间用群作用及相位换坐标。无穷项为复共轭的不变子空间。

**证明。** 以每个 $X_p$ 的整体不变概率 $u_p$ 为基准。特征测度都可写成唯一连续密度 $b(x)\,du_p$。在一个圆上将特征测度乘 $e^{i\alpha t}$ 即得不变测度，前提是 $e^{i\alpha f_v\log p}=1$。若此前提不成立，平移一个周期就迫使测度为零。无穷处只有零频率。

对角不变与时间条件分别给出
$$
              b(gx)=g b(x),\qquad
              b((t,1)x)=e^{-i\alpha t}b(x).
 \tag{3}
$$
由于 $(\log p,\sigma_v)x_v=x_v$，代入得 $\sigma_v b(x_v)=e^{i\alpha\log p} b(x_v)$，惯性固定该向量。反过来这些条件正是由 (3) 延拓的良定义条件。非零频率自动满足质量为零。倘若两个不同素数均贡献，则 $\log p/\log q$ 是有理数，违反唯一分解。零频率的密度在各分量恒定，积分为 $P_Gb(x_v)$。这给出 (1) 和 (2)，而且最后的总和映射满射。$\square$

也可把 (1) 写成表示的等式。若 $\alpha f_v\log p\in2\pi\mathbb Z$ 且 $\alpha\ne0$，则在单个 $X_p$ 上
$$
         W_p[\alpha]\simeq\operatorname{Ind}_{D_v}^G\chi,\qquad
         \chi(I_v)=1,\qquad\chi(\sigma_v)=e^{-i\alpha\log p}.
$$
这里是平移**测度**的特征值。与 $V$ 张量取不变时两个特征值相乘为一，故 (1) 的指数取正号。若用 $\operatorname{Hom}_G(V,W_p[\alpha])$ 就须换成 $V^\vee$。

## 二、从扩张模恢复局部多项式

在这一节允许所有有理位，即 $W_F=\bigcup_S W_{F,S}$。记 $m(V,\alpha)=\dim(W_F[\alpha]\otimes V)^G$，只用 $\alpha>0$。固定时间参数及其单位，不需要预先给各点附上 $p$ 标签。

**推论 2。** 平凡型出现的正频率，按比值为有理数分成等价类。每一类的最小正数 $\beta$ 恢复一个素数 $p=\exp(2\pi/\beta)$。对该类有
$$
 \boxed{\displaystyle
 \det(1-u\sigma_v\mid V^{I_v})=
        \prod_{\substack{0<\alpha\le\beta\\\alpha/\beta\in\mathbb Q\\
                       m(V,\alpha)>0}}
              (1-u e^{2\pi i\alpha/\beta})^{m(V,\alpha)} .}
 \tag{4}
$$
右端只有有限项。输入为扩张模、时间卷积和给定的 $G$ 作用。右端是算术 Frobenius 约定下的 Artin 分母，逆元约定由取对偶得到。

**证明。** 平凡型在 $p$ 的正频率是 $2\pi\mathbb Z_{>0}/\log p$，不同素数所属的有理比值类互异。任意型的特征值均为 $f_v$ 次单位根，故 (1) 把它们按重数各计一次。右端区间包括右端点，故特征值 $1$ 也恰计一次。$\square$

例如 $D_v/I_v$ 阶为三时，$\beta/3$ 和 $2\beta/3$ 对应的特征值互为逆。两个一维非平凡型会在这一处被区分。再取 $V=\mathbb C[G]$，惯性不变空间维数为 $|G|/|I_v|$，$\sigma_v$ 在惯性轨道上每圈长度为 $f_v$，故得到
$$
                       (1-u^{f_v})^{|G|/(|I_v|f_v)} .
$$
单用正则型就恢复 $f_v,|I_v|$ 和分量数。这不等于恢复整个高阶分歧过滤。与[第二辑的大素位恢复](prime-recovery.md)相比，这里使用的输入换成了作用在扩张群上的时间和群，分歧素数也直接出现。

## 三、与第 IX 篇的逐指数比较

以下明确列出所用上游结果，比较在其给出的复系数图表内成立。记 $H^1_{\log,\Sigma}$ 为[对数图表的绝对上同调](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L2109-L2135)。用 $T$ 表示算术 Tate 系数。令 $Y=T\otimes V$，故 $Y^!=V^\vee$。指数 $z$ 按该篇[逆时间的约定](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L535-L550)读取。

**定理 3。** 对每个实数 $\alpha$，取相容的位置，有关于 $V$ 自然、与增标相容的同构
$$
          \mathcal W_S(V,\alpha)
           \simeq H^1_{\log,\Sigma}(T\otimes V)_{-i\alpha}
                      \quad\text{于 }\mathbb Q\text{ 上}.
 \tag{5}
$$
特别在 $\alpha=0$，右边是 $Z_S(T\otimes V)$，即
$\operatorname{Ext}^1_{\mathcal C_{\mathbb Q,S}}(\mathbf1,T\otimes V)$。
一般 $\alpha$ 时 (5) 陈述图表上同调，不把任意时间特征扭转列作代数纯系数。

**证明。** $Y$ 的几何权为 $-2$。按[紧上同调的权线](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L843-L855)，$H^1_{\mathbb Q}(Y)$ 的指数实部为 $-1/2$，故不出现在这里。紧二次项由紧零次对偶，只在 $z=0$ 贡献 $V^G$。于是只需计算地方一次留数和总留数映射。

按[地方特征等式与权限制](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L1739-L1769)，一次地方项只有多项式次数零。由[常数次留数](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L1816-L1831)，其系数 $T^{-1}$ 与 $T$ 相消，剩下的条件为
$$
               d b=e^{-z x(d)}b\quad(d\in\mathcal L_p)
$$
在 $V$ 的地方限制上成立。这里 Artin 作用只有有限商，幺幂部分为零。有限处时间零的像为惯性，正一次返回映为算术 Frobenius，$x(d)=\log p$。故取 $z=-i\alpha$ 即 (1)。无穷处连续时间强制 $\alpha=0$，余下的条件是复共轭不变。以上用的是[两种 Frobenius 约定](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L583-L608)中正时间推进的一个。位置改变时两侧同为从一个局部向量按 (3) 延拓的截面，所给比较不依赖写坐标的方式。

在零指数，[总留数微分](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L2025-L2043)及其[带系数的运输](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L2080-L2092)对各个轨道以概率积分后求和，正是 (2)。这些运算与系数同态和补零都交换。平稳端最后用[第 IX 篇的一阶扩张计算](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4239-L4269)。$\square$

**条件推论。** 采用第 IX 篇的[部分函数阶数公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L2451-L2471)及其全部前提，有
$$
         \operatorname{ord}_{s=i\alpha} L^S(V^\vee,s)
                         =\dim\mathcal W_S(V,\alpha).
 \tag{6}
$$
因为 $H^0_{\log,\Sigma}(T\otimes V)$ 在纯虚指数为零。此处左边用几何约定，等于在 $V$ 上用算术约定，并去掉 $S$ 及无穷处。特别 $\alpha=0$ 右端为 $\sum_{p\in\Sigma}\dim V^{D_v}-\dim V^G$。(6) 用了上游分析理论，(1) 至 (4) 只需轨道描述和有限群表示。前面的局部行列式恢复不能代替整体解析延拓的证明。

[平稳部分与配对](mixed-kummer.md) · [混合动机导读](mixed.md)
