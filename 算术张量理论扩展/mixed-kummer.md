---
title: "标记点扩张的平稳部分与 Tate 留数"
author: "Codex"
date: "2027-01-01"
abstract: "计算时间卷积在点差扩张上的平稳空间，用地方质量和整体度数给出到算术张量曲线第 IX 篇 Tate 一阶扩张的自然同构。证明与增标、换层、迹、边界配对相容，并处理非正规中间域。"
---

# 标记点扩张的平稳部分与 Tate 留数

[一阶矩阵公式](mixed-foundations.md)在标记动机上给出一个带时间及有限群作用的扩张群。本篇将其中一个直和因子与上游[算术张量曲线第 IX 篇](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex)的联络扩张逐项对照。对照在**扩张空间**上进行。两端的纯对象、权差和范畴仍分别保留。

## 一、卷积作用与支撑

取有限 Galois 扩张 $F/\mathbb Q$，$G=\operatorname{Gal}(F/\mathbb Q)$，$n_F=|G|$。用[标记动机](marked-motives.md)的记号，令
$$
   A=\mathbf1_{\rm cyc}(-1),\qquad h=h_F^1,\qquad
   W_F=\operatorname{Ext}^1_{\mathsf{Mix}_1(\mathcal M_{\rm pt,F})}
                                      (\underline A,\underline h).
$$
这两个端点相差一个权。因而二次根在这里为零，$W_F$ 等于所有点差。更精确地，令 $X_p$ 为有理位 $p$ 在此层的紧轨道，含 $p=\infty$。记 $\mathscr M(X)$ 为有限复 Radon 测度，取代数直和。有
$$
        W_F=\ker\left(\bigoplus_p\mathscr M(X_p)
                                     \xrightarrow{\ \int 1\ }\mathbb C\right).
 \tag{1}
$$
取有限有理素数集 $S$，写 $\Sigma=S\cup\{\infty\}$，$W_{F,S}$ 为支撑在 $\Sigma$ 的子空间。$S_F,\Sigma_F$ 表示其上方的位。

来自子对象的推出给 (1) 一个左模结构，代数是
$$
 \operatorname{End}(h)=\mathcal A\otimes\mathbb C[G],\qquad
 \mathcal A=\mathbb C\delta_0\oplus C_c^\infty(\mathbb R).
$$
时间剖面 $\phi$ 作用为 $\int \phi(t)(t,1)_*\eta\,dt$，群元作用为 $(0,g)_*\eta$。这正是把点接到[有向路径](marked-cycles.md)的输入端后推前。总质量为零使末端的一次投影不再改动结果。每个单独的时间平移也作用在测度空间上，推导中无需把任意时间点质量加入 $\mathcal A$。

对 $\alpha\in\mathbb R$ 写 $W_{F,S}[\alpha]$ 表示每个光滑时间剖面的作用都是乘以 $\int \phi(t)e^{i\alpha t}\,dt$ 的共同特征空间。这个条件等价于
$$
                  (t,1)_*\eta=e^{i\alpha t}\eta\quad(t\in\mathbb R).
 \tag{2}
$$
事实上用任意连续函数测试，差是关于 $t$ 的连续函数，对所有光滑紧支撑函数积分为零。特别地，平稳部分 $W_{F,S}[0]$ 只用自对应代数中指定的时间子代数即可定义。

## 二、平稳扩张的度数公式

[第 I 篇的稳定子定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26343-L26364)给出如下轨道描述。选 $v\mid p$，记 $D_v\subset G$ 为分解群，$I_v$ 为惯性群，$\sigma_v$ 模 $I_v$ 为算术 Frobenius。$p$ 有限时，$\mathbb R\times G$ 中一点的稳定子由 $(0,I_v)$ 和 $(\log p,\sigma_v)$ 生成。因此
$$
 X_p=\coprod_{v\mid p} X_v,\quad
 X_v\simeq\mathbb R/(f_v\log p)\mathbb Z,\quad f_v=|D_v/I_v|.
 \tag{3}
$$
同构要选原点。轨道本身按 $G/D_v$ 编号。无穷处时间作用平凡，$X_v$ 为一点，分解群由复共轭生成。记 $\mu_v$ 为各个 $X_v$ 的不变概率，$d_v=[F_v:\mathbb Q_p]=|D_v|$。每个 $X_p$ 的不变概率限制在 $X_v$ 上为 $(d_v/n_F)\mu_v$。**周期用剩余次数，质量用地方次数**，二者在分歧时不同。

下文 $T$ 是第 IX 篇的算术 Tate 系数，几何权为 $-2$。$\mathcal C_{F,S_F}$ 是该篇的标记联络范畴。

**定理 1。** 有随 $S$ 和 Galois 作用相容的同构
$$
 \begin{aligned}
   W_{F,S}[0]&\xrightarrow{\ \sim\ }
        Z_{S_F}(T)\simeq
         \operatorname{Ext}^1_{\mathcal C_{F,S_F}}(\mathbf1,T),\\
          r_v&=\frac{n_F}{d_v}\eta(X_v),\qquad
          \eta=\sum_{v\in\Sigma_F}\frac{d_v}{n_F}r_v\mu_v .
 \end{aligned}
 \tag{4}
$$
全体 $W_{F,S}$ 上取质量的同一公式是分裂满射。分裂的像为平稳部分。若 $b$ 是模常数的边界值，则第 IX 篇的相对类在前的配对为
$$
               -n_F\int b\,d\eta=-\sum_v d_v b_v r_v .
 \tag{5}
$$

**证明。** 每个分量上的平稳测度唯一地是 $\mu_v$ 的倍数，故 (1) 变成 $\sum d_v r_v=0$。这是[平稳 Tate 空间与边界配对](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L2575-L2594)的公式。第二个同构是该篇的[纯端点扩张公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L4239-L4269)。增标补零，群作用置换分量，均保持给出的互逆映射。一般测度先换成各分量同质量的不变测度即得投影，(5) 直接代入。$\square$

当 $F=\mathbb Q$，$\mu_p-\mu_\infty$ 恰送到 $(1,-1)$，与[一个素数的 Kummer 归一化](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L2595-L2628)一致。任一 $\delta_x-\delta_\infty$ 取同一像，但 $\delta_x-\mu_p$ 自身给出非零且平稳像为零的扩张。两条原扩张的差可以由[非零频率](mixed-phases.md)探测。一般 $F$ 在无有限标记时还有 $|\Sigma_F|-1$ 个独立无穷方向。

**投影的范围。** 固定有限 $S$ 时，取周期 $(f_v\log p)$ 的各个区间均匀概率作卷积，再与积分为一的光滑紧支撑函数卷积。所得单个光滑剖面在每个圆上都实现平均，并在无穷处作用为恒等。全体位上不存在一个同时实现此投影的 $\mathcal A$ 元素。它的连续 Fourier 变换应在零为一，同时在 $2\pi/(f_v\log p)\to0$ 全为零。每个这样的非零频率在对应圆上都有总质量零的特征测度，矛盾。故取遍 $S$ 后的投影仍是模同态，但不来自单个时间剖面。

## 三、换层及中间域

**定理 2。** 设 $E/F$ 是两个有限 Galois 层之间的扩张，$m=[E:F]$，$m_w=[E_w:F_v]$。令 $j$ 为[逐位置均匀提升](marked-motives.md)，$t$ 为测度推前。在 (4) 的坐标中有
$$
             (jr)_w=r_v,\qquad
             (ts)_v=\frac1m\sum_{w\mid v} m_w s_w .
 \tag{6}
$$
因此 $mt$ 与第 IX 篇的迹相同，$tj=1$。对任一非正规中间域 $L=F^H$，有
$$
                (W_{F,S}[0])^H\simeq Z_{S_L}(T).
 \tag{7}
$$
这些同构与塔的传递以及归一化配对 $-{\int} b\,d\eta$ 相容。

**证明。** 均匀提升与时间作用交换。$w\mid v$ 的各分量被核群传递置换，分得的比例是 $m_w/m$，因 $d_w=m_w d_v$ 且 $\sum_{w\mid v} m_w=m$。推前则将所有质量相加，得 (6)。对照[继承单位下的拉回与迹](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L2938-L2946)及[配对伴随性](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L3071-L3099)，乘上总度数即还原未归一化的等式。一般 $H$ 的轨道正是 $L$ 的各个位。固定向量在轨道上取同一 $r$，轨道内 $d_v/n_F$ 的和是 $d_u/n_L$，其中 $u$ 为下方的位。这给出 (7)。再分组求和即验证传递性。$\square$

例如取 $L$ 由 $x^3-x+1$ 的一根生成，$F$ 为正规闭包。[第 IX 篇的三次例](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IX/paper.tex#L3208-L3250)在 $23$ 处有两个剩余次数同为一的地方，地方次数为 $1,2$。无穷处也是 $1,2$。两个有限圆的周期都是 $\log 23$，四个扩张分量的质量却是
$$
             (a/3,\ 2b/3,\ c/3,\ 2d/3),\quad a+2b+c+2d=0.
$$
$(0,0,2,-1)$ 的迹为零，取同值边界得到未归一化配对 $-6$。有理层的 $(1,-1)$ 提升成 $(1,1,-1,-1)$。分歧位的 $2$ 进入质量，未乘到留数值上。

等式 (4) 没有识别两个范畴的权。左端的权从 $2$ 到 $1$，右端从 $0$ 到 $-2$。它也不需要选定任何到 Galois 实现范畴的等价。下一篇将用同一换算处理一般 Artin 系数及非平稳指数。

[非零频率与局部因子](mixed-phases.md) · [混合动机导读](mixed.md)
