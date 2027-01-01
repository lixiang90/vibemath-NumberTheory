---
title: "合成切割对象的地方投影与零维循环类"
author: "Codex"
date: "2027-01-01"
abstract: "对由正则闭环与带极点标记树组成的满余维切割，构造在所有扭转上自然的逐分量地方直和分解。以两个方向的极点增加给出投影的核与像，证明每一项的长度恰为算术张量循环交积的对应地方系数。"
---

# 合成切割对象的地方投影与零维循环类

[分地方迹](place-traces.md)把一个环的交数按地方展开。这些数能否成为合成算术上同调中实际对象的长度？本篇在有限 Galois 层的正则交上给出肯定答案。即使同一个素数在几个连通分量中出现，这些分量也能各自选地方。

SAC I 已经在横向模型的接触对象 $J_D(P,Q)$ 上证明[局部长度公式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L19724-L19739)和[地方直和分解](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L21777-L21809)，还给出了[任意扭转处的双切割总长度](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L8823-L8860)。以下直接处理框架中的多轴迭代余锥，允许任意长环、树枝和非矩形扭转。我们的标号保留有理地方，未进一步区分同一有理地方以上的所有数域位置。

## 一、主要结论

用[活动支撑判据](active-loops.md)的长度和环公式假设。固定 $n$ 条轴，$L$ 由 $n$ 个有效切割组成，每个连通分量 $C$ 是下列两种之一。

* 一棵树，在根处有一个覆盖有理地方 $v_C$ 的一致极点切割，质量为 $s_C>0$。
* 一个单环图。各边为光滑紧支撑接缝，沿环顺次读取的各活动集乘积不含单位。允许两条重边。

所有树枝也取光滑紧支撑有效边。令
$$
 V_L(D)=H^0 K_L R(D).
$$
这是随扭转变化的对象，其他上同调均为零。每条树枝从子点指向父点，朝唯一的环或标记。令 $c_C$ 为所有树枝在此方向上的 $\mu$ 之积。若有环，令 $P_C$ 为沿环的有序卷积。置
$$
 t_C(v)=
 \begin{cases}
      s_C\,\mathbf1_{v=v_C},& \text{带标记树},\\
      \tau_v(P_C),&\text{单环分量}.
 \end{cases}
 \tag{1}
$$

**定理 1。** 有自然的有限直和分解
$$
   V_L(D)=\bigoplus_{\mathbf v}V_{L,\mathbf v}(D),\qquad
          \ell V_{L,\mathbf v}(D)
                  =\lambda\prod_C c_C\,t_C(v(C)).
 \tag{2}
$$
$\mathbf v$ 为每个连通分量指定一个有理地方。所有扭转增加都保持该分解。对一个分量内任一顶点和一个素数 $p$，在此顶点记覆盖 $p$ 的深度 $a$ 的一致极点为 $U$。取 $a$ 充分大，有
$$
 \begin{aligned}
   \bigoplus_{v(C)=p} V_{L,\mathbf v}(D)
       &=\ker\big(V_L(D)\to V_L(D+U)\big),\\
   \bigoplus_{v(C)\ne p} V_{L,\mathbf v}(D)
       &=\operatorname{im}\big(V_L(D-U)\to V_L(D)\big).
 \end{aligned}
 \tag{3}
$$
深度可与 $D$ 无关。所有有限位补空间的交给无穷位。因而这些投影与用来证明它们存在的高层、顺序及分量中选取的顶点无关。

右侧的 $\lambda$ 为单位矩形的截面长度，[SAC I 的算术实现](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L35903-L35925)取一。若把标记切割送到 $s_C d_{v_C}$，边送到 $G(a)$，设 $Z_L$ 是它们在[循环代数](place-cycles.md)内的交积，则
$$
          Z_L=\frac{1}{\lambda}
            \sum_{\mathbf v}\ell V_{L,\mathbf v}(D)
                      \prod_C\prod_{i\in C}d_{v(C),i}.
 \tag{4}
$$
这是一条保留每个分量地方的等式。仅对两侧取总次数会失去 (3) 的信息。

## 二、一个关于平移的分解引理

在一个阿贝尔范畴的扭转图中，固定极点增加 $T$，记 $F[a](D)=F(D+aT)$，$a$ 为整数。本节的方括号只指改变扭转。若 $F\to F[N]$ 恒为零，称 $F$ 被某次增加消去。若 $F\to F[1]$ 可逆，称增加在它上面可逆。

**引理 2。** 设 $F$ 有有限过滤，每个商或者被某次增加消去，或者增加可逆。则 $F=N_F\oplus I_F$，前者被某次增加消去，后者增加可逆。分解自然、正合，并由 (3) 的核与像给出。对若干交换的平移，所得投影两两交换。

**证明。** 两类各自对扩张封闭。第一类用两次指数之和，第二类由短正合列立即得出。两类之间两个方向的态射都为零，因为平移的自然性可将一次足够长的零增加与一个同构比较。

用过滤长度归纳。设倒数第二项已写成 $N\oplus I$。若末商被某次增加消去，$F/I$ 也被某次增加消去。于是充分长的向前映射 $F\to F[a]$ 经过 $I[a]$，再用 $I[a]\simeq I$ 得到 $I$ 的收缩。其核即所需另一项。若末商增加可逆，$F/N$ 也增加可逆。充分长的 $F[-a]\to F$ 经过 $(F/N)[-a]$，用 $F/N\simeq(F/N)[-a]$ 即得截面。这样得到分解。两个方向均无态射给出自然性，短正合列逐项分解给出正合性。一个平移的投影与其他平移相容，再用自然性即知投影交换。$\square$

## 三、有限层上把不同素位分开

给定原全虚 Galois 层 $F$。用 $T$ 界住每个环上时间绝对值之和，令 $S$ 包含 $\log p\le T$ 的所有素数和在 $F$ 中分歧的所有素数。在有正厚度返回的环上，有限地方必在 $S$ 中。因为其他素位只有时间零可用，在原层上惯性又平凡，这将是被排除的活动单位返回。

**引理 3。** 可一次性上提到一个有限 Galois 层 $F'$，使每条环上的每个剖面按单个 $F'$ 群标签拆开后，每组标签的活动乘积至多在一个有理地方有返回。若在有限位有返回，标签乘积必为非单位。

**证明。** 对 $p\in S$，取一个有限 Galois 局部扩张 $M_p/\mathbb Q_p$，包含 $F$ 在 $p$ 的一个完备化和一个次数大于 $T/\log p$ 的非分歧扩张。可直接取两者的合成。选全实 Galois 扩张 $E_p/\mathbb Q$，使其在 $p$ 的完备化为 $M_p$，在 $S\setminus\{p\}$ 的每个素数处完全分裂。

说明这一选择。取 $M_p$ 的本原元的首一最小多项式。在其余指定素位及实处，取同次、互异线性因子完全分裂的首一多项式。由[弱逼近定理](https://math.mit.edu/classes/18.785/2021fa/LectureNotes8.pdf#page=3)同时逼近系数。在 $p$ 处由 [Krasner 引理与根的连续性](https://math.mit.edu/classes/18.785/2021fa/LectureNotes11.pdf#page=5)保持分裂域，其他素位由单根提升保持完全分裂，实处仍有全部互异实根。取所得有理多项式的分裂域。由于局部域是正规扩张，在选定代数闭包内包含所需的各共轭完备化。

令 $F'$ 为 $F$ 和各 $E_p$ 的合成。不要求这些域线性无交。对一组标签，按环向的乘积记为 $y$。若在素位 $p$ 返回，时间为 $j\log p$。按[标记点的分解群与惯性比较](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26343-L26364)，在 $j\ne0$ 时它在 $E_p$ 的上述非分歧扩张上必有非平凡作用，因为 $0<|j|< [\text{所选非分歧扩张}:\mathbb Q_p]$。若 $j=0$，$y$ 在 $F$ 上必非平凡，否则是原活动单位返回。因 $M_p$ 包含原完备化，它在 $E_p$ 上仍非平凡。另一方面，在所有 $E_q$、$q\ne p$ 上它都平凡。若在无穷位返回，因所有 $E_p$ 全实，它在每个 $E_p$ 上都平凡。这些条件互斥。

新引入的分歧素数不会增加候选地方。在 $S$ 以外只可能是零时间，投到原层仍是单位。证毕。$\square$

这里只检测整个环的乘积。各条边本身的群标签无需分别来自一个局部分解群。

## 四、单一标签组合的消去与可逆性

先在引理 3 所得的层上，每条环边只保留一个群标签。称某处可能返回，是指有一组正厚度点，其有序乘积固定该处的某个标记点。这个条件可直接在该有限层用 Frobenius 陪集、惯性和实处共轭读取。

**引理 4。** 在这一份列表上，对一个单环分量有如下结论。

1. 一个地方没有可能返回时，该处任意一致极点增加在该分量的任一顶点上可逆。
2. 若只在一个有限位 $p$ 可能返回，则在该分量任一顶点，充分深的一致 $p$ 极点增加消去整个对象，深度可对所有扭转共用。

**证明。** 先设每条环边的闭支撑乘积避开单位，且在待考察的地方连闭支撑乘积也没有返回。按[正则性证明第三节](regular-loops.md)构造沿路径的辅助接缝。这里还可要求末段辅助支撑和闭合边在该处没有同轨道接触。理由是在共同有界时间范围内，接触条件是闭条件。有限位只有有限个时间和有限群标签，无穷位用单位和复共轭两种标签。在乘积紧集上可缩小各邻域而保留不接触。由[局部代价的定义](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2491-L2540)，末段保护条件可避开该处，故极点增加可逆，并沿边传递到各顶点。

对一般的活动不返回，使用[活动支撑判据第三节](active-loops.md)的内侧近似。需要确保近似后闭支撑也避开待查的返回。对固定群标签，有限处要求时间和等于指定的 $j\log p$，和为常数的解空间到每个坐标的投影仍是开映射。无穷处只要求标签，时间可自由变化。故若在各支撑的内部有这样的组合，就可在活动集中找到同类组合。于是内侧近似满足前一段的条件。原复形和增加后的复形同时用[长度连续性引理](active-loops.md)逼近。两条竖向比较的余锥上同调总长度趋零，近似对象之间的增加可逆，因此原增加的余锥长度也为零。此为第一条。

若只在 $p$ 可能返回且确有返回，环标签乘积非单位，故原闭支撑已经满足分离条件。以环上任一顶点作为闭合端，存在有限支撑的极点保护条件 $P$ 消去整份列表。具体地，三角形保护给出
$$
       I_{d_{j+1}}\mathcal O\subset
                    I_{d_j}\mathcal O+I_{a_j}\mathcal O,\qquad
       I_P\mathcal O\subset I_{d_m}\mathcal O+I_c\mathcal O .
$$
前者是两条树边，后者是两条支撑不交的重边，均正则。故由 [SAC I 的关联与限制命题](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L6130-L6160)，合并这些包含式，$P$ 在环商层上为零，并在全部附加切割后仍消去上同调。扩大到各有理地方的一致深度。除 $p$ 外的增加由第一条可逆，故单独的 $p$ 增加已为零。传给相邻顶点时，若 $U$ 是现有的消去极点，取该边和 $U$ 的同处保护条件 $G$，则 $I_G\mathcal O\subset I_U\mathcal O+I_E\mathcal O$。这一步可先沿用环商层上的整个 $P$，对其各处分别传递后相加，再消去可逆的其他地方。也可由第一条在所有扭转上的可逆性局部化到商层，再只传递 $p$。沿树枝归纳得证。$\square$

对带标记树有相同结论。根上的标记本身消去商层，其他地方用中国剩余公理，沿边传递即可。

## 五、求和与长度

若把一条边 $a$ 分成 $b+c$，对其他切割记 $Y$，有余锥的自然三角
$$
                K_bY(D-c)\longrightarrow K_{b+c}Y(D)
                    \longrightarrow K_cY(D)\longrightarrow K_bY(D-c)[1].
$$
这里 $[1]$ 是复形平移。满余维和活动分离使三个对象都只在零次。因此每一步给短正合列，且对所有扭转自然。把各环边按高层标签分开，得到以引理 4 的对象为商的有限过滤。每个分量要么指定一个有限素数，要么对所有有限位增加都可逆。对每个素数和每个选定顶点使用引理 2。交换的投影给出 (3)，也给出同时分解。换顶点所得投影在每个过滤商上的取值相同。两者交换，故一方为一而另一方为零的交叉部分的每个过滤商都为零。于是投影相等。式 (3) 也使分解独立于辅助层。

还需核对长度。对任意一组细分标签，把环公式取 $n$ 次混合差分。每个差分都要占用一个余维，恰好用尽。树枝从叶端依次贡献指向父点的 $\mu$，因为叶的位置只能由这一边的单点项填充。标记给 $s_C$。每个环由[整环差分公式](active-loops.md)给 $\mu(P_C)+\nu(P_C)-\operatorname{Tr}A(P_C)$。不同分量独立相乘，基底扭转的边或一元部分再没有空位可用。故长度为
$$
                 \lambda\prod_C c_C
                  \prod_{\text{标记树 }C}s_C
                  \prod_{\text{单环 }C}\tau(P_C) .
 \tag{5}
$$

对于活动分离的非负剖面，$P_C(1)=0$，各地方项均为非负的直接接触积分。闭支撑分离时见[分地方迹定理](place-traces.md)。一般时取内侧近似，有限层上有限处只涉及有限多个时间与标签，零时间的减项为零。无穷处在单位附近至多有常数倍 $|t|^{-1}$ 的密度，沿单位标签的光滑卷积在零处取零，近似卷积的一阶导数一致有界，故可受控收敛。这里使用[有限层接触测度](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex#L26238-L26265)及 [SAC I 的无穷位核](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L8490-L8496)。卷积在某点为正要求存在正厚度的乘积分解。由引理 3，每个细分环在 (5) 中只有所指定的地方能贡献。没有返回时商对象长度为零，故对象为零。

最后对原有限过滤施各地方投影。由正合性长度逐项相加，由卷积与 $\tau_v$ 的线性，恰好恢复 (1) 各地方的值。这证明 (2)，再由[单环交积规则](place-cycles.md)得到 (4)。$\square$

## 六、一个区别

取[两个惰性素数的三角形](place-traces.md)，归一化后两环的次数各为一。式 (2) 给合成切割对象只有一个非零地方组合 $(2,3)$，长度为 $\lambda$。同样的六边条件若要求在算术张量曲线的同一仿射测试上联合满足，得到的是空支撑。合成切割可以保留两个独立分量的地方，二者在这个例子中可以直接区分。

[闭环正则性](regular-loops.md) · [活动支撑判据](active-loops.md) · [逐地方零维检验](cycle-detection.md) · [循环与动机导读](motives.md)
