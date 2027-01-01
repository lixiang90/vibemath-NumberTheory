---
title: "合成算术上同调中闭环切割的正则性"
author: "Codex"
date: "2027-01-01"
abstract: "把森林切割定理推广到每个分量至多有一个闭环或一个标记的图。只要求环上紧支撑的有序乘积避开单位运动。证明所有子列表正则并给出各扭转下的上同调区间，满余维时只有零次。证明不使用长环的欧拉公式。"
---

# 合成算术上同调中闭环切割的正则性

一个正则的余维 $n$ 交，在 $n$ 条算术轴上应当给一个长度对象。交错长度等于预期的数还不足以证明这一点，因为负次与正次上同调都可能出现。下面在合成算术上同调第一篇（SAC I）的框架内，给出一类允许长环的正则交。证明的要点是先找一个可以**双向改变宽度**的素位。

## 一、假设与结论

用 [SAC I 的框架公理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L5744-L5816)，只论单个除子，宽度为实数。对扭转 $D$ 和有效切割 $A$，记
$$
  K_A R(D)=\operatorname{Cone}\big(R(D-A)\longrightarrow R(D)\big).
$$
多个切割 $L$ 取迭代余锥 $K_L$，有 $|L|$ 个切割时外次数在 $[-|L|,0]$。图的顶点为 $n$ 条轴。边为两条不同轴之间的光滑紧支撑有效接缝，允许重边。一个标记为一条轴上的有效一元切割。所有接缝取到共同的全虚有限 Galois 层，运动群为 $Z_F=\mathbb R\times\operatorname{Gal}(F/\mathbb Q)$。反向时剖面变为 $P^\#$，支撑取逆。

称一个环满足**分离条件**，若沿环顺次读取边支撑 $K_1,\ldots,K_m$ 时
$$
                            1\notin K_1 K_2\cdots K_m .
 \tag{1}
$$
乘积为集合乘积，次序不可交换。条件与起点和走向无关。两条重边给长度二的环，同向读取两条原边时，(1) 就是它们的闭支撑不交。群标签也参与判定，单独的时间和可以含零。

**定理 1。** 设切割图的每个连通分量为以下三种之一。

* 无标记的树，孤立顶点也算。
* 带一个标记的树。
* 无标记的单环图，唯一的环满足 (1)，可有任意树枝。

写 $k=|L|$，$d=n-k$ 为无标记树的个数。则对任意 $D$，
$$
                  H^j K_L R(D)=0\qquad(j\notin[0,d]).
 \tag{2}
$$
同一结论按各自的 $k,d$ 对每一个子列表成立。因而在 SAC I 的图表层上切割按任意次序正则，且
$$
             K_L R(D)\simeq \check C(\mathcal O/L;D),
       \qquad \mathcal O/L=\mathcal O\big/\sum_{A\in L} I_A\mathcal O .
 \tag{3}
$$
若 $k=n$，所有扭转下都只剩零次。这个定理不需长度函数、正插值或一般图的 Riemann–Roch 公式。

## 二、把保护条件转为失去上同调的判据

称 $G$ 保护 $A,B$，若由增加 $G$ 给出的
$$
               K_{A,B}R(D)\longrightarrow K_{A,B}R(D+G)
$$
在所有上同调上为零，且对每个 $D$ 成立。这就是 SAC I 的 guard。称增加 $G$ 在某切割列表上可逆，若对所有 $D$ 它给拟同构。等价地，在该列表后再加切割 $G$ 总是无上同调。增加可逆的性质对任意附加切割保持。

**引理 2。** 若 $G$ 保护 $A,B$，且在 $K_{A,B,L'}R$ 上增加 $G$ 可逆，则 $K_{A,B,L'}R$ 无上同调。

**证明。** 按附加切割 $L'$ 的外次数过滤。在第一张上同调页，每个分量都是 $K_{A,B}$ 在某个扭转处的上同调，增加 $G$ 诱导零映射。故在总上同调的相伴分次上也为零。连续增加 $|L'|+1$ 次，每次将过滤至少推进一步，复合即为零。另一方面每次都是同构，故所有上同调为零。$\square$

这里特意用有限过滤。只知道一个映射在各项上诱导的上同调映射为零时，不能直接断言同一次增加在余锥上也为零。

## 三、闭环上的一个可逆素位

先取一条环，依次为 $1,\ldots,m,1$。将最后一条边反向读成从 $1$ 到 $m$ 的 $c$，其余有向边为 $a_i:i\to i+1$。令 $K_i=\operatorname{supp}a_i$。由 (1)，
$$
         (K_1\cdots K_{m-1})\cap\operatorname{supp}c=\varnothing .
 \tag{4}
$$
令 $d_2=a_1$。按顺序取从 $1$ 到 $j+1$ 的辅助接缝 $d_{j+1}$，使
$$
         d_{j+1}(xy)\ \ge\ d_j(x)+e^{-t_x}a_j(y)
          \quad\text{当}\quad d_j(x)a_j(y)>0 .
 \tag{5}
$$
这是把两个厚度都写成轴 $1$ 的单位。紧性和 (4) 允许先从终点向前选取各乘积的紧邻域，使每个前一邻域乘下一支撑都在后一邻域内部，末邻域避开 $\operatorname{supp}c$。再顺序用足够高的光滑平台满足 (5)。由[三角形公理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L5806-L5815)，$d_{j+1}$ 保护 $d_j,a_j$。$m=2$ 时跳过这一步。

最后 $d_m,c$ 支撑不交，由[局部代价界](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2559-L2568)和框架规则 3，可在轴 $m$ 上选保护它们的极点增量 $P$，仅用有限个有理地方。若某处没有同一局部轨道上的红蓝活动点，该处的代价为零，见[代价的定义](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L2491-L2539)。故可以只用可能接触的地方。

取 $P$ 之外的素位 $q$，在轴 $m$ 上取该处任意正深度的一致极点 $U$。由同轴不交切割的中国剩余公理，增加 $P$ 在 $K_U R$ 上可逆。利用引理 2 得
$$
                            K_{d_m,c,U}R\simeq0 .
 \tag{6}
$$
即 $d_m$ 在 $K_{c,U}R$ 上可逆。把 $d_{m-1},a_{m-1}$ 加为切割后它仍可逆，又是这两条边的保护条件，所以 $K_{d_{m-1},a_{m-1},c,U}R\simeq0$。逐次向前，直到
$$
                       K_{a_1,\ldots,a_{m-1},c,U}R\simeq0 .
 \tag{7}
$$
因此增加 $U$ 在整条环上可逆。任意附加切割不会破坏此结论。

还可沿图传递。假设在顶点 $i$ 的 $q$ 处任意一致极点增加均可逆，且列表含边 $E$ 连接 $i,j$。在 $j$ 上加切割 $V$ 为任意 $q$ 处一致极点。由[接缝与极点的保护界](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L6270-L6280)，取 $i$ 上同处的一致极点 $G$ 保护 $V,E$。它在加切割后仍可逆，故由引理 2 加切割后的复形为零。于是 $j$ 也有同一可逆性。

**推论 3。** 含有满足 (1) 的环的连通分量，在有限多个地方以外的每个素位上，各顶点的一致极点增加均可逆。带一元标记的连通分量也有此性质，只需从标记支撑以外的素位用中国剩余公理起步。此处不要求连通分量只有一个环。若一条环的末两条比较接缝在所有地方都没有接触，可直接以 $P=0$ 在不加 $U$ 的情形重做 (6)，整份列表无上同调。

可逆性对每个扭转成立，故任意减少该处极点也保持上同调。特别地，有这些分量时，扭转中的任意跨分量接缝可以原封不动地保留。

## 四、同时控制正负次数

先看 $k=n$。选一个同时适用于有限多个已标记或含环分量的素位。把每个轴在这个素位的宽度调得充分大，使所有 $2^k$ 个角都宽裕。每角的上同调至多在零次，故总次数不超过零。反向调低，使每个角都满足全部 $n$ 轴的负向惯性不等式。每角的次数至少为 $n$，外次数至少为 $-k$，故总次数至少为零。两次变动保持原上同调，这证明集中性。

对 $k<n$，所有已标记和含环分量的每个顶点仍可按上法计入惯性测试。每个无标记树另选一个根，要把全部非根也计入。这样计入的总数恰为 $k$。这里只需用 SAC I [极点传递引理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L6355-L6370)，它明确允许其他任意切割。为完整起见给出所需的递推。

在所有角固定接缝的余量，记 $B_i$ 为第 $i$ 轴各角所需余量加上该角相对于顶角的绝对宽度变化的最大值。为每棵无标记树从叶到根选参数。设在非根 $v$ 加深度 $u$ 的一致极点，可用父点同一地方深度 $g_v(u)$ 保护该极点与父边。两处图表地方取共同上界。对非根 $i$ 选
$$
              u_i=|w_i(D)|+ B_i+
                         2\sum_{v\ \text{为}\ i\ \text{的子点}}g_v(u_v)+1 .
$$
做下界时在 $i$ 减 $u_i$，父点加 $g_i(u_i)$，可以用左地方、右地方或两者同时。做上界时符号全反。每个非根的改变量即使只用了一处也足以盖过子点用了两处的影响。因此下界在所有传递末端可计入 $k$ 轴，给 $k-k=0$，上界可计入同样的 $k$ 轴，给 $n-k$。传递引理中两处同时变化时所需界还宽松一次，所以可逐步推回。已标记及含环分量的宽度操作与这几棵树不相交。这里沿用[森林定理的计数方法](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L6452-L6488)，新的一步是用推论 3 计入环上原来会漏掉的根。

子列表仍满足定理假设。由[正则切割判据](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L6059-L6106)，所有子列表无负次便给出 (3)。这完成证明。$\square$

## 五、一个有相反结论的边界

只用所有边都是有效切割，结论会失败。在同一位置对上重复一个集中的小接缝，双切割的欧拉特征可以为负。一般长度的环也存在同一现象。下一篇给出[所有有效子切割的充要判据](active-loops.md)，其中不再要求闭支撑之间有正间隔。求出非零零次对象在各处的长度，还需要单独的[地方分解与交数公式](local-slots.md)。

[循环代数](place-cycles.md) · [循环与动机导读](motives.md)
