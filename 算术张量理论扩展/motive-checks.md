---
title: "算术张量循环与动机的复算说明"
author: "Codex"
date: "2027-01-01"
abstract: "列出八个标准库 Python 脚本和二十一条 Lean 代数命题的复算方法。分别说明原曲线定理、合成框架、长环公式及本辑新定义所承担的角色。"
---

# 算术张量循环与动机的复算说明

[本辑导读](motives.md)按数学问题组织正文。本文把可复算的步骤、依赖及未验证的部分分开列出。每个脚本都在本地运行过，使用固定样本或固定伪随机种子。

## 一、八个有限复算

使用 Python 3.12.5，只需标准库。将下表文件放在同一目录下运行，有几个脚本互相导入。请保留断言，不使用 `-O` 选项。

~~~sh
python -B verify_places.py
python -B verify_marked.py
python -B verify_local.py
python -B verify_slot_polynomial.py
python -B verify_support.py
python -B verify_filtration.py
python -B verify_rigid.py
python -B verify_marked_layers.py
~~~

| 文件 | 做法和本轮输出 |
|---|---|
| [verify_places.py](verify_places.py) | $S_3$ 模型中核对 21,952 次结合律，独立用分次交替型收缩 1,544 次。另有 4,400 次投影公式、2,200 次变元识别、36 个三位置投影和 180 个零质量闭合。 |
| [verify_marked.py](verify_marked.py) | 以 $\mathbb Z\times S_3$ 作用在带有扭转的离散时间圆上。175 组闭环起点和方向变换，15 组逐位置独立纤维提升。三组混合分划分别按根分离和时间差分两种方法恢复，另验 24 个总变差恒等式。另构造在五个固定周期上两种方向都不可见的非零剖面。 |
| [verify_local.py](verify_local.py) | 用有理指数权与外加的周期项，比较 3,024 个局部读数，恢复 30 个未知振幅，核对 180 个切片与惯性读数。在三个有限域的五维模型中，各选出 15 条点差直线。 |
| [verify_slot_polynomial.py](verify_slot_polynomial.py) | 在最多六轴的模型中，以置换循环展开逐角求值，与独立的叶端消元及有序闭环比较。818 组差分中 616 组用满所有轴，另验 202 组超余维消去。交换两个不对易标签后，三角形数值由 $-10$ 变为 $2$。 |
| [verify_support.py](verify_support.py) | 在有理数上求带符号的 Čech 矩阵秩。5,550 组窗口配置共用到 125,812 个字复形，缓存后为 6,884 组不同输入。检查 9,520 个最小覆盖及 19,038 份指定规则的总微分与符号。 |
| [verify_filtration.py](verify_filtration.py) | 用初等交换二群上的 Haar 平均核对 378 项惯性与频谱计算。再将一般矩阵代入后的张量按多项式系数求秩，四个互异字母、行数一至四时依次为 $1,14,23,24$。 |
| [verify_rigid.py](verify_rigid.py) | 直接追踪匹配图的路径和闭圈，在四种形式维数下作 21,504 组结合律及评价三角恒等式检查。以行列式的置换展开核对 100 个幂迹级数至十二次。 |

**标记根过滤的补充脚本。** [verify_marked_layers.py](verify_marked_layers.py) 以分划表示独立连续变量的同步复制，核对 44,168 个乘积测度分解的交集及 278 个同步分量。另检查 39,160 组水平与竖直计数、375 个 $S_3$ 树拼接矩恒等式。对总频率零、每个频率绝对值至多八的窗口，四至六位置分别有 $3281,50101,782153$ 个样本。这里使用精确有理数和组合公式。非原子测度的奇异性、一般分划的绝对连续分解及函数空间中的稠密性由[竖直](marked-radical.md)和[水平](horizontal-radical.md)两篇给出证明。

**标记测度的一个输出。** 三个离散时间圆的周期分别取 $8,11,15$。相位和群标签都保留。表中最后一列是输入加权范数，限制后总变差由直接筛出根位置分离的点组得到。

| 周期 | 顶次非零原子数 | 限制后总变差 | 全部总变差 | 输入范数 |
|---:|---:|---:|---:|---:|
| 8 | 40,896 | $133/8$ | $3163/24$ | 133 |
| 11 | 77,616 | $532/11$ | $4360/33$ | 133 |
| 15 | 144,720 | $1064/15$ | $5956/45$ | 133 |

离散圆中严格间距要多留一个格点。脚本用离散计数的概率校正，正文[一个大素位恢复定理](prime-recovery.md)用连续圆上的体积。[临界时间窗与差分](sharp-window.md)的测试取 $T=3$、$L=11$，此时无法取到距离大于 $3T$ 的根。对每个目标分划先施两次平移差分，再解出半径五的相对坐标，并逐次撤销差分。这里检验的是严格不等式内的反演，连续圆临界点的导数论证须另看证明。

另一个归一化细节在闭环的积分中。解出的那条边要使用相对概率 Haar 测度的密度。若数据存为质量，有限群上必须乘群阶。逐位置的换层试验可检出遗漏这一因子的错误。

## 二、Lean 的覆盖范围

文件为 [PlaceMotives.lean](PlaceMotives.lean)。本次使用 Lean 4.37.1 与 [Mathlib 58f6e1a](https://github.com/leanprover-community/mathlib4/tree/58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf)。在使用这一版本 Mathlib 的 Lake 项目中运行

~~~sh
lake env lean PlaceMotives.lean
~~~

文件有 21 条定理。对每一条分别执行 `#print axioms PlaceMotives.名称`，本轮列出的公理均在 `propext`、`Classical.choice`、`Quot.sound` 之内。证明中没有 `sorry` 或新增公理。

| 对应的研究稿 | 在 Lean 中核验的部分 |
|---|---|
| [地方直线](intrinsic-places.md) | `atomPair`、`detectorKills`、`detectorFormula`、`lineCriterion`。任意域上的有限指标集，非零向量满足双消去测试当且仅当为一个坐标向量或两个坐标之差的非零倍数。 |
| [权过滤](compact-motives.md) | `dropsMul`、`dropsList`、`mixedNilpotence`、`conjugateLift`。在非交换环中按投影分量计算降幅相加、混合乘积幂零和幂等提升共轭。宽度上界作为假设传入。 |
| [地方分解](local-slots.md) | `stableImage` 与 `pinCRT`。给定相应核像或拉回条件的线性分解，不含整个阿贝尔范畴中构造过滤的步骤。 |
| [路径、换向与迹](place-cycles.md) | `spliceAssoc`、`reverseTwice`、`reverseSplice`、`spliceMoment`、`cyclicTrace`。有限群卷积、乘性权与中心函数的恒等式。 |
| [闭环正则性](regular-loops.md)与[分划恢复](prime-recovery.md) | `guardDescent` 证明沿有限过滤逐次推进的单射列只能作用于零对象的加法群版本。`samePartition` 证明同样多块的有限分划间若一方细化另一方，则两者相同。 |

[单素位精确时间窗](sharp-window.md)还用到 `differenceInverse` 和 `killCompetitor`，分别验证差分跨出支撑后的求和反演、交换算子消去竞争项。`groupBudget` 验证[竖直分组](marked-radical.md)的层数计数，`treeBalance` 验证[水平树公式](horizontal-radical.md)在度数和与 Euler 等式已给定时排除环及竖直端。这里没有把整个测度空间或动机范畴形式化。

## 三、如何复查几个关键依赖

**原曲线。** [第 I 篇](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/I/paper.tex)的图闭条件、窗口、局部接触与显式公式，以及[第 IV 篇](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/IV/paper.tex)的生成系数、谱块和调和实现作为数学输入。原仿射支撑与逐边相对群要区分开。检查[多位置探针](multi-probes.md)时，可先追踪固定普通元组的读数，再核对有限列表取完备化不会添加无穷个独立图原函数。检查[统一采样](trace-localization.md)时要看常数是否对所有群型一致，尤其是消除低密度区的紧性论证。

**合成框架。** [闭支撑分离](regular-loops.md)用 [SAC I 的框架](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L5774-L5816)，[两轴判等版本](synthetic-tests.md)另用其[双切割长度](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L8823-L8860)。[活动支撑的充要判据](active-loops.md)、多轴的[分地方长度](local-slots.md)、[超余维交错消去](excess-cuts.md)与[多轴判等](synthetic-tests.md)还使用忠实长度和本仓库此前[一般图的环项公式](https://github.com/lixiang90/vibemath-NumberTheory/blob/450ce1e07b799b6ca5a5ec35c565ac871a3d135b/算术张量几何与合成算术上同调/cycle-rr.md)。后者属于本仓库的研究稿。SAC I 自身的[删点结果](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Synthetic-arithmetic-cohomology-I-Construction-and-Riemann-Roch-December-25-2026/build/main.tex#L9459-L9486)对简单环仍留有常数。

**模型内的结论。** [地方循环](place-cycles.md)对不相连的分量独立取地方，[标记循环](marked-cycles.md)在单个地方内继续保留联合测度，[连续迹类动机](trace-motives.md)只在 Galois 逆极限上允许所定义的可和竖直对角。[刚性扩张](rigid-envelope.md)的自交值是新增参数。上述脚本验证有限代数和部分组合推导，不能由此推出原始局部模型的存在、素数极限、无穷维迹的估计或所有动机对象的几何可实现性。

[本辑导读](motives.md) · [第一辑的脚本和 Lean 文件](checks.md)
