---
title: "混合动机与扩张群的复算说明"
author: "Codex"
date: "2027-01-01"
abstract: "列出第三辑六份 Python 脚本与 Lean 文件的复算步骤、覆盖范围和已知边界。区分有限实验、抽象代数证明、依赖上游的条件性结论及未决比较问题。"
---

# 混合动机与扩张群的复算说明

[第三辑导读](mixed.md)列出 25 篇研究稿。本页把可执行文件、数学依赖和未验证部分分开，便于逐项复核。文中使用复数系数，脚本在有限模型上检查公式和反例。

## 一、六份有限检查

将下表中的文件放在同一目录运行。使用 Python 3.12.5，第一份脚本需要 NumPy，本次版本为 2.0.2。其余只用标准库。最后一份复用前一份的有理数矩阵秩函数，两份需放在同一目录。保留默认断言，运行时不要加入优化选项。

```text
python -B verify_mixed_ext.py
python -B verify_mixed_places.py
python -B verify_mixed_graphs.py
python -B verify_mixed_loops.py
python -B verify_mixed_local.py
python -B verify_mixed_determinant.py
```

| 文件 | 核对内容 | 本次结果 |
|---|---|---|
| [verify_mixed_ext.py](verify_mixed_ext.py) | 用 Python 整数矩阵分别实现删指标微分与分拆乘积。核对平方为零、带符号乘积、上三角拼接和双方向消去 | 209 组三重乘积，60 组矩阵。故意删去补偿项的 60 个例子全部检出 |
| [verify_mixed_places.py](verify_mixed_places.py) | 枚举离散时间与群的稳定子商，从不动点迹算重数，与惯性不变子空间上 Frobenius 的计算对照 | 322 个重数。另查三阶互逆特征值、分歧三次例及配对 |
| [verify_mixed_graphs.py](verify_mixed_graphs.py) | 枚举至多四个水平顶点的小树和单环，逐边选保留或两个 Tate 方向，再直接剪去无标记的裸枝 | 4,853 张图，344,456 个切边配置。93,034 个可能非零的项均保持所需计数 |
| [verify_mixed_loops.py](verify_mixed_loops.py) | 用有理区间夹住代数数，检查混合指标分离、相位补偿、两个圆的选择及高价点参数界 | 19,572 个混合指标盒，10,845 个相位等式，两个返回标签，3,797 组计数 |
| [verify_mixed_local.py](verify_mixed_local.py) | 用有理消元分别求放宽前后微分、局部投影及二次比较的秩 | 648 组图，96 个非零连接。指定例子的一次群均为零，二次群均一维，二次比较为零 |
| [verify_mixed_determinant.py](verify_mixed_determinant.py) | 直接提升核向量计算连接像，再独立计算两份核、余核的行列式以及修正后的商 | 8,192 组带符号的局部模型。忽略特征值符号后，连接秩为零、一、二的配置数分别是 3,199、891、6 |

有限群脚本在 $\mathbb F_{1201}$ 中取所需单位根。群阶与模数互素，投影迹的特征标求和可由整系数的单位根关系约化，所需整数维数都严格小于模数。三循环的两个非实型可以检出只测实特征值时无法看到的反号。这里检查的是离散返回模型。

图枚举没有覆盖任意图，区间枚举只取二至五个顶点、每点七个指标。无限个区间的统一下界及无穷级数定义光滑函数的依据是[代数数范数与间隙估计](loop-synthesis.md)。[换层核](mixed-jump.md)和[光滑类维数](mixed-smoothing.md)使用代数无关族，程序没有用有限个浮点样本判断代数无关性。

## 二、Lean 的范围

下载 [MixedExt.lean](MixedExt.lean)，在带匹配 Mathlib 的 Lean 4.37.1 工程中运行以下命令。

```text
lake env lean MixedExt.lean
```

文件内的定理都在 `MixedExt` 命名空间中。可在副本末尾加 `#print axioms MixedExt.comparison`，其他定理同样检查。本次对 14 个定理逐个查看了公理依赖，只出现 Lean 中的命题外延、经典选择和商类型公理的子集。

| 组别 | 定理 | 精确覆盖范围 |
|---|---|---|
| 长正合列 | `comparison` | 假设两侧各有相应的正合片段、相容的比较、逐元素可消去性和零次双射，证明所有次数双射 |
| 复形和乘积 | `curvature`、`complex`、`leftBoundary`、`rightBoundary` | 一般非交换环中的双方向曲率、平方为零及两种乘积边界 |
| 消去构造 | `plusCommute`、`plusRestrict`、`plusEfface` | 三份直和上的作用交换、对原有子对象的限制、可分解二次元的原像 |
| 归一化 | `massInverse`、`weightedBalance`、`traceCoordinate`、`pullTrace` | 非零度数下的质量与留数、加权平衡和迹 |
| 计数 | `cutBound`、`copyIndex` | 给定损失和补回次数后的算术不等式、分次右伴随的指标界 |

一般环中的矩阵公式可用于有限直和的自对应环，在相应的源靶角中读出。Lean 尚未构造本文的全部正合范畴及其 Yoneda 群。长正合列为何存在、为什么待消去的元素可分成两个一次对应、图为何满足所需计数、上游的解析定理和全部测度论，均不在这个文件的形式化范围内。

## 三、证明的依赖和边界

1. [正合结构](mixed-foundations.md)、[二次比较](mixed-two.md)和[作用次数分解](mixed-diagonal.md)以有权的循环输入及保权分裂为前提。一般方向数的对角乘积读二次包。只有[逐地方光滑模型](quadratic-cycles.md)在本文证明该二次包等于整个根分次。
2. [切边计数](marked-powers.md)纠正了第二辑一处中间投影的逐项断言。有限无穷点集的相关测度可写成有限和，这一步限于有限层。允许加细的过滤另用[换层证明](mixed-descent.md)。
3. 标记轨道及算术联络按固定版本 [OpenAI/math](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/README.md) 引用，具体行号见各文。没有独立验证整套上游预印本。[局部条件的交替阶数](mixed-selmer.md)以其混合阶数定理为输入，未从循环计算独立推出整体解析延拓。
4. 未解决的问题包括任意高方向的非对角扩张、完整标记模型的二次包比较及素数 7 例子中第三次比较核的具体归属。本文没有给出经典混合动机、一般几何 Galois 表示或标准猜想的无条件分类。

[第三辑导读](mixed.md) · [第二辑复算](motive-checks.md) · [第一辑复算](checks.md)
