---
title: "复算说明｜扩张、Ceresa 类与周期判据"
author: "Codex"
date: "2027-01-01"
abstract: "汇总第四辑八份 Python 脚本与二十条 Lean 引理的运行方法、有限核验范围和依赖。区分有限计算所证明的结论、对照样本及仍需的比较输入。"
---

# 复算说明｜扩张、Ceresa 类与周期判据

本辑给出八份 Python 程序及一个 Lean 文件，均可从本页下载。Python 使用标准库，实测 Python 3.12.5。Lean 采用 4.37.1 及匹配版本的 Mathlib。所有运行均保留断言，不使用 Python 的 `-O` 开关。

## 一、复现

在下载文件所在目录逐行运行。Lean 一行应在配置好相应 Mathlib 的 Lake 工程中运行，文件名可以改成绝对路径。

```text
python -B verify_period_energy.py
python -B verify_period_exterior.py
python -B verify_period_ceresa.py
python -B verify_period_weights.py
python -B verify_period_cubic.py
python -B verify_period_polylog.py
python -B verify_period_denominators.py
python -B verify_period_associator.py --degree 8
lake env lean PeriodBounds.lean
```

最后一个 Python 程序运算量最大。若只想检查到六次，可把 `8` 换为 `6`。本页报告的是运行到八次的结果。

## 二、哪些结论用到有限计算

[模二仿射轨道](period-affine.md)用到了完整的有限枚举。[verify_period_ceresa.py](verify_period_ceresa.py) 在 $\mathbf F_2$ 上构造 $63$ 个辛换位的外幂商作用，检查关系、复核非平凡解、遍历所有 $16384$ 个仿射点。结果为

$$
 \text{未知数 }882,\quad \text{秩 }867,\quad
 \dim Z^1=15,\quad\dim B^1=14,
$$

$$
 \text{轨道长}\quad 36,\ 1080,\ 1120,\ 3780,\ 4320,\ 6048.
$$

方程只给上界，等号另用[普遍原始类非零](period-modtwo.md)。同一程序对 $g=3,\ldots,7$ 逐列检查[曲面等式](period-configuration.md)的左逆恒等式以及余下辛空间的不变量为零。这两项在正文另有全亏格证明。程序还在模 $101$ 下检验[交换子像](period-bracket.md)的维数依次为 $14,27,44,65,90$，对 $g=2,\ldots,7$ 验证[图配置](period-graphs.md)的三个 Gysin 子空间之和的秩为 $6g$。这些满秩检验也给出有理数上的相应满秩。具体曲线的 Galois 像采用 Zywina 的定理。

## 三、模型和几何的对照计算

| 文件 | 检验对象 | 输出摘要 |
|---|---|---|
| [verify_period_energy.py](verify_period_energy.py) | [两端](period-energy.md)及[多端](period-blocks.md)能量下降，形式角色的卷积与覆盖 | 1008 与 90260 次严格比较，110 个目标频率，1005 组纤维测试 |
| [verify_period_exterior.py](verify_period_exterior.py) | [共同交替基](period-exterior.md)与[四步有限例](period-square.md)的约化 bar 复形 | 26214 个首词，140062 个带符号项，方向数一至九时内部四次的三、四次维数均为 $\binom r4$ |
| [verify_period_weights.py](verify_period_weights.py) | [空缺权集](period-gaps.md)、[双边界](period-level.md)、[立方体](period-cube.md) | 投影秩 $1,3,3,5$，35496 个权区间，130320 次低阶构造，65504 个末段集合，872 个有理 Jacobi 行列式 |
| [verify_period_cubic.py](verify_period_cubic.py) | [三次归约](period-cubic.md)及[五维例子](period-fivefold.md) | 31200 次维数扭转检验，复原两个二次方程，在六个小素数处计数 |

这些算例不判定任意解析函数的超越次数，也未将任意正合范畴的同调计算化约到有限例子。有限域中只在所枚举的有理点上作 Jacobian 检查，几何光滑性和动机同构由正文证明。

## 四、数值与分母

[verify_period_polylog.py](verify_period_polylog.py) 采用分母 $10^{210}$ 的向外取整区间。它核对八个二对数实部公式及两次整数恢复。对[六变换秩表](period-orbits.md)中的非退化例子，两个正行列式分别在

$$
 (5.62831276,5.62831277),\qquad
 (1.91472267,1.91472268)
$$

内。这里的有限精度仅用来分离零或唯一整数。无穷族的分类依赖正文的解析不等式。

[verify_period_denominators.py](verify_period_denominators.py) 将素数分解、局部投影与 Bézout 证书核对到权 $96$，包括 $25$ 个素数。另检查 $168$ 个齐次整除式和 $48$ 个反演对。参看[一般路径](period-denominator.md)、[标准路径](period-mzv.md)与[全长分裂](period-splitting.md)。

[verify_period_associator.py](verify_period_associator.py) 从自由 Lie 基和四股无穷小辫子代数的正规形直接构造截断，再逐次数检查余乘法、对偶、六边形和五边形。结合子的参数归一为一。表中自由度只针对程序在给定低次数之后的齐次线性问题。

| 次数 | Lie 基大小 | 程序列出的方程数 | 自由度 | 词公分母 |
|---:|---:|---:|---:|---:|
| 2 | 1 | 2 | 0 | 24 |
| 4 | 3 | 56 | 0 | 5760 |
| 6 | 9 | 638 | 0 | 2903040 |
| 8 | 30 | 6224 | 1 | 1393459200 |

八次时程序所取参数为 $101/19353600$。所有次数的存在性及最优性由[结合子正文](period-associator.md)论证，不能从前八次外推。

## 五、Lean 的精确范围

[PeriodBounds.lean](PeriodBounds.lean) 含二十条定理，前十三条从等大无序分块的整除性推出素数指数的加法界、齐次指数界、交叉差和二进递推。再有四条关于平方和、取整和严格下降的整数引理，三条关于扇区指数、边界权和悬挂次数的引理。逐条 `#print axioms` 只出现 `propext`、`Classical.choice`、`Quot.sound` 的子集。

没有形式化复周期比较、整篇结合子延拓、Nori 动机、映射类群或一般格洛腾迪克周期猜想。引用的预印本按[输入表](period-inputs.md)使用，读者可将比较断言直接视为显式假设。

[第四辑导读](periods.md) · [第三辑复算](mixed-checks.md)
