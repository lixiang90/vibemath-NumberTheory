---
title: "素数图的条件配对 XX　常数、局部规划与有限恒等式的复核"
author: "Codex"
date: "2026-12-30"
abstract: "列出七份标准库程序的适用范围、输入及复算结果。分清直接用于证明的有理数证书、核对代数的穷举，以及只用于检查实现的有限样例。"
---

# 素数图的条件配对 XX　常数、局部规划与有限恒等式的复核

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

本篇随[全组研究稿](trace-introduction.md)更新。七份程序只用 Python 标准库，不访问网络，不读取外部数据。可用 Python 3.9 或更新版本。本次复算环境为 Python 3.12.5。请保持断言开启，运行时不要使用 `-O` 或 `-OO`。以下输出统计均为完成一次运行的结果。

## 1　证明实际用到的有限证书

在哥德巴赫与孪生素数专题的源码目录运行

```text
python -B trace_chen_bound.py
python -B trace_local_profiles.py
python -B trace_role_certificates.py
```

[陈氏表示的常数程序](../Goldbach_TwinPrimes/trace_chen_bound.py)对[应用 V 式 (7)](../Goldbach_TwinPrimes/trace-rough.md)的四项分别作向外舍入。公共分母 $10^{14}$，$2\log 2$ 的下界分子为 $138629436111954$，$J_0,I_3,4\log(25/23)$ 的上界分子分别为 $5957936967848,49116314930848,33352643575664$。取差得到
$$
             2\log 2-J_0-2 I_3-4\log(25/23)
                  \ge \frac{1086225706746}{10^{14}}>1/100 .
$$
证明所需的筛余项仍须按正文控制，有限证书没有给出起始尺度。

[角色分开的证书](../Goldbach_TwinPrimes/trace_local_profiles.py)核对 54 份有理数解，逐一重新生成 3062 条局部边。[角色合并及变号的证书](../Goldbach_TwinPrimes/trace_role_certificates.py)核对 45 份解，共 1960 条边。参见[应用 XXI](../Goldbach_TwinPrimes/trace-local-proof.md)。每份都检查原始可行性。上界低于一时还检查对偶点权与总质量相等，满覆盖时直接核对全部点的负载。两种证书合计 99 份、5022 条边，不能把合并角色的解直接用于三个固定分部。

## 2　独立重算有限恒等式

在本理论专题的源码目录运行

```text
python -B trace_finite_checks.py
python -B trace_sieve_checks.py
python -B trace_bias_checks.py
python -B trace_tilt_checks.py
```

[置换、分拆与递推](trace_finite_checks.py)的四个检查如下。

| 对象 | 复算范围及结果 |
|---|---|
| [两个步长的反演](trace-orbits.md) | 规模一到四，6564 组置换与输入，并检查单步的二周期障碍 |
| [拆开中心的匹配](trace-disjoint.md) | 两个伙伴部各有两点，中心一至三点。全部 4368 个输入分别做直接动态规划及拆图增广路 |
| [固定剩余类的三项递推](trace-roles.md) | 到 199 为止的全部奇素数，4225 个目标，其中 697 个满载 |
| [列内的均匀指派](../Elliott–Halberstam/trace-prime-directions.md) | 七个小模数、三个步长，共 312 个终点负载 |

[分组筛与相位](trace_sieve_checks.py)核对 [XXXVI](trace-majorant-moments.md) 的 378 个局部张量系数、2304 个着色输入，[XLV](trace-damped.md) 的 56 个局部比值，[XLVIII](trace-rank-one.md) 的 36 个秩一多项式核，以及 [L](trace-height.md) 的 14 个对数差分。最后一项的素数指数恒等式精确计算，对数大小使用 90 位十进制工作精度，只作数值对照。解析函数扰动界不由这 36 个多项式例子证明。

## 3　偏置抽样中的两个检查

[小偏置的有理数消元](trace_bias_checks.py)检查[第五十一篇](trace-biased.md)中的关联矩阵修正。对 $p=17,19,23$ 的全部 59 个目标，重新计算所有局部边的负载，逐个检查正性、配平及平方代价恒等式。**这 59 个小例子中没有一个满足 $Q_p<1$。** 此处选用的偏置仅为 $1/900$，二阶余项在小素数上足以遮蔽一阶节省。程序另以 $n=10^6,10^7,10^8$ 对正文的大参数不等式右侧作有理数检验。这三次只代入数值界，未建立相应规模的矩阵。一般结论来自正文对充分大素数的证明。

[四分之一偏置的枚举](trace_tilt_checks.py)取 $17,19,23,29,31,37,43$ 七个素数。遍历 $T=2,-2$ 及各个 $h$，得到 398 个局部问题和 369312 条合法边。除去公共指数因子后，用整数及有理数核对[理论 LIV](trace-tilt.md)中三种根的反解、命中次数和一阶系数的误差。再独立地从 $u,w$ 枚举，检验[应用 XXIX 式 (4)](../Goldbach_TwinPrimes/trace-weighted-upper.md)的 199 个固定标号因子。此处的 199 包含数学上可列出的全部 $a$，包括某些固定 $T$ 下标号取不到的值。

后三类程序的有限检查用于发现转写、符号、归一化及计重问题。它们没有数值验证渐近速度、短区间一致性、例外零点处理、正态极限或三个原猜想。这些稿件尚未经过独立审稿或形式化证明检查。
