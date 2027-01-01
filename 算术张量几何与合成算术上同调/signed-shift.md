---
title: "带符号的模数平均 III　小位移的短约数相关"
author: "Codex"
date: "2027-01-01"
abstract: "以 Tao–Teräväinen 的定量两点相关为输入，通过平方因子展开、截断与区间逼近，控制含有移动切口的 Möbius 余项。给出全部小位移共用的尺度例外集。"
---

# 带符号的模数平均 III　小位移的短约数相关

[模数分段矩阵](../Elliott–Halberstam/signed-matrix.md)在每个尺度、每个目标上允许少数模数段例外。本篇改用 [Tao–Teräväinen 预印本 v2 定理 3.1(ii)](https://arxiv.org/pdf/2512.01739v2#page=24) 及其中的式 (3.4)，对小位移、靠近上端的指定模数段给出一致估计。代价是去掉一小组尺度。以下对数幂常数均取很小，未作优化。

## 1　结论

记 $L_X=\log X$，$\sqrt X\le x\le X$，$T=4x$。用[第一篇](signed-identity.md)的 $G_s,H_s$，允许 $0\le s\le\delta\log L_X$，即 $e^s\le L_X^\delta$。常数 $\delta>0$ 将由外部定理确定。

**定理 1。** 有绝对 $\delta>0$，除去满足
$$
            \frac1{\log X}\int_{\mathcal E_X}\frac{dx}x
                                    \ll L_X^{-\delta}
$$
的尺度，以下估计同时成立。$F_1,F_2$ 可各自为 $G_s,H_s$ 之一，参数允许不同。对任一实区间 $J\subset[x/3,3x]$ 和整数 $|h_1|,|h_2|\le L_X^{30\delta}$，$h_1\ne h_2$，
$$
           \left|\sum_{u\in J}F_1(u+h_1)F_2(u+h_2)\right|
                                    \ll x L_X^{-\delta}.             \tag{1}
$$
这里允许把函数定义延伸到 $[x/4,4x]$，所有分解使用相同的 $T$。结论也适用于两个截断的差。没有对 $h_1,h_2$ 求平均。

## 2　把外部结果放在同一尺度上

取 $\lambda(n)=(-1)^{\Omega(n)}$。由[上一组第三篇第 4 节](bridge-correlation.md)中的非拟装估计，直接对 $\lambda$ 使用上述定理。选择 $0<\delta<1/2000$ 充分小，使在 $N\in[\sqrt X,X]$ 除对数测度比例 $O(L_X^{-1000\delta})$ 的尺度外，同时有
$$
 \left|\sum_{\substack{N<n\le2N\\n\equiv b\bmod r}}
                   \lambda(n+h_1)\lambda(n+h_2)\right|
                     \ll (N/r)L_X^{-1000\delta}                     \tag{2}
$$
于上述所有位移及 $r\le L_X^{40\delta}$ 的所有类。原文中可取参数为 $L_X^{b_0}$，其中 $b_0>0$ 固定充分小，再令 $1000\delta$ 小于相应的节约指数。

对一个 $x$，将 $[x/3,3x]$ 用间距 $xL_X^{-60\delta}$ 的网格覆盖，加上端点。对每一网格点 $y$，以 $y/2^k$ 为起点，$1\le k\le\lceil 70\delta\log_2 L_X\rceil+4$，其中 $\log_2$ 指以二为底。可先删去 $x<100\sqrt X L_X^{70\delta}$ 及 $x>X/4$，其对数测度比例为 $O(\log L_X/L_X)$。剩下的所有起点都在 (2) 范围内。每个起点为 $x$ 的固定倍数，按网格及 $k$ 取例外集的并仍在定理 1 的预算内。

对每个 $y$ 的这些倍长区间求和，未覆盖的起始段长度 $O(xL_X^{-70\delta})$。由两个前缀作差和网格间的整数计数，(2) 左侧改成任一子区间上的和后，统一得到 $O(xL_X^{-60\delta})$。只用倍长区间之差也可避免在很小正整数上给负位移的函数赋值。此处不再要求保留 $1/r$。

## 3　平方因子不作独立性假设

对 $v\mid n$ 有
$$
 \mu(n/v)=\lambda(n)\lambda(v)\sum_{d^2\mid n/v}\mu(d).
$$
将 $F(n)$ 中各短约数的平方因子和截到 $d\le D=L_X^{8\delta}$，得 $\widetilde F(n)$。每项为
$$
     \lambda(n)\lambda(v)\mu(d)\,\mathbf1_{vd^2\mid n}
                          U_i(\log(n/(Yv))),
$$
其中 $U_i$ 为[内积篇](signed-gram.md)的两个核。对任一固定 $v$，
$$
 \sum_{\substack{n\le4x\\v\mid n}}
       \left(\sum_{\substack{d>D\\d^2\mid n/v}}1\right)^2
   \le \frac{4x}v\sum_{d,e>D}\frac1{[d,e]_{\rm lcm}^2}
   \ll \frac{x}{vD}.
$$
末步写 $d=ga,e=gb$，按 $g>D$ 与 $g\le D$ 分开，后一段用 $\sum_{a>D/g}a^{-2}\ll g/D$。用三角不等式对 $v\le L_X^\delta$ 求和，得
$$
     \|F-\widetilde F\|_2
               \ll \sqrt x(1+\log L_X)L_X^{-7\delta/2}.
$$
第 2 篇的证明只需要 $n/T$ 介于两个固定正常数之间，故在扩大的区间上仍有 $\|F\|_2\ll\sqrt{x(1+\log L_X)}$。替换两个因子的损失在 (1) 所允许的误差内。

每端至多 $L_X^{9\delta}$ 项。两端同余条件相容时得到一个模数至多 $L_X^{34\delta}$ 的类。这在 (2) 允许的范围内。各权乘积的上确界和变差合计 $O((1+\log L_X)^2)$。对每项分部求和后，全部代价至多
$$
         O\left(x L_X^{-60\delta+18\delta}(1+\log L_X)^2\right).
$$
这证明 (1)。这里切口 $s$ 的一致性来自区间最大值和总变差界，不需要再对所有实数 $s$ 取例外集的并。

## 4　直接使用

在 (1) 中取 $h_1=0,h_2=2$。由[剩余类第一篇式 (6)](../Elliott–Halberstam/signed-local.md)，对全部 $4\le j,k,\ j+1,k+1\le\delta\log L_X$，各方向分别有
$$
   \sum_{q\in\mathcal Q_j}\mu(q)\Delta_{J,q}(J_k^{\rm band};t)
                                  \ll x L_X^{-\delta}.
$$
$J_k^{\rm band}$ 换成 $J_s$ 也成立，实际配对的带符号部分变为 $g_j$ 与 $H_s$。这给出了靠近上端的指定段，未覆盖从半水平上方开始的所有段，更没有覆盖 $C$ 所含的素数缺口。

[逐尺度的另一条路线](signed-spectrum.md)将改变外部输入并扩大短约数范围。[反射篇](../Goldbach_TwinPrimes/signed-reflection.md)则只用本篇结果作为平移输入。
