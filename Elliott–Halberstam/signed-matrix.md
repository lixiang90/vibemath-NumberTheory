---
title: "带符号的剩余类 II　每条直线上的模数分段平方和"
author: "Codex"
date: "2027-01-01"
abstract: "对固定差或固定偶数和，把两个端点都按约数的对数位置分段。证明余项矩阵的算子范数有一致上界，因而对每个指定的合数权，超过固定误差的模数段只有有界多个。"
---

# 带符号的剩余类 II　每条直线上的模数分段平方和

本篇的结论对每个固定目标成立，包括差二和任一符合中央范围的偶数和。不需要预设 EH、两点相关估计或谱估计。要付出的代价是允许少数模数段例外，且在每一段内保留 Möbius 符号。

## 1　矩阵定理

用[交数篇](../算术张量几何与合成算术上同调/signed-identity.md)的 $T=4x,\ m=h+\sigma n$，以及[上一文](signed-local.md)的固定端 $u\in J$、活动端 $w$ 和类 $t$。固定 $0<\alpha<1/3$，取
$$
   \mathcal I_x=\{j\in\mathbb Z:4\le j,\ j+1\le\alpha\log x\},
   \qquad \mathcal Q_j=(Te^{-j-1},Te^{-j}].
$$
写
$$
 \begin{aligned}
  f_j(u)&=\sum_{d\mid u,\ d\in\mathcal Q_j}1,\quad
  g_j(u)=\sum_{d\mid u,\ d\in\mathcal Q_j}\mu(d),\\
  J_j^{\rm band}(u)&=f_j(u)+g_j(u),\qquad
  M_{jk}=\frac1x\sum_{q\in\mathcal Q_j}\mu(q)
                            \Delta_{J,q}(J_k^{\rm band};t).
 \end{aligned}
$$
$\Delta$ 减去同一最大公因子的类平均。每个 $J_k^{\rm band}$ 是非负合数权。由互补约数 $v$ 计数，
$$
      \sum_{u\in J}J_k^{\rm band}(u)=x(1+O(e^{-k}))+O_A(xL^{-A}).
$$
事实上 $g_k$ 用上一文 (3) 取模一。$f_k$ 的实积分中，固定 $u$ 后的密度为 $u e^k/T\le v<u e^{k+1}/T$ 上的 $\sum 1/v=1+O(e^{-k})$，整数计数误差合计 $O(e^{k+1})$。直接用积分夹逼还给出这些质量一致 $\asymp x$。

**定理 1。** 存在常数 $C_\alpha$，使每个充分大的 $x$、每个符合条件的目标、每个方向都有
$$
 \boxed{\displaystyle
      \sum_{j\in\mathcal I_x}\left|\sum_{k\in\mathcal I_x}
                          M_{jk}b_k\right|^2
          \le C_\alpha\sum_{k\in\mathcal I_x}|b_k|^2.}                \tag{1}
$$
读数也可用两方向平均。特别地，任意指定的 $k$ 和 $\epsilon>0$，满足
$$
   \left|\sum_{q\in\mathcal Q_j}\mu(q)
                \Delta_{J,q}(J_k^{\rm band};t)\right|>\epsilon x
                                                                         \tag{2}
$$
的 $j$ 至多有 $C_\alpha/\epsilon^2$ 个。反过来，固定 $j$ 时，超过同一阈值的 $k$ 也至多这么多。这里的 $j,k$ 都可以随 $x$ 改变。

**证明。** 由[上一文式 (6)](signed-local.md)，
$$
              M_{jk}=\frac1x\sum_{u\in J}g_j(w)g_k(u)+O_A(L^{-A}).
$$
误差矩阵每行、每列都有 $O(L)$ 项，故其算子范数为 $O_A(L^{1-A})$。对主项和任意两个复向量 $a,b$，用 Cauchy 得
$$
 \left|\frac1x\sum_{u\in J}
     \left(\sum_j\overline{a_j}g_j(w)\right)
     \left(\sum_k b_k g_k(u)\right)\right|
          \ll_\alpha\|a\|_2\|b\|_2 .
$$
分别在 $w$ 和 $u$ 上用了[内积篇推论 2](../算术张量几何与合成算术上同调/signed-gram.md)，变换 $u\mapsto w$ 是整数区间之间的双射。这就证明了 (1)。取单位坐标向量及转置即可得两种例外计数。证毕。

## 2　更一般的非负权

若 $4\le s\le\alpha\log x$，用 $J_s=A_s+H_s$，同一论证给出
$$
    \sum_{j\in\mathcal I_x}
       \left|\frac1x\sum_{q\in\mathcal Q_j}\mu(q)
                      \Delta_{J,q}(J_s;t)\right|^2
                          \ll_\alpha 1+s.                           \tag{3}
$$
原因是 $A_s$ 仍由短约数给出，主项和实际值在每个模数段的带符号和分别有任意对数节约。剩下的是 $g_j(w)$ 和 $H_s(u)$ 的内积，后者的平方范数为 $O(x(1+s))$。假如 $s=o(\log x)$，超过固定阈值 $\epsilon x$ 的段数为 $o(\log x)$。

对[素数对检验](../Goldbach_TwinPrimes/signed-pairs.md)中的另一部分 $C=W-\Theta$，相应矩阵列满足
$$
       \frac1x\sum_{q\in\mathcal Q_j}\mu(q)\Delta_{J,q}(C;t)
          =-\frac1x\sum_{u\in J}g_j(w)\Theta(u)+O_A(L^{-A}).         \tag{4}
$$
这里不能把 $\Theta$ 的二次矩当成 $O(x)$。素数定理只给出 $\sum\Theta(u)^2\asymp xL$，同一论证在 (3) 的右侧只能给 $O(L)$。因总段数本来就是 $O(L)$，这个估计不足以保证任一给定精度下的例外比例趋零。

## 3　为什么信息仍有缺口

即使矩阵范数有界，全部对角项也可以是常数，单位矩阵就是例子。这仅说明由 (1) 单独推不出指定元素的小量。由 (1) 还得到，对任意两组指标 $E,F$，
$$
       \left|\sum_{j\in E,k\in F} M_{jk}\right|
                              \ll_\alpha\sqrt{|E||F|}.
$$
对全部 $O(L^2)$ 个元素求平均就有节约。若改成每个模数先取绝对值，等式 (6) 中识别 $g_j$ 的相消消失。这里没有推出普通 EH 的最大类绝对误差界。

[下一篇](signed-maximal.md)把估计扩展到从模一开始的全部截断，允许在每段中选择子区间，并给出适用于任意测试函数的平方和界。本篇处理了每个目标的大部分段。要对预先指定的段取得小量，[平移篇](../算术张量几何与合成算术上同调/signed-shift.md)会限制位移和尺度，[反射篇](../Goldbach_TwinPrimes/signed-reflection.md)会允许少数偶数和例外。
