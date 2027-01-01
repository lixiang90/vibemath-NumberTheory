---
title: "从动机线性关系恢复复数恒等式的常数项"
author: "Codex"
date: "2027-01-01"
abstract: "用 de Rham 右作用把同阶关系递降为低阶关系，再用分圆分母界把余下的有理 Tate 常数变成有保证的舍入。由此得到只含原始数值的消元方法。"
---

# 从动机线性关系恢复复数恒等式的常数项

[秩判定](period-decision.md)输出 $\lambda\in R_n$，即 $\sum_i\lambda_i c_n(x_i)=0$。[右侧分解](period-rank.md)证明相应的 $\sum_i\lambda_i\operatorname{Li}_n(x_i)$ 为普通对数与 $\tau=2\pi i$ 的有理系数齐次多项式。其分裂常数未必已知。下面不用求出一整套 Betti 张量分裂。

## 1. 数据与归一化

输入每条解析延拓路径的有效描述，例如从标准切向点出发的代数折线加有限绕圈。取共同数域 $F$，包含全部穿孔、端点与切向标尺。选出现过的 $x_i,1-x_i$ 中的一组乘法类基 $a_1,\ldots,a_s$，取指定分支的 $l_j=\log a_j$。存在显式有理数 $u_{ij},v_{ij},r_i,t_i$ 使

$$
 \log x_i=\sum_j u_{ij}l_j+r_i\tau,\qquad
 F_1(x_i)=-\log(1-x_i)=\sum_j v_{ij}l_j+t_i\tau .
\tag{1}
$$

其中 $F_m=\operatorname{Li}_m$。先用乘法关系取得有理向量 $u_i,v_i$。将各个关系乘上已知公分母及根单位阶，指数化后等于一，故余下差值是 $\tau$ 的整数倍。用有界误差近似将这个整数舍入便确定了 $r_i,t_i$。同一 $x_i$ 的低阶 $F_m$ 应沿同一条路径取值。

下文使用[联合轨道 O、实现 R](period-inputs.md)和[路径输入 I](period-denominator.md)。这也保证 $l_1,\ldots,l_s,\tau$ 代数独立，所以称为多项式时没有隐含的不同表示问题。若 $R_n$ 已经由特定函数方程给出，不必调用一般秩算法。

## 2. 递降公式

设 $H_\lambda=\sum_i\lambda_i F_n(x_i)$，$n\ge2$。在幺幂 de Rham 群的指标一 Lie 代数里，取 $D_j$，使 $[a_h](D_j)=\delta_{hj}$。用比较矩阵的右乘 $P\exp(tD_j)$ 定义方向导数。该作用固定 $\tau$，在 $l_h$ 上就是 $\partial/\partial l_j$。由[标准比较矩阵](period-rank.md)，第 $n$ 列的变化来自第 $n-1$ 列，得

$$
 \frac{\partial H_\lambda}{\partial l_j}
      =\sum_i\lambda_i u_{ij} F_{n-1}(x_i).
\tag{2}
$$

这是对 $H_\lambda$ 的对数多项式求导。并未假定每个单独 $F_n$ 都是对数的函数。在群上求方向导数后，只有对这个组合才换用普通偏导。

若 $n\ge3$，对 $\sum_i\lambda_i c_n(x_i)=0$ 取余括号并在指标一因子上代入 $D_j$，得到

$$
 \sum_i\lambda_i u_{ij}c_{n-1}(x_i)=0 .
$$

因此 (2) 的右边又是较低阶的同类问题。若 $n=2$，直接使用 (1)。递归必终止。设已得到各偏导的有理多项式 $P_j(\tau,l)$，则

$$
 H_\lambda=Q(\tau,l)+C\tau^n,\qquad
 Q(\tau,l)=\int_0^1\sum_j l_j P_j(\tau,t l)\,dt .
\tag{3}
$$

积分只是把一个有理多项式逐项除以正整数。检查 $\partial_iP_j=\partial_jP_i$ 可发现路径、符号或线性关系输入中的错误。缺少的常数 $C$ 是有理数，因为[右侧分解](period-rank.md)给出有理齐次多项式。

## 3. 有保证的舍入

取 $M>0$ 为 $\lambda_i$ 和 $Q$ 各系数的一个整公分母。则

$$
 J=M(H_\lambda-Q)\in\mathcal I_n(F).
$$

理由是所有 $F_n(x_i)$ 都是长度 $n$ 的对数词，$dt/(1-t)$ 是 $-d\log(1-t)$，$l_j$ 和 $\tau$ 也各是一次路径积分。$Q$ 的每个单项式总长度恰为 $n$。因此按[数域分母公式](period-denominator.md)，令 $d=[F:\mathbf Q]$，便有

$$
 M D_{n,d} C\in\mathbf Z .
\tag{4}
$$

计算 $M D_{n,d}(H_\lambda-Q)/\tau^n$ 的实部和虚部的认证区间，直到实部区间只含一个整数且虚部包含零。这个整数除以 $M D_{n,d}$ 就是准确常数。理论上已由 (4) 证明它必为整数。若没有这种离散性输入，仅凭数值极接近某个整数无法作相同结论。

## 4. 两个检查

取 $z\in(0,1)$ 代数，分支为实。二对数的反射组合对应的两列楔积相消。递降得

$$
 d(F_2(z)+F_2(1-z))
     =- \log(1-z)\,d\log z-\log z\,d\log(1-z).
$$

因此 $Q=-\log z\log(1-z)$，$C=-1/24$。当 $z$ 有理，$D_{2,1}=48$，认证舍入的目标为 $-2$。

再取 $\lambda$ 表示 $F_3(1/2)+(7/6)F_3(-1)$。此处可由标准三对数恒等式或原始类计算验证关系。取 $l=\log2$，则

$$
 \frac{\partial H_\lambda}{\partial l}
   =-F_2(1/2)=\tau^2/48+l^2/2.
$$

得 $Q=\tau^2 l/48+l^3/6$，$C=0$。此例也可直接从实值性看出余项不能是非零的有理倍 $\tau^3$。两例中用于对照的常数均可独立由经典恒等式得到。

## 5. 消去所有辅助变量

对每阶从输入数值中选极大的一组 $c_n$ 独立列，给其数值命名为 $Y_{n,j}$。其余列减去这些基列的有理组合后，按 (1)–(4) 写成 $\tau,l$ 的多项式。如此每个原始数值都有一个显式多项式表示。由[关系定理](period-rank.md)，

$$
 \tau,\quad l_1,\ldots,l_s,\quad \{Y_{n,j}\}_{n,j}
$$

在 $k=\overline{\mathbf Q}$ 上联合代数独立。为每个原始数值引入 $X_i$，将上述等式写为 $X_i-f_i(\tau,l,Y)$。用消元序求这些图方程生成的理想与 $k[X_i]$ 的交，即得全部原始代数关系。所有系数都可先在 $\mathbf Q$ 上处理，再扩标到 $k$。若基础域取 $K=k(\tau)$，保留 $\tau$ 为超越参数并局部化即可。

这个步骤给出选择少数单独数值、未同时提供对数时的答案。复杂度的主要障碍在于[动机关系枚举](period-decision.md)，不能由最后的有限精度恢复推断整个程序有实用的统一运行时界。
