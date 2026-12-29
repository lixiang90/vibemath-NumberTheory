---
title: "从素数分布到因子分拆 XV　共同窗口内的稀疏特征商判据"
author: "Codex"
date: "2026-12-29"
abstract: "在原模数范围内只用一个共同高度窗口。对每项固定精度，抽取的零点数和不同特征商数均至多为 1+Q²/X 乘固定对数幂，所有保留对的固定短乘积都具有大导子。另给确定性判据。"
---

# 从素数分布到因子分拆 XV　共同窗口内的稀疏特征商判据

[第十四篇](same-scale.md)的检验使用一个共同高度窗口，但直接平方会出现约 $q^2$ 对特征。[第十一篇](chain-differences.md)的等差序列可以减少商的数目，要先进入一个大循环子群。现在结合[零点系列第十八篇](../zeros-exact-distribution/box-sampling.md)，在整个单位群上使用多维盒。对于每一项固定精度，样本和商的额外损失均只有固定对数幂。

## 1　检验的参数

沿用第十四篇的 $X,L,\ell,D,Q_0,Q_*,C,B,T,\mathcal T_B,Z_\chi,P_q$。将 $(Q_0,Q_*]$ 切成二倍块，写 $Q/2<q\le Q$，最后一块再与该区间相交，求和记作 $\sum_{q\sim Q}'$。记
$$
    G=(\mathbb Z/q)^\times,\quad \Gamma=\widehat G,\quad g=\varphi(q),
        \qquad E=\exp(G)
$$
其中 $\exp(G)$ 表示群的指数。令 $K_0$ 是使第十四篇式 (6) 成立的固定正整数，例如可以取 $\lceil C+B+40\rceil$。给定所求精度 $A\ge1$、固定短关系界 $k\ge1$（整数），取
$$
 \begin{aligned}
   J_0&=\lceil A+K_0+20\rceil,\qquad d=\lceil100 J_0\ell\rceil,\\
   M_0&=(1+Q^2/X)L^{8J_0},\qquad J=\left\lceil M_0^{1/d}\right\rceil,
                                  \qquad M=J^d,\\
   R_q&=\frac{g}{M(20(k+1))^{4d}\tau(q)L^2},\qquad
                         S_q=\frac{R_q E}{g\,\tau(E)} .
 \end{aligned}\tag{1}
$$
略去 $\tau(q)>L^{J_0}$ 的模数，其读数置零。其余模数上，$M_0\le M\le 2^d M_0$。令
$$
                  H_Q=1+Q^2/X .
$$
下文的 $O(1)$ 指数只依赖所取固定参数，不随 $Q,D,X$ 变化。于是
$$
     M\le H_Q L^{O(1)},\qquad
          R_q\ge\frac{Q}{H_Q}L^{-O(1)}\longrightarrow\infty .
 \tag{2}
$$
最后一步在最大的 $Q$ 上也成立，因为 $X/Q\ge e^{\ell^2}$。

选取独立均匀的 $\theta,\delta_1,\ldots,\delta_d\in\Gamma$，令
$\chi_i=\theta\prod_{\nu=1}^d\delta_\nu^{i_\nu}$，$i\in\{0,\ldots,J-1\}^d$。保留这样的盒，即每对 $i\ne j$、每组整数 $|u|,|v|\le k,\ (u,v)\ne(0,0)$ 都满足
$$
    \operatorname{cond}(\chi_i^u\chi_j^v)>R_q,\qquad
                 \operatorname{ord}(\chi_i^u\chi_j^v)>S_q .
 \tag{3}
$$
未通过则重抽。通过概率至少为 $1-2/L^2$，由零点系列第十八篇式 (2) 及其第 4 节即得。其维数条件满足，因为可取群生成元数
$r\le\omega(q)+1\le1+J_0\ell/\log 2$。未被略去的模数都可使用，不要求单位群循环。阶门槛在部分模数上可能很低。这里保证的是 (2) 的导子门槛。

## 2　单个共同窗口内只看异位的有序对

对每个 $t\in\mathcal T_B$，同一个 $[t-T,t+T]$ 用于全部导子。记
$$
      V_i(a,t)=\overline{\chi_i(a)}Z_{\chi_i}(t),\qquad
      Z_{\rm box}(a,t)=
           \sqrt{\left(M^{-2}\sum_{i\ne j}V_i(a,t)
                                      \overline{V_j(a,t)}\right)_+}.
$$
和为实数，每项可以在零点上展开。设 $\rho,\rho'$ 分别是两个位置的零点，则出现的因子为
$$
       X^{\beta+\beta'}e^{i(\gamma-\gamma')\log X}
        F(\rho-it)\overline{F(\rho'-it)}
                         \overline{(\chi_i\bar\chi_j)(a)} .
$$
这里高度差决定主振荡，还须保留窗口权和实部。两个位置不会相同、互为共轭或落入 (3) 禁止的其他关系。非本原位置按零计。独立重复 $2\lceil L\rceil+1$ 次，逐 $(a,t)$ 取中位数 $\mathcal M_q(a,t)$，同一批盒用于所有选择。

**定理 1（无条件比较）。** 每块上有
$$
    \boxed{\displaystyle
       \sum_{q\sim Q}'\mathbb E\max_{a,t}
            \big|\mathcal M_q(a,t)-|P_q(a,t)|\big|
                                      \ll_{A,B,C,k} XL^{-A}.}
 \tag{4}
$$
对任意固定 $k$，第十四篇式 (2) 等价于对每个 $A\ge1,B>0,C\ge10$，在全部块上一致有
$$
          \max_{t\in\mathcal T_B}
              \sum_{q\sim Q}'\mathbb E\max_a\mathcal M_q(a,t)
                                  \ll_{A,B,C,k} XL^{-A}.
 \tag{5}
$$

每模在一个窗口内，所有重复合计选出的特征位置数、读取的带名零点数和不同特征商数分别至多为
$$
                           H_Q L^{O(1)} .
$$
确实，每特征零点数 $O_B(L\ell)$，每盒的商至多 $2^dM$ 种，重复次数 $O(L)$。这里限制了不同商数，展开后的有序对总数仍可为样本量的平方。例如在 $Q=X^{0.51}$ 处上界为 $X^{0.02} L^{O(1)}$，所有 (3) 中的导子大于 $X^{0.49}L^{-O(1)}$。在 $Q\asymp\sqrt X$ 处只需对数幂个位置。

**证明。** 先处理被略去的模数。由第十四篇式 (6) 和
$\sum_{q\le Q}\tau(q)^2\ll QL^3$，损失至多
$O(XL^{K_0+3-J_0})$。在其余模数上记
$$
          B_q=g^{-1}\sum_\chi \max_t|Z_\chi(t)|^2,\qquad
          U_q=\max_{a,t}|P_q(a,t)|.
$$
由零点系列第十八篇式 (3)，误差期望至多
$$
                 \ll \sqrt{B_q/M}+\sqrt{\Delta}\,U_q,
                  \qquad \Delta=3\cdot 2^r(5/8)^d .
$$
把所有高度都放进中位数的并集界只需把 $g$ 改成 $g|\mathcal T_B|\le X^{2}$。第十四篇式 (6) 给
$$
  \sum_{q\sim Q}'\sqrt{B_q/M}
       \ll\sqrt{\frac{(Q^2+X)X L^{K_0}}{M}}
       \le X L^{K_0/2-4J_0}.
$$
又 $\sqrt\Delta\ll L^{-20J_0}$，$\sum_{q\sim Q}' U_q\ll X L^{K_0+1}$，故第二项也足够小。得到 (4)。由三角不等式比较两种最大值，二倍块的 $O(L)$ 个数可用提高精度支付，得 (5) 的等价性。

## 3　把起点全部平均的确定性形式

对同一张表定义
$$
   C_a(\xi;t)=\frac1g\sum_{\chi\in\Gamma}
       Z_{\chi\xi}(t)\overline{Z_\chi(t)}\,\overline{\xi(a)}
       =\sum_{b\in G}|P_q(ab,t)|^2\xi(b).
 \tag{6}
$$
只将存在某个通过 (3) 的起点的方向组 $\boldsymbol\delta$ 称为可用。对这样的方向，取 $\eta_i=\prod_\nu\delta_\nu^{i_\nu}$，令
$$
   D_q(a,t)=
     \min_{\boldsymbol\delta\ \text{可用}}
      \sqrt{\left(M^{-2}\sum_{i\ne j}
                    C_a(\eta_i\bar\eta_j;t)\right)_+}.
$$
此处平均了全部起点，故每个**商**仍满足 (3) 中 $(u,v)=(1,-1)$ 的条件，而随起点改变的其他短关系不再保证逐对满足。被略去的模数仍置零。

**定理 2。** 将 (4)、(5) 的 $\mathcal M_q$ 换为 $D_q$ 并去掉期望，结论不变。

**证明。** 对固定方向，给根号内的和加回对角 $C_a(1;t)/M$ 后，按 (6) 它等于
$$
       \sum_{b\in G}|P_q(ab,t)|^2
                        \prod_{\nu=1}^d|D_J(\delta_\nu(b))|^2,
                \qquad D_J(z)=\frac1J\sum_{i=0}^{J-1}z^i .
$$
$b=1$ 项正是 $|P_q(a,t)|^2$，其他项非负。其余项对所有方向取平均至多 $B_q/M+\Delta U_q^2$，正是零点系列第十八篇的方差计算。可用方向的比例至少为一半，故最有利的可用方向至多付两倍的这个余量。取正部和平方根、再按定理 1 求和即得。

## 4　还缺哪一条相消

(4) 的误差是无条件的小量。真正未知的是不同本原特征在同一短窗口内的相位和 (5)。本篇给出两个选择。可以只读取少量实际零点，并且逐对保证所有固定短关系的大导子条件。也可以在所有起点上平均，此时只需对每个剩余类找到一组有利的方向，却要为每一个商计算全体特征上的相关 (6)。两者中都没有把抽样近似的准确度用作相消的证据。[下一篇](horizontal-cut.md)进一步限制所需零点的实部，并估计整行信息失真所造成的损失。
