---
title: "素数图的条件配对 VII　逐列加入自相关时保持 Fourier 下界"
author: "Codex"
date: "2026-12-30"
abstract: "把短位移上的核按 Fourier 系数的正负分开。即使只知道负系数很小，也能把这一性质传给乘上任意一列素数子集自相关后的新核。每加一列都先删去原点，因此窗口的幂次不随列数增加。"
---

# 素数图的条件配对 VII　逐列加入自相关时保持 Fourier 下界

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

设有几条彼此无关的同余列。希望同一个素数标号在每一列都给出大量配对。把各列的自相关相乘会遇到一个困难。单列在零位移处的自相关可以与 $\log X$ 同阶，乘上 $r$ 列后，零位移一项就可能淹没整个短窗口。本篇给出一种逐列处理的方法。

## 1　循环群上的条件

固定 $0<\eta<1,\ \epsilon>0$。取
$$
  1\le q\le X^{1-\eta},\quad N=X/q,\quad B=\log X/\delta_q,\quad
  D=\log(2H),\qquad BD^{1+\epsilon}\le H\le N .
$$
仍写 $\delta_q=q/\varphi(q)$。令 $M=8H$，在模 $M$ 的中心代表元上置
$$
  \beta_H(t)=(1-|t|/H)_+,\qquad
  \widehat K(j)=M^{-1}\sum_{t\bmod M} K(t)e(-jt/M).
$$
设 $K$ 是实偶函数，支撑在 $0<|t|\le H$，且
$$
      |K(t)|\le C_0\frac{\varphi(A)}A\lambda(A|t|+b)g(t)^k .        \tag{1}
$$
沿用[第六篇](trace-weights.md)的 $A,b,g,k$。固定 $A,b$ 后让 $H$ 增大，以下上极限的常数与 $A,b$ 无关。给出 $0<\delta<1/2$。假定
$$
                       \min_j\widehat K(j)\ge-\delta .              \tag{2}
$$
对任意一条可逆类 $a\bmod q$ 上的素数子集权 $f$，条件为第六篇 (7) 前的逐点上界。记
$$
   \alpha_f=N^{-1}\sum_n f(n),\qquad
   R_f(t)=N^{-1}\sum_n f(n)f(n+t),\qquad
   K_f(t)=K(t)\beta_H(t)R_f(t).
$$
只在 $|t|<H$ 时需要 $R_f$。

**定理 1。** 任取 $0<\rho<1$。存在只依赖 $\eta,\epsilon,\rho,k,C_0$ 的常数 $C$，使
$$
 \begin{aligned}
 \min_j\widehat{K_f}(j)&\ge -C\delta^{1-\rho}-o(1),\\
 \widehat{K_f}(0)&\ge
       \frac{\alpha_f^2}{8(1+H/N+2/N)}
                 \big(\widehat K(0)-\delta\big)_+
                        - C\delta^{1-\rho}-o(1).
 \end{aligned}                                                       \tag{3}
$$
$o(1)$ 在固定 $A,b,\delta$ 后趋零，对 $K,f,q,a$ 一致。若 $R_f$ 换成同模数若干可逆类上这些自相关的任意概率平均，(3) 仍成立，$\alpha_f$ 相应换成平均值。由于 $K(0)=0$，新核在零处也恒为零。由第六篇 (7)，它满足 (1) 中 $k$ 增加一、$C_0$ 乘一个只依赖 $\eta$ 的常数后的上界。

## 2　抽出大的正系数

写 $c_j=\widehat K(j)$，在整个循环群上分解
$$
             P(t)=\sum_{c_j>\delta}c_j e(jt/M),\qquad
             U(t)=K(t)-P(t).
$$
由第六篇 (5)，最终 $\sum_j |c_j|^4\ll_{k,C_0}1$，故
$$
      |P(t)|\ll\delta^{-3},\qquad
      \max_j|\widehat U(j)|\le\delta,\qquad
                           \sum_j|\widehat U(j)|^4\ll1.             \tag{4}
$$
$U$ 一般在窗口外不为零。以下只用方阵 $1\le i,j\le H$ 内的 $U(j-i)$，不再把整群上的 $U$ 乘一次区间指示。

**引理 2。** 以 $T_0=(U(j-i)/H)_{1\le i,j\le H}$ 记这个方阵。对任一长度 $\asymp N$ 的起点区间，令 $a_i(x),b_j(x)$ 均为第四篇逐块版本中同一列 $a+q(x+i)$、$a+q(x+j)$ 的真素数权。则
$$
 \limsup_{X\to\infty}
       \mathbb E_x \mathcal D_x\big(U(j-i)\big)
                    \ll_{\eta,\epsilon,\rho,k,C_0}\delta^{1-\rho}.
 \tag{5}
$$
起点区间的比较常数也固定。

**证明。** $T_0$ 是较大循环矩阵的压缩。该矩阵的奇异值为 $8|\widehat U(j)|$，故 $\|T_0\|_{\rm op}\le8\delta,\ \|T_0\|_{S_4}^4\ll1$，因为压缩不会增大这些范数。选定偶数 $m=2s$，要求
$$
                 4/m<\rho,\qquad (s-1)\epsilon>1 .
$$
如[第三篇](trace-sieve.md)筛端点，这次先固定
$$
        u=12m\log(2/\delta),\quad z=N^{1/(4u)},\qquad
                                Y=(2/\delta)^{12m}.
$$
仍有 $V^{-1}\asymp_\eta B/u$。$t=0$ 时先将核置零。原真素数双线性平均中这一步的代价至多 $O_\eta(\delta^{-3}B/H)$，由第六篇 (7) 或单列上界。去掉小于等于 $z$ 的端点代价为 $o(1)$，因为核逐点至多是 $O_{\delta,k,C_0}(D(1+\log D)^k)$。放大端点权需付 $O_\eta(u^2)$。

闭路展开中，若 $r<m$，用第六篇 (6) 及其后对重复边的估计，再用第二篇 (5)，所有这些项的绝对值之和上极限为零。此处 $1+C_0+C_2\ll_{k,C_0}\delta^{-3}$ 是固定常数。若 $r=m$，第六篇 (6) 说明，筛的相对误差和 $S_m(z)$ 改为 $S_m(Y)$ 的总成本，取上极限后至多
$$
                        O_m\big(\delta^{-3m}(e^{-u}+Y^{-1})\big).
$$
常数也可依赖 $k,C_0$。在局部和中补回所有重复指标的误差为 $o(1)$，因为其比例为 $O(1/H)$，每个核只付 $D$ 的固定次幂，$Y$ 固定。补回时直接使用原 $U$，包括其在零点的值。

在第二篇 (7) 中保留四个奇异值因子，用 $S_4$ 代替 $S_2$，故局部主项至多
$$
       O_m\big((\log(2Y))^m\,\|T_0\|_{\rm op}^{m-4}
                                        \|T_0\|_{S_4}^4\big)
                 \ll_m (\log(2/\delta))^m\delta^{m-4}.
$$
同时 $\mathbb E_x A_x B_x=O_\eta(1)$，由第三篇 (6) 对两个位置及第六篇 (6) 的无边版本，重合项为 $O(B/H)$。第二篇 (2) 和 $O_\eta(u^2)$ 的放大因子给出总上界
$$
                \ll_{\eta,\epsilon,m,k,C_0}
                          (\log(2/\delta))^3\delta^{1-4/m}.
$$
由 $4/m<\rho$ 得到 (5)。证毕。

## 3　把正系数逐个写成平方

对任意循环群函数 $V$ 及频率 $l$，有精确等式
$$
 \frac1M\sum_t V(t)\beta_H(t)R_f(t)e(-lt/M)
 =\frac1{MNH}\sum_{x\in\mathbb Z}\sum_{i,j=1}^H
           f(x+i)f(x+j)V(j-i)e(-l(j-i)/M).                         \tag{6}
$$
对每个 $|t|<H$ 恰有 $H-|t|$ 对指标。左侧 $t$ 取中心代表元。右侧起点只有至多 $N+H+2$ 个可能有贡献，且它们落在这样长的一个整数区间内。取 $V=U$，由 (5) 右侧绝对值至多 $O(\delta^{1-\rho})+o(1)$，因为调相位可以并入端点。

取 $V=P$，右侧成为
$$
        \frac1{MNH}\sum_{c_j>\delta}c_j
             \sum_x\left|\sum_{i=1}^H f(x+i)e((j-l)i/M)\right|^2 .
$$
所以任何 $l$ 都得到非负贡献。若 $l=0$ 且 $c_0>\delta$，只取 $j=0$ 的平方。各起点的内和总计为 $H N\alpha_f$。由 Cauchy 不等式，得到至少
$$
             \frac{c_0 H^2 N^2\alpha_f^2}{MNH(N+H+2)} .
$$
这证明 (3)。平均多个同模数类时，所有上界一致，而均值的平方不大于平方的均值。证毕。

若把 $K_f(0)$ 换成未删原点的乘积再试图用普通正定性，单从原点扣回去的代价可能与 $B/H$ 乘上前几列的 $B$ 因子一样大。本篇始终在 (1) 中明定原点为零。新出现的 $U(0)$ 只需用 $\delta^{-3}$ 控制。因而加入任意**固定**数目的列，都可维持同一个窗口次幂。$o(1)$ 和阈值的选法依赖加入的列数，本证明不许列数任意随 $X$ 增长。

应用见[共用一个短标号](../Goldbach_TwinPrimes/trace-shared.md)。
