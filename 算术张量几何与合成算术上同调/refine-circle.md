---
title: "因子细分与极端奇偶性 V　圆周切点和固定水平的误差"
author: "Codex"
date: "2026-12-31"
abstract: "在圆周上增加独立均匀切点，用旋转不变性消去第一个条件平均。由此证明只要满足水平 1−η 的标记筛界，任意固定因子形状上的平均偏差便与单因子格相差至多常数乘根号 η。完整水平下得到所有格只含一个未知数的公式。"
---

# 因子细分与极端奇偶性 V　圆周切点和固定水平的误差

[第四篇](refine-quadratic.md)给出的二分公式可以反复用于每个坐标。如果在单位圆周上均匀添一个点，一段长 $t$ 的弧被选中的概率为 $t$，且条件于选中它，切点在弧内均匀分布。这恰好把二分公式中的 $t$ 消掉了。

## 1　两种形状测度

令 $\lambda_k$ 是总长一的单纯形上的均匀概率，密度为 $(k-1)!\,dx_1\cdots dx_{k-1}$，单因子用单位原子。基准因子测度与它的关系为
$$
        d\nu_k=\frac{d\lambda_k}{k!(k-1)!\prod_i x_i}.
$$
取非负对称权 $A$，只在第 $k$ 层取值，支撑上各坐标至少为 $2\eta$，$0<\nu_k(A)<\infty$。记
$$
 f_A(x)=\frac{A(x)}{\nu_k(A) k!(k-1)!\prod_i x_i},
 \qquad V_A=\left(\int(f_A-1)^2d\lambda_k\right)^{1/2}.
$$
设 $V_A<\infty$。特别地，任意固定正下限以上的有界权均可用。

**定理 1。** 在[第四篇](refine-quadratic.md)的单端假设下，设 $P=\mu_1(\{1\})$。对每个整数 $N\ge k$，
$$
 \begin{aligned}
 \left|\frac{\mu_k(A)}{\nu_k(A)}-1-(-1)^{k-1}(P-1)\right|
 &\le E_k(A,\eta,N),\\
 E_k(A,\eta,N)&=18\eta k(k-1)+
      kV_A\left(36\eta(N-k)+\frac3N\right).                         \tag{1}
 \end{aligned}
$$
若 $\eta\le1/(12k^2)$，取 $N=\lceil1/\sqrt{12\eta}\rceil$，则
$$
                 E_k\le18\eta k(k-1)+12\sqrt3\, k V_A\sqrt\eta .     \tag{2}
$$
若对每个水平 $d<1$ 有筛界，则每个固定形状都有
$$
                    p_k=1+(-1)^{k-1}(P-1) \quad\text{几乎处处}.       \tag{3}
$$
即使 $P$ 严格介于零和二之间也适用。这里给出的是从抽象筛界出发的证明。[上一文](refine-quadratic.md)说明了完整水平结论与经典渐近筛的关系。

## 2　增加切点与对称化

在周长一的圆周上取 $n$ 个独立均匀点 $U_i$，记环绕一周的间距为 $G_n$。从第一个点开始读，并把它旋转到原点，余下 $n-1$ 点独立均匀，故间距服从 $\lambda_n$。以下只读间距的对称函数，起点选择没有影响。

令 $B_n=H_\eta(G_n)$，其中 $H_\eta$ 为第四篇的截断偏差。设 $\mathcal F_n$ 为前 $n$ 点提供的信息。将[二分误差](refine-quadratic.md)加到全部 $n$ 段弧上，
$$
             |B_n|\le3,\qquad
             |\mathbb E(B_{n+1}\mid\mathcal F_n)-B_n|\le36\eta n .    \tag{4}
$$

对任一对称函数 $g\in L^2(\lambda_k)$，把它看成 $k$ 个圆周点的函数。记
$$
       U_{n,k}(g)=\binom nk^{-1}
       \sum_{\substack{S\subseteq\{1,\ldots,n\}\\ |S|=k}}g(G_S),
$$
其中 $G_S$ 是只留下 $S$ 中切点时的间距。对前 $n$ 点的任何有界对称读数 $D$，
$$
                \mathbb E[Dg(G_k)]=\mathbb E[D U_{n,k}(g)].          \tag{5}
$$

**引理 2。** 若给定任意 $r-1$ 个切点，$g$ 的条件平均为零，$1\le r\le k$，则
$$
       \|U_{n,k}(g)\|_2\le
       \left(\frac{\binom{k}r}{\binom{n}r}\right)^{1/2}\|g\|_2
                 \le (k/n)^{r/2}\|g\|_2 .                          \tag{6}
$$
尤其 $k\ge2$ 且 $\int g\,d\lambda_k=0$ 时可取 $r=2$，因为条件于任意单个点的位置，整体旋转使平均保持不变。

**证明。** 对 $g(G_k)$，用 $P_i$ 表示只对第 $i$ 点积分的算子。展开 $\prod_{i=1}^k(P_i+(1-P_i))$，把使用 $1-P_i$ 的指标集合记为 $S$。所得分量只依赖 $S$，对其中任一变量积分即为零。不同集合的分量正交，低于 $r$ 阶的由假设为零。同阶 $j$ 的分量由对称性有相同形式，记其平方范数为 $v_j$。在 $U_{n,k}$ 中一个固定 $j$ 元组出现的比例为 $\binom kj/\binom nj$。再用正交性得
$$
 \|g\|_2^2=\sum_{j=r}^k\binom kj v_j,\qquad
 \|U_{n,k}(g)\|_2^2=\sum_{j=r}^k
                  \binom kj v_j\,\frac{\binom kj}{\binom nj}.
$$
此比随 $j$ 不增，故得 (6)。这是对称统计量的正交分解，此处旋转不变性额外消掉了一阶项。证毕。

## 3　沿同一列切点比较

取 $g=f_A-1$，其平均为零。由 (4)，
$$
                |\mathbb E B_k-B_1|\le18\eta k(k-1).
$$
还需控制 $\mathbb E[B_k g(G_k)]$。沿同一列点把 $B_k$ 逐步换成 $B_N$。由 (5)、(6)，终项至多为 $3kV_A/N$。每次替换的差为
$$
  \mathbb E\left[
       \{\mathbb E(B_{n+1}\mid\mathcal F_n)-B_n\}U_{n,k}(g)
            \right],
$$
绝对值至多为 $36\eta n\cdot kV_A/n=36\eta kV_A$。合计即得 (1)，因为 $B_1=P-1$ 且在 $A$ 上未发生截断。$k=1$ 时直接成立。由取整方向知 $N-k\le1/\sqrt{12\eta}$，从而得 (2)。对每个固定正下限及任意对称指示函数令 $\eta\downarrow0$，得到 (3)。

## 4　两端与一个未知数

设联合测度在两个方向都通过完整水平带标记筛界。固定右端权 $K$，左端测度除以 $\nu(K)$，对它应用 (3)。随后固定左端为单因子，在右端再用一次。设 $P$ 为双单因子质量，则
$$
 \boxed{\displaystyle p_{k\ell}(x,y)=1+(-1)^{k+\ell}(P-1)
                 \quad\text{几乎处处}.}                            \tag{7}
$$
此处两次取密度可由矩形上的积分等式延拓。每个 $0\le P\le2$ 在这套检验内都能实现，直接代回时，每个标记位置上的剩余积分都是两条完整水平界的凸组合。因而完整筛界只剩一个参数，自身不能给出 $P>0$。

只对一个指定矩形求估计时，实际需要的仅是上述两次单端检验。若两次都有固定水平损失，把两次的 (1) 相加即可。更进一步，当读数是[四点替换的差](refine-switch.md)时，可以在两端同时消掉一阶项。算术条件见[分布篇](../Elliott–Halberstam/refine-distribution.md)，应用见[三与四因子格](../Goldbach_TwinPrimes/refine-sixteen.md)。
