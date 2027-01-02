---
title: "哈代–李特尔伍德元组 IV　把启发式放进一个可计算的概率空间"
author: "Codex"
date: "2027-01-02"
abstract: "用非负 Selberg 筛权重抽整数，严格计算总质量和每端素数概率。将猜想等价地化为固定概率尺度上的联合偏差，并给出只需至少两个合数端的检验。"
---

# 哈代–李特尔伍德元组 IV　把启发式放进一个可计算的概率空间

怎样把启发式变成一个真正的概率命题，并使要测的事件不再随尺度变得越来越稀少？本篇对真实整数重加权。对所构造的概率，能够无条件证明每个指定端点为素数的概率趋向预先给定的正常数。剩余的问题是这些事件同时发生的概率。

这一路线与[连续参数](../算术张量几何与合成算术上同调/tuple-local.md)互补。筛权平方与素数的混合求和有成熟的先例，参阅 [Goldston、Pintz、Yıldırım 的 Primes in Tuples I](https://arxiv.org/abs/math/0508185)。这里选择逐端相乘的筛权，直接证明所需的概率公式，并检验该类权的优化极限。

## 1　一个真实的概率空间

固定 $k\ge2$ 和可容许元组 $\mathcal H$。写 $X<n\le2X,\ w_i=n+h_i,\ L=\log(3X),\ \mathfrak S=\mathfrak S(\mathcal H)$。设 $\alpha_i>0$ 满足
$$
       2\sum_i\alpha_i<1,\qquad
               2\sum_{j\ne i}\alpha_j<1/2\quad\text{对每个 }i.      \tag{1}
$$
取实函数 $f_i\in C^2[0,1]$，$f_i(0)=1,\ f_i(1)=0$，在 $[1,\infty)$ 上延为零。定义
$$
 \begin{aligned}
  Y_i&=\alpha_i L,\qquad
  V_i(w)=L\left(\sum_{d\mid w}\mu(d)f_i(\log d/Y_i)\right)^2,\\
  W(n)&=\prod_i V_i(w_i),\qquad
  \Pr_X(n)=\frac{W(n)}{\sum_{X<m\le2X}W(m)},\\
  p_i&=\frac{\alpha_i}{\int_0^1|f_i'(u)|^2du},\qquad
  B_i=\{w_i\text{ 为素数}\}.
 \end{aligned}
$$
权只读每个端点不超过 $(3X)^{\alpha_i}$ 的约数。在 $B_i$ 上 $V_i$ 恰为 $L$。

**定理 1。** 分母在充分大时为正。无条件有
$$
        \frac1X\sum_n W(n)
                =\mathfrak S\prod_i p_i^{-1}+O(1/L),\qquad
        \Pr_X(B_i)=p_i+O(1/L).                                     \tag{2}
$$
令 $N_\mathcal H(X)$ 为满足全部素数条件的整数个数，则
$$
    \boxed{\displaystyle
       \frac{\Pr_X(\bigcap_i B_i)}{\prod_i\Pr_X(B_i)}
            = \frac{L^k N_\mathcal H(X)}{X\mathfrak S}
                                    (1+O(1/L)).}                   \tag{3}
$$
因此只需证明左端趋于一，而且这恰与元组渐近式等价。只在此处需要多端联合信息。

## 2　差二例子与一般合数检验

取 $f_i(u)=1-u$，$\alpha_i=1/5$，$k=2$，$\mathcal H=\{0,2\}$。由 (2)，两端单独为素数的概率各自趋于 $1/5$。猜想恰好要求在这个抽样下
$$
 \Pr_X(B_1\cap B_2)\to1/25,\qquad\text{等价地}\qquad
              \Pr_X(B_1^c\cap B_2^c)\to16/25.                       \tag{4}
$$
故证明两个素数事件的协方差趋于零就足够。进一步，若沿无界尺度序列能将两个端点同时为合数的概率从下方保持在 $3/5+\delta$ 以上，$\delta>0$，则该序列上有主项量级的孪生素数下界。这里的 $3/5$ 正好是仅由边际得到的极限下界，目前缺少独立的严格改进。九组实际样本见[复核篇](../算术张量几何与合成算术上同调/tuple-checks.md)。

对一般 $k$，记 $Z=\sum_i\mathbf1_{B_i^c}$ 为合数端点的个数。恒等式 $(Z-1)_+=Z-1+\mathbf1_{Z=0}$ 给出
$$
       \Pr_X(\bigcap_iB_i)
             =\mathbb E_X (Z-1)_+-(k-1)+\sum_i\Pr_X(B_i).
$$
因而需要且只需要
$$
 \boxed{\displaystyle
       \mathbb E_X (Z-1)_+
             \longrightarrow (k-1)-\sum_i p_i+\prod_i p_i.}        \tag{5}
$$
左边仅在至少两个端点为合数时有贡献，且非负。如果 $k\ge3$，其余端点可以为素数。式 (5) 是等价转移，未提供其左侧的独立估计。

对 $k\ge3$，即使所有真子集都有独立的联合概率，仍有可能改变全部同时发生的概率。取独立 Bernoulli 概率表 $q$，对每个 $v\in\{0,1\}^k$ 改为
$$
                  q(v)+c(-1)^{k-\sum v_i}.
$$
$|c|$ 足够小时这仍是概率表，沿任一个坐标求和后扰动都消失，而全一格增加 $c$。所以仅证明全部两两协方差为零无法解决一般元组问题。另一方面，式 (3) 本身只要求全一格正确，不要求在这一个概率空间中所有子格同时独立。

## 3　单端平方的主项

下面证明 (2)。先给出主项计算中的一维部分。记 $Y\to\infty$，$f$ 满足上面的条件，
$$
 M_Y(v)=\sum_{l\ge1}\frac{\mu(l)}l f((v+\log l)/Y),\qquad v\ge0 .
$$
对 $0\le v\le Y$，用[局部概率第三篇](../算术张量几何与合成算术上同调/tuple-simplex.md)的 $m(t)=\sum_{l\le e^t}\mu(l)/l$ 分部求和，得到
$$
 \begin{aligned}
 M_Y(v)&=-\frac1Y\int_0^{Y-v}m(t)f'((v+t)/Y)\,dt\\
       &=-\frac{f'(v/Y)}Y
             +O_f\left(Y^{-2}+Y^{-1}(1+Y-v)^{-2}\right).
 \end{aligned}
$$
这里用 $\int m=1$、第一绝对矩有限和任意阶尾界。$v>Y$ 时 $M_Y(v)=0$。对 $b,c\ge1$，由此得
$$
   \sum_{g\ge1}\frac{M_Y(\log(bg))M_Y(\log(cg))}g
       =\frac1Y\int_0^1 |f'(u)|^2du
                       +O_f((1+\log(bc))/Y^2).                    \tag{6}
$$
确实，端点衰减项按 $\log g$ 的单位段求和有界。若 $\log(bc)<Y$，将两导数都移到 $\log g/Y$ 的代价由 $f''$ 有界控制，截去的端部长度至多 $\log(bc)$。最后将调和和与积分比较，未缩放的误差为 $O_f(1)$。若 $\log(bc)\ge Y$，用每个 $M_Y=O_f(1/Y)$ 即可。

## 4　局部因子与多端乘积

为每个端点引入两约数 $d_i,e_i$，用 $s_i,t_i$ 作 Dirichlet 变量。展开筛平方，在完整周期中约数条件的密度乘 $\prod_i\mu(d_i)\mu(e_i)$ 后取生成级数。对每个 $p$，按 $h_i\bmod p$ 相等分块 $B$，局部因子为
$$
       1+\frac1p\sum_B
          \left(\prod_{i\in B}(1-p^{-s_i})(1-p^{-t_i})-1\right).     \tag{7}
$$
因为若 $n$ 命中某一块，恰好该块所有端点被 $p$ 整除。分离
$$
                \prod_i
        \frac{\zeta(1+s_i+t_i)}
             {\zeta(1+s_i)\zeta(1+t_i)} .                          \tag{8}
$$
对不整除位移差的素数，(7) 与 (8) 的局部因子中分母为一次 $p$ 的项完全相同，即 $\sum_i(-p^{-s_i}-p^{-t_i}+p^{-s_i-t_i})/p$。故余因子系数以所有指标之积的 $1/8$ 次幂加权后绝对可和。每个普通素数的非恒定部分至多 $O_k(p^{-3/2})$，有限个例外素数的局部级数也绝对收敛。在全部变量为零时余因子的值为 (1) 所用元组的奇异级数，因为每个端点在 (8) 提供一个 $1-1/p$。

把余因子展开后，(8) 每一端的截断和正是 (6)，其中 $b,c$ 为相应的两个余因子指标。各端乘上 $L$ 后的主项是 $p_i^{-1}$，误差可由绝对矩相加得到 $O(1/L)$。从整周期密度回到整数区间，每组约数的误差至多一，总代价 $O(L^k e^{2\sum Y_i})=o(X/L)$，因为 (1) 严格成立。这证明 (2) 的第一式。

## 5　固定一个素数端

固定 $i$。当 $B_i$ 发生时，将 $V_i$ 换成 $L$，其余端仍用平方展开。约数条件给出模 $q=[d_j,e_j:j\ne i]_{\rm lcm}$ 的一个类或空集。由 (1)，$q\le e^{2\sum_{j\ne i}Y_j}\le X^{1/2-\delta}$，有固定的 $\delta>0$。对相容类，若 $w_i$ 落在非可逆类，则不可能是大于 $q$ 的素数。其余用[素数的 Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)求和。可以先用 $\Theta(w_i)=\mathbf1_{B_i}\log w_i$，原来的 $L\mathbf1_{B_i}$ 与之相对误差 $O(1/L)$，其他权非负。每个模数上至多 $\tau(q)^{2k}$ 组系数，每组至多固定对数幂。由 Cauchy、每类的平凡上界 $O(XL/q)$ 和固定约数幂的平均界可吸收这些代价，区间端点用定理的区间版本。

局部平均改成在 $w_i\not\equiv0\bmod p$ 的 $p-1$ 个类中取。于是从 (7) 中去掉包含 $i$ 的整块，并将 $1/p$ 换为 $1/(p-1)$。在包含 $i$ 的块中其他端的局部筛因子恒为一。在 (8) 去掉第 $i$ 个因子，其余分解与绝对收敛照旧。零点处的局部余因子为
$$
          \frac{1-(\nu_p-1)/(p-1)}{(1-1/p)^{k-1}}
                    =\frac{1-\nu_p/p}{(1-1/p)^k}.
$$
故 $X^{-1}\sum_n W(n)\mathbf1_{B_i}=\mathfrak S\prod_{j\ne i}p_j^{-1}+O(1/L)$，得 (2) 第二式。全为素数时 $W(n)=L^k$，再用 (2) 即证 (3)。

## 6　这种权最多能做到什么

由 Cauchy 不等式，$\int_0^1 |f_i'|^2\ge1$，等号恰在 $f_i(u)=1-u$。对固定长度，这一形状使单端概率最大。将 (1) 中所有去掉一个端的限制相加，得 $(k-1)\sum_i\alpha_i<k/4$。再用算术几何平均，
$$
                 \prod_i p_i < \left(\frac1{4(k-1)}\right)^k .
$$
各端长度相等时可从下方任意逼近右端。这个优化只在上述乘积平方及 (1) 的可证范围内进行。它也说明用单端概率的和直接迫使全部同时出现不可行。需要新的多端相关信息。[下一篇](tuple-anchored.md)给出另一族非负合数检验，并将其与[奇偶判据](tuple-parity.md)的截断坐标联系起来。
