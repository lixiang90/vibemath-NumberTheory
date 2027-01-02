---
title: "哈代–李特尔伍德元组 V　一个指定素数端与多端合数余项"
author: "Codex"
date: "2027-01-02"
abstract: "在一个坐标固定为素数时计算其余截断的可知区域。用连续正权把元组偏差写成至少两个合数端的非负总量与参考值之差，给出随参数指数下降的转移误差。"
---

# 哈代–李特尔伍德元组 V　一个指定素数端与多端合数余项

[第四篇](tuple-probability.md)用短约数筛平方得到固定概率。这里改用[理论第一篇的连续参数](../算术张量几何与合成算术上同调/tuple-local.md)。一个端点固定为素数后，其余端的可计算总截断从一缩到二分之一。这个数转化成非负合数检验中的指数误差。

## 1　一个端点为素数

取固定可容许元组 $\mathcal H$，$k\ge2$。令 $L=\log(3X),\ w_j=n+h_j,\ \Theta(w)=\mathbf1_{w\ {\rm prime}}\log w$，并记
$$
 \begin{aligned}
   \langle U\rangle&=\frac1{X\mathfrak S(\mathcal H)}
                        \sum_{X<n\le2X} U(n),\\
   A_z(w)&=\frac Lz\prod_{p\mid w}(1-p^{-z/L}),\qquad
   P_X=\left\langle\prod_j\Theta(w_j)\right\rangle,\\
   G_{X,i}(\mathbf z)&=\left\langle
                 \Theta(w_i)\prod_{j\ne i} A_{z_j}(w_j)\right\rangle .
 \end{aligned}
$$
$G_{X,i}$ 是 $k-1$ 变量的整函数。对固定 $i$，把其余坐标的每个 $A_z$ 换成 $L D_{e^{Lt}}$ 得到密度
$$
    T_{X,i}(t)=L^{k-1}
        \left\langle\Theta(w_i)\prod_{j\ne i}D_{e^{Lt_j}}(w_j)\right\rangle,
        \qquad t\in[0,1]^{k-1}.
$$
其中 $D_r(w)=\sum_{d\mid w,\ d\le r}\mu(d)$。由[紧性估计](../算术张量几何与合成算术上同调/tuple-compact.md)，$\Theta\le\Lambda=A_0$，故相同的紧性和有限阶估计成立。

**定理 1。** 任一子列极限 $T_i$ 满足
$$
   \operatorname{supp}(T_i-\delta_0)
      \subset \{t\in[0,1]^{k-1}:\sum_{j\ne i}t_j\ge1/2\}.           \tag{1}
$$
特别地，对某一只依赖于 $k$ 的整数 $s$，所有实数 $m\ge2$ 满足
$$
       \limsup_{X\to\infty}|G_{X,i}(m,\ldots,m)-1|
                      \ll_{\mathcal H}(1+m)^s e^{-m/2}.             \tag{2}
$$

**证明。** 在 $\sum t_j\le1/2-\delta$ 处，展开约数和并固定 $d_j\le e^{Lt_j}$。相容条件给出模数 $q=[d_j:j\ne i]_{\rm lcm}\le X^{1/2-\delta/2}$ 的一个类。若 $w_i$ 在该类不与 $q$ 互素，实际素数端为零。对可逆类用[素数的 Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)，每个模数的系数组数至多 $\tau(q)^{k-1}$。固定约数幂的吸收见[第四篇第 5 节](tuple-probability.md)。因此在所述区域，可用相容可逆类的 $1/\varphi(q)$ 替换归一化类计数，密度的误差有任意对数节约。

按相同剩余类把指标分块，记含 $i$ 的块为 $B_i(p)$。局部生成级数为
$$
      1+\frac1{p-1}\sum_{B\ne B_i(p)}
                    \left(\prod_{j\in B}(1-p^{-s_j})-1\right).
$$
分离 $\prod_{j\ne i}\zeta(1+s_j)^{-1}$ 后，余系数有 $1/4$ 次绝对矩，零点值的局部因子为 $(1-\nu_p/p)/(1-1/p)^k$。逐项理由与[局部概率第三篇](../算术张量几何与合成算术上同调/tuple-simplex.md)第 2 节相同，通常素数处用 $1/(p-1)-1/p=O(p^{-2})$。因此同一卷积证明局部模型趋于 $\delta_0$，得 (1)。在总坐标 $1/2$ 左方宽 $1/m$ 的范围作光滑过渡，保留 $T_i-\delta_0$ 的全部支撑，用有限阶界即得 (2)。证毕。

## 2　逐点非负的多端合数权

对 $m>0$ 令
$$
       c_m=\frac m{1-e^{-m}},\qquad
       V_m(w)=\frac{\log w}{1-w^{-m/L}}
                              \prod_{p\mid w}(1-p^{-m/L}).
$$
在素数上 $V_m(w)=\Theta(w)$，在合数上 $V_m(w)>0$。对每个固定 $m$，一致有 $V_m=(c_m+O_m(1/L)) A_m$，由 $\log w=L+O(1)$ 即得。记 $Z(n)$ 为这 $k$ 个数中合数的个数，定义
$$
          Q_X(m)=\left\langle (Z(n)-1)_+\prod_jV_m(w_j)\right\rangle,
       \qquad q_k(m)=(k-1)c_m^k-kc_m^{k-1}+1 .                     \tag{3}
$$

**定理 2。** 对所有 $m\ge2$，
$$
 \boxed{\displaystyle
   \limsup_{X\to\infty}
      |\,P_X-1-\{Q_X(m)-q_k(m)\}\,|
         \ll_{\mathcal H}(1+m)^{s+k}e^{-m/2}.}                      \tag{4}
$$
所以元组渐近式等价于
$$
       \lim_{m\to\infty}\limsup_{X\to\infty}|Q_X(m)-q_k(m)|=0.       \tag{5}
$$
外层只取整数也可以。必须是绝对误差趋零。因 $q_k(m)$ 随 $m$ 增长，单纯相对误差趋零不够。

**证明。** 有逐点恒等式
$$
 (Z-1)_+\prod_jV_j
   =(k-1)\prod_jV_j-\sum_i\Theta(w_i)\prod_{j\ne i}V_j
                                      +\prod_j\Theta(w_j),         \tag{6}
$$
其中 $V_j=V_m(w_j)$。只需验证 $Z=0$ 及 $Z\ge1$ 两种情形。在 (6) 中取平均，由固定参数下的紧性，替换 $V_j$ 为 $c_m A_m(w_j)$ 产生 $o_{X\to\infty}(1)$。第一项用[无素数端估计](../算术张量几何与合成算术上同调/tuple-simplex.md)式 (5)，主项为 $(k-1)c_m^k$，极限误差 $O_{\mathcal H}((1+m)^{s+k}e^{-m})$。第二项用 (2)，主项为 $-kc_m^{k-1}$。最后一项保留 $P_X$。这证明 (4)，再由三角不等式得 (5)。证毕。

## 3　如何读取差二

当 $k=2$，$Q_X(m)$ 完全由两端同时为合数的点贡献，$q_2(m)=(c_m-1)^2$。对任何固定非零偶数差，式 (4) 适用。若能独立证明沿无界尺度序列有
$$
   \liminf_{m\to\infty}\liminf_{X\to\infty,\ X\ {\rm in\ sequence}}
            \{Q_X(m)-(c_m-1)^2\}>-1 ,
$$
则这条序列上有主项量级的素数对下界。这里没有建立该不等式。

式 (4) 与[上一组奇偶消去](prime-joint.md)在算术上有区别。这里两端都是非负权，扣去随 $m$ 增大的参考量。前一组通过带符号交数相减保留固定大小的参考量。[两点可计算区域](tuple-pairs.md)还扩大了该组在固定差下可用的参数范围。三种表述都保留了需要另行估计的常数量。
