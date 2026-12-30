---
title: "加法图上的算术交数 V　局部方向、单位群平均与正性"
author: "Codex"
date: "2026-12-30"
abstract: "在每一个约分频率层上移动有限处方向，保持整数位移不变。得到一致的算子范数估计和单位群不变部分的显式核。证明可以用同一组三步非零位移路径和短平均恢复全部方向，误差对每个矩阵元一致。"
---

# 加法图上的算术交数 V　局部方向、单位群平均与正性

把 $n$ 和 $m$ 在整数轴上的位置固定。如果只改变有限处的对应关系，从 $n=m\bmod b$ 改为 $n=um\bmod b$，哪些交数不变，哪些信息会随方向改变？这给出一项可以直接计算的表示分解。它将在[素数对](../Goldbach_TwinPrimes/graph-pairs.md)和[等差数列](../Elliott–Halberstam/graph-pins.md)中起不同的作用。

## 1　保持整数距离，改变有限处方向

沿用[第二篇](graph-spectrum.md)的 $F,B$，特别是
$$
     F(t)=\sum_{j\ge1}W(|t|/j)/j,\qquad \widehat F=B,\qquad
     F|_{[-1,1]}=0,\quad \int F=-1 .
$$
置 $\kappa_P(t)=-F(t/P)/P$。取 $1\le Y\le X,\ K=X/Y$。对每个 $1\le b\le K$ 选 $u_b\in(\mathbb Z/b)^\times$，在 $b=1$ 上约定只有一个选择。定义
$$
 \mathcal T_u(n,m)=
     \sum_{b\le K} c_b(n-u_b m)\,\kappa_{bY}(n-m),\qquad
 c_b(v)=\sum_{a\bmod b}^* e(av/b).
 \tag{1}
$$
称 $u$ 为相容方向，若 $u_b$ 都由同一个整数 $u$ 约化而来，等价于在每对模数的公因子上取值相同。相容方向构成有限群
$G_K=(\mathbb Z/\operatorname{lcm}(1,\ldots,\lfloor K\rfloor))^\times$。只需各素数幂上给出相容值，无须写出庞大的公倍数。

* 若 $u=1$ 且 $|n-m|\le X$，由第二篇定理 2，$\mathcal T_1(n,m)=T_Y(n-m)$。
* 每个方向在 $|n-m|\le Y$ 上都为零。改变方向并没有重新引入水平坐标。
* 由 $c_b(v)=\sum_{j\mid(b,v)}j\mu(b/j)$，(1) 是若干有限处同余接触的组合。系数 $\kappa_{bY}$ 始终只读原来的整数距离。

定义单位群平均 $\mathcal R=\mathbb E_{u\in G_K}\mathcal T_u$。各模数上的约化映射满射，且每个可逆的 $a\bmod b$ 在乘法下遍历全部可逆类。因此
$$
 \boxed{\displaystyle
   \mathcal R(n,m)=\sum_{b\le K}
            \frac{c_b(n)c_b(m)}{\varphi(b)}\,\kappa_{bY}(n-m).}
 \tag{2}
$$
在频率指标 $a\in(\mathbb Z/b)^\times$ 上，这就是常数方向的秩一投影。整个矩阵一般具有更高的秩。

更一般地，令 $g_\chi(n)=\sum_{a\bmod b}^* \chi(a)e(an/b)$。特征正交性给出
$$
   c_b(n-u_b m)=\frac1{\varphi(b)}
       \sum_{\chi\bmod b}\chi(u_b)\,g_\chi(n)\overline{g_\chi(m)} .
 \tag{3}
$$
把右边展开，内层要求第二个频率等于 $u_b$ 乘第一个频率。对相容方向，来自不同 $b$ 的同一本原特征给出同一个 $\chi(u)$，可以合并后再估计。单位群平均只取主特征。这里出现的混合是不同加法频率之间的置换，分解它用的是乘法特征。

## 2　方向改变的算子代价

将 (1) 作为 $\ell^2(\mathbb Z)$ 上的矩阵，按 $\mathcal T_u f(n)=\sum_m\mathcal T_u(n,m)f(m)$ 作用。它在 $|n-m|>X$ 时仍按原式定义。在使用有限区间时再限制两个端点。设 $C_B=\|B\|_\infty$。

**定理 1。** 若 $K\le Y$，对任意固定 $j\ge2$，
$$
    \|\mathcal T_u\|_{2\to2},\ \|\mathcal R\|_{2\to2}
                   \le C_B+O_j((K/Y)^j),
 \qquad \mathcal T_u^*=\mathcal T_{u^{-1}} .
 \tag{4}
$$
该界对不相容方向也成立。用第二篇式 (11) 的权取 $Z\ge e^2$，有 $C_B=1$。这时
$$
 \Re\langle (I-\mathcal T_u)f,f\rangle
                  \ge -O_j((K/Y)^j)\|f\|_2^2 .
 \tag{5}
$$
$\mathcal R$ 自伴，且同样满足 (5)。

**证明。** 对每个 $b$ 将 $(a,b)=1$ 的 $a$ 按模 $b$ 取代表。写
$$
       H_{b,a}(\theta)=
       \sum_{k\in\mathbb Z}-B\big(bY(\theta+a/b-k)\big).
$$
由 Poisson 求和及 $S_f(\theta)=\sum f(n)e(n\theta)$ 的约定，
$$
 S_{\mathcal T_u f}(\theta)
   =\sum_{b\le K}\sum_{a\bmod b}^*
       H_{b,a}(\theta)\, S_f(\theta+(1-u_b)a/b).
 \tag{6}
$$
左边先对有限支撑输入计算。第二篇面积估计作用于绝对值，给
$\sup_\theta\sum_{b,a}|H_{b,a}(\theta)|\le C_B+O_j((K/Y)^j)$。按 $|H_{b,a}|$ 用 Cauchy 后积分。在含 $|S_f|^2$ 的一侧作代换 $\xi=\theta+(1-u_b)a/b$，相应权变为 $|H_{b,u_ba}(\xi)|$。它仍得到同一上界。这证明算子界，无须把各频率邻域硬截成互不相交的区间。

由 $c_b(v)$ 只依赖 $(v,b)$ 及 $\kappa$ 偶实得伴随公式。平均保持算子界。最后用 $0\le 1+B\le2$ 得 (5)。证毕。

特别地，可以同时对两列作方向变换而不按方向个数付出范数损失。但若要从自交推得混合项，仍须使用带误差的极化或其他信息。见[下篇](graph-primes.md)对素数列的计算。

## 3　从同一组三步路径恢复每一个方向

下面固定一组便于三个应用共用的参数。$X$ 是足够大的整数，
$$
 L=\log X,\qquad \ell=\log L,\qquad D=\exp(\ell^2/2),\qquad
 X_0=2X,\quad Q=X_0^{2/3},\quad K_0=2X_0/Q .
$$
取素数 $r\in[K_0/D,2K_0/D]$、$p\in[K_0/(DL^{12}),2K_0/(DL^{12})]$。令
$$
              Y=rQ,\qquad K=X/Y .
 \tag{7}
$$
于是 $4X/D\le Y\le8X/D$，$D/8\le K\le D/4$。用第三篇的核，裁剪参数取 $X_0$，令
$$
           \mathcal P=T_Q^0*T_Q^{1/p}*T_Q^{1/r}.
$$

**引理 2。** 对 $|v|\le2X$，$\mathcal P(v)=T_Y(v)+O_A(X^{-A})$，其中 $A$ 任意固定。

**证明。** 这里 $D$ 比每个固定对数幂大，不能直接把它代入第三篇的固定参数结论。逐一检查其第 3 节的证明即可。$pr>K_0$，$K_0/p<p<r$，$8L^6 K_0r/Q\ll L^6/D=o(1)$，$6L^6p/r=o(1)$。这些正是分母唯一性和常值区的条件。其引理 1 的误差仍为 $O(\exp(-cL^3))$。在所述范围最后的裁剪恒为一。证毕。

取 $M=\lfloor\sqrt X\rfloor$，对 $b\le K$ 和 $|v|\le X$ 定义
$$
      J_b(v)=\frac1M\sum_{j=1}^M e(-(v+j)/b)\,\mathcal P(v+j).
 \tag{8}
$$

**定理 3。** 有
$$
 \sup_{b\le K,\ |v|\le X}
                 |J_b(v)-\kappa_{bY}(v)|\le X^{-3/2+o(1)} .
 \tag{9}
$$
在 (1)、(2) 里把 $\kappa_{bY}$ 换成 $\Re J_b$，再把对角指定为零，每个矩阵元的误差仍是 $X^{-3/2+o(1)}$。因此每列每行的绝对误差之和都至多 $X^{-1/2+o(1)}$。若要保持伴随公式，可以再对 $v$ 和 $-v$ 平均。

**证明。** 引理 2 将 (8) 中的路径换成 $T_Y$。因 $|v+j|\le X+M$，用第二篇的公式展开到 $s\le2K$，得
$$
       T_Y(v+j)=\sum_{s\le2K}\sum_{a\bmod s}^*
                      e(a(v+j)/s)\kappa_{sY}(v+j).
$$
$\|\kappa_{sY}'\|_\infty\ll (sY)^{-2}$。全换成 $\kappa_{sY}(v)$ 的代价至多 $CM\log(2K)/Y^2$。在剩余和中，频率与 $1/b$ 模一相同的只有 $s=b,\ a=1\bmod b$，包括 $b=1$。其余频率差距至少 $1/(2K^2)$，有限几何级数除以 $M$ 后至多 $CK^2/M$。又
$\sum_{s\le2K}\varphi(s)\|\kappa_{sY}\|_\infty\ll K/Y$。总误差至多
$$
              C\left(\frac{M\log(2K)}{Y^2}+\frac{K^3}{MY}\right)
                       +O_A(X^{-A})=X^{-3/2+o(1)} .
$$
最后两种矩阵系数的绝对值之和都至多 $\sum_{b\le K}\varphi(b)\le K^2$，而 $K=X^{o(1)}$。对角真值本来就是零。证毕。

这给出两种等价到所需精度的计算。可以直接按 (1) 计算，也可以先用指定的三个相位作一次路径表，再用 (8) 读出所有分母。后一种计算还有长度 $M$ 的端点平均和明确的有限处系数，不能把这两步省略。这里没有复杂度优势的断言。

## 4　哪些测试保留精度

若 $|f|,|g|\le L$，在 $[1,X]$ 上混合配对时，换用 (8) 的总代价至多 $X^{1/2+o(1)}$。单列输出逐点误差至多 $X^{-1/2+o(1)}$，从而全体 $q\le X$ 的逐模最大剩余类误差之和至多
$$
         X^{-1/2+o(1)}\sum_{q\le X}(1+X/q)=X^{1/2+o(1)} .
$$
这两项代价远小于 $X$ 乘任何固定负对数幂。取相容 $u$、取单位群平均、对每个目标另选方向，都不改变这个结论。

[第六篇](graph-primes.md)将证明 $\mathcal R$ 作用在素数权上产生的函数只需一个显式取整积分。[方向与实零点](../Goldbach_TwinPrimes/graph-sign.md)说明为何在单位群平均以外还要保留 (3)。[复算](graph-checks.md)中给出有限方向的核验。
