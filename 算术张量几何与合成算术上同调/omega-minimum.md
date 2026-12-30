---
title: "分辨素因子奇偶性的算术交数 VIII　平方权下最小因子的位置"
author: "Codex"
date: "2026-12-30"
abstract: "证明中心反射平方权的最小对数坐标服从统一误差为因子数负二分之一次幂的 Gamma 近似。给出负次矩和一次反射权的逐层绝对矩界。"
---

# 分辨素因子奇偶性的算术交数 VIII　平方权下最小因子的位置

沿用[第七篇](omega-energy.md)的 $H_r,\nu_k,c_{k,r}$。取固定 $r\ge1$，$k>r$ 且 $k-r$ 为奇数。按
$$
          d\mathbb P_{k,r}(x)=c_{k,r}^{-1}H_r(x)^2d\nu_k(x)
$$
抽取分解，记 $m_*=\min_i x_i,\ U=\log(1/m_*),\ \rho=r+1/2$。这里 $x_i$ 已除以总长度。对整数分解，$U$ 对应 $\log(\log n/\log P^-(n))$。

## 1　分布与误差

**定理 1。** 若 $G\sim {\rm Gamma}(k+1,\text{速率 }2r+1)$，则
$$
 \sup_{B\in\mathbb R}|\Pr(U\le B)-\Pr(G\le B)|\ll_r k^{-1/2}.             \tag{1}
$$
从而 $((2r+1)U-k)/\sqrt k$ 趋于标准正态。另对每个固定 $0<a<2$，
$$
             \int H_r^2 m_*^{-a}\,d\nu_k
                     \ll_{a,r}(\rho-a/2)^{-k}.                       \tag{2}
$$
例如一次反射只留下偶数高层，在这些层上，最小对数坐标典型为 $\exp(-k/3+O_{\Pr}(\sqrt k))$。这里概率是按平方质量抽取的，未对同一次数的整数作均匀抽样。

## 2　截去小坐标对频率积分的影响

取第七篇中独立的 $T\sim{\rm Gamma}(2r,1)$，$y_i=T x_i$，$\widetilde U=\log(1/\min_i y_i)=U-\log T$。设 $B\ge0,\ z=e^{-B}$。在该篇式 (4) 中取 $g_B(y)=\mathbf1_{y\ge z}$。记 $u=\xi+\eta,\ v=\xi-\eta,\ t=\log((1+u^2)/(1+v^2))$。有
$$
 \begin{aligned}
 Q_B&=Q_{g_B}=2(F_z(v)-F_z(u)),\\
 F_z(b)&=\int_z^\infty e^{-x}\cos(bx)\frac{dx}x
       =\left(B-\tfrac12\log(1+b^2)\right)_++O(1).
 \end{aligned}
$$
第二式对 $b,z$ 一致。若 $|b|\le1$，直接与 $[z,1]$ 上常数一的积分比较。若 $|b|>1$，先积至 $1/|b|$，之后用分部积分，起点大于 $1/|b|$ 时只作后一项。

写 $C$ 为可增大的绝对常数。由上式和删掉的积分得
$$
 \begin{aligned}
 |Q_B|&\le\min(t,2B)+C,\\
 |t-Q_B|&\le C(1+v^2)e^{t-2B},\qquad |Q_B|\le Ct .                     \tag{3}
 \end{aligned}
$$
第一行来自两个正部之差。第二行的前一界对 $0<x<z$ 用 $|\cos(vx)-\cos(ux)|\le u^2x^2$。后一界在 $b\ge0$ 用 $|F_z'(b)|\ll b/(1+b^2)$，小 $b$ 时用 $|\sin(bx)|\le bx$，大 $b$ 时对指数积分直接计算，再从 $|v|$ 积至 $u$。

还需要
$$
              |t-Q_B|\ll 1+\log_+\big((1+v^2)e^{t-2B}\big)
                    \quad\text{当 }(1+v^2)e^{t-2B}\ge1 .               \tag{4}
$$
在删去部分先用二次界至 $1/u$，其余直接积 $2/x$ 即可。式 (4) 中 $\log_+x=\max(0,\log x)$。

**引理 2。** 允许再取一个固定的 $0\le g\le1$，要求它在零的某邻域恒为一。把第七篇式 (4) 中的 $Q_{g g_B}^k$ 换为
$$
                     \mathbf1_{t\le2B}\, Q_g^k                         \tag{5}
$$
后，积分差的绝对值除以 $c_{k,r}$ 为 $O_{r,g}(k^{-1/2})$，对 $B\ge0$ 一致。

**证明。** 以下均用第七篇式 (6) 的变量。$Q_g-t$ 与 $Q_{g g_B}-Q_B$ 均为 $O_g(1)$，因为改动的积分在零附近消失。在 $0<t<1$ 上，单个积分的绝对值在除去共同系数后至多为 $O_g(C_g^k)$。保留 $r+1$ 个因子用第七篇的绝对可积界，余下各因子有界即可。相对于 $k!/\rho^{k+1}$ 此项可忽略。

在 $1\le t\le2B$ 上，被删积分的绝对值至多为
$$
                 O\big((1+v^2)^{1/2}e^{(t-2B)/2}\big).
$$
这由积分的二次界与对数界得到，乘以 $g$ 后仍成立。差的 $k$ 次幂估计使用
$$
     |a^k-b^k|\le k|a-b|\max(|a|,|b|)^{k-1}.
$$
$D_r$ 有界，$v$ 的积分因 $\rho\ge3/2$ 收敛。对 $t$ 使用 Stirling 公式给出的
$$
       \sup_{t\ge1}\frac{k(t+C_g)^{k-1}e^{-\rho t}}{k!/\rho^{k+1}}
                                 \ll_{r,g} k^{-1/2}.
$$
剩余的指数 $e^{(t-2B)/2}$ 积分有界。对于 $t>\max(1,2B)$，只需估计原截断积分。它至多是常数乘 $(2B+C_g)^k e^{-2\rho B}$，除以同一分母亦为 $O_{r,g}(k^{-1/2})$。这证明引理。所有幂次估计允许负底数。

## 3　去掉额外的总长度

对 $g=1$ 用引理 2 和第七篇式 (7)。$\Pr(\widetilde U\le B)$ 与 $\Pr(G\le B)$ 一致相差 $O_r(k^{-1/2})$。负 $B$ 按 $B=0$ 处的概率作上界即可。

要从 $\widetilde U$ 换回 $U$，不能说二者只差一个固定常数。由 Gamma 密度上界，任意区间 $J$ 有
$$
  \Pr(\widetilde U\in J)\ll_r(1+|J|)/\sqrt{k}.
$$
因 $U,T$ 独立，先限制 $|\log T|\le1$，概率为固定正数，故
$$
  \Pr(U\in J)\Pr(|\log T|\le1)
                \le\Pr(\widetilde U\in J+[-1,1]).
$$
于是 $U$ 也有相同的区间上界。把 $U$ 的分布函数在 $B+\log T$ 处对 $T$ 平均，与 $B$ 处的差至多为 $O_r((1+\mathbb E|\log T|)/\sqrt{k})$。这证明 (1)。$G$ 是 $k+1$ 个同速率指数变量的和，正态极限随之得到。

## 4　负次矩与绝对质量

由 (3)、(4)，对 $0<a<2$，
$$
       \int_0^\infty e^{aB}|t-Q_B|\,dB
                         \ll_a (1+v^2)^{a/2}e^{at/2}.                 \tag{6}
$$
可在 $2B=t+\log(1+v^2)$ 处分段。将
$$
 e^{a\widetilde U}\le1+a\int_0^\infty e^{aB}\mathbf1_{\widetilde U>B}\,dB
$$
取期望。在频率积分中，尾概率对应 $t^k-Q_B^k$。用 (6) 与幂差界，当 $t\ge1$ 时，乘回 $c_{k,r}$ 后贡献至多
$$
 \ll_{r,a}\frac1{(k-1)!}
 \int_1^\infty (t+C)^{k-1}e^{-(\rho-a/2)t}dt
 \int_{\mathbb R}(1+v^2)^{-\rho+a/2}dv
      \ll_{r,a}(\rho-a/2)^{-k}.
$$
最后的 $v$ 积分用 $a<2\le 2r$。$0<t<1$ 时用 $|Q_B|\le Ct$ 和 $D_r\ll_r t^{-r-3/2}$，若 $k\ge r+2$ 则贡献至多 $O_{r,a}(C^k/(k-1)!)$。$k=r+1$ 直接以 $|H_r|\ll_{k,r}\min x_i$ 证明 (2)，固定层的对数幂可积。由于 $\mathbb E T^{-a}=\Gamma(2r-a)/\Gamma(2r)>0$，可把 $e^{a\widetilde U}$ 换成 $m_*^{-a}$。定理证毕。

还有一个简单的独立积分。对 $a>0$，
$$
         \int m_*^a\,d\nu_k\le a^{1-k}.                              \tag{7}
$$
将 $1=\sum x_i$ 放入分子，消去其中一个坐标的分母。剩余 $k-1$ 个坐标放宽到单位立方体，最小值也只在这些坐标中取。换为 $-\log x_i$ 后，得到 $\int_0^\infty a e^{-at}t^{k-1}dt/(k-1)!$。

**推论 3。** 对一次反射和偶数 $k\ge2$，有
$$
       \int |H_1|\,d\nu_k
                \ll (2\sqrt2/3)^k .                                 \tag{8}
$$
用 Cauchy 不等式、(2)、(7)，取 $a=3/2$。更一般地，固定 $0<\delta<1/12$，把 (7) 的指数改成 $3/2-2\delta$，得到 $\sum_{k\ge2}\int |H_1|m_*^{-\delta}d\nu_k<\infty$。这是单端分解空间上的估计。可比较 [Wakid 预印本定理 1.1](https://hexagonmath.org/pdf/2612.07344v1)给出的二元和的尾界，二者所积分的对象不同。

下一篇保留引理 2 中的 $g$，借此同时读取大坐标和最小坐标。
