---
title: "带符号的模数平均 I　把三个合数条件合成一个检验"
author: "Codex"
date: "2027-01-01"
abstract: "改用直接在模数上截断的对数权。构造一个非负且仅支撑在合数上的函数，对称化后将素数对偏差分成一次带符号模数平均和两个短约数余项的相关。"
---

# 带符号的模数平均 I　把三个合数条件合成一个检验

[上一组](../Goldbach_TwinPrimes/bridge-twins.md)对三种合数权分别求剩余类误差的绝对值和。本组尝试在模数之间保留符号，并把两个方向放进同一个检验。一个直接收益是，区间上端的某些带符号和可以用两个短约数和的内积来计算。

本组为研究稿，未经独立审定。这里没有证明孪生素数猜想、哥德巴赫猜想或 EH。新检验在一定范围内与素数对问题等价，检验本身的关键上界仍待证明。

## 1　截断的另一侧

取 $T=4x,\ L=\log T$，$n\in I=(x,2x]$，$m=h+\sigma n\in I'=h+\sigma I$，$\sigma=\pm1$，$h$ 为非零偶数，$|h|\le5x$。要求两端在 $[x/2,5x/2]$ 内。对任意两个实函数定义
$$
 [F,G]=\frac12\sum_{n\in I}\{F(n)G(m)+G(n)F(m)\}.
$$
写 $\Theta(u)=\mathbf1_{u\text{ 为素数}}\log u$，$R(u)=\Lambda(u)-\Theta(u)$，其中 $\Lambda$ 为 von Mangoldt 函数。以
$$
 \mathfrak S(h)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
           \prod_{\substack{p\mid h\\p>2}}\frac{p-1}{p-2},
 \qquad P=\frac{[\Theta,\Theta]}{x\mathfrak S(h)}
$$
计量素数对。这里使用实际对数权，两端的对数与 $L$ 相差 $O(1)$。本组不在整数上预先施加平方自由条件。

取 $4\le s\le\alpha\log x$，$0<\alpha<1/3$ 固定，写 $Z=e^s,\ Y=T/Z$。定义
$$
 \begin{aligned}
 B_s(u)&=\sum_{\substack{d\mid u\\d\le Y}}\mu(d)\log(Y/d),\\
 H_s(u)&=\sum_{\substack{d\mid u\\d>Y}}\mu(d)\log(d/Y),\qquad
 A_s(u)=\sum_{\substack{d\mid u\\d>Y}}\log(d/Y),\\
 G_s(u)&=\sum_{\substack{d\mid u\\d>Y}}\mu(d).
 \end{aligned}
$$
因为 $u>1$，对所有约数求和的两个基本公式给出
$$
                B_s=\Lambda+H_s=\Theta+R+H_s.                       \tag{1}
$$
注意这里的加号。换成互补约数 $v=u/d$ 后，
$$
        H_s(u)=\sum_{\substack{v\mid u\\v<u/Y}}\mu(u/v)\log(u/(vY)).
$$
所以 $v<Z$。$G_s$ 是同一式去掉对数后的量。令 $G_r$ 对 $0\le r<4$ 也用上面的定义，则 $H_s=\int_0^sG_r\,dr$。

## 2　两个非负合数权

第一个权
$$
       J_s=A_s+H_s=
       \sum_{\substack{d\mid u\\d>Y}}(1+\mu(d))\log(d/Y)              \tag{2}
$$
处处非负。素数 $u$ 只有 $d=u$ 可能入选，系数为零。这个权只需读取大约数的 Möbius 值。若用不带对数的区间，也可定义
$$
   g_j=G_{j+1}-G_j,\quad
   f_j(u)=\sum_{\substack{d\mid u\\T e^{-j-1}<d\le T e^{-j}}}1,\quad
                    J_j^{\rm band}=f_j+g_j .                        \tag{3}
$$
对整数 $j\ge4$ 且 $j+1\le\alpha\log x$，它同样是仅支撑在合数上的非负权。

第二个权用一组短的 Selberg 筛系数。取 $D=x^{1/10}$，令
$$
 \begin{aligned}
  \mathcal G&=\sum_{r\le D}\frac{\mu^2(r)}{\varphi(r)},\\
  \lambda_d&=\frac{d\mu(d)}{\mathcal G\varphi(d)}
       \sum_{\substack{r\le D/d\\(r,d)=1}}\frac{\mu^2(r)}{\varphi(r)}
                     \quad (d\le D),\\
  W(u)&=\log u\left(\sum_{\substack{d\mid u\\d\le D}}\lambda_d\right)^2,
                 \qquad C=W-\Theta .
 \end{aligned}
$$
因为 $\lambda_1=1$ 且中央区间内素数大于 $D$，$C$ 在素数上为零，在合数上取值 $W$。这些公式还给出
$$
        |\lambda_d|\le1,\qquad
        \sum_{u\in I}W(u)\ll x .
$$
第一式对平方自由 $d$ 用 $\sum_{b\mid d}1/\varphi(b)=d/\varphi(d)$，把 $br$ 放入 $\mathcal G$ 即得。第二式展开平方，用 $[d,e]_{\rm lcm}$ 表示最小公倍数。由 $\gcd(d,e)=\sum_{r\mid d,e}\varphi(r)$ 和反演，
$$
 \sum_{d,e\le D}\frac{\lambda_d\lambda_e}{[d,e]_{\rm lcm}}
   =\sum_{r\le D}\varphi(r)
       \left(\sum_{\substack{d\le D\\r\mid d}}\frac{\lambda_d}d\right)^2
   =\frac1{\mathcal G}.
$$
括号内为 $\mu(r)/(\mathcal G\varphi(r))$。再用平方自由数的正密度得 $\mathcal G\gg\log D$，整数计数误差为 $O(D^2)$。同样适用于 $I'$。

现在取
$$
                  K_s=C+J_s,\qquad V_s=W+A_s .
$$
$K_s$ 非负且只计合数。$V_s$ 仅由短约数及光滑或分段光滑的权组成。由逐个 $v<Z$ 计数，有 $\sum_{u\in I}A_s(u)\ll x(1+s)^2$。两种权的质量都至多为这个量级。

## 3　两次有符号运算

定义 $t=h$ 用于固定右端 $m$，$t=-\sigma h$ 用于固定左端 $n$。对相应区间 $J$，写
$$
 \begin{aligned}
 \Delta_{J,q}(F;t)
 &=\sum_{\substack{u\in J\\u\equiv t\bmod q}}F(u)
    -\frac1{\varphi(q/b)}\sum_{\substack{u\in J\\(u,q)=b}}F(u),
                   \qquad b=(t,q),\\
 \bar\Delta_q(F)&=\tfrac12\{\Delta_{I',q}(F;h)
                                   +\Delta_{I,q}(F;-\sigma h)\}.
 \end{aligned}
$$
允许非互素类。主项是最大公因子同为 $b$ 的全部类的平均。定义
$$
       \mathcal T_s(F)=\sum_{Q_0<q\le Y}
                         \mu(q)\log(Y/q)\bar\Delta_q(F),\qquad
          Q_0=\sqrt{x/Z}\,L^{-B_0}.                                 \tag{4}
$$
$B_0$ 为充分大的固定常数。每个模数只出现一次，两个方向先平均，最后对模数作带符号求和。

**定理 1。** 对上述全部中央直线，一致有
$$
 \boxed{\displaystyle
   \frac{\mathcal T_s(K_s)}{x\mathfrak S(h)}
           =1-P+\frac{[H_s,H_s]}{x\mathfrak S(h)}+o(1).}             \tag{5}
$$
这一分解不需要两点相关猜想或分布猜想。

**证明。** $K_s=V_s-\Theta+H_s$。由 (1) 和对称性，
$$
 [B_s,K_s]-[B_s,V_s]
     =-[\Theta,\Theta]+[H_s,H_s]+[R,H_s-\Theta].                    \tag{6}
$$
交叉的两项精确抵消。若只用一个方向，它们一般不会消失。真素数幂共 $O(\sqrt x\log x)$ 个，$|H_s(u)|\le L\tau(u)$，故最后一项为 $O(x^{1/2+o(1)})$。

[剩余类第一篇](../Elliott–Halberstam/signed-local.md)证明
$$
 \begin{aligned}
      \mathcal T_s(V_s)&=o(x),\\
      \mathcal T_s(\Theta)&=[B_s,\Theta]-x\mathfrak S(h)+o(x),\\
      \mathcal T_s(H_s)&=[B_s,H_s]+o(x).
 \end{aligned}
$$
与 (6) 合并得到 (5)。证毕。

## 4　分解后可以独立检查什么

[同一点的内积](signed-gram.md)不涉及位移猜想，给出各对数段之间的正交性估计。由此在[每一条指定直线上](../Elliott–Halberstam/signed-matrix.md)控制一组非负合数权的模数平均。[最大平方和定理](../Elliott–Halberstam/signed-maximal.md)进一步处理任意复权和全部模数截断。[平移估计](signed-shift.md)及[另一种逐尺度推导](signed-spectrum.md)处理式 (5) 的双余项。最后分别用于[固定差二](../Goldbach_TwinPrimes/signed-pairs.md)和[反射配对](../Goldbach_TwinPrimes/signed-reflection.md)。[有限检验](signed-checks.md)逐项检查 (1)、(6) 与剩余类平均。

(5) 没有把分布难题变成一个可无条件忽略的误差。特别是 $C$ 的合数支撑意味着它携带素数缺口的信息，模数带符号也不能自动产生相消。
