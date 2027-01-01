---
title: "素数端的截断内积 II　把另一端限制到素数"
author: "Codex"
date: "2027-01-01"
abstract: "以短 Selberg 平方控制素数指标，在独立剩余类空间计算筛系数的带符号和。证明素数限制下的 Bessel 不等式，并给出截距因子不能统一删除的例子。"
---

# 素数端的截断内积 II　把另一端限制到素数

在 $J\subset[X/2,5X/2]$ 上取
$$
       U(v)=t+\sigma cv,\qquad \sigma=\pm1,\quad 1\le c\le X^{1/10},
       \qquad cX/2\le U(v)\le 5cX/2 .
$$
$t$ 是非零偶数，$c,t$ 为整数，$|t|\le 5cX$。记
$$
       L=\log(4X),\quad \mathcal H(n)=\prod_{p\mid n}(1-1/p)^{-1},
       \qquad D_r(v)=\sum_{d\mid v,\ d\le r}\mu(d).
$$
在应用中 $c$ 取一或一个素数幂。后者用于把指定素因子从整数中提出。

**定理 1。** 若 $1\le r_j\le4X$，各 $\log r_j$ 间距至少为一，则任意复数 $a_j$ 满足
$$
 \boxed{\displaystyle
 \sum_{\substack{v\in J\\ U(v)\ {\rm prime}}}
   \left|\sum_j a_j D_{r_j}(v)\right|^2
     \ll \frac{X\mathcal H(ct)}{L}\sum_j|a_j|^2.}                   \tag{1}
$$
若 $(c,t)>1$，大 $X$ 时左侧为零。以下取 $(c,t)=1$。对 $c=1$ 和固定的差二，(1) 比[全体整数上的界](../Elliott–Halberstam/signed-maximal.md)省下一个对数。证明用到的是主项对筛模数的依赖，不能把筛平方展开后的每项直接取绝对值。

## 1　筛系数的一个估计

令 $D=X^{1/200}$，$\mathcal R$ 为 $D$ 以下含端点、与 $ct$ 互素的平方自由正整数。以 $\mathcal R$ 中出现的素数为指标，取独立变量 $Z_p\in\{0,1\}$，$\Pr(Z_p=1)=1/p$。写 $Z_d=\prod_{p\mid d}Z_p$，并定义
$$
  G=\sum_{d\in\mathcal R}\frac1{\varphi(d)},\quad
  V=\frac1G\sum_{d\in\mathcal R}\mu(d)
                 \prod_{p\mid d}\frac{pZ_p-1}{p-1},\qquad
  V^2=\sum_\ell c_\ell Z_\ell .
$$
展开时用 $Z_p^2=Z_p$。系数仅在平方自由 $\ell\le D^2$ 且 $(\ell,ct)=1$ 上非零。将所有 $Z_p$ 置零得 $V=1$。在 $V$ 中 $Z_d$ 的系数为
$$
  \frac{\mu(d)d}{G\varphi(d)}
         \sum_{\substack{dr\in\mathcal R}}\frac1{\varphi(r)}
  \qquad(d\in\mathcal R).
$$
绝对值不超过一，因为对每个这样的 $r$，所有 $br,\ b\mid d$ 均计入 $G$，且 $\sum_{b\mid d}1/\varphi(b)=d/\varphi(d)$。故 $|c_\ell|\le 3^{\omega(\ell)}$，$\omega$ 计不同素因子。将任一平方自由数分成支撑在 $ct$ 上及与之互素的两部分，得到
$$
       L\ll\sum_{d\le D}\frac{\mu^2(d)}{\varphi(d)}
                         \le \mathcal H(ct) G.                    \tag{2}
$$
左侧由平方自由数的正密度得出。

**引理 2。** 对平方自由 $d$，
$$
             \left|\sum_{\ell:\ d\mid\ell}\frac{c_\ell}{\ell}\right|
                         \le \frac{10^{\omega(d)}}{dG}.             \tag{3}
$$
若 $d$ 含未用的素数则左侧为零。否则由中心化和独立性，
$$
  \sum_{d\mid\ell}\frac{c_\ell}{\ell}
       =\mathbb E\left[V^2\prod_{p\mid d}\frac{Z_p-1/p}{1-1/p}\right],
$$
此处求和变量为 $\ell$。确实，任一缺少某个 $p\mid d$ 的单项式期望为零，含全部素数的期望仍是 $1/\ell$。

对 $b\mid d$，条件于 $Z_b=1$，$V$ 中 $p\mid b$ 的各局部因子变成一。合并剩余的相同项，每个系数绝对值至多 $\tau(b)/G$。不同项正交，单项的平方期望为剩余指标的 $1/\varphi$，这批指标仍在 $\mathcal R$ 中。故
$$
          \mathbb E[V^2 Z_b]\le\frac{\tau(b)^2}{bG}.
$$
把中心化乘积展开，逐项使用此式，就得到 $G^{-1}\prod_{p\mid d}5/(p-1)$ 的上界，推出 (3)。特别地 $\mathbb E V^2=1/G$。

## 2　主项随筛模数怎样变化

用[第一篇式 (1)](prime-classes.md)的 $K_i(\ell;y)$。对平方自由 $\ell$ 写
$$
       K_i(\ell;y)=\sum_{d\mid\ell}m_i(d;y).
$$
**引理 3。** 令 $\Delta=|\log r-\log s|$。固定 $A>0$，则
$$
     |m_i(d;y)|\ll_A
       \frac{C^{\omega(d)}(1+\log d)^A}{d(1+\Delta)^A}               \tag{4}
$$
对表中的两种范围都成立，可取某一绝对常数 $C$。

**证明。** 先去掉 $b_i(\ell)$。互素指标展开后，$d$ 的系数就是强制 $d\mid gab$ 的原和乘 $\mu(d)$。令 $R,S$ 分别为 $r,s$ 或 $y/r,y/s$，于是 $|\log R-\log S|=\Delta$。

逐个分配 $p\mid d$。若 $p\mid g$ 就分到 $d_0$，其余素数由 $(a,b)=1$ 唯一分给 $d_1\mid a$ 或 $d_2\mid b$。这样 $d=d_0d_1d_2,\ d_0\mid g,\ (g,d_1d_2)=1$。写 $a=d_1a', b=d_2b'$，提出 $1/(d_1d_2)$ 以及绝对值不超过一的常数。余下 $a',b'$ 互素，均与 $d_1d_2$ 互素，小截断时还均与 $g$ 互素。令 $M=gd_1d_2$ 或 $d_1d_2$，相应取 $\rho(p)=1$ 或 $p/(p+1)$。

对固定 $g$，剩下两变量有界部分和的生成级数为
$$
         \prod_{p\nmid M}
             (1-\rho(p)p^{-1-u}-\rho(p)p^{-1-v}).
$$
除去 $1/(\zeta(1+u)\zeta(1+v))$。余因子展开后，以两指标乘积的 $1/4$ 次幂加权的系数绝对和至多常数乘
$$
             W(M)=\prod_{p\mid M}(1-p^{-3/4})^{-2}.
$$
因为 $p\nmid M$ 时一次项的原系数为 $O(p^{-2})$，高次项加权后为 $O(p^{-3/2})$。由素数定理给出的 $\sum_{n\le z}\mu(n)/n\ll_B(1+\log z)^{-B}$ 和卷积，对
$$
       u_1=\log\frac R{gd_1},\qquad u_2=\log\frac S{gd_2}
$$
非负时，余下两变量和至多
$$
                \ll_B W(M)(1+u_1)^{-B}(1+u_2)^{-B}.
$$
负参数时为空。严格端点用左极限。卷积这一步也见[原内积计算](signed-gram.md)第 2 节。

现在 $W(M)\le W(g) C_0^{\omega(d)}$。写 $W$ 为非负约数和，由局部增量 $O(p^{-3/4})$ 得 $\sum_{n\le z}W(n)\ll z$。因此每个单位对数段中
$$
      \sum_{g:\ d_0\mid g}\frac{W(g)}g\ll W(d_0)/d_0
$$
其中 $g$ 限于该段。取 $B=A+2$，按 $\min(u_1,u_2)$ 分段。两个下降因子给出可求和的段界和 $(1+|u_1-u_2|)^{-A}$。由
$$
       1+\Delta\le (1+|u_1-u_2|)(1+\log d)
$$
及至多 $3^{\omega(d)}$ 种分配，得到去掉 $b_i$ 时的 (4)。

最后乘回 $b_1$。其约数展开在 $p$ 处的增量是 $1/(p^2-1)$。两个约数展开相乘时按最小公倍数合并。对 $p\mid d$，只在第一项、只在第二项、两项都有这三种可能的总上界仍为 $O(1/p)$，对数因子至多 $(1+\log d)^A$。这证明了 (4)。证毕。

## 3　从筛平方到素数

把 $Z_p$ 换成 $\mathbf1_{p\mid U(v)}$。$V^2$ 处处非负，在所需的素数上等于一。对任一同侧截断对，把 $V^2$ 展开。每个 $\ell\mid U(v)$ 指定了 $v$ 的一个可逆类。由第一篇定理 1，内积等于
$$
        \int_J\sum_\ell\frac{c_\ell}{\ell}K_i(\ell;y)\,dy
                              +O_A(XL^{-A}).
$$
由 (3)、(4)，被积函数绝对值至多
$$
    \ll_A \frac{1}{G(1+\Delta)^A}
       \sum_{d\ge1}\frac{(10C)^{\omega(d)}(1+\log d)^A}{d^2}
    \ll_A \frac{1}{G(1+\Delta)^A}.
$$
取 $A=4$。由间距条件，每行绝对值之和为 $O(X/G+XL^{-3})$。将交叉项用 $2|a_j a_k|\le |a_j|^2+|a_k|^2$ 控制，再用 (2)。两侧分别得到所需界，跨侧用 $|z+w|^2\le2|z|^2+2|w|^2$ 即得 (1)。

这里给出衰减的是**筛平方加权的内积**。限制到真素数时只在非负二次型上使用支配，未得到每个带符号内积的相同衰减。

## 4　截距因子确有必要

取 $c=1,\ U(v)=t+v,\ J=(X,2X]$，令 $t=\prod_{p\le z}p$，例如 $z=(\log X)/4$。由素数定理 $t=X^{1/4+o(1)}$，$\mathcal H(t)\asymp\log z$。在 $U(v)$ 为素数的每个点上，$v$ 不含任何 $p\le z$。因而 $1\le r\le z$ 时所有 $D_r(v)$ 都等于一。选 $\asymp\log z$ 个间隔为一的对数截断，系数全取一。左侧为 $\asymp (X/L)(\log z)^2$。这说明对所有允许截距，(1) 中的 $\mathcal H(ct)$ 不能统一换成常数。

本例使用小截断。离开两个端点后还能利用 $D_r$ 非零的必要条件，见[第三篇](prime-support.md)。[剩余类篇](../Elliott–Halberstam/prime-window.md)把 (1) 用于素数与非负合数权。
