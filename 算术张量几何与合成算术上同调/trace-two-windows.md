---
title: "素数图的条件配对 XLI　不相交零点窗口之间的乘积"
author: "Codex"
date: "2026-12-30"
abstract: "在两个任意分开的普通 ζ 零点窗中读取交叉乘积，恢复指定位置的素数平方权以及两位置的联合权。两窗中心的共同平移不必已知。可以要求每一对零点都相隔窗口半宽的固定倍数，或取更远的间隔。"
---

# 素数图的条件配对 XLI　不相交零点窗口之间的乘积

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

[第三十九篇](trace-relative-sampling.md)使用同一窗口中的两点和，里面包括了对角。下面分开两个窗口。即使强制所有两点都相距很远，仍能读取逐点的素数权。这里的相距很远指未按平均零点间距归一化的纵坐标差。

## 1　两个窗口和本地变换

使用[第四十篇](trace-short-products.md)的参数 $L=\log X,\ \log L\le V=U/k\le U\le L,\ R=C X/V$，以及[第三十八篇](trace-local-spectrum.md)的子窗、核和允许的例外精度。选
$$
                  2R\le T_1<T_2\le X^{C_0},\qquad
                            D=T_2-T_1\ge 4R .
$$
$T_1,T_2$ 不要求正好是零点的高度。给出两张表 $s_{j,\rho}=\rho-iT_j$，$|\gamma-T_j|\le R$，计重数，另给出 $D$。可以不知道共同的绝对原点。例如在以两个零点为参考的输入中，$D$ 就是两参考点的纵坐标差。也可预定 $T_1=2R,T_2=6R$。所有跨窗对都满足
$$
                         D-2R\le|\gamma-\gamma'|\le D+2R .
$$
每个整数 $n$ 用它所在的二倍段 $Y(n)$。令
$$
 \begin{aligned}
  Z_j(n)&=-\int g_{n,Y(n)}(v)\,
             F_{j,Y(n)}(\log n+v)\,dv,\\
  F_{j,Y}(t)&=\sum_{|\gamma-T_j|\le R_Y} e^{s_{j,\rho}t}.
 \end{aligned}
$$
对非候选、例外、高次幂以及 $n=1$ 令 $Z_j(n)=0$。先生成小素数表时对小中心直接使用不插值公式并取模，或用下面的对角位置读数再开平方。取 $\lambda(n)=(\log n)\mathbf1_{\mathbb P}(n)$，记 $\lambda_0$ 为在例外上置零的 $\lambda$。

由[第三十八篇式 (4)–(6)](trace-local-spectrum.md)证明中取模以前的带相位等式，对任意固定 $B>0$ 可用足够精度得到
$$
                        Z_j(n)=e^{-iT_j\log n}\lambda_0(n)
                                                +O(X^{-B-3}).       \tag{1}
$$

## 2　位置相同的读数

对 $n\ge2$，令
$$
         b(n)=\frac1{\log n}
                         \Re\big(e^{-iD\log n}Z_1(n)\overline{Z_2(n)}\big).
                                                                    \tag{2}
$$
于是 $b(n)=\lambda_0(n)+O(X^{-B})$，因为 $\lambda(n)^2=\lambda(n)\log n$。用 (2) 时零点从不同的窗中取，参与的**整数**却相同。这里的两种对角要分开。

写 $t,t'$ 为两次积分的频率，$s=s_{1,\rho},\ s'=s_{2,\rho'}$。由第二窗对称性得到
$$
  F_{1,Y}(t)\overline{F_{2,Y'}(t')}
        =e^{t'}\sum_{\rho,\rho'}
                \exp\left(\frac{t+t'}2(s-s')\right)
                \exp\left(\frac{t-t'}2(s+s')\right).              \tag{3}
$$
其中 $s-s'=\rho-\rho'+iD$。在 (2) 中 $Y=Y'$，$|t-t'|\ll L/R_Y$。当 $n\asymp X$，所有中点频率的绝对值均为 $O(LV/X)$。用第三十九篇的等距样本，也只需两窗之间相距 $O(L)$ 个网格的样本乘积，单窗内部不需要作乘积。

## 3　位置不同的读数

对 $n,m\ge2$，令
$$
                     B(n,m)=e^{-iD\log m}Z_1(n)\overline{Z_2(m)} .
$$
由 (1) 得
$$
       B(n,m)=e^{iT_1\log(m/n)}\lambda_0(n)\lambda_0(m)+O(X^{-B}).
                                                                    \tag{4}
$$
因此存在三种用法。

* 不知道绝对高度时取 $|B(n,m)|$，即可恢复两个位置的乘积。若只想保留多项式运算，可取 $|B(n,m)|^2/(\log n\log m)$。后者在原始零点上相当于两对跨窗项。
* 若预先知道 $T_1$，可以先消去 $e^{iT_1\log(m/n)}$ 再取实部，仍然只用一个两点和。
* 若 $T_1\asymp X/V$，且 $n\asymp X,\ |n-m|\le c V$，取足够小的固定 $c$，直接取实部也能保留正权的固定比例。特别在固定差二时，该相位实部为 $1+O(V^{-2})$。这一用法只需知道高度的上界。

在一般的 $n,m$ 上，(3) 中的频率差允许到 $\log(n/m)+O(L/R_{Y(n)}+L/R_{Y(m)})$，并不总趋零。如果只想用趋零的中点频率，可以对每个位置各用一次 (2)，再将两个读数相乘。

## 4　选择两窗的自由

误差界对允许范围的 $T_1,T_2$ 一致。可以预先指定一个大的分离距离，也可以在看到两张表后选取合格的两个中心，只要窗口完整，所需的相对位置已知，估计就不变。不需要任何两个高度窗之间的独立性。若 $D$ 只知道近似值，(2) 中的相位误差至多为 $L$ 乘 $D$ 的绝对误差。按固定幂预留精度即可。

[下一篇](trace-midpoint-jets.md)说明怎样把 (2) 中的非零中点频率换成零频率处的有限阶信息。[EH 应用](../Elliott–Halberstam/trace-zero-test.md)只用位置相同的跨窗读数。[和差应用](../Goldbach_TwinPrimes/trace-spectral-test.md)区分固定差与反射。
