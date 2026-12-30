---
title: "素数图的条件配对 XXXVIII　只给相对零点坐标的共同窗口"
author: "Codex"
date: "2026-12-30"
abstract: "不指定普通 ζ 零点窗的绝对中心，用相对于一个参考零点的复数差恢复候选位置上的非负素数幂权。将时间积分限制在每个对数频率附近的短段，把高度窗口、局部候选数和所需的两点中点频率联系起来。"
---

# 素数图的条件配对 XXXVIII　只给相对零点坐标的共同窗口

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

[第三十七篇](trace-sharp-window.md)用一个高度窗恢复算术权。本篇去掉该窗在虚轴上的绝对位置。所用统计仍含横坐标信息，不设 RH。零点差指复数差，并保留相对于同一参考点的标记。

## 1　输入及输出

沿用第三十七篇的 $X,L,U,k,V=U/k,z,H,B,C_0,\mathcal C_z,\mathcal E$。令
$$
     R=C X/V,\qquad 2R\le T\le X^{C_0},
$$
$C$ 充分大。设 $\rho_0=\beta_0+iT$ 是一个参考零点。给出多重集
$$
                        \{\rho-\rho_0:|\gamma-T|\le R\}.            \tag{1}
$$
要求整窗完整。$T$ 的数值和 $\beta_0$ 的数值均不用输入。特别地，连续若干高度之间有重零点时，必须保留重数。也可取任一适当高度为原点，直接给 $\beta+i(\gamma-T)$ 的表。

由函数方程及共轭对称性，$\rho\mapsto 1-\overline\rho$ 保持窗内多重集。故窗内 $\beta$ 的均值为 $1/2$。将 (1) 的每个实部减去全表实部均值再加 $1/2$，便得到
$$
                           s_\rho=\rho-iT .
$$
这一步未估计也不需要估计 $T$。

把 $[2,X]$ 划成 $Y\le n<2Y$ 的二倍段，$Y$ 为二的幂。对每段取
$$
       R_Y=C_1\begin{cases}
                YL+L^2,&Y\le 4z+4H,\\
                Y/V+L^2,&Y>4z+4H .
               \end{cases}
$$
常数 $C_1$ 固定充分大，再取 $C$ 足够大，故 $R_Y\le R$。定义实变量上的复指数和
$$
                 F_Y(t)=\sum_{|\gamma-T|\le R_Y} e^{s_\rho t}.     \tag{2}
$$

**定理 1。** 存在常数 $C_2$ 和显式实函数 $g_{n,Y}$，支撑在 $|v|\le C_2 L/R_Y$，一范数至多为 $X^{O(1)}$，在每个候选 $n\notin\mathcal E$ 上满足
$$
      \left|\int g_{n,Y}(v)F_Y(\log n+v)\,dv\right|
                       =\Lambda(n)+O(X^{-B}).                      \tag{3}
$$
非候选位置取零。在 $n\le 2z+2H$ 的第一次读取中，不必预先给出候选表。因此 (1) 本身就够执行这个两次读取的过程。常数可依赖固定参数。

## 2　把高度余量用于缩短积分

取[第三十七篇式 (4)](trace-sharp-window.md)及该文第 4 节的 $\Phi_n$。若 $Y\le4z+4H$，整段均可使用不插值的 $H_n=1$ 版本。其余取 $H_n=H$。选 sinc 幂次 $M$ 及衰减精度，比所求的 $B$ 预留足够多的固定余量。记
$$
            R_n=8Mn/H_n,\qquad a_Y=\frac{R_Y}{K\sqrt L},
$$
先取固定 $K$ 充分大，再使 $C_1$ 足够大，保证 $R_n\le R_Y/4$。把上轮[插值篇](../zeros-exact-distribution/interpolation.md)的对数 Gaussian 换为 $e^{-a_Y^2 v^2}$。未截断的核取
$$
                      g^0_{n,Y}(v)=e^{-a_Y^2v^2}\Phi_n(nv).
$$
它的 Mellin 读数为
$$
 \begin{aligned}
 K_n(s)
     &=n^s\int_{\mathbb R} g^0_{n,Y}(v)e^{(s-iT)v}\,dv\\
     &=\frac{n^s\sqrt\pi}{2\pi a_Y}
          \int\widehat\Phi_n(u)
               \exp\!\left(\frac{(s-iT+inu)^2}{4a_Y^2}\right)\,du.
 \end{aligned}                                                       \tag{4}
$$
算术侧权仍在 $j=n$ 处为一，近邻候选处由插值消掉，更远的整数上由 sinc 幂的衰减给出充分小的误差。因为 $a_Y\ge L$，远处的 Gaussian 只会加强原有的界。小中心版本同样成立。于是
$$
   \sum_{j\ge2}\Lambda(j)e^{-iT\log(j/n)}g^0_{n,Y}(\log(j/n))
                                    =\Lambda(n)+O(X^{-B-3}).        \tag{5}
$$

## 3　移线时控制全部余项

为明确常数次序，记 $\|\widehat\Phi_n\|_1\ll X^{C_3}$，它来自第三十七篇的局部条件及所选的 sinc 幂。$C_3$ 先固定，与 $K,C_1$ 无关。在 $|\sigma|\le C_4 L$ 上，因 $a_Y\gg L^{3/2}$，
$$
       |K_n(\sigma+i\gamma)|\ll n^\sigma X^{C_3}
           \exp\left(-\frac{(|\gamma-T|-R_n)_+^2}{4a_Y^2}\right).
                                                                    \tag{6}
$$
固定 $C_4$ 时 $\exp(\sigma^2/(4a_Y^2))$ 有界。把 $-(\zeta'/\zeta)(s)K_n(s)$ 从实部二移到 $-D$，$D$ 为足够大的常数乘 $L$ 取奇数。所用对数导数界和避开零点的水平线与[经典显式公式](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/zetacoursenotes1.pdf#page=22)及[插值篇第 3 节](../zeros-exact-distribution/interpolation.md)相同。为便于核对，列出各项。

* 水平边取距所有零点纵坐标 $\gg1/\log(2+|\gamma|)$ 的高度。单位段的零点数 $O(\log(2+|\gamma|))$，故这样的高度可选。固定 $X$ 后由 (6) 得水平边贡献趋零。
* 左边使用函数方程与 Stirling 估计，因 $D$ 为奇数，对数导数为 $O(\log(2+D+|\gamma|))$。总损失至多 $O(2^{-D}X^{C_3}(1+R_Y)L^2)$，可先按 $B,C_3$ 选 $D$ 并令 $C_4$ 足够大。
* 非平凡零点窗外，$|\gamma-T|>R_Y$，有 $|\gamma-T|-R_n\ge3|\gamma-T|/4$。由单位段计数和 (6)，保留一半指数衰减作求和，另一半给 $e^{-cK^2L}$。总损失 $\ll X^{C_3+1}(1+R_Y)L^2 e^{-cK^2L}$。极点和平凡零点的高度为零，因 $T\ge2R$ 也有这项节省。

因此 $K$ 足够大后，(5) 等于 $-\sum_{|\gamma-T|\le R_Y}K_n(\rho)$ 加上 $O(X^{-B-2})$。在 (4) 中 $n^\rho=n^{iT}e^{s_\rho\log n}$，所以未知的 $T$ 在整个读数之外只留下同一个模一相位 $n^{iT}$。

## 4　截断、取模与频率

由 Fourier 逆变换，$\sup|\Phi_n|\ll X^{C_3}$，故 $g^0_{n,Y}$ 的一范数至多为一个固定幂。取
$$
                  g_{n,Y}(v)=g^0_{n,Y}(v)
                                  \mathbf1_{|v|\le C_2 L/R_Y}.
$$
在截断外，高斯指数 $a_Y^2v^2\ge C_2^2 L/K^2$。留一半作积分，吸收 $e^{|v|}$ 及窗内零点总数的多项式因子，取 $C_2$ 足够大，截断损失为 $O(X^{-B-1})$。最后用 $\Lambda(n)\ge0$ 和 $|n^{iT}|=1$，证明 (3)。移线时始终使用未截断的核。

对 $t,t'$ 在同一积分的频率段内，由 $\rho'\mapsto1-\overline{\rho'}$ 得
$$
 \begin{aligned}
 F_Y(t)\overline{F_Y(t')}
      =e^{t'}\sum_{\rho,\rho'}&
         \exp\!\left(\frac{t+t'}2(\rho-\rho')\right)\\
                    &\cdot
         \exp\!\left((t-t')\left(\frac{\rho+\rho'}2-iT\right)\right).
 \end{aligned}                                                       \tag{7}
$$
两点均在子窗内并计入对角。相对于中心 $T$，中点的虚部只以频率 $t-t'$ 进入，故 $|t-t'|\le2C_2 L/R_Y$。对 $n\asymp X$，这是 $O(LV/X)$。核中仍有横坐标、差坐标及窗选择。没有声称只从无标记的实纵坐标间距即可重建 (3)。

[下一篇](trace-relative-sampling.md)把这些连续积分换成一张与候选素数位置无关的有限采样表。
