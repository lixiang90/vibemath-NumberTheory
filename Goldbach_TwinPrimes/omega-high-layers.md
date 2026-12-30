---
title: "素因子奇偶性与加法图 VII　反射平方权在真实整数的高层分布"
author: "Codex"
date: "2026-12-30"
abstract: "将连续分解的平方权定理转到平方自由整数。允许因子个数达到小于临界值的任意固定倍二重对数，无需预筛小素数。给出最小因子过渡、大因子两份分拆和整张中间计数表的一致转移。"
---

# 素因子奇偶性与加法图 VII　反射平方权在真实整数的高层分布

[理论第七篇](../算术张量几何与合成算术上同调/omega-energy.md)以固定总长度的分解作积分，给出了高层反射权的平方质量。以下让因子个数和整数大小**同时增长**。先给单端结果，[第八篇](omega-weighted-graphs.md)再接上指定的和或差。

## 1　整数与连续分布

取 $L=\log X,\ \ell=\log L$。沿用[第一篇](omega-two-signs.md)的区间 $I$，$Y=|I|\asymp X$，允许排除 $(n,h)>1$，其中 $0<|h|\ll X$。固定整数 $r\ge1$，写
$$
               D=2r+1,\qquad \rho=D/2,\qquad k>r,\quad k-r\text{ 奇}.
$$
对平方自由 $n=p_1\cdots p_k$，令
$$
        x_i(n)=\frac{\log p_i}{\log n},\qquad
        W(n)=H_r(x(n))^2,\qquad H_r(x)=\sum_J(-1)^{|J|}(1-2x_J)_+^r .
$$
$x_J$ 是选中坐标的和。记 $c_{k,r}=\int H_r^2d\nu_k\asymp_r \rho^{-k}$，$d\mathbb P_{k,r}=H_r^2d\nu_k/c_{k,r}$，总长度固定为一，$\nu_k$ 如理论第七篇。$k-r$ 偶且 $k>r$ 时整层权为零，故不在以下归一化中使用。

**定理 1。** 对任意固定 $0<\epsilon<D$，存在 $\gamma>0$，使得对 $k\le(D-\epsilon)\ell$，
$$
 \frac{L}{Yc_{k,r}}\!
    \sum_{\substack{n\in I,\ (n,h)=1\\n\ {\rm squarefree},\ \Omega(n)=k}}
      W(n)\Psi(x(n))
                 =\mathbb E_{k,r}\Psi(x)+O(L^{-\gamma}).              \tag{1}
$$
取 $h=1$ 即不排除任何因子。允许的 $\Psi$ 是以下两类的乘积。

- 绝对值至多一的对称函数，对坐标一范数的 Lipschitz 常数至多 $L^C$。可先作降序排列。
- 在至多 $L^C$ 个任意区间中，读取 $-\log x_i$ 各有多少个落在每个区间内，再应用任意模不超过一的函数。允许区间重叠和端点随 $X$ 改变。

$C$ 预先固定，常数可依赖于它。只需其中一类时另一类取一。特别地，$\Psi=1$ 给出归一化常数。第二类允许对全体计数的任意子集作测试，故得到离散计数表的总变差估计。连续坐标用第一类检验，未断言离散样本与连续分布的总变差小。

若再令 $k\to\infty$，在实际整数上按 $W(n)$ 抽取，记
$$
            U_n=\log\frac{\log n}{\log P^-(n)} .
$$
则 $(D U_n-k)/\sqrt k$ 依分布趋于标准正态，大坐标降序排列趋于两份独立 $\operatorname{PD}(0,\rho)$ 各缩半再合并，二者独立。由[理论第九篇](../算术张量几何与合成算术上同调/omega-partition.md)与 (1) 得出，最小因子的阈值只需一个区间。连续坐标可取有界 Lipschitz 测试，降序排列在一范数下不扩大距离。

## 2　所有大因子的素数定理替换

取 $y=\exp(\ell^4)$，将 $n=bv$ 唯一分成所有 $p\le y$ 的部分与其余部分。若 $k\le C_0\ell$，则 $b\le y^k=X^{o(1)}$。固定一个平方自由 $b$，设其因子数 $j$，余下 $l=k-j$。$l=0$ 时没有实际点。以下把 $b$ 的因子当作固定位置。设 $l\ge1$，对 $u\in I$ 置
$$
       a_i=\log p_i/\log u\quad(p_i\mid b),\qquad
       s=\log b/\log u.
$$
对 $l$ 个变量 $z_i$ 按 $\nu_l$ 积分，它们的和为一。记 $x=(a,(1-s)z)$。

**引理 2。** 若 $b=1$，允许定理 1 的全部 $\Psi$。若 $b>1$，以下只需 $\Psi=1$。未剔除与 $h$ 的公因子时，固定行的和为
$$
 \begin{aligned}
 &\sum_{\substack{bv\in I,\ v\ {\rm squarefree}\\
                   \Omega(v)=l,\ P^-(v)>y}} W(bv)\Psi(x(bv))\\
 &= \frac1b\int_I\frac{du}{\log(u/b)}
     \int_{z_i>\log y/\log(u/b)}
           H_r(x)^2\Psi(x)\,d\nu_l(z) +O_A(X b^{-1} L^{-A})            \tag{2}
 \end{aligned}
$$
对预定的任意固定 $A$ 一致。若 $b=1$，也可在 $\Psi$ 中包括 $\log P^-/\log n$ 上的单侧条件。

**证明。** 对 $l$ 个有序大素数求和再除以 $l!$。允许先带重复，因 $v$ 有重复大素因子的整数至多 $O(X/(by))$，每个整数除以 $l!$ 后重数不超过一。$H_r^2\le4^k=L^{O(1)}$。以实变量 $p_i>y$ 和测度 $dp_i/\log p_i$ 代替各素数。令 $u=b\prod p_i$，再取 $z_i=\log p_i/\log(u/b)$，Jacobian 恰给 (2)，最后一个坐标直接消去。

下面核查替换的一致精度。自 $y$ 起按倍率 $1+\Delta$ 分箱，$\Delta=L^{-B}$，最后一箱允许超过 $X$。对每箱，经典[素数定理及其误差](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)所需形式仅为 $\pi(t)=\operatorname{li}(t)+O(t e^{-c\sqrt{\log t}})$。每箱的相对误差为 $O(L^{B+1}e^{-c\ell^2})$，可节省任意固定对数幂。用箱的乘积时相对误差至多增加 $O(l)$ 倍，非负求和无须再乘箱数。以下给出绝对可控的外箱质量与振幅，所以也可处理有符号权。

所有相关箱内，$u\asymp X$，$z_i\ge a_0=\ell^4/(2L)$。恒有
$$
        \nu_l(\min z_i\ge a_0)
             \le\frac{(\log(1/a_0))^{l-1}}{(l-1)!}\le a_0^{-1}.
$$
把 $\sum z_i=1$ 放入分子即可。故积分总量至多 $(X/b)L^{O(1)}$。同箱内乘积相对波动 $O(k\Delta)$，区间端点损失为 $(X/b)\Delta L^{O(1)}$。归一化向量一范数变化 $O(k\Delta/L)$。$H_r^2$ 的 Lipschitz 常数至多 $4r\cdot4^k$，因此连续测试的损失也是同阶。

当 $b=1$，计数表若改变，至少有一个坐标落在某个边界值 $e^{-t}$ 的 $O(k\Delta/L)$ 邻域中。$l=k\ge2$。对任一指定坐标，在其余坐标中消去一个，被指定者和被消去者的倒数各以 $1/a_0$ 计。其余积分至多使这个宽度再乘
$$
                \frac{1}{a_0^2}
                 \frac{(\log(1/a_0))^{k-2}}{(k-2)!}
                          \le a_0^{-3}.
$$
乘上端点数与位置数仍只损失固定对数幂。选择 $B$ 足够大，所有外箱误差均为 (2) 的余项。这也说明不能在每个因子区间的组合上分别支付同一绝对误差。证毕。

## 3　先用截断，再把小素数放回

在 $b=1$ 行，删去的连续质量比例由[理论第八篇式 (2)](../算术张量几何与合成算术上同调/omega-minimum.md)至多为
$$
       \ll_{a,r}(\ell^4/L)^a
                          \left(\frac{\rho}{\rho-a/2}\right)^k .
$$
在定理 1 的范围内取固定且充分小的 $a>0$，此式为 $O(L^{-\gamma})$。分母 $\log u$ 可换成 $L$，相对误差 $O(1/L)$。若另要求与 $h$ 互素，该行因 $p>y,\ p\mid h$ 而删去的权至多 $O(4^k XL/y)$。

对于 $b>1$，可先去掉 $\Psi$ 并取非负上界，再在连续积分中去掉 $z_i$ 的下限。由[理论第十四篇式 (4)、(5)](../算术张量几何与合成算术上同调/omega-stability.md)，固定合适的 $a,z$，有
$$
       \int H_r(a_1,\ldots,a_j,(1-s)\mathbf z)^2 d\nu_l(\mathbf z)
           \ll 4^j(\ell^4/L)^a z^{-l},\qquad
              L^{-a}(\rho/z)^k\le L^{-\gamma_0}.
$$
这里 $z$ 为常数，$\mathbf z$ 为积分变量。对 $b$ 的全部主项，以 $Yc_{k,r}/L$ 为单位，相加至多
$$
 \ll \ell^{4a}L^{-\gamma_0}
       \sum_{\substack{b\ {\rm squarefree}\\p\mid b\Rightarrow p\le y}}
                                    \frac{(4z)^{\Omega(b)}}b
      =\ell^{4a}L^{-\gamma_0}\prod_{p\le y}(1+4z/p)
      \ll L^{-\gamma_0}\ell^{O_r(1)} .                               \tag{3}
$$
即使把每行再乘 $\prod_{p\mid b,\ p>2}(p-1)/(p-2)$，估计也不变，因为只多出收敛的二次项。余项按 $\sum_{b\le y^k}1/b\ll1+k\ell^4$ 求和，$A$ 可预先加大。这证明定理 1。

## 4　截断版本的临界窗口

在 $k\to\infty,\ k\le C_0\ell$ 的更大范围，先只用 (2) 的 $b=1$ 行，得到
$$
 \frac L{Y c_{k,r}}\!
 \sum_{\substack{n\in I,\ (n,h)=1,\ P^-(n)>y\\
                         n\ {\rm squarefree},\ \Omega(n)=k}} W(n)
   =\Phi\left(\frac{D(\ell-4\log\ell)-k}{\sqrt k}\right)
                    +O_r(k^{-1/2})+o(1).                             \tag{4}
$$
这里 $\Phi$ 是标准正态分布函数。实际截点是 $\log(\log u/\log y)=\ell-4\log\ell+O(1/L)$。理论第八篇的 Gamma 分布逼近和独立指数和的 Berry–Esseen 界给出 (4)。因 $4\log\ell=o(\sqrt\ell)$，在 $k=D\ell+t\sqrt{D\ell}+o(\sqrt\ell)$ 时，右边趋于 $\Phi(-t)$。

式 (4) 给的是**没有任何 $y$ 以下因子**的一行，相对于完整连续模型的比例。这里没有证明临界窗口内其余行可以忽略，亦未给出不加平方自由条件时的相同临界律。
