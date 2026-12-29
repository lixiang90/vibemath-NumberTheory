---
title: "加法约束下的约数反射 L　把一个因子拆成两个以后只剩一个常数"
author: "Codex"
date: "2026-12-29"
abstract: "假设给定剩余类有每个固定指数小于一的素数分布估计。用带标记的 Selberg 恒等式建立相邻因子层的分拆关系，再用独立均匀切点的条件期望证明唯一性。所有固定层的对数形状只剩一个交替的自由常数，它由原方程的素数配对数给出。"
---

# 加法约束下的约数反射 L　把一个因子拆成两个以后只剩一个常数

一个约束 $n=p_1\cdots p_k$ 给出一根长度为一的线段。第 $i$ 段长 $\log p_i/\log n$。若把其中一个因子拆成两个，所对应的两段之和保持不变。哪些素数分布信息能看见这样的变化？

下文在指定剩余类满足 EH 型估计时给出一个答案。其背景是 Bombieri 的渐近筛和奇偶障碍，参看 [Friedlander 与 Iwaniec](https://www.numdam.org/item/ASNSP_1978_4_5_4_719_0.pdf)、[Ford](https://ford126.web.illinois.edu/wwwpapers/asymsieve.pdf) 及 [Ford 与 Maynard](https://arxiv.org/abs/2407.14368)。这里的目的在于从一个二阶恒等式导出适合移动加性目标、还可固定部分因子的结论。最后一步只用均匀切点和初等概率。

## 1　问题的尺度

沿用 [EH 系列 II](../Elliott–Halberstam/marked-selberg.md) 的记号。$I$ 长 $H\asymp X$，$n\in I$ 时 $n,m=h+\sigma n\in[cX,CX]$，$\sigma=\pm1$，$h\ne0$ 为偶数，$L=\log X$。写
$$
       S=H\mathfrak S(h),\qquad T_1=\sum_{n\in I}\lambda(n)\lambda(m),
                     \qquad c_X=T_1/S-1.
$$
$\lambda(p)=\log p$，其余为零。$h=2,\sigma=1$ 对应孪生素数，$h=N,\sigma=-1$ 对应哥德巴赫。以下假定对每个固定 $0<\theta<1$ 和 $A>0$ 有
$$
       \sum_{\substack{q\le X^\theta\\(q,h)=1}}E_q(h)
                           \ll_{\theta,A} X L^{-A}.
 \tag{E}
$$
其中 $E_q(h)$ 在 $[cX,CX]$ 的区间中取上确界，见所引第二篇 (1)。对一族移动的 $h,I$，要求常数在该族上一致。完整 EH 蕴含此条件。

令 $\Delta_k$ 是 $x_i\ge0,\sum x_i=1$ 的单纯形。测度 $dx$ 取前 $k-1$ 个坐标的 Lebesgue 测度，总量 $1/(k-1)!$，$k=1$ 时取单位点质量。用**有序**素数元组，允许重复，定义
$$
 \mathcal M_k(F)=\frac1{S L^{k-1}}
    \sum_{\substack{n=p_1\cdots p_k\in I}}
           \lambda(m)\prod_{i=1}^k\log p_i\
                  F\left(\frac{\log p_1}{\log n},\ldots,
                         \frac{\log p_k}{\log n}\right).
 \tag{1}
$$
分母里用 $L$，坐标里用 $\log n$。

**定理 1（假定 E）。** 对每个固定 $k$ 和固定连续 $F$，
$$
       \boxed{\mathcal M_k(F)=
         (1+(-1)^{k-1}c_X)\int_{\Delta_k}F(x)\,dx+o(1).}
 \tag{2}
$$
允许有界且间断点集为零测集的 $F$。有 $-1\le c_X\le1+o(1)$，但这里**没有证明 $c_X$ 收敛**。若某列目标 $T_1=o(S)$，那么每个固定奇数层趋于零，每个固定偶数层趋于基准的两倍。这个描述对每个连续形状检验成立。

## 2　为什么可以取密度

标记前 $j$ 个素数，写
$$
 b=p_1\cdots p_j,\quad x_i=\log p_i/L,\quad
 t=1-\sum_{i\le j}x_i,\qquad
 T_b=\sum_{bp\in I}\log p\ \lambda(h+\sigma bp).
$$
暂时用 $\log p_i/L$，在 (1) 中改回精确坐标只差 $O(1/L)$。当 $t\ge\delta>0$ 时，$b\le X^{1-\delta}$。若 $(b,h)>1$，配对权为零。否则 [EH 系列 II 式 (5)](../Elliott–Halberstam/marked-selberg.md) 给出
$$
          T_b\ll_\delta B_b,\qquad
          B_b=S a(b)/b,\qquad a(b)=\prod_{p\mid b,\ p>2}\frac{p-1}{p-2}.
 \tag{3}
$$
在 $p\le CX$ 上，素数定理或 Mertens 估计给出弱收敛
$$
       \sum_{p\nmid h}
        \frac{a(p)\log p}{pL}\,\delta_{\log p/L}
                              \longrightarrow \mathbf1_{[0,1]}\,dx .
 \tag{4}
$$
删去 $p\mid h$ 损失 $O((1+\log L)/L)$，局部修正的总影响 $O(1/L)$。

在 (1) 中每次指定一个最大素数作最后一位。其对数比例至少 $1/k$，可取 $\delta=1/(2k)$。用 (3) 先求最后一位，再用 $a(b)\le\prod a(p_i)$ 和 (4)。这给出总质量 $O_k(1)$，并使任意弱极限由常数倍的单纯形测度控制。具体地，对任意非负连续检验函数，在已有的 $k-1$ 个坐标上以 $1-\sum x_i$ 补最后一位即可，坐标误差由一致连续性吸收。各次选择至多多付 $k$ 倍。因此边界、重复素数所在的对角面都不带极限质量。$k=1$ 直接用 (3)。

从任意趋于无穷的序列中取共同子列，使每个固定 $k$ 都有密度极限 $f_k(x)\,dx$，且 $c_X\to c_*$。每个 $f_k$ 非负并对坐标置换对称，$f_1=1+c_*$。

## 3　从指定模数误差得到分拆等式

取 $j=k-1$，对前 $j$ 个坐标用支撑在 $x_i>0,t>\delta$ 的连续测试 $\Phi$，$j=0$ 时只取一。对 [EH 系列 II 定理 1](../Elliott–Halberstam/marked-selberg.md) 乘
$$
               \frac{\Phi(x_1,\ldots,x_j)\prod_{i\le j}\log p_i}
                         {S L^{j+1}}
$$
并对有序标记求和。取 $Y=X^\varepsilon,\ 0<\varepsilon<\delta/100$。该式里 $q=bd\le CX^{1-\varepsilon/2}$。各 $q$ 的分解个数至多为固定约数幂，系数中只有固定对数幂，故由 (E) 和该篇第 5 节，分布误差总计 $o(1)$。其余误差在 (4) 下至多 $O_{\delta,\Phi,k}(\varepsilon)+o(1)$。

主项 $2B_b\log(X/b)$ 由 (4) 给出 $2\int\Phi\,t\,dx_1\cdots dx_j$。用 $a(b)$ 和用 $\prod a(p_i)$ 在此有相同极限，因为标记重复的参考质量趋零。另一边按 $\Lambda_2=\Lambda\log+\Lambda*\Lambda$ 拆开，第一项给 $t f_k$，第二项给 $f_{k+1}$ 沿新增切点的积分。

说明为何可以只取素数。写 $y=X/b\ge X^\delta$。第一项中高次幂的总损失每个 $b$ 至多 $O(\sqrt y L^4)$。第二项中若有高次幂 $v=p^u\ge y^{1/3},\ u\ge2$，用
$$
      \sum_{\substack{p^u\ge y^{1/3}\\u\ge2}}\frac{\log p}{p^u}
                                  \ll y^{-1/12}
$$
及另一因子至多 $Cy/v$ 个取值，损失 $O(y^{11/12}L^2)$。若有小于 $y^{1/3}$ 的高次幂 $v$，另一因子大于 $cy^{2/3}$，可先处理完它也是高次幂的情况。它是素数时，由 (3) 在乘数 $bv$ 上应用，损失至多
$O_\delta(B_b\sum_{u\ge2,p}a(p)\log p/p^u)=O_\delta(B_b)$。与 $h$ 不互素的 $bv$ 无贡献。以上误差对标记求和再除以指定分母均趋零。

先令 $X$ 沿子列趋于无穷，再令 $\varepsilon\downarrow0$，由 $\Phi$ 任意性得几乎处处
$$
       \boxed{ t f_k(\boldsymbol x,t)+
              \int_0^t f_{k+1}(\boldsymbol x,v,t-v)\,dv=2t.}
 \tag{5}
$$
$\delta$ 可以任意小。由非负性，$0\le f_k\le2$，这个界与 $k$ 无关。由对称性，任意坐标都能作为最后一位。

## 4　独立切点排除非恒定的解

置 $g_k=(-1)^{k-1}(f_k-1)$。式 (5) 变为
$$
          g_k(\boldsymbol x,t)=
                \frac1t\int_0^t g_{k+1}(\boldsymbol x,v,t-v)\,dv .
 \tag{6}
$$
在 $[0,1]$ 上依次取独立均匀点 $U_1,U_2,\ldots$。把前 $k-1$ 个点排序，连同两端得到依次排列的 $k$ 个间距 $\Delta^{(k)}$，其分布是 $(k-1)!\,dx$。令 $Z_k=g_k(\Delta^{(k)})$。下一点落入某段的概率是该段长度，在段内条件均匀，故由 (6)
$$
        \mathbb E(Z_{k+1}\mid U_1,\ldots,U_{k-1})=Z_k,\qquad |Z_k|\le1.
$$
只要几乎处处成立即可，因为这些间距有密度。

固定 $k\ge2$，再取 $J>k$。$Z_J$ 对 $J-1$ 个切点的编号不敏感。任选其中 $k-1$ 个，给定这些点时 $Z_J$ 的条件期望就是用它们计算的 $Z_k$。将 $J-1$ 个切点分成 $\lfloor(J-1)/(k-1)\rfloor$ 组完整的不交组，忽略剩余点。各组上的中心化条件期望相互正交。Bessel 不等式给出
$$
      \left\lfloor\frac{J-1}{k-1}\right\rfloor\operatorname{Var}(Z_k)
                 \le\operatorname{Var}(Z_J)\le1 .
$$
令 $J\to\infty$，每个 $Z_k$ 几乎处处等于 $\mathbb E Z_1=c_*$。这就证明 (2) 在子列上成立。由于反例序列也可以抽取这样的子列，原结论一致成立。这里先对每个固定 $J$ 取算术极限。没有在 (E) 中使用随 $X$ 增长的约数幂。

## 5　把奇数层换回配对数

令 $P^-(n)$ 为最小素因子，$\Omega$ 计重数。给定 $0<a<1/k$，
$$
 \begin{aligned}
 C_{k,a}&=\frac1{k!}
      \int_{\substack{x\in\Delta_k\\\min x_i>a}}\frac{dx}{x_1\cdots x_k},\\
 \frac1S\sum_{\substack{n\in I,\ \Omega(n)=k\\P^-(n)>X^a}}
                \lambda(m)\log n
      &= C_{k,a}\big(1+(-1)^{k-1}c_X\big)+o(1).
 \end{aligned}
 \tag{7}
$$
确实，在该区域倒数乘积有界，重复因子贡献趋零，$k!$ 去掉排列，坐标阈值的 $O(1/L)$ 变化不影响极限。$C_{k,a}>0$。例如 $C_{2,a}=\log((1-a)/a)$。

于是若能在 (E) 下对某个固定奇数 $k\ge3$ 证明 (7) 左边有正的固定下界，便得到 $T_1\gg S$。也可在某个偶数层证明它与 $2C_{k,a}$ 保持固定向下间隔。实际需要的是这类**单侧信息**。仅用 (5) 还允许 $f_1=0,f_2=2,f_3=0,\ldots$。

[下一篇](odd-transfer.md)给出连接第一层和第三层、更少用到 (E) 的公式。[第三十二篇](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/marked-bands.html)研究的许多小素因子，其 $\log p/\log X$ 趋于零，无法直接代入这里固定的区域。[第五十四篇](replicated-marks.md)则允许在固定区域内任意选取随 $X$ 改变的具体素数集合。
