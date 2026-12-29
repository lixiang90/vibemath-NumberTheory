---
title: "加法约束下的约数反射 LXXVII　固定差下连续大因子检验的显式正比例下界"
author: "Codex"
date: "2026-12-29"
abstract: "在每个非零偶差上，无需 EH 和平移消去假设，给出一次对数次数、平方根以上连续检验的正比例下界。层数可限在任意给定的标准差区间。另给移动和与任意缓慢增长次数的相对公式。"
---

# 加法约束下的约数反射 LXXVII　固定差下连续大因子检验的显式正比例下界

[第六十篇](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/perm-cycles.html)的末尾留下两个要求。第一，需要在次数增大时把配对与原始素数对联系起来。第二，要独立证明含大段的高层配对有正比例质量。本篇处理第二个要求。所用检验在原来的分拆空间中连续，层数区间比[第六十三篇](repeated-mass.md)窄，而且下界的常数可以算。

## 1　一个具体的检验

沿用[第七十五篇](marked-local.md)的 $m=h+\sigma n,\ n\in I,\ H,\lambda,L$ 和 $h$ 的范围，$r\to\infty$ 是不超过 $L$ 的整数。写
$$
       s=r/L,\qquad w=\log r,\qquad
       \mathcal K_J=\left\{k\ge3:k\text{ 为奇数},
                                 \ (k-w)/\sqrt w\in J\right\},
$$
其中 $J$ 是任一固定实区间，可有无穷端点，标准正态概率为 $\gamma(J)$。在降序分拆的空间上取
$$
                F_a(x)=(\max_i x_i-a)_+,\qquad 1/2\le a<t_0,
                \qquad t_0=1-\tfrac12 e^{-1/4}.
$$
这是相对一范数的 $1$-Lipschitz 函数。对[第六十一篇](cycle-cover.md)第 $k$ 层中每个有序素数幂分解 $n=v_1\cdots v_k$，在原权中插入 $F_a((\log v_i/\log n)_i)$，记为 $W_{r,k}(n;F_a)$。要明确要求真正的素因子时，使用
$$
       Y_{r,J}(a)=\sum_{n\in I}\lambda(m)
                    (M(n)-a)_+\sum_{k\in\mathcal K_J} W_{r,k}(n),
            \qquad M(n)=\frac{\log P^+(n)}{\log n}.
$$
只要 $M>1/2$，该素数在每个分解中都单独出现且最大。故把 $W_{r,k}(n;F_a)$ 求和至少有 $Y_{r,J}(a)$ 这么大。

**定理 1（无条件，逐目标）。** 用第七十五篇式 (2) 的 $d_h(s)$ 和[第七十六篇](edge-cap.md)式 (2) 的 $c(a)>0$，有
$$
 \boxed{\displaystyle
   \frac{Y_{r,J}(a)}{H d_h(r/L)}
                        \ \ge\ \gamma(J)c(a)-o(1).}
 \tag{1}
$$
特别地，$h$ 是任一固定非零偶数，$r=\lfloor s_0 L\rfloor,\ 0<s_0\le1$ 固定时，
$$
   \liminf_{X\to\infty}
      \frac{Y_{r,J}(1/2)}{H\mathfrak S(h)}
       \ge
       \gamma(J)\frac{d_h(s_0)}{\mathfrak S(h)}
                       \left(\tfrac12-\log(2e^{1/4}-1)\right).
 \tag{2}
$$
任何正长度的 $J$ 都给正下界。例如可取 $h=2,\ \sigma=1,\ I=(X,2X]$，只取层数在 $\log r\pm\sqrt{\log r}$ 内的奇数。常数不含素数对计数，也不要求知道平移 Möbius 函数的符号分布。此例在 $s_0=1$ 时右侧严格大于 $33/10000$，有理数证书见[第八十篇](constants-tests.md)。由于 $F_a$ 很小的值已被按比例扣减，这比只留下 $M>1/2$ 的指示更直接地检验大段。

对移动偶数 $h=N,\ \sigma=-1$，(1) 对每个允许的 $N$ 仍成立。若 $s\asymp1$ 且 $\mathfrak S(N)$ 一致有界，$d_N(s)/\mathfrak S(N)$ 也一致有正下界。事实上，若不整除 $N$ 的最小奇素数趋于无穷，则
$\mathfrak S(N)=\mathfrak S(2)\prod_{p\mid N,\ p>2}(p-1)/(p-2)$ 趋于无穷，矛盾。于是可用第七十五篇式 (5)。对一般 $N$ 不能省掉 $d_N$。例如当前若干素数的乘积作目标且 $s\asymp1$ 时，相对于 $H$ 的这个保证只有 $1/(L\ell)$ 的量级。

## 2　把贡献逐层取出

写 $J_n=\log n$。在第六十一篇的有标号抽样中，记 $\mathcal C_r$ 为每个置换循环都被抽到的事件，$K$ 是循环数，$j_p$ 是在 $p$ 处被碰过的不同标号数。若 $\omega(n)\ge2$ 且 $k\ge3$ 为奇数，取
$$
   D_{r,k}(n)=\frac{2J_n}{r-2}\,
       \Pr\left(\mathcal C_r,\ K=k,\ \max_p j_p\ge2\right).
$$
其余情形取零。于是 $0\le D_{r,k}\le W_{r,k}$，且
$$
       D_r^\circ(n):=\sum_k D_{r,k}(n)
          =\mathbf1_{\omega(n)\ge2}\frac{J_n}{r-2}(P_r(n)-Q_r(n)).
 \tag{3}
$$
确实，在 $\max j_p\ge2$ 时，第六十一篇式 (3) 的条件生成函数在 $-1$ 处为零，故通过覆盖的奇偶权各半。总覆盖概率在给定抽中标号数时为 $\prod j_p/e_p$。其中所有 $j_p=1$ 的部分按标号交换性为 $Q_r$。$\omega\ge2$ 时不可能有 $K=1$，得到 (3)。这就把不依赖奇偶判断的那部分真正分配到了奇数层。

**定理 2。** 写 $D_{r,J}=\sum_{k\in\mathcal K_J} D_{r,k}$。有
$$
 \begin{aligned}
      \frac{\sum_{n\in I}\lambda(m)D_{r,J}(n)}{H d_h(s)}
          &=\gamma(J)+o(1),\\
      \frac{\sum_{n\in I}\lambda(m)D_{r,J}(n)M(n)\mathbf1_{M>1/2}}
                   {H d_h(s)}
          &=\tfrac12\gamma(J)+o(1).
 \end{aligned}\tag{4}
$$
还可把第七十六篇式 (1)–(3) 的全部界照搬到这个归一化的正权上。特别是若只要求真正的大素因子超过平方根，下界的系数可以取 $b_*>0.55$。这些渐近等式只针对 $D$ 部分。对全部 $W$ 在这里只使用下界。

## 3　无需任何增长速度的抽样比较

暂不去掉 $\omega(n)=1$。令 $E_j(n)=P_j(n)-Q_j(n)$，这是 $j$ 抽已碰到每个指定标号且额外碰到至少一份非指定标号的概率，随 $j$ 非降。若 $R$ 的 Poisson 均值为 $\tau J_n$，则
$$
                         \mathbb E E_R(n)=U_\tau(n)
$$
由标号独立即得。令 $\epsilon=r^{-1/4}$，
$\tau_\pm=(1\pm\epsilon)s$，$R_\pm$ 对应于这两个参数。因 $J_n=L+O(1)$，在全区间有
$$
 E_r(n)\le\frac{U_{\tau_+}(n)}{1-O(e^{-c\sqrt r})},\qquad
 E_r(n)\ge U_{\tau_-}(n)-O(e^{-c\sqrt r})U_s(n).
 \tag{5}
$$
首式由 Poisson 下尾和单调性。第二式关键在误差仍带覆盖权。对每个 $j>r$，较小均值与均值 $sJ_n$ 的 Poisson 概率之比为
$$
            \exp(\epsilon sJ_n)(1-\epsilon)^j
                        \le\exp(-\epsilon^2r/2+O(\epsilon r/L)).
$$
逐项乘 $E_j(n)$ 后求和即可。若只用裸尾概率，在 $r$ 极慢增长时不能与 $m_h(s)$ 比较。

对 (5) 乘 $\lambda(m)$ 及任意一致有界的非负检验。第七十五篇式 (5) 给
$m_h(\tau_\pm)=(1+O(\epsilon))m_h(s)$，该篇和第七十六篇的结论对三个参数同时成立。$J_n/(r-2)=(1+o(1))/s$ 也一致。$\omega=1$ 中素数本身使 $E_j=0$，其余素数幂只有 $O(\sqrt X L)$ 个，靠第七十五篇式 (6) 即可略去。因此 (4) 及该篇所引的其他界已经在 $D_r^\circ\mathbf1_{Z_\omega\in J}$ 上成立。

最后从 $\omega$ 换到 $K$。逐个分解有 $\omega\le K\le\Omega$。在 $D_r^\circ$ 归一化的权下，$\Omega-\omega$ 的均值有界，由 (5) 的上界和第七十五篇式 (11) 即得。因此超过 $\delta\sqrt w$ 的质量是 $o(1)$，$\delta>0$ 任取。其余项只有在 $Z_\omega$ 距 $J$ 的一个有限端点至多 $\delta$ 时可能改变归属。标准正态分布没有原子，先取极限再令 $\delta\downarrow0$ 即可。这证明定理 2，由 $D_{r,k}\le W_{r,k}$ 即得定理 1。

## 4　与原始配对的关系

用第六十篇的记号，$S=H\mathfrak S(h)$，$T_1=\sum_{n\in I}\lambda(n)\lambda(m)$。连续基准中
$$
              \mathbb E F_a(P)=\int_a^1\frac{t-a}{t}\,dt
                        =1-a+a\log a .
$$
可直接在均匀切棒过程中验证。第 $j$ 块的期望测试等于对前 $j-1$ 次剩余长度平均，再取一次均匀切割。等价地，各次切割前剩余长度负对数的平均计数测度是零点单位质量加上正半轴的 Lebesgue 测度，因为第 $j$ 次后的密度为 $e^{-x}x^{j-1}/(j-1)!$。积分得到块长的平均计数密度 $dt/t$。大于 $a$ 的块至多一个，故上式成立。

如果对 $r=\lfloor s_0L\rfloor$ 能**另证**第六十篇式 (4) 的误差仍为 $o(1)$，那么取全部层数，由 (2) 可以给出 $T_1/S$ 的正下界。这项比较目前缺失。实际上，[第六十六篇](growing-degree.md)在能算出主项时出现了 $C_h(s_0)$ 这一局部常数，[下一篇](degree-variation.md)进一步证明，在任何正区间内都不能让所有对数次数同时沿用原常数。[第七十九篇](normalized-transfer.md)检验把局部因子补回后的比较。[第七十四篇](parity-transition.md)也给出了不同增长速度读数相同而固定层不同的模型。若 $r=o(L)$ 且 $h$ 固定，第七十五篇式 (7) 所示的 $d_h(s)$ 只有 $s^2$ 的量级，单靠本篇这一项不能填满整个 $S$ 尺度。

对 EH 的[共同窗口判据](../Elliott–Halberstam/same-scale.md)仍要估计每模最坏剩余类。[零点系列的抽样检验](../zeros-exact-distribution/window-tests.md)核查了窗口计算。即使给出通常固定指数的分布估计，层数随 $X$ 增大时的上述比较也还需要单独证明。
