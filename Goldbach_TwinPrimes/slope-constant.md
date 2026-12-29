---
title: "加法约束下的约数反射 XLIV　保留素因子组成后的最优常数"
author: "Codex"
date: "2026-12-29"
abstract: "将不同斜率的平方权二次型转为素因子删添算子。用幂和多项式和有理数矩求出给定截断下的最优极限，并给出一个九次迭代的显式权。删去所有小乘数后仍有相同的充分条件，所需的单侧估计尚未证明。"
---

# 加法约束下的约数反射 XLIV　保留素因子组成后的最优常数

[第四十三篇](slope-weights.md)中的矩阵每行与许多别的行相连。若只看 $\log r$，$r$ 是一个素数还是几个大小接近的素数之积就被忽略了。本文保留这些信息。无需对一个极大的 $X$ 建矩阵，也可以给出极限常数的严格区间。

## 1　结论

沿用[第四十二篇](slope-balance.md)的 $U,V,T_1,S,L,Y,Z$ 和第四十三篇的 $K_X,A_X$。固定 $\alpha=1/4$。

**定理 1。** 第四十三篇式 (1) 中所有平方权的有限维最优值 $C_{\min}(X,h)$ 一致趋于常数 $C_*$，并且
$$
 \begin{aligned}
 4.47589274046182&< C_* <4.47589274046187,\\
 1.28769587402950&< \frac{C_*}{C_*-1}<1.28769587402952 .
 \end{aligned}
 \tag{1}
$$
此最优性限于约数和平方、平方自由支撑及 $Z=X^{1/4}/Y$。没有在所有筛权或其他分布水平上取最优。只按约数大小取固定连续函数时，临界比值为 $1+\log(4/3)$，小于 (1)。

**定理 2。** 使用第 4 节的显式多项式权，甚至只保留
$$
                b>\exp(L^{1/4}),\qquad p>Y=\exp(L/\ell)
$$
的其他斜率，分别将 $U,V$ 的限制记为 $U',V'$。对每一个允许的目标，充分大时有
$$
             U'\ge0.47589 S,\qquad
             T_1-S=V'-U'+o(S).
 \tag{2}
$$
此外，有如下**条件推论**。
$$
             \boxed{\displaystyle
               U'\le1.28769 V'\quad\Longrightarrow\quad
               T_1\ge0.00002 S .}
 \tag{3}
$$
(3) 的前提尚未证明。它允许其他斜率的加权总和超过局部预测，无须逐个 $b$ 给出上界。取 $h=N,\sigma=-1,I=(N/3,2N/3]$，得到适用于每个充分大偶数的条件。取 $h=2,\sigma=1,I=(X,2X]$ 则对应孪生素数。两种情形均按 $p$ 与另一端的对数乘积计权。第 6 节还将把乘数限制到所有素因子均大于 $\exp(L/\ell^4)$ 的范围。

## 2　把矩阵作用写成素因子操作

对每个平方自由 $r$，用多重集 $\mathbf x$ 收集其素因子 $s$ 的坐标 $x=\log s/L$。记
$$
       P_j(\mathbf x)=\sum_{x\in\mathbf x}x^j,\quad
       t=P_1(\mathbf x)\le\alpha,\quad j\ge1 .
$$
在有限个幂和的多项式上定义
$$
 \begin{aligned}
  (K_\alpha F)(\mathbf x)
    ={}&\sum_{x\in\mathbf x}x
               \big(F(\mathbf x)-F(\mathbf x\setminus\{x\})\big)\\
       &-\int_0^{\alpha-t} F(\mathbf x\cup\{v\})\,dv .
 \end{aligned}
 \tag{4}
$$
重合坐标每次只删一个。删去 $x$ 时 $P_j$ 减 $x^j$，加入 $v$ 时 $P_j$ 加 $v^j$，故右端仍为多项式。

令 $F_X(r)=F(\mathbf x(r))$。对每个固定多项式，
$$
           \sup_{r\in\mathcal R}
             |K_X F_X(r)-(K_\alpha F)_X(r)|=o(1).
 \tag{5}
$$
事实上，第四十三篇式 (2) 中 $\sum_{s\mid r}k_s v_s\ll (1+\ell)/L$。加入素因子的离散和按 Mertens 公式满足
$$
     \sum_{s\le X^z,\,s>2} k_s v_s=z+O(1/L)
                  \qquad (0\le z\le\alpha).
$$
删去 $s\mid rh$ 的质量为 $O((1+\ell)/L)$，将上端点 $\alpha_X-t$ 改为 $\alpha-t$ 损失 $O(1/\ell)$。对积分变量的多项式作分部求和即得 (5)，因为所有幂和及所用导数都一致有界。$\|K_X\|_\infty\le1/2+o(1)$，故固定次数的迭代也可这样替换。

## 3　多项式的积分公式

定义线性泛函 $\mathcal I_\alpha$。空单项式取 $\mathcal I_\alpha(1)=\alpha$。若 $j_1,\ldots,j_a$ 都是正整数，$J=\sum_i j_i$，则
$$
 \boxed{\displaystyle
 \mathcal I_\alpha\left(\prod_{i=1}^a P_{j_i}\right)=
 \frac{\alpha^{J+1}}{(J+1)!}
 \sum_{\pi}\prod_{B\in\pi}
               \left(\sum_{i\in B}j_i-1\right)! .}
 \tag{6}
$$
$\pi$ 遍历带标签位置 $\{1,\ldots,a\}$ 的所有集合划分。

**引理。** $\langle1,F_X\rangle_X\to\mathcal I_\alpha(F)$，一致于允许的 $h$。

把每个幂和展开，按选到相同素数的位置分块。设有 $b$ 块，各块指数总和为 $e_i$。抽掉相应 $b$ 个不同素数后，剩下的平方自由余因子须与它们及 $h$ 互素。暂时不要求与选出的素数互素。用第四十三篇式 (4)，余因子的归一化质量为
$$
              (\alpha_X-v_1-\cdots-v_b)_++o(1).
$$
若某个所选素数 $s$ 又出现在余因子中，相应余因子质量至多 $O(k_s)$。对该坐标求和的额外损失至多 $\sum_{s>2} k_s^2 v_s^{e_i}=o(1)$。不同块之间重合的误差同理。其余每个坐标的总质量有界。排除整除 $h$ 的素数仍只损失 $o(1)$。因此该划分的极限贡献为
$$
       \int_{\substack{v_i\ge0\\\sum v_i\le\alpha}}
                 (\alpha-\sum v_i)\prod_i v_i^{e_i-1}\,d\mathbf v
            =\frac{\alpha^{J+1}}{(J+1)!}\prod_i(e_i-1)! .
$$
最后一次等号可逐变量用整数指数的 beta 积分。对所有划分求和，得到 (6)。例如 $\mathcal I_\alpha(P_1^2)=\alpha^3/3$，把两个位置一律当成不同素数会少算一半。

## 4　有理数矩和严格的尾界

令 $F_0=1$，$F_{j+1}=K_\alpha F_j$，$m_j=\mathcal I_\alpha(F_j)$。由 (5)、(6) 和有限矩阵的自伴性，
$$
 m_j=\lim_{X\to\infty}\langle1,K_X^j1\rangle_X,\qquad
 m_{i+j}=\mathcal I_\alpha(F_i F_j).
$$
又因范数界一致，
$$
     \Theta=\lim_{X\to\infty}\langle1,A_X^{-1}1\rangle_X
                       =\sum_{j\ge0}m_j,\qquad C_*=1/\Theta.
$$
给定正整数 $r_0$，将有限矩阵几何级数在 $2r_0$ 处截断。余项恰是 $\langle K_X^{r_0}1,A_X^{-1}K_X^{r_0}1\rangle_X$。逆矩阵的谱在 $[2/3-o(1),2+o(1)]$ 内，故
$$
       \sum_{j<2r_0}m_j+\tfrac23m_{2r_0}\ \le\ \Theta
                     \le\ \sum_{j<2r_0}m_j+2m_{2r_0}.
 \tag{7}
$$
前三个非平凡矩为 $-1/32,1/192,-1/1536$。取 $r_0=10$，[有理数程序](verify_slopes.py)按 (4)、(6) 求出
$$
 \begin{aligned}
 1.49918\cdot10^{-15}&<m_{20}<1.49919\cdot10^{-15},\\
 0.2234191161374458&<\Theta<0.2234191161374479 .
 \end{aligned}
$$
对 (7) 的有理数端点直接取倒数及 $1/(1-\Theta)$，得到 (1)。程序内核将坐标除以 $\alpha$ 后用端点一运算，每个 $K$ 带来一次 $\alpha$，积分再带来一次，故第 $j$ 个矩乘 $\alpha^{j+1}$。

取**显式权**时，无需先解矩阵。令 $F=\sum_{j=0}^9 F_j$，再取
$$
 f(r)=F_X(r)/\langle1,F_X\rangle_X,\qquad W=W_f
$$
代入第四十三篇式 (1)。它的极限总量常数为
$$
             C_9=\frac{\sum_{j=0}^9(m_j-m_{j+10})}
                              {(\sum_{j=0}^9 m_j)^2},
 \qquad 4.47589274046188<C_9<4.47589274046189 .
 \tag{8}
$$
分子由 $(1-K_\alpha)F=1-F_{10}$ 得到。这个权的临界比值也严格超过 $1.28769587402950$。

## 5　小乘数的去除

写 $B=\exp(L^{1/4})$。对 $1<b\le B$、$(b,h)=1$，令 $b_0$ 为 $b$ 的不同素因子之积。将第四十三篇式 (1) 内的 $r$ 写成 $de$，其中 $d\mid b_0$，$(e,b)=1$。则 $u_r(b)=\mu(d)k_e$。若 $e\le Z/b_0$，全部 $d$ 都出现。由 $\sum_{d\mid b_0}\mu(d)=0$，可将 $f(de)$ 换成 $f(de)-f(e)$。因 $F$ 是固定多项式且归一化分母有正下界，各幂和的改变量不超过 $\log b/L$，故此差为 $O(\log b/L)$。

若 $Z/b_0<e\le Z$，直接用第四十三篇式 (4) 作差。两段合计得
$$
       W(b)\ll 4^{\omega(b)}
                \left(\frac{\log b+(1+\ell)^{O(1)}}L\right)^2 .
$$
又 $u_h(b)\ll1+\ell$，$\sum_{b\le B}4^{\omega(b)}/b\ll(1+\log B)^4$，故
$$
                       \sum_{2\le b\le B}W(b)u_h(b)/b=o(1).
 \tag{9}
$$
这里 $u_h$ 是第四十二篇式 (7) 前的局部密度比，与约数基函数 $u_r$ 用途不同。对 $b\le B$，以 $X/b$ 为尺度的两条线性式 $p,h+\sigma bp$ 均为大素数时，可用[第三十二篇式 (6)](marked-bands.md)的经典平方筛上界。$\log(X/b)\sim L$，故 $T_b\ll S u_h(b)/b$。该上界的证明与该篇使用 H 的其他结论无关。$B_b$ 也满足相同上界。因此 (9) 足以同时删去两边的小乘数，留下 $b=1$ 单列。

由第四十三篇第 5 节、(8)、(9) 得 (2)。若 (3) 前提成立，则
$$
               T_1/S\ge C_9-1.28769(C_9-1)+o(1).
$$
常数部分大于 $0.00002041$，即得所述下界。整个推论仍需对其他斜率的真素数配对给出独立上界。计算极值本身没有提供这个上界。

## 6　删掉带小素因子的全部乘数

令 $z=\exp(L/\ell^4)$，$P(z)=\prod_{s\le z}s$。对显式权只取 $b\ge2$ 且 $(b,P(z))=1$，将所得的两个和记为 $U_z,V_z$。这比 $b>\exp(L^{1/4})$ 更强。由[第四十二篇式 (10) 的加筛推论](slope-balance.md)，任意固定 $A>0$ 下
$$
                    T_1-S=V_z-U_z+O_A(XL^{-A}).
 \tag{10}
$$
因 $V_z\le V$，即使不估计删掉了多少质量，$U_z\le1.28769V_z$ 也足以推出 (3) 的结论。事实上，
$$
     0\le V-V_z\ll S/\ell^4,\qquad
     V_z=(C_9-1+o(1))S,\qquad U_z\ge0.47589 S
 \tag{11}
$$
最后一项对充分大尺度成立。

证明时对 $s\le z,\ s\nmid h$ 单独研究 $W_f(sj)$。因为 $u_s(sj)=-1$，沿用第四十三篇的基展开有
$$
 W_f(sj)=W_{f_s}(j),\quad
 f_s(r)=
 \begin{cases}
 0,&s\mid r,\\
 f(r)-f(sr),&s\nmid r,\ sr\le Z,\\
 f(r),&s\nmid r,\ sr>Z.
 \end{cases}
$$
中间一行由多项式的有界导数为 $O(v_s)$，最后一行只在 $Z/s<r\le Z$ 上出现。由第四十三篇式 (4) 得
$$
                \|f_s\|_X^2\ll v_s+(1+\ell)^{O(1)}/L.
$$
对任意一致有界的实向量 $g$，无需 $W_g(1)=1$，有
$$
   \sum_{j\le CX/Y} W_g(j)u_h(j)/j
                      \ll \|g\|_X^2+X^{-1/10}.
$$
这是把第四十二篇式 (8) 用于上端点 $CX/Y$ 的直接结果。具体地，$Q=\Sigma\|g\|_X^2/L$，$|Q_s|\le Q$ 且 $|Q_{\log}|\ll\Sigma\|g\|_X^2$，末项由第四十三篇式 (2) 的算子范数界得到。式 (8) 的尾项相加后至多 $X^{-1/8+o(1)}$。

现在 $u_h(sj)\le2u_h(j)$，结合 $B_{sj}\le S u_h(sj)/(sj)$，所有被删项的总量至多
$$
     O(S)\sum_{\substack{s\le z\\s\nmid h}}
                \frac{\|f_s\|_X^2+X^{-1/10}}s
           \ll S\,\frac{\log z}{L}+S\,\frac{(1+\ell)^{O(1)}}L .
$$
这给出 (11) 的前两项。用 $T_1\le(4+o(1))S$ 和 (10) 得最后一项。尤其若 $T_1=o(S)$，就在没有这些小素因子的乘数中仍必须有 $U_z/V_z\to C_9/(C_9-1)$。
