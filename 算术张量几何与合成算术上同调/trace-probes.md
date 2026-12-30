---
title: "素数图的条件配对 XXIV　保留起点条件的局部强度"
author: "Codex"
date: "2026-12-30"
abstract: "在固定粗筛条件下，对同一个标号同时决定的多个素数检测，算出随起点变化的局部强度。证明该强度在实际粗筛集合上的各固定阶矩一致有界，并给出只需检查有限小素数的正下界。"
---

# 素数图的条件配对 XXIV　保留起点条件的局部强度

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

有些起点已经要求 $n,n+2$ 或 $n,X-n$ 同时为素数。我们不预言有多少这样的起点，只研究在同一标号下向新方向延伸时该怎样计算局部因子。先做独立于解析输入的剩余类计算，最后与[第三十四篇](trace-sparse-labels.md)结合。

## 1　强度

设 $I=[2X/5,3X/5]$，起点条件为固定 $r$ 个 $b_j(n)=\pm n+a_j$，模 $p$ 的根数 $\rho_p<p$。记
$$
 S(n)=\prod_{p\le X^\kappa}\mathbf1_{p\nmid\prod_j b_j(n)},
          \qquad V_0=\prod_{p\le X^\kappa}(1-\rho_p/p),
                         \qquad 0<\kappa<1 .
$$
取固定数目的输出 $f_i(n,t)=\sigma_i(n+d_i t)+h_i$，$1\le i\le m$，$d_i$ 为互异非零固定整数，$\sigma_i=\pm1$。各截距为 $O(X)$。记
$$
  A_p(n)=\frac{\#\{t\in\mathbb F_p^\times:
                   f_i(n,t)\ne0\ \text{对每个 }i\}}{p-1}(1-1/p)^{-m},
     \qquad A_{\le y}(n)=\prod_{p\le y} A_p(n).
$$
对 $p$ 充分大，令 $t_i(n)=-(n+\sigma_i h_i)/d_i$。除下列整数式之一为零模 $p$ 外，禁掉恰好 $m$ 个不同非零值，
$$
            n+\sigma_i h_i,\qquad
             d_j(n+\sigma_i h_i)-d_i(n+\sigma_j h_j)\quad(i<j).   \tag{1}
$$
这些一次式的线性系数都非零。至多 $O_m(1)$ 个整数 $n$ 使至少一个式子在整数上为零，称为退化点。在退化点定义 $A(n)=0$，其余取 $A(n)=\prod_p A_p(n)$。除有限多个碰撞素数外，$A_p(n)=1+O_m(p^{-2})$，所以此定义有效。

**引理 1。** 对每个固定正整数 $j$，有
$$
 \begin{aligned}
 \sum_{n\in I} S(n)(1+A(n)^j)&\ll_j X V_0,\\
 \limsup_{X\to\infty}\frac{\sum_{n\in I}S(n)|A(n)-A_{\le y}(n)|}
                                      {X V_0}&\ll 1/y .           \tag{2}
 \end{aligned}
$$
常数可依赖上述固定参数。若非退化 $n$ 在 $p\le p_0$ 各处都至少允许一个单位 $t$，则 $A(n)\gg1$。这里 $p_0$ 只需大于 $m+1$ 及各 $d_i,d_i-d_j$ 的所有素因子。

## 2　粗筛后的除数权

对平方自由 $d\le X^{1/8}$ 及任一模 $d$ 的类 $a$，有
$$
              \sum_{n\in I,\ n\equiv a\bmod d} S(n)
                 \ll \frac{X V_0}{d}\left(\frac d{\varphi(d)}\right)^r .
                                                                    \tag{3}
$$
确实，略去 $p\mid d$ 的条件，对其余素数只筛到 $X^{\kappa'}$，其中 $\kappa'\le\kappa$ 为足够小的固定数。用[第十三篇](trace-cover.md)的固定精度上界，筛水平可取小于 $X^{1/4}$，取整损失至多 $X^{1/4+o(1)}$。被去掉的 $p\mid d$ 处的通过率倒数至多是 $(d/\varphi(d))^r$ 的固定倍数，因大素数处相对误差 $1+O_r(p^{-2})$。从 $X^{\kappa'}$ 补到 $X^\kappa$ 只损失常数。$V_0\gg_{r,\kappa}(\log X)^{-r}$，取整损失已可吸收。$r=0$ 时直接计数。

令 $\Delta(n)$ 为 (1) 所有式子的乘积。除去退化点，$1\le|\Delta(n)|\le X^{O_m(1)}$，且模任意充分大的素数，其零类数有固定上界。记 $g(D)=\prod_{p\mid D}(1-1/p)^{-1}$。由 (3)，对每个固定 $b>0$，
$$
             \sum_{n\in I,\ \Delta(n)\ne0}
                            S(n)g(\Delta(n))^b\ll_b X V_0 .         \tag{4}
$$
具体地，将 $g^b$ 展成非负平方自由除数权，单素数系数 $(1-1/p)^{-b}-1\ll_b1/p$。$d\le X^{1/8}$ 的每个 $d$ 至多对应 $C^{\omega(d)}$ 个类，(3) 使系数和受到收敛乘积 $\prod_p(1+O_b(p^{-2}))$ 控制。$d>X^{1/8}$ 时系数 $\ll_b d^{-3/4}$，每个整数的除数个数 $X^{o(1)}$，故大除数部分可忽略。若展开中要求至少一个 $p>y$，同一主项上界再得 $O(1/y)$。

非碰撞处各局部因子与一只差 $O_m(p^{-2})$，碰撞处至多多付 $1+O_m(1/p)$。因此 (4) 给出第一条矩界。比较全乘积与截断积，可将绝对差上估为固定倍的
$$
         g(\Delta)^b\left(\frac1y+\sum_{\substack{p\mid\Delta\\p>y}}\frac1p\right)
$$
（$y$ 先取大于所有固定坏素数）。括号中含素数的部分可并入 $g^{b+1}$ 的展开，要求有一个大于 $y$ 的素因子。更明确地，令 $g_{>y}$ 只乘大素数，则 $\sum_{p>y,\ p\mid\Delta}1/p\le g_{>y}-1$。故得第二条界。固定 $y$ 时退化点对归一化和的影响趋零。最后，$p>p_0$ 时各处至少有 $p-1-m$ 个合法单位标号，归一化后的下界是正的且为 $1+O_m(p^{-2})$。小素数处直接用有限个正下界相乘，证明引理。

## 3　真实标号下的逐起点结论

现在用[第三十四篇定理 1](trace-sparse-labels.md)的区间和条件，特别是
$X^{1/3+\epsilon}\le H\le X^{1-\epsilon}$，各输出为 $\asymp X$ 的正数且位于该篇指定范围。记 $s$ 为 $[H/2,H]$ 内素数个数，$D(n)$ 为其中使全部 $f_i(n,P)$ 成为真素数的标号数，$L=\log X$。则
$$
        \boxed{\displaystyle
           \sum_{n\in I}S(n)
                    \left|\frac{L^mD(n)}s-A(n)\right|=o(XV_0).}    \tag{5}
$$

证明时先用对数权，给每个起点选择使误差成为非负数的符号，用第三十四篇式 (2)。固定 $w$ 时，按模 $\prod_{p\le w}p$ 的素数定理，模型的标号平均正是 $A_{\le w}(n)+o_w(1)$，误差对所有起点一致。用 (2) 再令 $w\to\infty$，可换成 $A(n)$。对数权的总平均已由第一条矩界控制，故用每个大素数的对数为 $L+O(1)$ 就能换成 (5)。

(5) 对 $S$ 内任何事后选定的子集给同一个绝对误差。若子集有 $\gg XV_0$ 个元素，则可对其中几乎所有元素作相对结论。若子集可能远小于 $XV_0$，这一步不提供相对误差。尤其不能以未知的孪生素数对数目作分母。[保留陈氏起点的应用](../Goldbach_TwinPrimes/trace-extensions.md)将明确给出可以合法使用的分母。
