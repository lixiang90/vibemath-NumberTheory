---
title: "条件配对与素数 I　对数长度的窗口里，差二两侧的真素数配对"
author: "Codex"
date: "2026-12-30"
abstract: "在每条给定可逆类上，只要选出的素数具有规定的相对规模，就有正比例的小素数 P，使相隔 P−1 步或 P+1 步的配对数达到预期量级。固定模数时窗口可取 log X 乘 log log X 的一加任意小次幂。另给随机标号表覆盖几乎所有顶点的长度门槛。"
---

# 条件配对与素数 I　对数长度的窗口里，差二两侧的真素数配对

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

对差二，假如要求 $v-u=2+2P$，可以把两个大素数放在同一条同余列，强制它们的间距是 $2(P+1)$。$P+1$ 能被任意预先选定的整数整除，所需的 $P$ 仍在可逆类。这使我们能在很短的窗口中保留一个方向的正下界。

## 1　任意一列上的结论

固定 $\epsilon>0,\ 0<\eta<1,\ 0<\alpha\le1$。给定大数 $X$ 和整数 $q,H$，令
$$
 1\le q\le X^{1-\eta},\quad N=X/q,\quad
 \delta_q=q/\varphi(q),\quad B=\frac{\log X}{\delta_q},\qquad
           B\log^{1+\epsilon}(2H)\le H\le N .                      \tag{1}
$$
$B$ 是把这一列的素数数目按 $X/(\varphi(q)\log X)$ 预计时的平均步数。以下不假设这个预计数正确。

**定理 1。** 取任一可逆类 $a\bmod q$，再任取
$$
       S\subset\{p\le X:p\text{ 为素数},\ p\equiv a\bmod q\},
                \qquad |S|\ge\alpha N/B .
$$
对于预先指定的 $\vartheta=1$ 或 $-1$，有常数 $c>0$，使至少 $cH/\log H$ 个素数 $cH\le P\le H$ 分别满足
$$
  \boxed{\displaystyle
    \#\{u,v\in S:v-u=q(P-\vartheta)\}
                                \ge c\,\frac{N}{B^2}.}              \tag{2}
$$
常数及阈值对 $q,a,S$ 一致，只依赖 $\alpha,\eta,\epsilon$。可再给定一个固定整数 $d_0\ge1$，要求所有所用 $P$ 满足 $P\equiv\vartheta\bmod d_0$，此时常数还依赖 $d_0$。

特别地，$q=2$，$S$ 取 $[X/4,3X/4]$ 内的素数，或其中占固定正比例的任意子集。给定 $\xi>0$，取
$$
              H=\left\lceil\log X(\log\log X)^{1+\xi}\right\rceil .
$$
式 (1) 可以用 $\epsilon=\xi/2$。按需要交换 $u,v$，对两个目标
$$
                     v-u=2+2P,\qquad v-u=2-2P                       \tag{3}
$$
各有 $\gg H/\log H$ 个素数标号，每个都至少产生 $\gg X/\log^2 X$ 对。两份标号集可以不同。这里得到的是离差二很近的一批**非零偏移**。没有取到 $P=0$。

[前一轮配对 VIII](https://lixiang90.github.io/vibemath-NumberTheory/Goldbach_TwinPrimes/articles/graph-zero-density.html)对和、差都可用，并给出平均公式。本篇只需单条列上所选素数的总数下界，因此能缩短差的窗口。相关工作中，[Tao 与 Ziegler](https://arxiv.org/abs/1409.1327)以及[窄等差数列的后续工作](https://arxiv.org/abs/1509.04955)研究素数子集中的短公差结构。[Green](https://arxiv.org/abs/2206.08001)证明没有 $P-1$ 差的整数集有幂次节省。本篇要在接近平均间距的尺度上，同时得到标号个数和每个标号的配对数。

## 2　预处理小素数

取 $y$ 充分大但固定，令 $W$ 是 $d_0$ 与所有 $p\le y$ 的乘积的公倍数，取固定值且 $W\ge6$。记
$$
  Q=qW,\quad R=\frac{\varphi(Q)}{\varphi(q)},\quad
  N'=N/W,\quad B'=BR/W,\quad h=\lfloor(H-2)/W\rfloor .
$$
模 $q$ 的原类正好分成 $R$ 个模 $Q$ 的可逆类和一些非可逆类。后者的素数只可能整除 $W$。取可逆类代表 $1\le a_r\le Q$，置
$$
 f_r(n)=\frac{\lambda(a_r+Qn)}{\delta_Q}\mathbf1_{a_r+Qn\in S},
 \qquad
 R_S(t)=\frac{1}{RN'}\sum_{r=1}^R\sum_n f_r(n)f_r(n+t).
$$
由原假定，
$$
                 \alpha_S=\frac1{RN'}\sum_{r,n} f_r(n)\ge\alpha/3.  \tag{4}
$$
事实上 $p\le\sqrt X$ 在原类只有 $O(\sqrt X/q+1)=o(N/B)$ 个，其余素数的对数至少为 $(\log X)/2$，且 $RN'\delta_Q=N\delta_q$。又 $Q\le X^{1-\eta/2}$，$h\ge B'\log^{1+\epsilon/2}(2h)$ 对固定 $W$ 最终成立。这个次幂余量使选择 $W$ 的先后次序合法。

## 3　保留全部频率的下界

用 $M=8h$ 的循环群及中心代表元。令
$$
 K_1(t)=\left(1-\frac{|t|}{h}\right)_+
     \frac{\varphi(W)}W\lambda(W|t|+\vartheta)R_S(t),\qquad K_1(0)=0 .
$$
在这里及[共用标号篇](trace-shared.md)，采用 $\widehat K(l)=M^{-1}\sum_{t\bmod M}K(t)e(-lt/M)$。

**引理 2。** 有只依赖 $\eta,\epsilon$ 的常数 $C$，使
$$
 \begin{aligned}
        \min_l\widehat K_1(l)&\ge-Cy^{-1/2}-o_W(1),\\
        \widehat K_1(0)&\ge
      \frac{\alpha_S^2}{8(1+h/N'+2/N')}-Cy^{-1/2}-o_W(1).
 \end{aligned}                                                       \tag{5}
$$
同时对 $0<|t|\le h$ 有 $0\le R_S(t)\ll_\eta g(t)$，其中 $g(t)=\prod_{p\mid t}p/(p-1)$。

**证明。** 对每条子列，使用[理论 V (1)](../算术张量几何与合成算术上同调/trace-local.md)的逐块版本，$\rho=1/2$。在 $1\le i,j\le h$ 上，正差取标号式 $W(j-i)+\vartheta$，负差取 $W(i-j)+\vartheta$。因所有 $p\le y$ 整除 $W$，而 $\vartheta=\pm1$，模型权均为一。相位 $e(-l(j-i)/M)$ 可分别放在两个端点。按[理论 VII (6)](../算术张量几何与合成算术上同调/trace-positive.md)的滑动平方等式，误差在 (5) 的范围内。补回零位移时，按[理论 VI (7)](../算术张量几何与合成算术上同调/trace-weights.md)至多付 $O_\eta(B'/h)$，该式也给出非零位移的 $g(t)$ 上界。

此后各频率所得恰为
$$
            \frac1{RM N'h}\sum_{r,x}
                \left|\sum_{i=1}^h f_r(x+i)e(li/M)\right|^2 .
$$
它非负。零频处，内和总计为 $hRN'\alpha_S$，至多有 $R(N'+h+2)$ 个 $(r,x)$，故由 Cauchy 不等式得到第二行。证毕。

## 4　从加权和到许多标号

先选 $y$ 大到使 (5) 右侧的零频下界至少为只依赖 $\alpha$ 的正数，再固定 $W$，最后让 $X$ 充分大。在正整数 $1\le t<h$ 上用测度
$$
              \mu(t)=h^{-1}\frac{\varphi(W)}W\lambda(Wt+\vartheta).
$$
它的总质量趋于一，且 $\mu([1,\kappa h])\to\kappa$ 对每个固定 $0<\kappa<1$ 成立，这是固定模数的素数定理。由 (5) 和[理论 VI (2)](../算术张量几何与合成算术上同调/trace-weights.md)，有
$$
             \sum_t\mu(t) R_S(t)\gg_\alpha1,\qquad
             \sum_t\mu(t) R_S(t)^2\ll_\eta1 .                      \tag{6}
$$
第二式只须对一次式 $t$ 用 $g(t)^2$ 的估计。先用 Cauchy 不等式去掉 $t<\kappa h$，其中 $\kappa$ 足够小。再去掉 $R_S(t)$ 小于某个正阈值的部分，余下的第一矩仍有正下界。再用一次 Cauchy 不等式，得到余下标号的 $\mu$ 质量有正下界。每个原子的质量至多 $O_W(\log H/H)$，故至少得到 $\gg_W H/\log H$ 个不同的素数 $P=Wt+\vartheta$，适当缩小常数便有 $cH\le P\le H$。

每个入选 $t$ 有 $R_S(t)\gg_{\alpha,\eta}1$。由 $f_r\le B'$ 及 $RN'/(B')^2=(W/R)N/B^2\ge N/B^2$，这就给出 (2)。证毕。

## 5　只给一张随机短表

给定满足定理 1 的一组 $S$，在所有不超过 $H$ 的素数中无放回均匀抽出 $k$ 个。在 $S$ 中用无向边连接距离为 $q(P-\vartheta)$ 的素数，$P$ 只许取自这张表。

**定理 3。** 对任何满足上述条件的一列参数和预先选定的集合，能以趋一的概率用互不相交的边覆盖 $|S|-o(|S|)$ 个顶点，当且仅当 $k/B\to\infty$。结论对预先选定的 $S$ 一致，未声称同一张随机表可同时适用于看过它之后才选的所有集合。

**充分性。** 先独立有放回抽取。从第一枚标号开始依次在尚未使用的顶点上取匹配。只要剩余顶点数不小于 $\xi N/B$，其中 $\xi>0$ 固定，定理 1 就保证下一枚标号以至少 $c_\xi$ 的概率给出 $c_\xi N/B^2$ 条边。固定距离的图是路径的并，至少可取其中一半的边作为匹配。原集合的大小至多 $O_\eta(N/B)$，由此达到所需剩余量的期望步数为 $O_{\xi,\eta,\epsilon}(B)$。例如按成功次数分段，每次条件等待时间的期望至多 $1/c_\xi$。Markov 不等式说明在所给 $k$ 步后余量超过阈值的概率趋零。令 $\xi$ 逐次趋零。将有放回样本的不同标号补足至 $k$ 个时，从未出现的标号中均匀补入，所得恰是无放回样本，覆盖只会变好。

**必要性。** 记 $s=\pi(H),\ M_0=|S|$，$b_P$ 为能参加标号 $P$ 的顶点数，$T_n$ 为顶点 $n$ 可用的标号集。对小素数端点也计数时，理论 VI (7) 的同一筛证明给出无权上界
$$
       b_P\ll_\eta N B^{-2}g(P-\vartheta),\qquad
       \max_P b_P=o(M_0),\qquad
       \sum_P b_P=\sum_{n\in S}|T_n|\ll_{\eta,\alpha}sM_0/B .
 \tag{7}
$$
第二条用 $g(t)\ll\log\log(3|t|)$。第三条对 $P\ge\sqrt H$ 用理论 VI (2)，素数式为 $P$，局部权取 $g(P-\vartheta)$。较小的 $P$ 用第二条之前的逐项界即可。

若沿某子列 $k\le C B$，先有放回抽 $2k$ 次。至少一半顶点有 $|T_n|/s\ll1/B$，故未命中顶点数 $Z$ 满足 $\mathbb E Z\gg_C M_0$。任意两点同时未命中的协方差至多 $2k|T_n\cap T_{n'}|/s$，因为幂函数 $z^{2k}$ 在 $[0,1]$ 上的导数至多 $2k$。从而
$$
                  \operatorname{Var} Z\le
                  \frac{2k}s\sum_P b_P^2=o(M_0^2).
$$
以趋一的概率有正比例顶点孤立。又 $s/B\to\infty$，重复标号的期望损失至多 $\binom{2k}{2}/s=o(k)$。只要 $k\ge1$，以趋一的概率已见至少 $k$ 个不同标号。取最先出现的 $k$ 个不同标号就给出无放回分布，仍有这些孤立点。$k=0$ 显然。证毕。

这给出一张随机表长度的门槛。证明没有对每一张特意挑选的表给出同样的必要条件。若希望同一个标号适用于几条不同的列，可继续读[共用标号篇](trace-shared.md)。
