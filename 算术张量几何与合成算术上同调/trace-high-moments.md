---
title: "素数图的条件配对 XIX　逐个加入素数时的波动和标号的局部主项"
author: "Codex"
date: "2026-12-30"
abstract: "对一个短标号表的局部筛密度，逐个加入小素数并估计鞅增量。把剩余类概率空间的增长阶数矩带回实际整数，得到对任意标号表成立的集中估计。对素数标号，明确算出起点处的局部因子以及高精度检验所需的有限截断。"
---

# 素数图的条件配对 XIX　逐个加入素数时的波动和标号的局部主项

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

[第十八篇](trace-random-residues.md)把真素数短平移的一部分波动交给独立抽样。还要分析另一部分，亦即小素数剩余类本身产生的波动。如果标号只用素数，平均值通常依赖起点。将它直接换成一会产生系统误差。

## 1　两种空间上的截断比较

令 $L=\log X,\ \ell=\log L$。固定 $K>1,\ \eta>0,\ 1\le q\le X^{1-\eta}$，整数 $H$ 满足 $L^{1/2}\le H\le L^K$。$z=L^F$，$F>K+2$ 固定。对 $2\le y\le z$ 定义
$$
 \begin{aligned}
 C_{y,t}&=\prod_{\substack{p\le y\\p\nmid q}}
       \frac{\mathbf1_{U_p+t\not\equiv0\bmod p}}{1-1/p},\\
 c_{y,t}(n)&=\prod_{\substack{p\le y\\p\nmid q}}
       \frac{\mathbf1_{p\nmid n+qt}}{1-1/p}.
 \end{aligned}
$$
第一行用相互独立的均匀 $U_p\bmod p$。第二行在任一列 $n=b+qi,\ 1\le n\le X$ 上计算。取实或复系数 $|a_t|\le1$，支撑在一段长至多 $H$ 的整数区间中。记
$$
        M_y=H^{-1}\sum_t a_t C_{y,t},\qquad
        m_y(n)=H^{-1}\sum_t a_t c_{y,t}(n).
$$

**定理 1。** 对任意 $A>0$，上述每条列上除 $O_A((X/q)L^{-A})$ 个位置外，
$$
             |m_z(n)-m_y(n)|
                \ll_{A,F,K} \ell^3\left(y^{-1/2}+H^{-1/2}\right).     \tag{1}
$$
这里 $y$ 和系数先确定，例外位置可以随它们改变，误差常数一致。若允许作后续平均，第一种空间中对 $1\le j\le\lceil\ell\rceil$ 有
$$
       \|M_z-M_y\|_{2j}
                 \ll_F \ell^3\left(y^{-1/2}+H^{-1/2}\right).         \tag{2}
$$
增长的阶数只在小素数模型上使用。第十八篇从真素数转入模型时仍只用固定阶数。

## 2　鞅增量

按素数从小到大依次揭示 $U_p$。在 $p\nmid q$ 处，以 $C_{<p,t}$ 记较早素数的乘积。它不超过 $O_F(\ell)$。第 $p$ 次增量为
$$
    D_p=\frac1{(p-1)H}\sum_t a_t C_{<p,t}
     -\frac{p}{(p-1)H}\sum_{t\equiv-U_p\bmod p}a_t C_{<p,t}.
$$
其条件均值为零，绝对值为 $O_F(\ell(1/p+1/H))$。在 $p>H$ 时第二个和至多有两个位置，非空概率至多 $(H+1)/p$。故条件二次矩至多 $O_F(\ell^2/(Hp))$。对 $y<p\le H$ 直接用增量上界的平方。于是可取增量统一界和条件方差总上界为
$$
        b=C_F\ell(1/y+1/H),\qquad
        V=C_F\ell^2(1/y+\ell/H).
$$
对实部、虚部分别处理。若 $|t|b\le1$，由 $e^u\le1+u+2u^2$ 在 $|u|\le1$ 时成立，逐步取条件期望得指数矩上界 $\exp(2t^2 V)$。选择 $|t|=\min(x/(4V),1/(2b))$，正负尾合计至多 $C\exp(-c\min(x^2/V,x/b))$。用 $2j\int_0^\infty x^{2j-1}\mathbb P(|M_z-M_y|>x)\,dx$ 积分，得到
$$
                    \|M_z-M_y\|_{2j}\ll\sqrt{jV}+jb .
$$
由此即得 (2)。

## 3　为什么增长阶数仍可移回整数

取 $j=\lceil\ell\rceil$，展开 $|m_z-m_y|^{2j}$。系数绝对和至多 $4^{2j}$。每项含至多 $2j$ 个筛指标，归一化总因子至多 $(C_F\ell)^{2j}$。在每个素数处至多禁去 $2j$ 个类。若有全禁，两空间中都为零。否则按出现的违规素数个数作容斥，截在 $k=\lceil\ell^3\rceil$ 和 $k+1$ 这两阶。

独立模型中的两阶差至多 $(2j\sum_{p\le z}1/p)^{k+1}/(k+1)!$。因为 $j=O(\ell)$，这一项小于 $\exp(-c\ell^3\log\ell)$。每个整数列中则至多出现 $(1+2jz)^{k+1}=\exp(O_F(\ell^4))=X^{o(1)}$ 个类，分别按区间长度除以模数计数误差至多一。除以 $X/q\ge X^\eta$ 后足够小。合并所有损失，两个空间的 $2j$ 阶矩相差至多 $\exp(-\ell^3)$。由 (2) 和 Markov 不等式，把右侧常数放大依赖 $A$ 的固定倍数，得到 (1)。对于很大的 $y$，注意 $H^{-j}\ge\exp(-O_K(\ell^2))$，足够吸收这次矩比较的绝对误差。

## 4　素数标号本身产生的局部因子

现在用 $P\in[H/2,H]$ 中的素数，数目为 $s_H$。固定 $\tau=\pm1$，对任意整数 $w$ 记
$$
       A_y(w)=\frac1{s_H}\sum_P c_{y,\tau P}(w).
$$
给定任意固定 $D>0$，若 $y=\ell^D$，则对每个固定 $J>0$ 一致有
$$
 A_y(w)=
    \prod_{\substack{p\le y,\ p\nmid q\\p\mid w}}\frac{p}{p-1}
    \prod_{\substack{p\le y,\ p\nmid q\\p\nmid w}}
                       \left(1-\frac1{(p-1)^2}\right)
                   +O_{D,J,K}(\ell^{-J}).                          \tag{3}
$$
只须在 $\tau qP+w$ 的每个零类上按 $P$ 的单位分布计算。具体地，$p\mid w$ 时无需筛，$p\nmid qw$ 时排除一个单位类，$p\mid q$ 时该素数本来就略去。按违规素数个数容斥到 $\lceil C\log\ell\rceil$ 阶，模型相邻阶之差连同归一化因子为 $O(\ell^{-J-2})$，与第 3 节的阶乘估计相同。展开所需的平方自由模数不超过 $\exp(O_D((\log\ell)^2))<H^{1/3}$，每个模数仅需一个单位类。用 [Bombieri–Vinogradov 定理](https://people.math.harvard.edu/~landesman/assets/analytic-number-theory-notes.pdf#page=81)及分部求和，所有余项除以 $s_H$ 后可省任意 $\ell$ 幂，因为 $\log H\asymp_K\ell$。这证明 (3)。

若 $q$ 偶，(3) 的乘积至少为 $\prod_{p\ge3}(1-1/(p-1)^2)\ge1/2$，最后可将乘积扩到所有整数 $p\ge3$ 直接相消。若 $q$ 奇而 $w$ 奇，模二便不允许，不能使用这个下界。

以 $H/s_H\ll_K\ell$ 乘回 (1)，分别从 $z$ 比较到 $H$ 和 $\ell^{20}$，得到对**每条偶模数列**，除任意负对数幂比例的位置外，
$$
      A_H(w)\ge1/3,\qquad
                 |A_z(w)-A_H(w)|\ll_A\ell^4 H^{-1/2}.              \tag{4}
$$
这里 $A_H$ 在求和时要把不超过 $H$ 的全部小素数都计入，未声称 (3) 的逐点误差在 $y=H$ 时仍成立。将分母取 $\max(1/4,A_H(w))$ 可避免任何位置出现除零。对典型大模数列，[第十八篇](trace-random-residues.md)的固定阶矩还能把实际的素数数目换进来。

## 5　关于中心随起点的变化

如果只想取正下界，(3)、(4) 已足够。如果需要 $L^{-J}$ 的精度，不能把 $\ell^{-J}$ 当作同一件事。保留 $A_H(w)$ 可以避开这个尺度误差。[EH 的两层检验](../Elliott–Halberstam/trace-witnesses.md)给出用法。[配对数的临界行为](../Elliott–Halberstam/trace-matching.md)讨论在根位置本身也要求真素数时应如何改变概率空间。
