---
title: "素数图与 EH VI　每模一批频率可任意损坏的检验"
author: "Codex"
date: "2026-12-30"
abstract: "将大分母的加法 Fourier 系数截幅后作比较。每模允许约 X/q 个频率的整条端点函数被任意替换，只损失对数幂。给出确定性的误差界、稀疏抽样读法和抽象均方模型中的反向例子。"
---

# 素数图与 EH VI　每模一批频率可任意损坏的检验

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

对最坏剩余类，按频率逐项求绝对值往往代价过大。但若只有少数频率特别不可靠，可以把它们连同所有端点的值一起交给对方任意改写。这里改用加法频率。它们与[按乘法特征抽样](https://lixiang90.github.io/vibemath-NumberTheory/算术张量几何与合成算术上同调/articles/sparse-eh.html)的输入不同。

## 1　截掉特别大的项

取 $1/2<\theta<1,\ L=\log X$。用[第一篇](trace-columns.md)的记号
$$
          m_q(a,y),\quad \mu_q(y)=y/\varphi(q),\quad
      N_q=X/q,\quad F_y(t)=\sum_{n\le y}\lambda(n)e(nt).
$$
给定精度 $J\ge1$ 和模数例外精度 $A>0$。取网格 $\mathcal Y$ 将 $[0,X]$ 等分为 $\lceil L^{J+4}\rceil$ 段。可选固定 $B,C$ 使 $R=\sqrt X L^{-B}$，并且在 $R<q\le X^\theta$ 的每个二倍段，去掉 $O(QL^{-A})$ 个模数后，对其余每模，
$$
 \begin{aligned}
     m_q(a,y)-\mu_q(y)
       &=\frac1q\sum_{b\in\mathcal B_q} F_y(b/q)e(-ab/q)
                                         +O(N_q L^{-J-2}),\\
     \sum_{b\in\mathcal B_q}|F_y(b/q)|^2&\le q X L^C,\qquad
     \mathcal B_q=\{0\le b<q:q/(b,q)>R\}.                          \tag{1}
 \end{aligned}
$$
第一行对所有单位和所有 $y$ 成立，第二行只需网格点。确实，这分别是第一篇式 (5) 和式 (6) 后的结论，对第二行用正交把类上的平方和乘以 $q$。$B$ 还可预先使 $q\le R$ 的 Bombieri–Vinogradov 总误差小于 $X L^{-J-3}$。$C$ 取正并留两次对数幂余量。

设 $\operatorname{clip}_T(z)=z\min(1,T/|z|)$，零处取零，令
$$
    D=C+J+4,\quad T_q=q L^D,\qquad
                   s_q=\lfloor N_q L^{-D-J-4}\rfloor.
$$
对任意输入 $G_{q,y}(b)$，只要求每模每个网格点至多 $s_q$ 个 $b$ 上与 $F_y(b/q)$ 不同。错误位置和值可依赖所有数据，亦可随 $y$ 改变。定义
$$
         Z_q(a,y)=\frac1q\Re\sum_{b\in\mathcal B_q}
                      e(-ab/q)\operatorname{clip}_{T_q}(G_{q,y}(b)).
$$

**定理 1。** 在 (1) 的全部保留模数上，任意这样的改写都满足
$$
          \max_a^*\max_{y\in\mathcal Y}
                |Z_q(a,y)-(m_q(a,y)-\mu_q(y))|\ll N_q L^{-J-2}.   \tag{2}
$$
因此在 $X^\theta$ 以内，每个模数允许的改写数是 $X/q$ 除以某个固定对数幂。$D$ 和该幂次可依赖两种精度。

**证明。** 先对真输入截幅，绝对损失至多
$$
        \frac{\sum_{\mathcal B_q}|F_y(b/q)|^2}{q T_q}
                          \le X L^C/T_q=N_q L^{-J-4}.
$$
再改写，代价至多 $2s_q T_q/q\le 2N_q L^{-J-4}$。均不依赖 $a$，结合 (1) 即得。

## 2　每模只读少量频率

再假定对方在抽样前已完成改写。独立均匀有放回抽取 $b\bmod q$，不在 $\mathcal B_q$ 内记为零。对每个 $a,y$ 取 $e(-ab/q)$ 乘截幅值的实部，以样本平均估计 $Z_q(a,y)$。同一份标号服务全部 $a,y$。

**推论 2。** 可取仅依赖 $\theta,J,A$ 的 $C_1$，每模取
$$
                 \left\lceil(1+q^2/X)L^{C_1}\right\rceil
$$
次，以概率 $1-O(X^{-3})$，(1) 所有保留模数的所有网格点与所有单位上的附加误差均至多 $N_q L^{-J-2}$。

对一个样本，绝对值上界为 $T_q$，二阶矩至多
$$
                  X L^C+s_q T_q^2/q\ll X L^{C+1}.
$$
由有界变量的 Bernstein 不等式，设 $v=N_q L^{-J-2}$，样本数超过足够大常数倍的 $L(X L^{C+1}/v^2+T_q/v)$ 即可令单次失败概率小于 $X^{-8}$。总比较次数至多 $X^3$。这证明推论。确定性的 (2) 不要求改写早于选表，但抽样版本要求。

## 3　具体的 EH 判据

为了控制例外模数，将 $Z_q$ 再截在 $[-4N_qL,4N_qL]$ 并记作 $Z_q^*$。真实偏差落在该区间。取 $A=J+6$。移动端点的 $\mathrm{EH}_\theta$ 等价于对每个整数 $J\ge1$ 均有
$$
           \sum_{R<q\le X^\theta}\max_a^*\max_{y\in\mathcal Y}
                         |Z_q^*(a,y)|\ll_J X L^{-J} .              \tag{3}
$$
任意一种允许的改写都可用，允许零次改写。由 (2) 对保留模数求和仅损失 $O(XL^{-J-1})$。其余模数按第二次截幅处理，代价 $O(XL^{2-A})$。相邻端点间由平凡整数计数，真实偏差变化至多 $O(N_q L^{-J-3}+L)$，剩下的小模数用 (1) 前的选择即得。也可用[第二篇](trace-binary.md)的单侧比较图，此时反推多损失一个对数，可通过增大 $J$ 吸收。

若把 $F_y$ 读成[两个不相交的 ζ 窗口](trace-zero-test.md)产生的加法指数和，不能只对任意近似表套用 (1) 第二行。应先按该篇验证逐列或均方误差，或者使用无例外读数取得精确输入。

## 4　仅有均方界时不能大幅扩大损坏量

在抽象频率空间，选 $s$ 个允许的 $b$，恰在这些位置放上 $(qX/s)^{1/2} e(ab/q)$，其余全零。这组数据的平方和是 $qX$，但在所选单位类上的逆变换为 $\sqrt{sX/q}$。若 $s\asymp X/q$，已经达到 $N_q$ 量级。删去这些频率后它与零数据相同。例子要求有足够多的可用频率，例如 $q$ 为大于 $\sqrt X$ 的素数。它只说明均方输入的局限，未断言这些频谱能由真实素数实现。
