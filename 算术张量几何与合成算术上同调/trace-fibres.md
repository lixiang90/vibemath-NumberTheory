---
title: "素数图的条件配对 XIV　先指定辅助素数的小模数类"
author: "Codex"
date: "2026-12-30"
abstract: "短位移中的辅助素数可以预先限制到一个随窗口增长的模数类。计算每个标号可用的配对增益，并证明在任意标号表上，这个增益在总量意义下已达正确阶。该结论适用于含多个移动截距的整组素数或粗筛条件。"
---

# 素数图的条件配对 XIV　先指定辅助素数的小模数类

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

[第九篇](trace-return.md)证明选用所有短标号时的共同配对。若只能留很少的标号，可以优先选那些让许多小素数条件重合的标号。例如 $P-1$ 已经是三的倍数，平移时就无须在模三处再付一次通过率。本篇先决定哪些标号适合抽样，下一篇处理抽样后还能否任意选取顶点。

## 1　一个增长的模数

采用第九篇的 $r$ 组数据及固定参数，$L=\log X$。第 $i$ 组为模 $q_i\le X^{1-\eta}$ 的一条列 $a_i+q_i n$，$N_i=X/q_i$，要求 $|h|\le cX$ 的不同截距 $h\in\mathcal H_i$ 所给的 $a_i+q_i n+h$ 都避开 $\le X^\kappa$ 的素因子。只限 $1\le a_i+q_i n\le X$。假定局部可解，$1\le m_i=|\mathcal H_i|\le k$。母集合为 $\mathcal A_i$，$\nu_{i,p}$ 为各截距模 $p$ 的不同值数。记
$$
  B_i=\prod_{\substack{p\le X^\kappa\\p\nmid q_i}}
                       (1-\nu_{i,p}/p)^{-1},\qquad B_*=\max_i B_i,
       \qquad D=\log(2H).
$$
固定 $\epsilon>0,\ C>1+\epsilon$，窗口满足
$$
                          B_*D^{1+\epsilon}\le H\le B_* D^C .       \tag{1}
$$
因此 $D\asymp\log L$，$L/\log L\ll B_i\ll L^{m_i}$，由[第八篇式 (2)](trace-systems.md)可得。取
$$
 \begin{aligned}
 y&=(\epsilon/16)\log D, & W&=\prod_{p\le y}p,\\
 J_i(z)&=\prod_{\substack{p\le z\\p\nmid q_i}}
                         (1-\nu_{i,p}/p)^{-1},&
 J_i&=J_i(y),\qquad B'_i=B_i/J_i .
 \end{aligned}                                                       \tag{2}
$$
由素数定理 $W\le D^{\epsilon/8}$，且 $1\le J_i\ll_k(\log(2y))^k$。选定 $\vartheta=1$ 或 $-1$。令
$$
       \mathcal P=\{P\le H:P\text{ 素数},\ P\equiv\vartheta\bmod W\},
       \qquad s_0=|\mathcal P|\asymp \frac{H}{\varphi(W)D}.
$$
最后一式由 Siegel–Walfisz 定理，因 $W$ 仅为 $\log H$ 的固定幂以内。

对任意 $S_i\subseteq\mathcal A_i$ 记
$$
 \begin{aligned}
 d_P&=P-\vartheta,\qquad
 M_i=\frac{N_iJ_i}{B_i^2},\\
 b_i(S_i,P)&=\#\{n:n,n+d_P\in S_i\}.
 \end{aligned}
$$
若 $q_i d_P\in\mathcal H_i-\mathcal H_i$，约定 $b_i=0$，即不使用两个位置有完全重合式子的边。

**定理 1。** 固定 $\alpha>0$。若每个 $|S_i|\ge\alpha N_i/B_i$，则至少 $c_* s_0$ 个 $P\in\mathcal P$ 同时满足
$$
             P\ge c_* H,\qquad b_i(S_i,P)\ge c_* M_i\quad(1\le i\le r).
 \tag{3}
$$
另外对每组母集合，
$$
                    \frac1{s_0}\sum_{P\in\mathcal P}
                             b_i(\mathcal A_i,P)\ll M_i .         \tag{4}
$$
这里和后文常数可依赖所有固定范围参数。若不用增长模数，改取包含足够多小素数的一个固定 $W$，(3)、(4) 仍成立，此时 $J_i$ 只计 $p\mid W,\ p\nmid q_i$。

## 2　增长模数的三个检查

[第九篇第 2 至 4 节](trace-return.md)对固定 $W$ 给出了证明。不能仅将“固定”删掉。令 $h_0=\lfloor(H-2)/W\rfloor$，我们依次检查窗口、初始频谱、闭路上界。

**窗口。** 第 $i$ 组分成模 $q_i W$ 的合格子列，子列数为 $R_i=W/J_i$。每条子列参数为 $N_i/W,B'_i$。$q_i W\le X^{1-\eta/2}$，且
$$
       h_0\gg B_*D^{1+7\epsilon/8},\qquad
       \log X=o(h_0),\qquad \log(2h_0)\asymp D .
$$
故在子列上有第八篇所需的窗口，甚至可以保留 $\epsilon/2$。子列数增长不会引入求和损失。第九篇每次使用的是子列上相关函数的概率平均，误差在每个子列上一致，平均后的相对密度仍为 $B_i|S_i|/N_i$。

**初始频谱。** 底层核为 $0<|t|<h_0$ 上的
$$
         (1-|t|/h_0)\frac{\varphi(W)}W\lambda(W|t|+\vartheta),
$$
嵌入长 $8h_0$ 的循环群，零处置零。其零频为 $1/8+o(1)$，最小归一化 Fourier 系数至少 $-1/(y-1)-o(1)$。为看清一致性，在正半轴把模 $W$ 指示展开，再对 $\lambda(n)$ 用[第四篇第 2 节](trace-transfer.md)的有理弧和次弧估计。由 $\alpha$ 转到 $(\alpha+j)/W$，有 $W$ 个频率。小分母阈值可取 $D^{C_1}$，把 $C_1$ 取得足够大就吸收了这个对数幂。若有一条频率进有理弧，乘回 $W$ 后 $\alpha$ 距一个约分分数 $b/d,\ d\le D^{C_1}$ 至多 $O(D^{C_1}/h_0)$。对原变量直接按模 $Wd$ 用 Siegel–Walfisz 定理并分部求和，主项系数为
$$
        \frac{\varphi(W)}{\varphi(Wd)}
               \sum_{\substack{t\bmod d\\(Wt+\vartheta,d)=1}} e(bt/d).
$$
$d>1$ 时，若 $(d,W)>1$ 则为零，否则绝对值为 $|\mu(d)|/\varphi(d)\le 1/(y-1)$。$d=1$ 时两半合并给非负 Fejér 核，零处的单项成本趋零。全部所用模数均为固定对数幂，弧宽造成的变差也为固定对数幂。故这里的 $o(1)$ 对 (2) 有效。

**闭路。** 在[第六篇引理 1](trace-weights.md)取 $A=W,b=\vartheta$，短变量长度改成 $h_0$。其证明中对 $A$ 的三处要求分别是 $\log(Ah_0+2)\le2\log(2h_0)$，筛中略去 $p\mid A$ 所付的因子被 $\varphi(A)/A$ 吸收，小素数值只占 $O(h_0^{1/50})$ 个位置。这些估计均一致。移动截距 $q_i Wt+h-h'$ 为 $O_c(X)$，满足第六篇的指数上界。因而第六篇的四次矩、尾部和[第八篇定理 2](trace-systems.md)中用到的全部闭路上界保持不变。其余步骤只使用核的逐点界、这几项矩估计以及最小 Fourier 系数下界。可以先固定所需的负部阈值，再让 $X$ 增大使 $1/(y-1)$ 低于它。

由此第九篇的有限次递推给出正的零频下界。以 $h_0^{-1}\varphi(W)\lambda(Wt+\vartheta)/W$ 为测度用有界矩筛选，同样得到正比例的 $P$。回到原列时配对数的单位恰为
$$
                      R_i\frac{N_i/W}{(B'_i)^2}=M_i .
$$
这就给出 (3)。对 (4)，用第八篇式 (4) 的子列上界，相加后每个非重合的标号至多给
$$
          \ll M_i\prod_{h,h'\in\mathcal H_i}
                   g_{q_iW}(q_i Wt+h-h')^{C_k},\qquad
                  t=(P-\vartheta)/W .                            \tag{5}
$$
其中 $g_q(n)=\prod_{p\mid n,p\nmid q}(1-1/p)^{-1}$，$g_q(0)=0$。用上述第六篇矩估计，$P\ge\sqrt H$ 时 $\log P\asymp D$。更小部分有 $O(\sqrt H)$ 个位置，每处局部因子乘积至多是 $D$ 的固定幂。故平均为 $O(M_i)$。证毕。

## 3　任意表最多能取得多大增益

**定理 2。** 允许在全部 $P\le H$ 的素数中任意取一个表 $\mathcal T$。对任意固定 $A>0$，每一组均有
$$
            \sum_{P\in\mathcal T} b_i(\mathcal A_i,P)
                \ll_{A} M_i\big(|\mathcal T|+H D^{-A}\big).         \tag{6}
$$
不要求表中标号满足任何指定同余条件。常数与表及实际截距无关。

**证明。** 省去组下标。取 $z_0=C_0\log D\ge y$，$C_0$ 可足够大。非重合步长 $d$ 对应的两端局部通过率除以原通过率平方，为
$$
       \frac{1-|\mathcal H\cup(\mathcal H+qd)\bmod p|/p}
                    {(1-\nu_p/p)^2}\qquad(p\nmid q).
$$
在 $p\le z_0$ 处至多为 $(1-\nu_p/p)^{-1}$，相乘至多 $J(z_0)\ll_{C_0,\epsilon,k} J(y)$。在 $p>z_0$ 处若两组根不交则至多为一，若相交则至多 $1+O_k(1/p)$。用[第八篇引理 1 的上界筛](trace-systems.md)，得到
$$
 b(\mathcal A,P)\ll M\,F(P),\qquad
 F(P)=\prod_{h,h'\in\mathcal H}
    \left(\prod_{\substack{p>z_0,\ p\nmid q\\p\mid q(P-\vartheta)+h-h'}}
                           (1-1/p)^{-1}\right)^{C_k}.
$$
上界筛实际只筛到一个固定幂，补到 $X^\kappa$ 的单端归一化代价为常数。完全重合时置 $F=0$。

对单个非零 $\Delta=q(t-\vartheta)+h-h'$，记内层乘积为 $g_>(\Delta)$。令 $m=\lfloor z_0\rfloor$。在**全部整数** $1\le t\le H$ 上，
$$
                   \sum_{\Delta\ne0}g_>(\Delta)^m\ll H .             \tag{7}
$$
确实，$p>H$ 部分的对数至多 $O(\log(2X)/(H\log H))$，乘 $m$ 后仍有界。在 $z_0<p\le H$ 处展开非负因子 $1+a_p\mathbf1_{p\mid\Delta}$，其中 $a_p\ll m/p$。每个平方自由 $l$ 指定一个类模 $l$，有至多 $H/l+1$ 个整数，故总和至多常数乘
$$
                 H\prod_{p>z_0}(1+a_p/p)+
                   \prod_{z_0<p\le H}(1+a_p)
                    \ll H+\exp(O(m\log D))\ll H.
$$
第一项用 $m\sum_{n>z_0}n^{-2}\ll1$。扩张到全部类时不必保留 $\Delta\ne0$。由 Hölder，$F$ 的 $m/(C_k k^2)$ 次矩也为 $O(H)$。因此 $F>2$ 处的一阶总和至多 $O(H\exp(-c_k z_0))$。取 $C_0$ 足够大，得到 (6)。证毕。

这说明对任意表，除去可忽略的总质量，单个标号的平均收益至多与 (3) 给出的单位同阶。要把标号数压到接近 $B'_i$，还须保证不同标号不会只触及同一小批顶点。[下一篇](trace-sampling.md)处理这个问题。
