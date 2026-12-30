---
title: "素数图与 EH XII　随机缩表后未覆盖位置的精确比例"
author: "Codex"
date: "2026-12-30"
abstract: "在一条典型大偶模数单位列内，从较长标号区间只抽平均间距乘一个增长参数个素数。给出孤立整数比例的相对渐近式，含指数常数和局部乘积。证明直到任意固定负对数幂精度，单张随机表都具有同一规律。"
---

# 素数图与 EH XII　随机缩表后未覆盖位置的精确比例

研究稿，尚未独立审定。参见[全组导读与结论边界](../算术张量几何与合成算术上同调/trace-introduction.md)。

[第十篇](trace-spacings.md)的混合 Poisson 极限在均值有界时判定哪些点没有邻居。若要求例外比例小到任意负对数幂，固定阶分布收敛并不足够。这里利用从一张较长表中抽样这一层随机性，给出增长均值下的相对误差。

## 1　取样与结论

沿用[第八篇](trace-prime-directions.md)的典型偶模数 $q$ 和单位列 $\mathcal I_b$，
$$
 \begin{gathered}
    L=\log X,\quad\ell=\log L,\qquad N=X/q,\quad B=L\varphi(q)/q,\\
    X^{5/8+\eta}\le Q\le X^{1-\eta},\qquad Q\le q<2Q,\\
            L^{1+\epsilon}\le H\le L^K,\qquad
       \mathcal P=[H/2,H]\cap\mathbb P,\quad s=|\mathcal P|.
 \end{gathered}
$$
$\eta,\epsilon>0,K$ 固定，取非空的参数范围。固定 $\tau=\pm1$。从 $\mathcal P$ 均匀无放回抽 $m$ 个素数，记为 $\mathcal T$。设 $Z_{\mathcal T}$ 为 $\mathcal I_b$ 中没有任何一个 $P\in\mathcal T$ 使 $w+\tau qP$ 成为 $[1,X]$ 内素数的整数 $w$ 所占比例。定义
$$
     t=m/B,\qquad
     C_q=\prod_{p\nmid q}(1-(p-1)^{-2}),\qquad
                V_q(t)=\prod_{\substack{p\le t\\p\nmid q}}(1-1/p).
$$
$q$ 偶，故 $1/2\le C_q\le1$。

**定理 1。** 固定 $D>0$，设 $t\to\infty$ 且 $t\le D\ell$。则
$$
                  \boxed{Z_{\mathcal T}
                     =(1+o_{\mathbb P}(1))V_q(t)e^{-C_qt}.}         \tag{1}
$$
期望也有同一渐近式。对任意预定 $A$，可删 $O_A(QL^{-A})$ 个模数和其余每模 $O_A(qL^{-A})$ 个类，上界常数还允许依赖 $D$ 及其他固定参数。概率结论对每个保留的列一致，未在一次抽样后对所有列取最大值。使用的高阶输入同[理论 XVIII](../算术张量几何与合成算术上同调/trace-random-residues.md)，来自 [Teräväinen 的预印本](https://arxiv.org/pdf/2610.03707v2#page=2)。

## 2　算准单点漏选概率

记 $A_w=\{P\in\mathcal P:w+\tau qP\in[1,X]\cap\mathbb P\}$，$d_w=|A_w|$。固定很大的 $J>4D+A+20$，后续所有例外可先按 $J$ 或更高精度删除。由第八篇式 (4)、(5)，取充分大的固定 $F$，$y=\ell^F$，除比例 $O(L^{-J})$ 的根外，
$$
          Bd_w/s=r_y(w)+O(\ell^{-4}),\qquad
 r_y(w)=C_{q,y}\prod_{\substack{p\le y\\p\nmid q,\ p\mid w}}
                                          (1+1/(p-2)),             \tag{2}
$$
其中 $C_{q,y}$ 是 $C_q$ 截到 $y$ 的乘积。特别 $r_y\ll\log y$。这里先固定第八篇的误差参数，再按所需精度增加该篇所用的有限矩阶。

对这些根，完全漏掉的概率为
$$
  \frac{\binom{s-d_w}m}{\binom sm}
     =\exp\{-md_w/s+O(m(d_w/s)^2+(m^2/s)d_w/s)\}
     =(1+o(1))e^{-t r_y(w)}.                                       \tag{3}
$$
因为 $B\gg L/\ell,\ s\gg L^{1+\epsilon}/\ell$，$m/s=o(1)$，两个误差和 $t\ell^{-4}$ 都一致趋零。将两个好根的禁集取并，第一等式的指数估计仍成立。这个相对精度在方差估计中有用。

在列中平均右边，模 $\prod_{p\le y,p\nmid q}p$ 是完整周期，长度 $\exp(O(\ell^F))=X^{o(1)}$，故可在误差 $X^{-\eta+o(1)}$ 内按独立的 $I_p=\mathbf1_{p\mid w}$ 处理，其参数为 $1/p$。把 $C_{q,y}$ 换成 $C_q$ 引起指数误差 $O(t\log y/y)=o(1)$。

若 $p\le t$ 的 $I_p$ 都为零，概率是 $V_q(t)$。余下乘积比一多出的期望是
$$
  \prod_{\substack{t<p\le y\\p\nmid q}}(1+1/(p(p-2)))-1
                        \ll 1/(t\log t)
$$
由素数计数上界分段即可。因此用 $e^{-x}\ge1-x$ 得 (1) 右端的期望下界。反过来，乘积至少是一加各增量的和，故平均至多
$$
 e^{-C_qt}V_q(t)
          \prod_{\substack{p\le t\\p\nmid q}}
           \left(1+\frac{\exp(-C_qt/(p-2))}{p-1}\right)
                =(1+o(1))e^{-C_qt}V_q(t).                          \tag{4}
$$
最后在 $p\le\sqrt t$ 上直接用指数衰减，其余按 $t/2^{j+1}<p\le t/2^j$ 分组，乘积的对数为 $O(1/\log t)$。由于 $V_q(t)e^{-C_qt}\gg L^{-D}/\log(2t)$，先前例外均可忽略。这就证明了期望公式。

## 3　两根共享很多候选的情况足够少

令 $w,w'$ 独立均匀取自该列，$K_{12}=|A_w\cap A_{w'}|$。对任一固定 $j$，由理论 XVIII 式 (3)，任意 $j$ 个互异的标号同时属于 $A_w$ 的概率至多
$$
                              \ll_j(\ell/B)^j .
$$
确实在 $w\ge X^{9/10}$ 的模型里，各因子至多 $O(\ell/B)$。越过端点的只会使实际事件减少，低端比例及矩误差可取为 $o(L^{-j})$。这里对类先按所需的最大固定阶和精度作删除。对独立的两根，该上界可平方。把 $K_{12}^k$ 按不同标号个数分组，得到
$$
         \mathbb E K_{12}^k
                 \ll_k \sum_{j=1}^k(s\ell^2/B^2)^j .
$$
从而
$$
     \mathbb E(mK_{12}/s)^k
           \ll_k (m/s)^{k-1}m\ell^2/B^2+(m\ell^2/B^2)^k .          \tag{5}
$$
$m/s\ll L^{-\epsilon}\ell^2$，另一底数 $m\ell^2/B^2\ll \ell^4/L$。取足够大的固定 $k$，除比例 $O(L^{-J})$ 的根对外，$mK_{12}/s\le\ell^{-1}$。虽然同一张表服务所有根，这里从未假设这些根的漏选事件独立。

对保留的好根对，将 (3) 用于并集，因其大小是 $d_w+d_{w'}-K_{12}$，联合漏选概率等于两个单根概率之积乘 $1+o(1)$。全部例外根对贡献 $o((\mathbb E Z_{\mathcal T})^2)$，故 $\operatorname{Var}Z_{\mathcal T}=o((\mathbb E Z_{\mathcal T})^2)$。这就证明了 (1)。

## 4　随机表的必要尺度

若 $m/B$ 沿子列有界，直接由 (2)、(3) 及 $r_y$ 均值有界可得漏选比例的期望远离零。式 (5) 同样给出集中。因此要使随机表的遗漏比例以趋一概率对任意固定 $A$ 都达到 $O_A(L^{-A})$，必须
$$
                              m/(B\ell)\to\infty .                 \tag{6}
$$
若 $t\to\infty$ 但 $t\le D\ell$，式 (1) 在 $A>D+1$ 时即给矛盾。若 $t$ 有界则连趋零都做不到。[下一篇](trace-thinned.md)证明 (6) 在同一典型列的意义下也充分，且可控制所有被选终点的最大负载。这里没有排除针对特定列专门挑选的更短表。
