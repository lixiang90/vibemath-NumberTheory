---
title: "加法图与 EH VII　用一条共同的终点列和短素数表检验全部起点"
author: "Codex"
date: "2026-12-30"
abstract: "把移动端点的 EH 化为短素数倍平移或反射后两组真素数配对的差。对绝大多数终点列，无条件地同时恢复所有起点列的质量，允许逐模选择最坏起点。保留辅助素数表算出的有限权，给出同指数的双向判据，还可让不同模数共用同一个素数选终点列。"
---

# 加法图与 EH VII　用一条共同的终点列和短素数表检验全部起点

[第六篇](graph-short-tests.md)在短位移上用平方和得到充分条件，但平方和还会读到短段内部的波动。本篇只让一端接受短区间估计，另一端可以是任一异常类。这样能同时回答两个问题。

* 只取 $qP$ 这样的非零偏移，$P$ 只有对数幂大小，能否仍然保留 EH 的原指数和两个推导方向？
* 同一个终点类能否同时用于这个模数的全部起点类，甚至允许在选完终点之后再找最坏起点？

下面的判据对这两个问题都给出肯定答案。它使用[交数理论 XIV](../算术张量几何与合成算术上同调/graph-row-model.md)中逐个位置算出的有限权。判据中的最坏起点上界仍待证明。

## 1　检验只用到哪些素数对

固定 $1/2<\theta<1$。取 $X$ 为大整数，$L=\log X,\ \ell=\log L$，
$$
  Q_*=\sqrt X\exp(-\ell^2),\qquad
        \mathcal Q=\{q:2\mid q,\ Q_*<q\le 2X^\theta\}.
$$
记 $\lambda(n)$ 为真素数上取 $\log n$、其余位置为零的函数。对可逆类 $a$ 及整数 $0\le y\le X$，记
$$
 \begin{aligned}
   N_q&=X/q,\qquad \delta_q=q/\varphi(q),\\
   m_q(a,y)&=\sum_{\substack{1\le u\le y\\u\equiv a\bmod q}}\lambda(u),\\
   E_q(X)&=\max_{(a,q)=1}\max_{0\le y\le X}|m_q(a,y)-y/\varphi(q)|.
 \end{aligned}
$$
切换到实端点的每模误差至多 $1/\varphi(q)$。

给定精度 $J>0$，取充分大的固定数 $F$，再取充分大的固定数 $K$，选法见第 2 节。令
$$
  R=L^F,\quad H=\lceil L^K\rceil,\qquad
  \mathcal P=[H/2,H]\cap\mathbb P,\quad
                      \Theta=\sum_{P\in\mathcal P}\log P .
$$
固定任一方向 $\sigma,\tau=\pm1$，可以自始至终只用一个组合。写 $h_*=2$（$\sigma=1$）或 $h_*=y$（$\sigma=-1$）。给定两个可逆类 $a,b$，唯一选取整数
$$
       h_*\le h<h_*+q,\qquad h\equiv b-\sigma a\bmod q .
$$
中心的这一次调整使全部起点都能指向同一个 $b$。当 $w=\sigma u+h$ 时，所有 $v=w+\tau qP$ 均在 $b$ 上。

定义由短表给出的实数
$$
   A_q(w)=\frac1\Theta\sum_{P\in\mathcal P}(\log P)
         \sum_{\substack{d\le R\\(d,q)=1}}
                    \frac{\mu(d)c_d(w+\tau qP)}{\varphi(d)},
 \quad c_d(n)=\sum_{j\bmod d}^*e(jn/d).                         \tag{1}
$$
$e(x)=\exp(2\pi i x)$。计算 $A_q(w)$ 只用整数剩余类和辅助素数表，无需判断 $u,v$ 是否为素数。对所有充分大 $X$，有 $A_q(w)\ge c_0>0$，包括任何异常起点、异常终点。相应的真素数配对读数为
$$
 T_q(a,b,y)=\frac1{\delta_q\Theta}
        \sum_{P\in\mathcal P}\ \sum_{\substack{1\le u\le y,\ u\equiv a\bmod q\\
             v=\sigma u+h+\tau qP,\ 1\le v\le y,\ v\ne u}}
        \frac{\lambda(u)\lambda(v)\log P}{A_q(\sigma u+h)} .
 \tag{2}
$$
这里允许 $a=b$，但永远去掉同一个素数与自身的配对。分母取 (1) 的实际值。

对固定 $b$ 只读两个起点的差，定义
$$
 \begin{aligned}
  W_q(b)&=\max_{0\le y\le X}
       \max_{\substack{a,a'\bmod q\\(aa',q)=1}}
                       (T_q(a,b,y)-T_q(a',b,y)),\\
  W_q&=\operatorname{median}_{b\bmod q,\ (b,q)=1} W_q(b).
 \end{aligned}                                                     \tag{3}
$$
当项数为偶数，约定取较小的中位数。两个起点使用同一 $y,b,\sigma,\tau$，各有自己按上述规则调整的 $h$。即使只计算上界，两个起点仍须允许交换次序。

## 2　同时恢复所有起点

**定理 1（无条件）。** 对每个 $J\ge1$，可选固定 $F,K$ 使每个二倍段 $Q\le q<2Q$ 中，除了 $O_J(Q L^{-J})$ 个模数外，每个其余 $q\in\mathcal Q$ 至多有 $O_J(q L^{-J})$ 个例外类 $b$。每个余下的可逆 $b$ 同时满足
$$
       \boxed{\displaystyle
       \max_{\substack{(a,q)=1\\0\le y\le X,\ \sigma,\tau=\pm1}}
             |T_q(a,b,y)-m_q(a,y)|\ll_J N_q L^{-J}.}              \tag{4}
$$
常数和参数还可依赖 $\theta$。这里没有删掉任何 $a$，$a$ 和 $y$ 可以在看过 $b$ 后再选。

**证明。** 固定足够小的 $\epsilon>0$，例如 $\epsilon=(1-\theta)/8$。在[交数理论 XIV 定理 1](../算术张量几何与合成算术上同调/graph-row-model.md)取 $B=1$、精度 $2J+20$，按其证明先取 $F$ 再取 $K$。以后增大固定的 $K$ 也可以。由 $Q_*/2\le Q\le 2X^\theta$，对充分大 $X$ 总有
$$
          QH\ge X^{2/15+\epsilon},\quad
          QH\le X^{1-\epsilon/2}/2,\quad Q\le X^{1-\epsilon}.
$$
事实上这里 $Q\ge X^{1/3+\epsilon}$，所以只用[配对 VII 的短块估计](../Goldbach_TwinPrimes/graph-log-shifts.md)也足够。本篇 (1) 正是该文式 (3) 的 $A(w)$，故该文式 (5) 的下界保证其正性。

对 $1\le u\le y$，在平移时 $w$ 与 $u$、反射时 $w$ 与 $y-u$ 相差至多 $q+2$。因而在一条起点列上，除了 $O(H+1)$ 个位置，均有
$$
                        1+qH\le w\le y-qH .
$$
若 $y$ 很短，可全部归到例外位置。每个这样的位置在 (2) 中绝对贡献至多 $O(L^2)$。在内部位置，$1\le v\le y$ 自动成立。先允许 $u=v$，将[第十四篇推论 2](../算术张量几何与合成算术上同调/graph-row-model.md)用于这些位置上的 $f=\lambda$，得到对应的 $m_q(a,y)$，误差为 $O(N_qL^{-J}+(H+1)L^2)$。

平移时 $h\in[2,q+2)$，而 $qP>q+2$，所以不可能有自环。反射时每个 $P$ 至多给一个 $u=v$，除以 $\Theta$ 后的总代价至多 $O(L^2)$。由于 $N_q\ge X^{1-\theta}/2$，这些损失均可吸收。证明不要求起点列的任何分布估计。证毕。

## 3　同指数的双向判据

**定理 2。** 下列估计等价。每个 $A\ge1$ 在第二式选用 $J=A+10$ 所对应的 (1)–(3)。
$$
 \begin{aligned}
    {\rm (E)}\quad & \sum_{q\le X^\theta} E_q(X)\ll_A XL^{-A}
                                                   &&(\text{每个 }A\ge1),\\
    {\rm (T)}\quad & \sum_{q\in\mathcal Q}W_q\ll_A XL^{-A}
                                                   &&(\text{每个 }A\ge1).
 \end{aligned}                                                     \tag{5}
$$
还可把第二行左侧的中位数放到所有模数求和的外面，并且**只抽一个素数来指定所有终点列**。确切地说，令 $\mathcal B=[X,2X]\cap\mathbb P$，可把 (T) 的左端换成
$$
             \operatorname{median}_{B'\in\mathcal B}
                      \sum_{q\in\mathcal Q} W_q(B'\bmod q).
 \tag{6}
$$
这里 $B'$ 只指定剩余类，并不作为 (2) 中的一个端点或辅助素数。可用平移或反射的任一固定符号版本。

**证明。** 记
$$
          U_q=\max_{0\le y\le X}
                   \left(\max_{a}m_q(a,y)-\min_{a}m_q(a,y)\right),
$$
只取可逆类。对定理 1 中的好模数，$\varphi(q)\gg q/\log\log X$，所以好终点超过一半。每个好终点有 $|W_q(b)-U_q|\ll N_q L^{-J}$，中位数继承这个界。对于任意模数和可逆终点，由统一的 (1) 下界，有
$$
                    W_q(b)+U_q\ll N_q L^2 .
$$
对例外模数用此界，按段求和得
$$
           \sum_{q\in\mathcal Q}|W_q-U_q|\ll_J XL^{3-J}.          \tag{7}
$$

在 (6) 中，任意 $B'\in\mathcal B$ 都与每个相关 $q$ 互素。对固定好模数，落在例外终点类的整数至多
$O(qL^{-J}(1+X/q))\ll X L^{-J}$。由素数定理，均匀取 $B'\in\mathcal B$ 时命中例外类的概率至多 $O(L^{1-J})$。此处不需要大模数上的素数定理。于是
$$
    \mathbb E_{B'}\sum_{q\in\mathcal Q}|W_q(B'\bmod q)-U_q|
                                     \ll_J XL^{4-J}.             \tag{8}
$$
由 Markov，(6) 与 $\sum U_q$ 之差也至多为这一量级。还可把 (6) 的中位数换成算术平均。没有要求每个 $B'$ 都成功。

最后比较 $U_q$ 和 $E_q$。显然 $U_q\le2E_q$。反过来，$\bar m_q(y)$ 为可逆类上的平均，由普通素数定理及去掉整除 $q$ 的素数，任给固定 $T>0$ 有
$$
 \begin{aligned}
    \max_{0\le y\le X}|\bar m_q(y)-y/\varphi(q)|
                        &\ll_T (XL^{-T}+\log q)/\varphi(q),\\
              E_q(X)&\le U_q+O_T((XL^{-T}+\log q)/\varphi(q)).
 \end{aligned}
$$
小端点可在 $y\le XL^{-T-2}$ 时直接估计，其余端点的对数与 $L$ 同阶。由 $\sum_{q\le2X^\theta}1/\varphi(q)\ll L$，该项求和可节约任意对数幂。

若 (E) 成立，取 $X'=2^{1/\theta}X$，范围覆盖 $\mathcal Q$，而允许的端点没有变小。由 (7)、(8) 即得两种 (T)。若有任一种 (T)，上述估计先给出 $\mathcal Q$ 上的 $E_q$ 之和。奇模数 $q$ 的每条可逆类有唯一的模 $2q$ 的奇提升，另一提升只可能含素数二，$\varphi(2q)=\varphi(q)$。所以 $E_q(X)\le E_{2q}(X)+\log 2$，总损失 $O(X^\theta)$。余下的 $q\le Q_*$ 用[移动端点的 Bombieri–Vinogradov 定理及真素数权转换](graph-pins.md)。这证明 (E)。证毕。

## 4　还剩哪个上界

式 (4) 把**每一个**起点的未知量同时交给两列间的真素数配对。它没有断言任意两个起点的读数接近。若一个异常起点的质量多出 $\eta N_q$，它与几乎所有终点的归一化配对也将同时多出约 $\eta N_q$，只要 $\eta$ 超过所取精度。

由[第五篇引理 3](graph-neighbours.md)，对任意预定的 $D$，在每段可再排除 $O_D(QL^{-D})$ 个模数和每个模数上的 $O_D(qL^{-D})$ 个起点，使其余起点满足 $E_q$ 定义中该类的误差至多 $O_D(N_qL^{-D})$。结合 (4)，取 $J>D+2$，可无条件控制 (3) 中两个起点都在这批正常类的部分。若极差超过这个量级，两个见证中至少一个必须来自剩余异常类。

与[第五篇](graph-neighbours.md)和[第六篇](graph-short-tests.md)相比，这里不用沿邻居图走多步，也不用估计同列平方。代价在于中心须按起点调整不到一个模数，且必须带上 (1)。把 (1) 换成其无限乘积的近似，在 $H$ 仅为对数幂时没有得到 (4) 的精度。式 (5) 仍需要控制异常起点之间，或异常起点与正常起点之间的极差。
