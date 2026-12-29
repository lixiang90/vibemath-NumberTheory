---
title: "近邻 ζ 零点的中点相位 XXI　普通 ζ 的共同窗口半宽降至 X 除以对数距离"
author: "Codex"
date: "2026-12-29"
abstract: "在每条等差数列内转移非负筛上界的中心矩。对所有固定的分布指数小于一，半宽 O(X/log X) 的同一段普通 ζ 零点足以复原素数权，例外在每模每类中均有任意对数节省。"
---

# 近邻 ζ 零点的中点相位 XXI　普通 ζ 的共同窗口半宽降至 X 除以对数距离

[第九篇](https://lixiang90.github.io/vibemath-NumberTheory/zeros-exact-distribution/articles/centered-sieve.html)给出的半宽是 $O(X\ell/(U\log\ell))$。这里 $L=\log X,\ \ell=\log L$，$U$ 是从模数上限到 $X$ 的对数距离。用[第二十篇](positive-sieve-moments.md)的正权中心矩，可以去掉 $\ell/\log\ell$。同样的办法允许 $U$ 小到充分大的常数乘 $\ell$。

## 1　统一的候选表和例外

给定 $A,B>0$ 及 $C_0\ge1$。取整数 $k>2A+8$，令
$$
   S=200k,\qquad 10 S\ell\le U\le L,\qquad Q=X e^{-U},
   \qquad z=e^{U/S},\quad H=\lfloor LU\rfloor .
$$
当 $U$ 不为整数时也使用这些定义。取候选表
$$
    \mathcal C_z=\{n\ge2:P^-(n)>z\}
      \ \cup\ \{p^j:p\le z\text{ 为素数},\ j\ge1\}.
$$
它只需知道小于等于 $z$ 的素数，包含 $\Lambda$ 的全部支撑。

**定理 1（无条件）。** 可以仅由候选表及小素数选定 $\mathcal E\subset[2,X]$，使
$$
 \boxed{\displaystyle
   \#\{n\in\mathcal E:n\equiv a\bmod q\}
                         \ll_A X/(qL^A)\qquad(q\le Q,\ a\bmod q).}
 \tag{1}
$$
取
$$
                      R=C_{A,B,C_0}X/U,\qquad
                       2R\le T\le X^{C_0},
$$
常数足够大，用同一批**普通黎曼 ζ 函数**的非平凡零点 $\rho=\beta+i\gamma$（按重数，给两个坐标），有显式权使
$$
      -\sum_{|\gamma-T|\le R}K_n(\rho)
                           =\Lambda(n)+O_{A,B,C_0}(X^{-B})
                  \qquad(2\le n\le X,\ n\notin\mathcal E).
 \tag{2}
$$
非候选位置用零权。可由同一窗口先读出不超过 $z$ 的素数。可取 $T=2R$。对固定 $0<\theta<1$，$Q=X^\theta$ 给 $R=O_{\theta,A,B,C_0}(X/\log X)$。对 $Q=Xe^{-\ell^2}$ 给 $R=O_{A,B,C_0}(X/\ell^2)$。

## 2　固定一条数列，保留同一删去规则

在 $\sqrt L\le r\le2H$ 中先只考虑 $r\ge H/\sqrt L$。对中心 $n$ 定义
$$
 N_r(n)=\#\{d\in\mathbb Z:0<|d|\le r,\ 
                         p\nmid n+d\ \text{对全部 }p\le z\}.
$$
固定 $q\le Q$、任意类 $a$，在其中 $1\le n\le X$ 上取均匀分布。其长度 $M=X/q+O(1)\gg e^U$。我们要证明，有只依赖 $k$ 的 $C_k$，使
$$
                 \Pr\{N_r(n)>C_k r/U\}\ll_k L^{-k/2}.
 \tag{3}
$$

小素数取 $p\le Y=L^{1/(200k)}$，大素数取
$$
                  \mathcal P=\{4H<p\le z:p\nmid q\}.
$$
两者中间的素数忽略。使用第二十篇的非负多项式，以 $X_{p,d}=\mathbf1_{p\mid n+d}$ 为输入。小素数多项式记为 $A_d$，大素数的记为 $W_d$，顶端参数分别为 $Y,z$。逐点有 $N_r\le\sum_d A_d W_d$，不要求 $n$ 自身通过筛选。设 $\pi_0=\prod_{p\in\mathcal P}(1-1/p)$。由 Mertens 乘积，
$$
          \pi_0\ll\frac{\log(4H)}{\log z}\ll_k\frac{\ell}{U}.
$$
删除 $p\mid q$ 的修正有界，因为 $p>4H$ 时它们的倒数和 $\ll L/(H\log H)$。

在独立模型中，凡 $p\nmid q$，以独立均匀剩余类代替 $n\bmod p$，若 $p\mid q$ 则维持 $n\equiv a\bmod p$。大素数处 $4H<p$，各偏移剩余类彼此不同，正好符合第二十篇引理 2。记 $\mu_0=\mathbb E_{\rm loc}W_d\ll\pi_0$。在模型与真实数列上，均有确定界
$$
         \mu_0\sum_d A_d\ll_k r/U
$$
由第二十篇式 (6) 即得。故只需控制
$$
                     P(n)=\sum_d A_d(W_d-\mu_0).
$$
固定小素数的全部剩余类后，大素数仍独立。用第二十篇式 (5)，取其中的幂和上界为常数乘 $r/\ell$，$\mu$ 取足够大的常数乘 $r/U$，得
$$
                  \mathbb E_{\rm loc}|P|^{2k}\ll_k(r/U)^k .
 \tag{4}
$$
注意 $r/U\gg\sqrt L$，并且 $r/U\ll H$。

## 3　只转移一个多项式

展开 $P^{2k}$。每个单项式是若干整除指示之积。同一素数若要求两个不同的剩余类，该项在两个模型都为零。否则每个 $p\nmid q$ 至多指定一个剩余类，故由中国剩余定理，单项式的实际期望与独立期望之差至多 $1/M$。未展开的 $\mu_0$ 只是一个有界常数。由第二十篇式 (1)，全部系数的绝对和至多
$$
 \left(2\lfloor r\rfloor Y^{12}(z^{12}+\mu_0)\right)^{2k}
      \le \exp\left(4k\ell+24k\log Y+
                                (24k/S)U+O_k(1)\right)
      \le e^{U/3}.
$$
最后用 $10S\ell\le U$。所以 (4) 的转移只付 $O(e^{-2U/3})$。用 Markov 不等式得到 (3)。此处的阶数由所求矩和固定的分组规则决定。全过程没有把真实幸存概率逼近到 $L^{-A}$。

令 $r$ 从 $H/\sqrt L$ 开始依次倍增，直到达到或超过 $H$。将 $n>2z+2H$ 且在任一半径上违反 $N_r(n)\le C_k r/U$ 的候选中心列入 $\mathcal E$。定义中没有 $q,a$。在每条等差数列中用 (3) 并对 $O(1+\ell)$ 个半径取并即有 (1)。不存在对所有模数再作概率并集的损失。

## 4　从邻居数到同一批零点

对没有删去的大中心，距离至多 $H/\sqrt L$ 的粗数邻居有 $O_k(\sqrt L)$ 个，每个的插值代价至多 $O(\ell)$。其余按二倍段使用 (3) 中的确定门槛。于是
$$
   \sum_{\substack{0<|d|\le H\\P^-(n+d)>z}}\log(1+2H/|d|)
        \ll_k \sqrt L\,\ell+\frac HU\sum_{j\ge0}(1+j)2^{-j}
        \ll_k L.
$$
还要补回底数 $\le z$ 的素数幂。此时 $n>2z+2H$，区间内没有一次幂，且 $n>L^6$。每个底数 $\le L$ 至多有一个幂，故共 $O(L/\ell)$ 个。较大底数的指数至多 $\log(2X)/\log L$。每个固定指数至少为二，在这里相邻的该次幂之差 $\gg\sqrt n>2H$，故也只有 $O(L/\ell)$ 个。计入之后仍满足[第五篇式 (3)](https://lixiang90.github.io/vibemath-NumberTheory/zeros-exact-distribution/articles/interpolation.html)的条件。

具体地，在该篇式 (4) 取全部候选邻居为插值节点，$M$（这里指 sinc 的幂次）为足够大的常数乘 $L$ 再向上取偶数。该篇式 (7) 给出本篇 $K_n$。所需半宽 $O(XL/H+L^2)=O(X/U)$。对 $2\le n\le 2z+2H$ 用同篇 $P_n=1$、局部长度一的公式，所需半宽 $O((z+H)L+L^2)=o(X/U)$。这也说明只给零点时如何先生成所需的小素数表。取 $B$ 至少为二，排除真幂并把所得实部同 $(\log 2)/2$ 比较即可识别小素数。提高精度不会改变半宽的数量级。

## 5　下界和送入 EH 的代价

在[第六篇式 (7)](https://lixiang90.github.io/vibemath-NumberTheory/zeros-exact-distribution/articles/short-windows.html)的稳定线性插值条件下，若 $A>2$，在同一候选表上去掉满足 (1) 的例外后，仍必须有
$$
                              R\gg_{A,C}X/U .
$$
确实 $z<X^{1/32}$，该篇第 5 节用无重乘积及一个大素数给出
$\#(\mathcal C_z\cap[X/2,X])\gg X/\log z\gg X/U$。$q=1$ 的例外不影响数量级。该篇的 Taylor 秩界说明总变差至多 $X^C$ 的频率测度若能将这些列逐一隔开到 $X^{-2}$，则列数至多 $O_C(R+L)$。这条下界限于指定的候选表和逐列隔开要求，未对其他形式的零点计算作最优性断言。

将例外位置置零，所得读数记作 $\widetilde\Lambda$。三角不等式给
$$
 \sum_{q\le Q}\max_{a\bmod q}\max_{y\le X}
    \left|\sum_{\substack{n\le y\\n\equiv a\bmod q}}
                   (\widetilde\Lambda(n)-\Lambda(n))\right|
                  \ll X L^{2-A}+X^{1-B}L .
$$
$n=1$ 取零。按所求精度选定 $A,B$ 后即可在 EH 检验中替换。对[连续大因子配对](../Goldbach_TwinPrimes/large-lipschitz.md)，去掉真幂后也可代替其中一端的 $\lambda$，因为映射 $n\mapsto m$ 单射、权至多对数大小，所用算术规模只须放大固定倍数。

与[EH 第十六篇](../Elliott–Halberstam/horizontal-cut.md)的区别在输入。这里只用一批普通 ζ 零点，有一个长度约 $X/U$ 的窗口。该篇用许多带特征的 Dirichlet 零点，窗口半宽只有 $O(\log\log X)$。两种做法都还要证明带剩余类相位的真实相消。
