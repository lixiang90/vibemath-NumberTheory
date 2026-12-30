---
title: "加法图与 EH II　在已有普通配对主项的差上检验最坏剩余类"
author: "Codex"
date: "2026-12-30"
abstract: "将 EH 转化为同一剩余类中真素数非对角配对的分布问题。每个二倍模数段只需共用一张对数幂长度的素数表。除去任意负对数幂比例的模数，全部所用差值已有不限制剩余类的配对渐近式。另给出每个类和端点只需找到一个上界见证的非负计数判据。"
---

# 加法图与 EH II　在已有普通配对主项的差上检验最坏剩余类

对每个大模数 $q$，固定一个可逆类。在其中只数不同的素数 $n,m$，并要求差 $m-n$ 是 $pq$ 的倍数，其中 $p$ 从一张共同短表中选。若知道全体整数上这个差的素数对总数，仍缺什么？本篇证明，只要控制这些配对在各个可逆类之间的不均匀程度，就恰好控制了 EH。表里的差可以同时避开普通二元素数渐近式的例外集合，代价是删去极少数模数。

下面是一个双向归约。它没有证明所需的逐类估计。与[第一篇](graph-pins.md)不同，第一个检验只含真素数之间的**非零位移**配对，不含单列计数或减去一条未知的一阶误差。

## 1　稀疏的配对表

取充分大的整数 $X$，$L=\log X,\ \ell=\log L$，
$$
    Q_0=\sqrt X e^{-\ell^2},\qquad
    \sqrt X\le M\le Xe^{-\ell^2}.
$$
从 $Q_0$ 起把 $(Q_0,M]$ 分成二倍段 $(Q,2Q]$，末段与此区间取交。对每个所求精度 $A\ge1$，取 $B=A+12$。在每段上置
$$
          N=\lceil X/Q\rceil,\qquad P=N/L^{B+3}.
$$
本段共用一张素数表 $\mathcal P_Q\subset(P,2P]$，
$$
                    |\mathcal P_Q|\ll_B L^B(\log N)/\ell .
 \tag{1}
$$
对模 $q$ 的一个可逆类 $a$ 和实端点 $0\le y\le X$，令 $\lambda(n)=(\log n)\mathbf1_{n\ {\rm prime}}$，
$$
 \begin{aligned}
 J_{q,p}(a,y)&=p
   \sum_{\substack{1\le n,m\le y,\ n\ne m\\
     n\equiv m\equiv a\bmod q\\ pq\mid n-m}}\lambda(n)\lambda(m),\\
 \overline J_{q,p}(y)&=\frac1{\varphi(q)}
                       \sum_{a\bmod q}^{*}J_{q,p}(a,y),\\
 W_q&=\max_{(a,q)=1}\sup_{0\le y\le X}
       \operatorname{med}_{p\in\mathcal P_Q}
               |J_{q,p}(a,y)-\overline J_{q,p}(y)|.
 \end{aligned}
 \tag{2}
$$
中位数可取上下中位数之间任一点。$p$ 可以整除 $q$，这里要求的是 $pq\mid n-m$。正差都是 $jpq$，$j\le L^{B+3}$。$p>\sqrt N$，所以一个列内非零差至多由表里一个 $p$ 读到。

**定理 1。** 对每个 $A$，可以预选满足 (1) 的表，使下列两个条件等价。

**端点分布条件。** 对所有 $A\ge1$，有
$$
 \mathcal E_M=\sum_{q\le M}\max_{(a,q)=1}\sup_{0\le y\le X}
      \left|\sum_{\substack{n\le y\\ n\equiv a\bmod q}}\lambda(n)
                         -\frac y{\varphi(q)}\right|\ll_A XL^{-A}.
 \tag{3}
$$
**逐类配对条件。** 对所有 $A\ge1$，有
$$
           \mathcal G_A=\sum_Q\frac1N\sum_{q\in(Q,2Q]\cap(Q_0,M]}
                              W_q\ll_A XL^{-A}.
 \tag{4}
$$

这里的表只需按第 2 节和第 4 节的两条性质选择，在这些表中任取一组即可。按段独立均匀抽取所述数量的素数，全部性质同时成立的概率趋于一。取 $M=X^\theta,\ 1/2<\theta<1$ 保留同一指数。取接近 $X$ 的上述移动上限也不变。去掉素数幂对 (3) 没有影响，证明见第一篇第 4 节。

**同时成立的无条件估计。** 每个二倍段除至多 $O_B(QL^{-B-8})$ 个模数外，对每个表中 $p$ 和每个 $0<h=jpq\le X$ 都有
$$
 \sup_{0\le z\le X-h}
 \left|\sum_{n\le z}\lambda(n)\lambda(n+h)-z\mathfrak S(h)\right|
                          \le XL^{-B-12}.
 \tag{5}
$$
$\mathfrak S(h)$ 是[配对篇](../Goldbach_TwinPrimes/graph-pairs.md)的奇异级数，奇 $h$ 时为零。并且对这些好模数上的**每一个**表项，
$$
             \overline J_{q,p}(y)
                    = (y/\varphi(q))^2 + O_B(N^2 L^{-B})
                      \quad (0\le y\le X).
 \tag{6}
$$
因此可以把那批坏模数直接从 (4) 删掉。即使 (5)、(6) 全部已知，还要控制 (2) 中同一张表对特定类的偏差。这正是本归约保留下来的信息。

## 2　同一张表如何同时处理全部剩余类

取 $1\le a\le q$，按 $a+sq$ 列出整数，令 $x_s=\lambda(a+sq)\mathbf1_{a+sq\le y}$，$0\le s<N$。$N\ge X/q$，所以需要的位置全在列内。记 $m_q(a,y)=\sum_s x_s$。式 (2) 就是[交数理论第八篇](../算术张量几何与合成算术上同调/graph-sparse.md)式 (1) 的 $J_p(x)$。

要求表满足第八篇定理 1 的通用方差界。这是第一条性质。由该篇式 (6)，对每一列有至少四分之三的 $p$ 满足
$$
          |J_{q,p}(a,y)-m_q(a,y)^2|\ll N^2 L^{2-B}.
 \tag{7}
$$
重要的是先固定一张表对任意输入成立，再允许这四分之三随 $q,a,y$ 改变。没有把对所有剩余类取最大值的代价乘进右端。第八篇的证明把单段失败概率控制在 $O(N^{-6}+|\mathcal P_Q|^2\log P/P)$。所有段合并仍趋于零。

## 3　普通差值的例外集合

为使 (5) 的依赖清楚，给出所需的经典圆法推论。对任意固定 $D,C>0$，至多 $O_{C,D}(X L^{-C})$ 个整数 $1\le h\le X$ 不满足
$$
       \sup_{0\le z\le X-h}
       \left|\sum_{n\le z}\lambda(n)\lambda(n+h)-z\mathfrak S(h)\right|
                                                   \le XL^{-D}.
 \tag{8}
$$

**证明。** 给定 $E$，取足够大的固定 $F$，$R=L^F$，令
$$
           w_R(n)=\sum_{b\le R}\frac{\mu(b)c_b(n)}{\varphi(b)} .
$$
在所有 $0\le t\le X$ 和实频率 $\alpha$ 上，
$$
       \left|\sum_{n\le t}(\lambda(n)-w_R(n))e(n\alpha)\right|
                 \ll_E XL^{-E},\qquad
       \sum_{n\le X}|w_R(n)|^2\ll X L^2 .
 \tag{9}
$$
说明所用输入。用 [Vaughan 的素数指数和估计及大弧法](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)和 Siegel–Walfisz 定理。若 $|\alpha-a/b|\le 2R/(bX)$，$b\le R$ 且已约分，分部求和给出共同主项
$\mu(b)\sum_{n\le t}e((\alpha-a/b)n)/\varphi(b)$。其余约分频率相距至少 $1/(2R^2)$，合计 $O(R^3)$。不在这些弧上时，Dirichlet 逼近给 $R<b\le X/R$ 和 $|\alpha-a/b|\le1/b^2$，素数和上界为
$O((X/\sqrt b+X^{4/5}+\sqrt{Xb})L^4)$。对 $w_R$ 至多一个分数 $c/d$ 距离小于 $1/(2R^2)$，该项至多 $O(Xd/(R\varphi(d)))$，其余仍为 $O(R^3)$。素数幂的贡献可以吸收。这证明第一式。第二式展开平方，零频率项至多 $X\sum_{b\le R}\mu^2(b)/\varphi(b)$，其余 $O(R^4)$。

固定 $t$，第一列截到 $t$，第二列截到 $X$。分别将两列换为 $w_R$，按差值 $h$ 的误差平方和由 Parseval 和 (9) 至多 $O_E(X^3L^{2-2E})$。两个 $w_R$ 的相关按频率展开，等于
$$
      \min(t,X-h)\sum_{b\le R}
         \frac{\mu^2(b)c_b(h)}{\varphi(b)^2}+O(R^4+L^2)
$$
对 $1\le h\le X$ 成立。尾部平均由
$$
      \sum_{h\le X}\sum_{b>R}\frac{\mu^2(b)|c_b(h)|}{\varphi(b)^2}
          \le X\sum_{b>R}\frac{\tau(b)}{\varphi(b)^2}
          \ll X R^{-1/2}
$$
控制。最后取间距至多 $XL^{-D-4}$ 的端点网格。先取 $E$ 使平方和估计经并集仍满足所需精度，再增大 $F$ 控制尾部。可在所有好点先留一半误差。网格间的真素数和由每项至多 $L^2$ 控制，主项由 $\mathfrak S(h)\ll\log L$ 控制，取整也可吸收。证毕。

## 4　同一批位移还能避开普通例外

令 $\mathcal B$ 为 (8) 在 $D=B+12$ 的例外集合。在一段中，考虑所有导致某个 $jpq\in\mathcal B$ 的 $(q,p)$。有序三因子分解数不超过 $\tau(h)^2$，所以对每个固定 $C>0$，
$$
         \#\{(q,p):\exists j,\ jpq\in\mathcal B\}
         \le\sum_{h\in\mathcal B}\tau(h)^2
         \le |\mathcal B|^{1/2}
               \left(\sum_{h\le X}\tau(h)^4\right)^{1/2}
         \ll_{C,B} X L^{-C}.
$$
这里 $\sum_{h\le X}\tau(h)^4\ll XL^{15}$，可用十六重约数函数作上界。随机选取 (1) 的表，碰到任何坏差的模数期望数至多这个界乘 $O(|\mathcal P_Q|\log P/P)$。由于 $P=N/L^{B+3}$ 且 $N\asymp X/Q$，仍是 $Q$ 乘任意指定的负对数幂。用 Markov 和所有二倍段的并集估计，便能同时要求每段坏模数至多 $QL^{-B-8}$。这就是第二条性质。第 2 节的选择和这一次选择无需独立。

## 5　平均每类的配对数

先给出一致于正整数 $d$ 及 $T\ge0$ 的估计
$$
          \sum_{1\le j\le T}\mathfrak S(dj)
          =\frac d{\varphi(d)}
             \big(T+O((\log(2+T))^3)\big).
 \tag{10}
$$
写 $C_d=\prod_{p>2,\ p\nmid d}(1-1/(p-1)^2)$，$b_d=1$ 若 $d$ 偶，否则 $b_d=2$。则
$$
  \mathfrak S(dj)=\frac d{\varphi(d)}\,C_d\,
        b_d\mathbf1_{b_d\mid j}
        \sum_{\substack{s\mid j\\(s,2d)=1}}
                   \mu^2(s)\prod_{p\mid s}\frac1{p-2}.
$$
按 $j$ 求和，把 $b_d\lfloor T/(b_d s)\rfloor$ 换为 $T/s$。误差由 $\prod_{2<p\le T}(1+1/(p-2))\ll (\log(2+T))^3$ 控制。补回 $s>T$ 的尾部用同一界分部求和，主项的 Euler 乘积恰为 $1/C_d$。这证明 (10)。

对好模数和表中的 $p$，置 $d=pq$。在 (2) 中按所有可逆类求和。对于 $h=jd$，去掉 $(n,q)=1$ 的限制，每个差至多多计 $\omega(q)$ 个整除 $q$ 的素数起点。结合 (5) 得
$$
       \overline J_{q,p}(y)=\frac{2p}{\varphi(q)}
                \sum_{1\le j\le y/d} (y-jd)\mathfrak S(jd)
                         +O_B(N^2 L^{-B-2}).
$$
因为正差个数至多 $X/d$，且 $X/q\asymp N$。对 (10) 积分，主项为
$$
              \frac{p y^2}{\varphi(q)\varphi(pq)} .
$$
当 $p\mid q$ 时正好等于 $(y/\varphi(q))^2$，否则多出比例 $1/(p-1)$。积分误差至多
$$
      \ll\frac{p y}{\varphi(q)}
          \frac{pq}{\varphi(pq)}(\log(2+X/(pq)))^3
                   \ll_B N^2 L^{-B}.
$$
末步用 $p\le2N/L^{B+3}$，$n/\varphi(n)\ll\log\log(3n)$ 及 $X/(pq)\le L^{B+3}$。由此得到 (6)。

## 6　两个方向的推导

令 $t_q(y)=y/\varphi(q)$，
$$
      e_q=\max_{a,y}|m_q(a,y)-t_q(y)|,\qquad
      W_q^0=\max_{a,y}|m_q(a,y)^2-t_q(y)^2| ,
$$
在此及下文 $\max_{a,y}$ 表示前述可逆类的最大值和实端点的上确界。对好模数，由 (6)、(7) 及中位数定义，
$$
            |W_q-W_q^0|\ll_B N^2 L^{2-B}.
$$
坏模数上由 $J_{q,p}\ll N^2 L^2$ 和平凡界即可。按 $N$ 归一化，在全部二倍段相加得到
$$
       \left|\mathcal G_A-\sum_Q\frac1N\sum_{Q<q\le\min(2Q,M)}W_q^0\right|
                        \ll_B X L^{3-B}.
 \tag{11}
$$
同样的结论允许从 $\mathcal G_A$ 删除全部坏模数。两项均非负，故
$$
                   e_q^2\le W_q^0\ll NL e_q .
$$
若 (3) 对各精度成立，第二个不等式给 (4)。反之，由 Cauchy 和 $\sum_Q\sum_{Q<q\le\min(2Q,M)}N\ll XL$，
$$
              \sum_{Q_0<q\le M}e_q
                     \ll_B (XL)^{1/2}(\mathcal G_A+X L^{3-B})^{1/2}.
$$
可选任意大的 $A$。小模数由 Bombieri–Vinogradov 定理处理。定理 1 得证。

## 7　另一种检验只需一个上界

如果允许另一种非负顶点权，甚至不必用中位数。取 $U=L^2$。对第 2 节的列 $x$，令 $x'_s=U-x_s$，包括端点之后的补零位置。令 $\rho=t_q(y)/(NU)\in[0,1]$。定义
$$
 Z_{q,p}(a,y)=(1-\rho)J_p(x)+\rho J_p(x')-t_q(y)(NU-t_q(y)).
 \tag{12}
$$
前两项都是非负边的总权，最后一项已知。第二种权包括未被素数权占据的质量，因此 (12) 不能理解为只读真素数对。

**定理 2。** 固定任意满足第 2 节方差界的表。对每个 $q,a,y$ 都有
$$
 \left|\min_{p\in\mathcal P_Q}(Z_{q,p}(a,y))_+
                      -(m_q(a,y)-t_q(y))^2\right|
                   \ll_B N^2 L^{4-B}.
 \tag{13}
$$
允许对每个 $q,a,y$ 分别删去不超过一半的表。于是 (4) 中可以用 $\max_{a,y}\min_p(Z_{q,p}(a,y))_+$ 替换 $W_q$，仍和 (3) 等价。

**证明。** 恒等式
$$
       (1-\rho)m^2+\rho(NU-m)^2-t(NU-t)=(m-t)^2
                          \quad(\rho=t/(NU))
$$
说明两个平方的配比。由第八篇式 (1)、(2)，单个 $p$ 上将两个总质量平方换成 $J_p$，下降至多 $2PNU^2$。另一方面，在任意保留至少半数的表上，两个附加方差的加权平均总量至多 $C L^{-B}N^2U^2$。故有一个 $p$ 使上升量不超过这个值。因 $2P\le 2NL^{-B-3}$，取正部和最小值便得 (13)。归一化求和后误差 $O_B(XL^{5-B})$，照第 6 节证明即可。

这使剩下的目标非常具体。若一个模数、一个类和一个端点有大偏差，那么表中**每一个**辅助素数都会在 (12) 上产生同向超额，除非偏差已小于 (13) 的分辨率。要排除这一情形，上界只须在该列的某一层成立。困难是把上界落实到真实素数，不能从已知的普通差值主项直接推出。[四种模型](../算术张量几何与合成算术上同调/graph-models.md)给出这一点的反例。[有限检验](../算术张量几何与合成算术上同调/graph-checks.md)逐层核对 (12) 的方差和对角代价。
