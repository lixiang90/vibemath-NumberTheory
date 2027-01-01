---
title: "带符号的剩余类 I　非互素类的主项和小模数"
author: "Codex"
date: "2027-01-01"
abstract: "在含有大量小素因子的截距上，保留非互素类的准确平均。用欧拉乘积和算术级数均值处理局部修正，证明截断后的带符号分解。"
---

# 带符号的剩余类 I　非互素类的主项和小模数

把非互素类也纳入统计时，按同一最大公因子的类取平均有一个好处。主项会自动排除与截距共享素因子的点。本文建立[对称分解](../算术张量几何与合成算术上同调/signed-identity.md)及[模数分段](signed-matrix.md)需要的三个估计。

沿用 $T=4x,\ L=\log T,\ Y=T e^{-s},\ Z=e^s,\ 4\le s\le\alpha\log x,\ 0<\alpha<1/3$。$n\in I=(x,2x],\ m=h+\sigma n\in I'$，两端均在 $[x/2,5x/2]$。固定一端 $u\in J$，相应目标类为 $t=h$ 或 $-\sigma h$，另一端记为 $w$，因此 $q\mid w$ 等价于 $u\equiv t\bmod q$。$\mathfrak S(h)$ 取[第一篇](../算术张量几何与合成算术上同调/signed-identity.md)的归一化。

## 1　带符号的主项

令
$$
 c_q(u)=\frac{\mathbf1_{(u,q)=(h,q)}}{\varphi(q/(h,q))},\qquad
 \nu_h(u)=\mathbf1_{(u,h)=1}
            \prod_{\substack{p\mid u\\p>2}}\frac{p-1}{p-2}.
$$
给定 $\delta>0$，$x^\delta\le M\le T$。若 $\sum_{u\in J}|F(u)|^2\ll xL^C$，则对任意 $A>0$，
$$
 \begin{aligned}
 \sum_{u\in J}F(u)\sum_{q\le M}\mu(q)c_q(u)&=O_A(xL^{-A}),\\
 \sum_{u\in J}F(u)\sum_{q\le M}\mu(q)c_q(u)\log(M/q)
        &=\mathfrak S(h)\sum_{u\in J}F(u)\nu_h(u)+O_A(xL^{-A}).
 \end{aligned}                                                       \tag{1}
$$
下文常数也可依赖固定的 $\alpha,\delta,C$ 及约数函数的固定幂次。

**证明。** 对固定 $u$，$c_q$ 在平方自由模数上是乘法的。其素数值为
$$
 c_p=\begin{cases}
      1 & p\mid h,\ p\mid u,\\
      0 & p\text{ 恰整除 }h,u\text{ 中的一个},\\
      1/(p-1)&p\nmid hu .
     \end{cases}
$$
特别地，$2\mid h$。分离出 $1/\zeta(1+w)$，剩余因子的系数满足
$$
 \prod_p\frac{1-c_p p^{-w}}{1-p^{-1-w}}=\sum_d a_u(d)d^{-w},
       \qquad a_u(p^k)=(1/p-c_p)p^{1-k}\quad(k\ge1).
$$
在 $w=0$ 逐素数相乘得 $\sum a_u(d)=\mathfrak S(h)\nu_h(u)$，包括共同素因子时的零因子。

下面说明为何可一致截断。取 $\theta=1/\log L$，$x$ 充分大。由 Euler 乘积，
$$
  \sum_d|a_u(d)|d^\theta
        \ll L^{O(1)}\prod_{p\mid(u,h)}(1+C_0 p^\theta).
$$
这里及下文用到，对 $1\le k\le T^3$ 和任一固定 $b>0$，$\sum_{p\mid k}p^{-1+b/\log L}\ll_b 1+\log\log L$。在 $p\le L^2$ 用 Mertens 公式，较大的素数至多 $O(L)$ 个。上式右侧的平方在 $u\in J$ 的总和为 $O(x L^{O(1)})$。将乘积展开到 $h$ 的平方自由约数 $r$ 上，使用 $\#\{u\le T:r\mid u\}\le T/r$ 即得。

现在与 $\mu(d)/d$ 作卷积。对 $d\le\sqrt M$，内层的 Möbius 倒数和及对数和分别为任意对数节约的小量及一加小量，见[内积篇第 2 节](../算术张量几何与合成算术上同调/signed-gram.md)。余下系数的绝对值和有因子 $M^{-\theta/2}$。对 $u$ 用 Cauchy 即得 (1)。特别地，两个大截断之间不带对数的模数段，其加权主项有任意对数节约。证毕。

## 2　小模数上使用什么分布结果

这里需要 Möbius 函数在任意类的**原始和**。对 $N$ 大、任意固定 $A,c>0$，有充分大的 $B$ 使
$$
  \sum_{r\le\sqrt N/\log^B N}\mu^2(r)\tau(r)^c
       \max_{a\bmod r}\ \max_{J_0\subset[N/8,3N]}
       \left|\sum_{\substack{n\in J_0\\n\equiv a\bmod r}}\mu(n)\right|
                 \ll_{A,c} N\log^{-A}N .                            \tag{2}
$$
$J_0$ 只取区间。给出从可逆类形式过渡的细节。

在可逆类上，Möbius 函数的 Bombieri–Vinogradov 定理由 [Granville–Shao 定理 1.1(b)](https://doi.org/10.1017/fms.2018.14) 得到。其素数限制为负的素数指标，Siegel–Walfisz 条件可直接用 [Davenport 的一致指数和界](https://www.numdam.org/item/10.5802/aif.2401.pdf#page=4) 与加性角色展开验证，主项的互素和用容斥及同一界。具体地，任意模数的一个类中的原始和都 $\ll_A N\log^{-A}N$，按所有可逆类平均也如此。要在模数求和后去掉可逆类平均，还用
$$
 \mu(n)\mathbf1_{(n,r)=1}
     =\sum_{\substack{d\mid n\\p\mid d\Rightarrow p\mid r}}\mu(n/d).
$$
对 $d\le\sqrt N$ 用素数定理，余项取指数 $1/\log\log N$ 作 Rankin 估计，乘积界同第 1 节。故互素总和有任意对数节约，再乘 $1/\varphi(r)$ 求和即可。区间最大值可先在步长 $N\log^{-M}N$ 的网格上取前缀并增加所需节约，网格之间由平凡类计数控制。$\tau(r)^c$ 用 Cauchy、类计数 $O(N/r)$ 及约数函数固定次矩吸收。

对非互素类，写 $b=(a,r)$，$r=br'$，因 $r$ 平方自由，$(b,r')=1$。令 $n=bm$，得到 $\mu(b)\mu(m)\mathbf1_{(m,b)=1}$ 及 $m$ 的一个可逆类模 $r'$。用上式展开为仅含 $b$ 的素因子的 $d$。将对 $b$ 的最大值放宽为求和。若 $d\le b^{1/2}\log^M N$，长度参数 $N/(bd)\gg N^{1/5}$，且
$$
    \frac{\sqrt N}{b\log^B N}
         \le \sqrt{N/(bd)}\,\log^{-B+M/2}N.
$$
故可先对 $r'$ 用可逆类估计。剩余损失为 $\sum_{b\le\sqrt N}\tau(b)^c b^{-1}\prod_{p\mid b}(1-1/p)^{-1}$，至多固定对数幂。

对更大的 $d$，按每个 $r'$ 用 $O(N/(bdr')+1)$，只需 $d\le3N/b$。取 $\epsilon=1/8$，有
$$
 \prod_{p\mid b}(1-p^{-1+\epsilon})^{-1}\ll b^{\epsilon/4},\qquad
 \#\{d\le y:p\mid d\Rightarrow p\mid b\}\ll y^\epsilon b^{\epsilon/4}.
$$
第二式使用 $\prod_{p\mid b}(1-p^{-\epsilon})^{-1}\ll b^{\epsilon/4}$，两种乘积界都可将有限小素数与其余素数分开得到。于是大 $d$ 的倒数和 $\ll b^{-\epsilon/4}\log^{-M\epsilon} N$，所有加一误差合计 $\ll N^{1/2+\epsilon}\log^{O(1)}N$。先选 $M$ 再选 $B$，得到 (2)。

对 $G_s,H_s$，先确定短约数 $v<Z$，写 $u=vd$。在模 $q$ 的指定类中，若可解，$d$ 落在模 $q/(q,v)$ 的一个类。对数权用分部求和。于是对任意 $A,c>0$，取 $B_0$ 充分大、$Q_0=\sqrt{x/Z}\, L^{-B_0}$，对 $F=G_s,H_s$ 有
$$
 \sum_{q\le Q_0}\mu^2(q)\tau(q)^c
   \max_{a\bmod q}\ \max_{J_1\subseteq J}
             \left|\sum_{\substack{u\in J_1\\u\equiv a\bmod q}}F(u)\right|
                             \ll xL^{-A}.                            \tag{3}
$$
对每个 $v$，(2) 的参数用 $x/v$，可先定 $(q,v)\mid v$。额外损失 $\sum_{v\le Z}\tau(v)^{c+1}/v$ 及对数权都是固定对数幂。$g_j$ 用两次 (3)，下界截断参数相应取较大的 $Z$。

## 3　短约数函数的参考平均

设
$$
         V(u)=\sum_{k\le x^\beta,\ k\mid u} w_k(u),\qquad
 \sup|w_k|+\operatorname{Var}(w_k)\ll L^C\tau(k)^C ,
$$
其中 $\beta<1/3$ 固定，变差在中央区间取。则
$$
 \begin{aligned}
 \mathfrak S(h)\sum_{u\in J}V(u)\nu_h(u)
    &=\sum_{\substack{k\le x^\beta\\(k,h)=1}}
                        \frac1{\varphi(k)}\int_J w_k(v)\,dv+O_A(xL^{-A}),\\
 \sum_{u\in J} V(u)\Lambda(w)
    &=\sum_{\substack{k\le x^\beta\\(k,h)=1}}
                        \frac1{\varphi(k)}\int_J w_k(v)\,dv+O_A(xL^{-A}).
 \end{aligned}                                                       \tag{4}
$$
第一式将 $\nu_h(u)$ 写为 $\sum_{d\mid u}\kappa_h(d)$，$\kappa_h$ 支撑在平方自由数上，乘法定义为 $p\mid h$ 时取 $-1$，否则取 $1/(p-2)$。对每个 $k$，
$$
    \mathfrak S(h)\sum_{d\ge1}\frac{\kappa_h(d)}{[d,k]_{\rm lcm}}
                         =\frac{\mathbf1_{(k,h)=1}}{\varphi(k)} .
$$
在 $p\nmid k$ 处用 $1+\kappa_h(p)/p$，在 $p\mid k$ 处改为 $1+\kappa_h(p)$ 并保留 $1/k$ 即得。截断 $d\le x^{1/10}$ 时整数计数误差 $\ll x^{\beta+1/10}L^{O(1)}$。更大的 $d$，实际和与积分均用 $O(x/[d,k]_{\rm lcm})$ 乘权的上界。用
$$
 \sum_{k\le x^\beta}\frac{\tau(k)^C}{[d,k]_{\rm lcm}}
 \ll \frac{\tau(d)^{C+1}L^{O(1)}}d,\qquad
 \sum_d\frac{|\kappa_h(d)|\tau(d)^{C+1}}{d^{1-1/\log L}}\ll L^{O(1)}
$$
即有任意对数节约。第一个界展开最大公因子，第二个界按第 1 节分素数。此处 $\mathfrak S(h)\ll L^{O(1)}$。

第二式对 $(k,h)=1$ 使用[素数的 Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)与分部求和，固定约数幂如上吸收。其余 $k$ 要求 $w$ 为底数整除 $h$ 的素数幂，全部合计 $x^{o(1)}$。同样由 (3)，若 $\beta<(1-\alpha)/2$，则
$$
        \sum_{u\in J} V(u)H_s(w)\ll_A xL^{-A}                        \tag{5}
$$
且可换成 $G_s$。这里允许短约数含平方因子。

**非平方自由的短约数。** (2) 的证明可直接适用于任意模数 $r$，故 (3) 亦然。具体地，$b_1=(a_1,r)$ 若不平方自由则 $n\equiv a_1\bmod r$ 上 $\mu(n)=0$。否则仍有 $(a_1/b_1,r/b_1)=1$。展开仅含 $b_1$ 素因子的 $d$ 后，若 $(d,r/b_1)>1$ 则相应类空，其余情况照旧。可逆类的 Bombieri–Vinogradov 定理本来包括全部模数，且 $\tau(uv)\le\tau(u)\tau(v)$。因此 (2)、(3) 中的 $\mu^2$ 实际可直接去掉，(5) 没有平方自由限制。

## 4　汇合

在有权主项中还需要
$$
 \mathfrak S(h)\sum_{u\in J}\Theta(u)\nu_h(u)
             =x\mathfrak S(h)+O_A(xL^{-A}),\qquad
 \sum_{u\in J}H_s(u)\nu_h(u)\ll_A xL^{-A}.
$$
前者用素数定理，整除 $h$ 的素数端点数 $O(L)$。后者展开 $\kappa_h$ 至 $x^{1/10}$ 后用 (3)，尾部按 (4) 第一式的论证处理，取绝对值后用 $|H_s|\le A_s$。

在全范围 $q\le Y$，把各类的实际值相加即是活动端读 $B_s$，参考值由 (1) 给出。去掉 $q\le Q_0$ 的影响如下。

* 对 $\Theta$，可逆类用素数的 Bombieri–Vinogradov 定理。非互素类在同一最大公因子的各类中至多只可能读到一个素数，即该最大公因子本身，贡献 $O(Q_0L^2)$。
* 对 $H_s$，实际类和平均类均由 (3) 控制。
* 对 $V$，每个 $k$ 限制下的类计数只有当 $(k,q)\mid t$ 才可能非零。此条件在同一最大公因子组内不变。可解时周期 $[k,q]_{\rm lcm}$ 一样，区间计数误差为常数。故代价 $\ll Q_0 x^\beta L^{O(1)}$。

令 $V=V_s=W+A_s$，可取 $\beta=\max(1/5,\alpha)$。用 (4)、(5) 和对称平均即得[第一篇第 3 节](../算术张量几何与合成算术上同调/signed-identity.md)的三条公式。另一个推论是，对 $4\le j,k$，$j+1,k+1\le\alpha\log x$，
$$
   \sum_{T e^{-j-1}<q\le T e^{-j}}\mu(q)\Delta_{J,q}(f_k+g_k;t)
             =\sum_{u\in J}g_j(w)g_k(u)+O_A(xL^{-A}).               \tag{6}
$$
参考值由 (1) 首式在两端相减，实际值中 $f_k$ 的贡献由 (5) 给出。此式在每个方向分别成立。
