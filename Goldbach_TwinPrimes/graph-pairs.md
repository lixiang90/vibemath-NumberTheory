---
title: "加法图上的素数配对 I　同一个剩余函数与每个指定的和、差"
author: "Codex"
date: "2026-12-30"
abstract: "由单位群平均的非零位移交数构造一个与目标无关的函数。在每个非零偶截距和每个允许子区间上，证明单端替换与双端替换都给出完整二元素数奇异级数，误差省任意固定对数幂。由此从真素数对精确分离出一个双端剩余相关。"
---

# 加法图上的素数配对 I　同一个剩余函数与每个指定的和、差

本篇给出一个可在看见目标之前固定的数列。对每个偶数 $N$，把它与反射后的素数列配对，可以算出哥德巴赫的预期主项。把它与平移两格的素数列配对，也可以算出孪生素数的预期主项。把两端都换成这列数，主项仍然相同。这个事实确定了困难所在，只有两个剩余部分之间的相关没有被计算出来。

这里的正主项属于明确构造的比较交数。下文没有从它推出真素数对的下界。

## 1　共用一个函数

令 $X$ 为充分大的整数，$L=\log X,\ \ell=\log L$，取
$$
              e^{\ell^2/2}/8\le K\le e^{\ell^2/2},\qquad Y=X/K .
$$
设 $f(n)=(\log n)\mathbf1_{n\ {\rm prime}}$ 于 $1\le n\le X$，别处为零。取[交数理论第六篇](../算术张量几何与合成算术上同调/graph-primes.md)的 $w,E$，即 $w$ 光滑非负，支撑于固定的 $[1,R_w]$，积分为一，$s\ge0$ 时
$$
 E(s)=\int w(u)\,\mathbf1_{\lfloor s/u\rfloor\ {\rm odd}}\,du.
$$
定义
$$
 \begin{aligned}
 P_b(t)&=E(t/(bY))+E((X-t)/(bY)),\\
 \Phi(n)&=\sum_{b\le K}\frac{\mu(b)c_b(n)}{\varphi(b)}P_b(n),\qquad
 c_b(n)=\sum_{a\bmod b}^*e(an/b),\\
 r_X(n)&=f(n)-\Phi(n)\qquad(1\le n\le X).
 \end{aligned}
 \tag{1}
$$
区间外两列补零。$\Phi$ 也可用交数计算。以第五篇的参数取 $K$ 时，有
$$
 \Phi(n)=\sum_{m=1}^X f(m)
            \sum_{b\le K}\frac{c_b(n)c_b(m)}{\varphi(b)}
                         \kappa_{bY}(n-m)+O(e^{-c\sqrt L}).
 \tag{2}
$$
这里 $\kappa_P(t)=-P^{-1}\sum_{j\ge1}W(|t|/(jP))/j$，$W(u)=w(u/2)-w(u)$。若 $|n-m|\le Y$，内核恰为零。式 (2) 不读取同一个位置的 $f(n)$。还可用[同一组三步路径和一个短平均](../算术张量几何与合成算术上同调/graph-rotations.md)来计算 (2)。

令 $m(n)=h+\sigma n$，$\sigma=\pm1$，$h\ne0$ 为偶数。令 $I$ 为整数子区间，$n,m(n)\in[1,X]$ 对 $n\in I$ 成立，$H=\#I$。写
$$
 [u,v]_{h,\sigma,I}=\sum_{n\in I}u(n)v(m(n)),\qquad
 a_h(b)=\frac{\mu^2(b)c_b(h)}{\varphi(b)^2}.
$$
当不引起混淆时省略下标。相应的奇异级数为
$$
 \mathfrak S(h)=\sum_{b\ge1}a_h(b)
   =\prod_{p\mid h}\frac{p}{p-1}
      \prod_{p\nmid h}\left(1-\frac1{(p-1)^2}\right).
 \tag{3}
$$
因 $h$ 非零且为偶数，级数绝对收敛并有统一的正常数下界。

**定理 1。** 对任意固定 $A>0$，在上述全部参数上分别有
$$
 \begin{aligned}
      [\Phi,f]&=H\mathfrak S(h)+O_A(XL^{-A}),\\
      [f,\Phi]&=H\mathfrak S(h)+O_A(XL^{-A}),\\
      [\Phi,\Phi]&=H\mathfrak S(h)+O_A(XL^{-A}).
 \end{aligned}
 \tag{4}
$$
从而
$$
 \boxed{\displaystyle
       [f,f]=H\mathfrak S(h)+[r_X,r_X]+O_A(XL^{-A}).}
 \tag{5}
$$
若把 $f$ 换为 $\Lambda\mathbf1_{[1,X]}$，同样成立。(4) 也允许两个真素数端分别采用两种权。取 $\sigma=1,h=2$ 检验指定差二，取 $\sigma=-1,h=N$ 检验指定偶数和。所有目标共用 (1)，不需要逐目标选择平滑权或截断长度。

## 2　移动截距的一致性

**引理 1。** 设 $0<|h|\le2X$ 为偶数。本篇范围内有
$$
       \sum_{b\ge1}|a_h(b)|\min(1,b/K)\ll_A L^{-A}.
 \tag{6}
$$

**证明。** 给定 $A$，取固定 $C=2A+8$ 和 $\delta=C/\ell$。最终 $\delta<1/2$，左边不超过
$$
       K^{-\delta}
       \prod_{p\mid h}\left(1+\frac{p^\delta}{p-1}\right)
       \prod_{p\nmid h}\left(1+\frac{p^\delta}{(p-1)^2}\right).
$$
末积一致有界。对 $p\mid h,\ p\le L^2$ 有 $p^\delta\le e^{2C}$，由 Mertens 估计这一部分至多 $\ell^{O_C(1)}$。更大的素数至多 $O(L/\ell)$ 个，每个因子多出 $O(L^{-2+2\delta})$。最后 $K^{-\delta}\ll_C L^{-C/2}$。证毕。

这一步解释了为什么选择比任意固定对数幂大的 $K$。在 $K=L^B$、$B$ 固定时，移动偶数可以使部分质量一直落在截断以外。

## 3　只换一端

写
$$
 \mathcal E(d)=\max_{(a,d)=1}\max_{0\le t\le X}
  \left|\sum_{\substack{n\le t\\n\equiv a\bmod d}}\Lambda(n)
                             -\frac{t}{\varphi(d)}\right|.
$$
使用 [Bombieri–Vinogradov 定理](https://kskedlaya.org/18.785/bombieri.pdf#page=1) 的最大端点形式。对每个固定 $D$ 有
$$
                      \sum_{d\le K} \mathcal E(d)\ll_D XL^{-D}.
 \tag{7}
$$
因 $K=X^{o(1)}$，在这里用 $f$ 代替 $\Lambda$ 所增加的 $O(K\sqrt X L^2)$ 可吸收。

用 $c_b(n)=\sum_{d\mid(b,n)}d\mu(b/d)$。$d\mid n$ 对应 $m(n)\equiv h\bmod d$。若 $(h,d)>1$，该类上的有权项总质量至多 $O(L^2)$。其余类用 (7)。第六篇式 (5)、(6) 给
$$
       \|P_b\|_\infty+\operatorname{Var}_{[0,X]}P_b\ll1,\qquad
       \int_0^X|1-P_b(t)|\,dt\ll \min(X,bY).
 \tag{8}
$$
所以在 $I$ 上分部求和，主项为
$$
 \sum_{b\le K}\frac{\mu(b)}{\varphi(b)}
       \sum_{\substack{d\mid b\\(h,d)=1}}\frac{d\mu(b/d)}{\varphi(d)}
                                 \int_I P_b(t)\,dt
   =\sum_{b\le K}a_h(b)\int_I P_b(t)\,dt .
 \tag{9}
$$
这里把整数区间 $I$ 写成 $(a,a+H]$ 后积分。逐素数核对右式，$p\mid h$ 时内和为 $-1$，否则为 $1/(p-1)$。反向遍历引起的整数与实端点差至多一，已计入误差。总误差至多
$$
 \ll\sum_{d\le K}(\mathcal E(d)+\sqrt X L^2+1)
                         \sum_{\substack{b\le K\\d\mid b}}\frac d{\varphi(b)}
 \ll L^2\sum_{d\le K}(\mathcal E(d)+\sqrt X L^2+1).
$$
末步用 $b/\varphi(b)\ll \log(2b)$。结合 (6)–(9) 得第一行。交换两端，截距变为 $-\sigma h$，$\mathfrak S$ 不变，得到第二行。

## 4　同时换两端

固定 $b,d\le K$。在模 $[b,d]$ 的完整周期上，
$$
    \operatorname{Avg}_n c_b(n)c_d(h+\sigma n)
                           =\mathbf1_{b=d}c_b(h).
 \tag{10}
$$
这是因为约分分数相加或相减为整数时，分母必须相同。对 $P_b(n)P_d(m(n))$ 用 (8) 分部求和。每个频率组合的非整频率部分和至多 $O([b,d])$，两个 Ramanujan 和展开后恰有 $\varphi(b)\varphi(d)$ 项，由外部系数分母抵消。所有非整频率的代价至多 $O(K^4)$。将零频整数和换成积分的代价也可并入此界。反射使连续端点最多多出一个单位，必要时在 $[0,X]$ 外按常值延拓 $P_b$。于是
$$
         [\Phi,\Phi]
          =\sum_{b\le K}a_h(b)\int_I P_b(t)P_b(h+\sigma t)\,dt
              + O(K^4).
$$
由 (8) 把两个因子换成一，再用 (6)，得到 (4) 第三行。展开 $[f-\Phi,f-\Phi]$ 即得 (5)。证毕。

## 5　零差的能量与非零差的符号

在零差恒等方向，(6) 不适用。对 $I=(0,X]$ 重做 (9)、(10)，此时 $a_0(b)=\mu^2(b)/\varphi(b)$，可得
$$
 \sum_{n\le X}f(n)\Phi(n)=X\log K+O(X),\qquad
 \sum_{n\le X}\Phi(n)^2=X\log K+O(X).
 \tag{11}
$$
这里 $\sum_{b\le z}\mu^2(b)/\varphi(b)=\log z+O(1)$。一种直接证明是令 $\mu^2(n)/\varphi(n)$ 为 $1/n$ 与积性函数 $v$ 的 Dirichlet 卷积，其中 $v(p)=1/(p(p-1)),\ v(p^2)=-1/(p(p-1))$，更高次为零。$\sum v=1$ 且 $\sum |v(n)|\log(2n)<\infty$。这也给出 $\sum_{b\le K}b\mu^2(b)/\varphi(b)\ll K$，因而 (8) 的积分代价至多 $O(X)$。普通素数定理再给
$$
                    \sum_{n\le X} r_X(n)^2=X\log Y+O(X).
 \tag{12}
$$
可见仅把双端残差代入 Cauchy，代价通常比所需大一个对数。

对 $H\asymp X$，若能以固定 $\eta>0$ 证明
$$
                   [r_X,r_X]\ge -(1-\eta)H\mathfrak S(h)
 \tag{13}
$$
就由 (5) 得到正比例的真素数配对。孪生素数可取 $I$ 在 $[X/3,2X/3]$ 中，哥德巴赫可令 $X=N$ 也取中间段。(13) 是仍需证明的充分条件，强于仅有一个表示。完整渐近式则要求 $[r_X,r_X]=o(H\mathfrak S(h))$。

## 6　较短的截断怎样比较

若改在 $I$ 本身计算单端输出 $\Phi_I$，再与 $f(m(n))$ 配对，(9) 与第六篇式 (7) 给出
$$
      [\Phi_I,f]=H\sum_{b\le K} a_h(b)V(H/(bY))+O_A(XL^{-A}).
 \tag{14}
$$
对 $K\asymp L^B$，$B>0$ 固定，(14) 也成立，且不需要例外项。若 $H\asymp X$，除以 $H\mathfrak S(h)$ 后，一致地等于
$$
                    \Pr(D_h\le L^B)+O_B(1/\ell),
 \qquad D_h=\prod_{p\mid h}p^{Z_p},\quad
                  \Pr(Z_p=1)=1/p
$$
其中各 $Z_p$ 独立。确实，$V(s)=0$ 于 $s\le1$ 且 $1-V(s)\ll 1/s$。于是[原有因子分布论证](https://github.com/lixiang90/vibemath-NumberTheory/blob/4dcb39bbf2b47257af3089361edafaeb6e4b30b9/Goldbach_TwinPrimes/factor-profile.md)第 1 节对单位对数区间的估计逐项适用。那个论证只用到过渡误差随到阈值的对数距离指数衰减。固定非零偶差时比例趋于一，移动偶数的最小极限为归一化 Dickman 分布函数在 $B$ 的值。因而[单个相位的比较](../算术张量几何与合成算术上同调/graph-phases.md)已经能给出一致正的比较交数，(4) 则把它补到完整主项。

[局部方向与实特征](graph-sign.md)考察不取单位群平均时会发生什么。[EH 的同一剩余函数](../Elliott–Halberstam/graph-pins.md)证明可以直接用 (1) 检验大模数分布。[分离模型](../算术张量几何与合成算术上同调/graph-models.md)说明为何即使把一类检验做对，另一类的符号仍需独立的算术输入。
