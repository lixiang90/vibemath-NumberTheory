---
title: "加法约束下的约数反射 XXII　用几套余数类占用记录辨认配对"
author: "Codex"
date: "2026-12-29"
abstract: "每个余数类只记录两端各自是否出现过目标整数，两端共用相同模数。对固定 d 套独立记录，证明全数通过规则的平均误报量有临界指数 1−1/d。给出全部指数下的双侧同阶界，并在临界点以下算出带欧拉乘积的渐近主项。结论适用于素数和固定粗合数类，且对给定的和与差一致。"
---

# 加法约束下的约数反射 XXII　用几套余数类占用记录辨认配对

取一条固定的直线 $m_n=h+\sigma n$。对每个模数 $q$，只问某个余数类里是否出现过左端素数，以及是否出现过右端素数。两次回答“有”可能来自不同位置。如果让同一位置接受第二套、第三套模数的检查，这种误报还有多少？

下面给出一条具体判别规则的分界。两套记录时，每组位置数的临界量级是 $\sqrt{\log X}$。三套时变为 $(\log X)^{2/3}$。所有记录都取自同一份整数表，不需要假设不同素数事件相互独立。

## 1　只保留每组的两个比特

沿用[第十九篇](column-switch.md)的区间与截距，$L=\log X$，$H=|I|\asymp X$，$S=H\mathfrak S(h)$。左、右两端各选一个集合，可以是素数，也可以是 $A_{u,k}$ 的支撑，即固定 $u\ge4,k\ge2$ 的平方自由粗合数类。写 $x_n,y_n$ 为 $n,m_n$ 各自的入选指示。置
$$
  w_n=\log n\log m_n,\qquad M=\sum_{n\in I}w_n x_n y_n .
$$
这里允许公共因子，与互素版本相差 $O_A(XL^{-A})$。给定 $0<B<1$，取 $Q=\lfloor H/L^B\rfloor$，$K=H/Q$。每个模数给出
$$
 A_q(n)=\sum_{\substack{n'\in I\\n'\equiv n\bmod q}}x_{n'},\qquad
 B_q(n)=\sum_{\substack{n'\in I\\n'\equiv n\bmod q}}y_{n'},\qquad
 Z_q(n)=\mathbf1_{A_q(n)>0}\mathbf1_{B_q(n)>0}.
$$
实际只需知道两个和是否为正。同一余数类内 $Z_q$ 是常数。左右两端使用**同一个** $q$。

固定正整数 $d$，从 $[Q,2Q)$ 的整数中独立均匀抽取 $q_1,\ldots,q_d$，允许重复。用所有记录都通过的位置估计配对总量，
$$
        \widehat M_d=\sum_{n\in I}w_n\prod_{i=1}^d Z_{q_i}(n).
$$
任何真实配对必通过，故 $\widehat M_d\ge M$。估计量在给定区间和直线后只用这些占用记录，无需知道各个记录由哪一个位置造成。

**定理 1。** 令 $x=K/L$，$y=K^d/L^{d-1}=Lx^d$。当 $X$ 充分大时，在上述所有目标上一致有
$$
 \boxed{\displaystyle
          \mathbb E(\widehat M_d-M)\asymp X(y+y^2).}
 \tag{1}
$$
常数依赖固定的 $d,B$、支撑参数及区间比较常数。特别地，

| 每组位置数的指数 | 平均加权误报量 |
|---|---|
| $0<B<1-1/d$ | $\sim \kappa_d(h)H L^{dB-d+1}$ |
| $B=1-1/d,\ d\ge2$ | $\asymp X$ |
| $1-1/d<B<1$ | $\asymp X L^{2dB-2d+2}$ |

第一行的系数在正的常数之间，允许截距移动。用 $\alpha,\beta$ 表示两端对数权在第十九篇中的质量。令
$$
 \begin{aligned}
 \gamma_p&=1-\frac{\mathbf1_{p\nmid h}}{p-1},\\
 \mathfrak A_d(h)&=\prod_p\left[
       \gamma_p\left(1+\frac1{p(p-1)}\right)^d
        +(1-\gamma_p)(1-1/p)^d\right],\\
 \kappa_d(h)&=(\alpha\beta^d+\beta\alpha^d)(\log2)^d\,\mathfrak A_d(h).
 \end{aligned}
$$
各局部因子为正且为 $1+O_d(p^{-2})$，所以乘积一致收敛。第一行的渐近式将误报精确到主项系数，另外两行只确定量级。

下界针对这条保留全部通过者的规则的**期望**。它不排除更好的解码方式，也不意味着每一组模数的误报都很多。

## 2　用于误报的初等上界筛

先给出证明所需的统一估计。设变量为 $n,q_1,\ldots,q_s$，取值于 $I\times[Q,2Q)^s$ 的整点。将同一端完全相同的式子合并，考虑 $D$ 个不同的式子
$$
 n+jq_i,\qquad n+\sigma h+kq_i,\qquad |j|,|k|\le K.
 \tag{2}
$$
右端目标整数实际为第二式乘 $\sigma$，不影响整除测试。要求对应位置落在 $I$ 内且入选。每式的斜率向量为 $j e_i$ 或 $k e_i$，零向量只按每端一次计。设 $\ell$ 是左右两端共有的斜率数。取非零整数 $\Delta$ 为各非零斜率坐标及各斜率差向量的所有非零坐标的绝对值之积，空积取一。写
$$
           W_D(m)=\prod_{p\mid m}(1-1/p)^{-D}\quad (m\ge1).
$$

**引理 2。** 对固定 $s,D$，同时入选的点数至多为
$$
       \ll \frac{X Q^s}{L^D}\,\mathfrak S(h)^\ell W_D(\Delta).
 \tag{3}
$$

**证明。** 入选要求每式的绝对值没有小于 $X^\delta$ 的素因子，某个 $\delta>0$ 固定。筛时放宽位置落在 $I$ 内的要求，只保留原变量盒子。略去 $p\le2D+2$ 和 $p\mid\Delta$。其余每个 $p$ 上，禁用集合为使至少一式为零的剩余向量，比例为
$$
 g(p)=\frac{D-\ell\mathbf1_{p\mid h}}p+O_D(p^{-2}),\qquad
                       1/p\le g(p)\le D/p.
$$
相同斜率的两式在 $p\mid h$ 时重合，否则平行不交。不同斜率对应的两个超平面相交比例为 $p^{-2}$，二阶容斥即够。$g$ 在筛用的平方自由数上按乘法延拓。

为说明一致性，给出平方权的细节。取 $z=X^{1/20}$，$w=X^\epsilon$，固定 $\epsilon>0$ 足够小且 $\epsilon<\delta$。只用未略去的 $p\le w$，下文的 $r,d'$ 等均取这些素数的平方自由乘积。设 $b(p)=g(p)/(1-g(p))$，按乘法延拓，并令
$$
 G=\sum_{r\le z}b(r),\qquad
 Y_r=\frac{\mu(r)b(r)}G\ \ (r\le z),\qquad
 \lambda_{d'}=\frac1{g(d')}\sum_{\substack{r\le z\\d'\mid r}}\mu(r/d')Y_r .
$$
则 $\lambda_1=1$，$|\lambda_{d'}|\le d'$。在每个点对所有整除各式乘积的 $d'\le z$ 累加 $\lambda_{d'}$ 再平方，未被筛去的点权为一。模 $m\le z^2$ 的禁用条件要求每个 $p\mid m$ 都至少整除一个式子。由中国剩余定理和盒子计数，满足条件的点数为盒子体积乘 $g(m)+O_s(m/Q)$。展开平方，主项系数为
$$
 \sum_{d',e'}\lambda_{d'}\lambda_{e'}g([d',e'])
  =\sum_{r\le z}\frac1{b(r)}
       \left(\sum_{r\mid d'}g(d')\lambda_{d'}\right)^2
  =\sum_{r\le z}\frac{Y_r^2}{b(r)}=\frac1G .
$$
第一步用 $1/g(m)=\sum_{r\mid m}1/b(r)$，第二步为 Möbius 反演。相对盒子体积的误差至多 $O_s(z^6/Q)$，比任意固定负对数幂小。

全乘积 $\prod_{p}(1+b(p))$ 展开并归一化后，$\log r$ 的期望为 $\sum_p g(p)\log p\le D\log w+O_D(1)$。取 $\epsilon$ 足够小，Markov 不等式给出 $G\ge\tfrac12\prod_p(1-g(p))^{-1}$。用 $g(p)$ 的展开、Mertens 乘积及
$\prod_{p\mid h}(1-1/p)^{-1}\asymp\mathfrak S(h)$，
即有 $1/G\ll L^{-D}\mathfrak S(h)^\ell W_D(\Delta)$。证毕。

还要用到如下平均事实。对固定 $D,a>0$，
$$
            \sum_{1\le m\le T} W_D(m)^a\ll_{D,a}T .
 \tag{4}
$$
展开为平方自由约数和，除以 $T$ 后由 $\prod_p(1+((1-1/p)^{-Da}-1)/p)<\infty$ 控制。若 $\Delta$ 是固定多个非零坐标或其差的乘积，坐标各自在 $[-K,K]$ 变化，则 $W_D(\Delta)$ 的和至多是常数乘 $K$ 的自由变量个数次幂。确实，每个非恒零的因子单独固定其余变量后，每个非零值至多出现一次。对各因子用 (4) 和 Hölder 不等式即可。若事先规定某些坐标相等，先合并变量、删去恒零因子再用此论证。

## 3　只有一端真实的误报

置 $p_n=\mathbb E_q Z_q(n)$，令 $E_{ab}=\sum_{x_n=a,\ y_n=b}w_n p_n^d$。独立抽取模数给出
$$
           \mathbb E(\widehat M_d-M)=E_{10}+E_{01}+E_{00}.
$$
这个分法先排除了所有真实配对，包括它们在多个模数下被重复读到的情形。

**命题 3。** 对每个固定的 $0<B<1$，在所有允许目标上一致有
$$
         E_{10}=\big(\alpha\beta^d(\log2)^d\mathfrak A_d(h)+o(1)\big)H y .
 \tag{5}
$$
$E_{01}$ 交换 $\alpha,\beta$ 即可。

**第一步，去掉多次命中。** 令 $T_q(n)=B_q(n)-y_n$ 只计右列的非零步，$b_n=\mathbb E_q T_q(n)$。当 $x_n=1,y_n=0$ 时 $p_n=\Pr_q(T_q(n)>0)$。固定非零步 $j$，对 $m_{n+jq}$ 用第十九篇式 (6)，取 $q=Qv$，得到
$$
 \begin{aligned}
 b_n&=\frac{\beta}{L}D(n)+O(x/L),\\
 D(n)&=\int_1^2
   \sum_{\substack{0<|j|\le K\\ n+jQv\in I}}
             \frac{|j|}{\varphi(|j|)}\,\mathbf1_{(m_n,j)=1}\,dv\ll K .
 \end{aligned}
 \tag{6}
$$
这里把 $\log m_{n+jq}$ 换成 $L$ 的相对误差为 $O(1/L)$，小模数误差可取任意对数精度。末界用 $\sum_{j\le K}j/\varphi(j)\ll K$，由 (4) 即得。特别地 $b_n\ll x$，对所有 $n$ 成立。

由 (3) 对三个不同式子应用上界筛，
$$
 \sum_n x_n\mathbb E_q[T_q(n)(T_q(n)-1)]
        \ll XK^2L^{-3}(\log L)^{O(1)}.
$$
确实，左端位移为零，右端两个位移非零且不同。于是用 $b_n^d$ 代替 $p_n^d$ 的加权总误差至多是上式乘 $O_d(L^2x^{d-1})$，即 $o(Xy)$。再把真实配对位置也加进 $\sum_{x_n=1}w_nb_n^d$，至多增加 $O(Sx^d)=o(Xy)$，因为由 (3) 两个零斜率式子同时入选的位置只有 $O(S/L^2)$ 个。由 $\sum x_n\ll X/L$、(6) 和 $w_n=L^2(1+O(1/L))$ 得
$$
            E_{10}=\beta^d L^{2-d}\sum_{n\in I}x_nD(n)^d+o(Xy).
 \tag{7}
$$

**第二步，同一位置被查 $d$ 次。** 把 $D(n)^d$ 展开，固定非零步数 $j_1,\ldots,j_d$ 和 $v_1,\ldots,v_d\in[1,2]$。余下的 $n$ 属于区间
$$
        J=I\cap\bigcap_{i=1}^d(I-j_iQv_i).
$$
模 $r=[|j_1|,\ldots,|j_d|]\le K^d$，在每个可逆的 $n$ 类上应用第十九篇式 (6)。还要求 $(m_n,r)=1$，故保留可逆类的比例为 $\prod_{p\mid r}\gamma_p$。换成无权指示得
$$
  \sum_{n\in J}x_n\mathbf1_{(m_n,r)=1}
  =\frac{\alpha |J|}L\prod_{p\mid r}\gamma_p+
           O(|J|/L^2)+O_A(XL^{-A}).
$$
$A$ 可任意取大，已吸收模数与类数的固定对数幂。故下一步只需按向量 $\mathbf j$ 平均
$$
    G_h(\mathbf j)=\prod_i\frac{|j_i|}{\varphi(|j_i|)}
                  \prod_{p\mid j_1\cdots j_d}\gamma_p
$$
并带上 $\int_{[1,2]^d}|J|/H\,d\mathbf v$。该因子是 $\mathbf j/K$ 的有界连续函数，支撑在 $[-1,1]^d$。

**第三步，算术平均与长度平均。** 先在 $G_h$ 中只取 $p\le P$。它是固定周期函数，随 $h$ 只有有限种取值模式。在每个剩余类上用 Riemann 和，除以 $K^d$ 后极限主项为周期平均乘连续函数的积分。模 $p$ 下每个坐标以 $1/p$ 的比例被 $p$ 整除，坐标独立。若没有坐标被整除则没有 $\gamma_p$ 因子。故局部平均为
$$
       \gamma_p(1+1/(p(p-1)))^d+(1-\gamma_p)(1-1/p)^d .
$$
删去大素数的平均误差一致趋于零。事实上，完整乘积与截断乘积的绝对差至多为
$$
       O_d\left(\prod_i\frac{|j_i|}{\varphi(|j_i|)}
                 \sum_{\substack{p>P\\p\mid j_1\cdots j_d}}\frac1p\right).
$$
由 (4) 的二阶矩和 Cauchy 不等式，每个 $p$ 的归一化贡献至多 $O_d(p^{-3/2})$，因为在非零坐标范围内整除比例至多 $O_d(1/p)$。这就允许令 $P\to\infty$。

连续积分也可直接算出。用 $t\in[0,1]$ 代表 $n$ 在 $I$ 中的相对位置，固定 $t,\mathbf v$，每个实坐标 $s_i=j_i/K$ 要求 $0<t+s_iv_i\le1$，可用长度为 $1/v_i$。先对 $\mathbf s$ 积分，再对 $\mathbf v,t$ 积分得到 $(\log2)^d$。综上，
$$
 \sum_{n\in I} x_nD(n)^d
    =\frac{\alpha H K^d}{L}
         \left(\mathfrak A_d(h)(\log2)^d+o(1)\right).
$$
代回 (7) 即得 (5)。交换两端后，可逆类比例不变。证毕。

## 4　两端都不真实的误报

先给出 $E_{00}$ 的上界。因为 $x_n=y_n=0$，每套记录中两端的见证位置都具有非零位移。以非零步的入选个数乘积控制占用比特的乘积，展开后上界筛中恰有 $2d$ 个不同式子。每个 $q_i$ 对应两个非零斜率 $j_ie_i,k_ie_i$，只有 $j_i=k_i$ 时才共有一个斜率。按发生相等的指标集分类，有 $\ell$ 个相等就少 $\ell$ 个自由位移。相同斜率的两端仍有不同截距。由 (3)、(4)，除去抽样模数的体积 $Q^d$ 后，
$$
 E_{00}\ll X L^{2-2d}\sum_{\ell=0}^d K^{2d-\ell}\mathfrak S(h)^\ell
             \ll X y^2 ,
$$
因为 $\mathfrak S(h)/K\ll(\log L)/K=o(1)$。抽到相同的模数时也包含在盒子计数内。

为证反向界，先证一套共同模数通过的位置数满足
$$
         \mathbb E_q\sum_{n\in I} Z_q(n)\gg XK^2/L^2 .
 \tag{8}
$$
先把 $Z_q$ 换成 $A_qB_q$。每对同余的入选位置会被所在类的全部位置读到，该类长度至少 $\lfloor H/q\rfloor\gg K$。只取两个入选位置不同的项。由第十九篇式 (7)，这些同余对按两端对数加权后的平均至少为常数乘 $XK$。只需保留主项中的 $1\le j\le K/4$，使用 $\mathfrak S_j(h)\gg1$ 及两端质量均为正。去掉权至少得到 $\gg XK/L^2$ 对。再乘类长即得所需下界。

从计数改为占用比特，损失受下式控制，
$$
    0\le AB-\mathbf1_{AB>0}\le A(A-1)B+AB(B-1)
$$
对非负整数 $A,B$ 成立。右边每项展开后是三个不同式子，其中两个在同一端且位移不同。由 (3)，粗用 $\mathfrak S(h)^\ell W_3(\Delta)\ll(\log L)^{O(1)}$，损失至多
$$
              O\left(XK^3L^{-3}(\log L)^{O(1)}\right)
                   =o(XK^2/L^2).
$$
这里 $\Delta\le (2K)^{O(1)}$，且 $B<1$ 是固定常数。于是 (8) 成立。

真实配对位置至多有 $O(S/L^2)$ 个。仅一端真实的位置由命题 3 在 $d=1$ 时得到未加权平均通过数 $O(XK/L^2)$。二者均为 $o(XK^2/L^2)$。故 (8) 仅在两端都不真实的位置上仍成立。幂平均不等式给出
$$
 E_{00}\gg L^2 H^{1-d}\left(\sum_{x_n=y_n=0} p_n\right)^d
         \gg X L^2(K/L)^{2d}=X y^2 .
$$
结合 (5) 及其交换端点的版本，定理 1 得证。特别地，当 $y\to0$ 时，两端都不真实的误报是低阶项，故只有一端真实的两项给出完整主项。

## 5　对两个原问题的含义

取两套记录、$B=1/3$。对任何充分大的指定偶数的平衡分拆，或 $X<n\le2X$ 上的差 $2$，均有
$$
     \mathbb E\widehat M_2-M=(\kappa_2(h)+o(1)) H L^{-1/3}.
$$
由 Markov 不等式，除去比例 $O(L^{-1/6})$ 的模数组合，误报量至多 $X L^{-1/6}$。这里先固定目标再抽模数。两套记录总共只需 $O(X/L^{1/3})$ 个比特，结论是加权总数的绝对近似，单对的存在性仍可能被误报淹没。

取两端都是素数。现在有一个尺度比 $S$ 小的门槛。若能对某个固定 $\epsilon>0$ 证明
$$
      \mathbb E\widehat M_2\ge(\kappa_2(h)+\epsilon)H L^{-1/3},
 \tag{9}
$$
便有 $T\gg_\epsilon H L^{-1/3}$，从而有 $\gg_\epsilon H/L^{7/3}$ 个互素素数对。差 $2$ 时将给出无穷多对，平衡分拆时只涉及充分大的偶数。若能在正比例的模数组合上证明至少 $cS/L^2$ 个位置同时通过两套记录，$c>0$ 固定，就得到 $T\gg S$。也可以取[第二十篇](factor-profile.md)的合数类，先对通过者给出下界，再用[第十五篇](finite-detector.md)的比较。**所需的通过者下界尚未证明。** 使用 Jensen 不等式从一套记录推两套，只自动给出 $X L^{-2/3}$ 量级的加权下界，仍在误报能够解释的范围内。

[第二十三篇](column-rigidity.md)讨论保留更多模数时，怎样排除保持全部边缘计数却消去配对的重排。[第二十四篇](column-tests.md)在小区间上逐个核对占用规则的期望和实际误报。
