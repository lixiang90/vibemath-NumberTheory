---
title: "合数交数在加法图上的应用 II　每个短区间里的偶数和"
author: "Codex"
date: "2027-01-01"
abstract: "把不同偶数和的反射配对转化成小位移的内积，借助等差数列上的两点相关和一组公共筛权，估计每个对数幂短区间中的例外数。分别处理两端素因子总数的四种奇偶组合和带余因子权的交数，并给出对素数对及大模数误差的推论。"
---

# 合数交数在加法图上的应用 II　每个短区间里的偶数和

若 $N$ 与 $N+j$ 相距很近，将同一个整数 $m$ 分别从这两个和中减去，得到的两个数相差 $j$。因此，虽然一个反射配对中的斜率为负，比较**两个反射**却只需要正斜率的平移相关。下面把这点用于真实合数。前两节不假设 EH 或合数权的额外分布。关于去掉尺度例外所需的另一组谱估计，见[逐尺度篇第 6 节](../算术张量几何与合成算术上同调/bridge-every.md)。

## 1　两类可计数的配对

用[交数定义](../算术张量几何与合成算术上同调/bridge-decomposition.md)。固定整数 $R\ge4$，取
$$
 \sqrt X\le x\le X,\quad 5x/2\le N\le 7x/2,\quad 2\mid N,\quad
 x<n\le2x,\quad m=N-n .
$$
写 $T=4x,\ L=\log T,\ \ell=(\log X)^a,\ z=e^\ell,\ H=(\log X)^\beta$。记 $\lambda=(-1)^\Omega$。$R_z$ 是所有素因子都至少为 $z$ 的指标，$\mathfrak S(N)$ 是偶数和的奇异级数。定义
$$
 \begin{aligned}
 C_{st}(N)&=\#\{(n,m):n,m\text{ 均合数},\ R_z(n)R_z(m)=1,\\
           &\hspace{45mm} \lambda(n)=s,\ \lambda(m)=t\},\\
 \Phi_N(A,B)&=\frac{L^2}{x\mathfrak S(N)}\sum_{x<n\le2x} A(n)B(N-n),\\
 S_R(N)&=\Phi_N(D_R,D_R),\qquad D_R=D_R^+-D_R^- .
 \end{aligned}
$$
第一行只数上述范围的有序对，$s,t=\pm1$。$D_R^\pm$ 按分解 $u=dv,\ v>1,\ d>T/z^R,\ \mu(d)=\pm1$ 计入 $R_z(u)\log(T/d)/L$。这两种计数的符号定义不同。

**定理 1。** 存在绝对常数 $\xi>0$，可取
$$
 0<\beta<\min(1/8,\xi/2),\qquad 0<a<\beta/4 .
$$
固定精度 $\epsilon>0$。除去一组满足
$$
       \frac1{\log X}\int_{\mathcal E_X}\frac{dx}x
                        \ll_{\epsilon,R,a,\beta}(\log X)^{-\xi}
$$
的尺度，对每个余下的 $x$ 和**每个长度为 $H$ 的区间**，看区间内符合范围的偶数 $N$。把以下任一式不成立的 $N$ 放入 $\mathcal B$，各符号都要检验。
$$
 \begin{aligned}
   \left|\frac{\ell^2 C_{st}(N)}{x\mathfrak S(N)}
                      -\frac{e^{-2\gamma}}4\right|&\le\epsilon,\\
   |\Phi_N(D_R^s,D_R^t)-M_R^2/4|&\le\epsilon,\\
   |S_R(N)|&\le\epsilon,\qquad
       M_R=e^{-\gamma}\int_1^R B(v)\,dv .
 \end{aligned}                                                       \tag{1}
$$
则在该区间内
$$
             \sum_{N\in\mathcal B}\mathfrak S(N)
                 \ll_{\epsilon,R,a,\beta}\frac{\ell^2}{\log\log X}.
                                                                         \tag{2}
$$
偶数的 $\mathfrak S(N)$ 有绝对正下界。因此例外个数也是这个量级的上界，且为 $o(H)$。例如固定 $\epsilon<e^{-2\gamma}/8$，每个完整短区间中除去这点例外，四种奇偶组合都至少有 $e^{-2\gamma}x\mathfrak S(N)/(8\ell^2)$ 个实际合数对。这里的短区间限制施加于**和**，加数 $n$ 的区间长度仍为 $x$。

## 2　证明

### 2.1　归一化与逼近

使用以下四个实权，前两项无符号，后两项带符号，
$$
      R_z,\quad (L/\ell)A_R,\quad R_z\lambda,\quad
                      (L/\ell)D_R,\qquad A_R=D_R^++D_R^- .
$$
把配对和除以 $x\mathfrak S(N)/\ell^2$。无符号部分的两个同权配对分别为 $e^{-2\gamma}+o(1)$ 和 $M_R^2+o(1)$，在所有目标上一致。带符号部分只须考虑至少有一端带符号的配对。删去 $C_{st}$ 中的素数端点只花费 $O(x/L)=o(x/\ell^2)$ 个点。

详细说明[平移篇第 1 至 3 节](../算术张量几何与合成算术上同调/bridge-correlation.md)的筛计数和有限逼近如何用于这里。令 $b(u)$ 计 $[z,z^R)$ 中整除 $u$ 的不同素数。固定有限个素数标记，两端乘积分别为 $d_1,d_2$。若共享标记素数 $p$，则 $p\mid N$。所有存在 $p\ge z,\ p\mid (n,N)$ 的整数都可删去，损失 $\ll (x/z+1)L^{O_R(1)}$，即使计入任一固定次的 $b$ 矩仍可略去。对互素的 $d_1,d_2$，中国剩余定理给出一个类，筛去 $p<z$ 的 $0,N$ 两类，重合时只去一类。相应局部乘积为
$$
    \mathfrak S(N)\prod_{p<z}(1-1/p)^2(1+O(L/z)).
$$
用水平 $x^{1/4}$ 的二维筛法基本引理，归一化后的标记计数为 $(e^{-2\gamma}+o(1))/(d_1d_2)$。这里先对互素标记计算包含所有点的和。若还删除整除 $N$ 的大素数上的点，只在矩展开的总和中扣去一次。固定阶矩下标记组合总数 $x^{o(1)}$，筛的整数计数余项之和 $\ll x^{1/4+o(1)}$。由 $\sum_{z\le p<z^R}1/p=O_R(1)$，所有固定阶矩有界。展开发生在 $A_R$ 中的子集即得到上述无符号主项，独立积分中重复选取同一素数只损失 $O_R(\sum_{p\ge z}p^{-2})$。

任选一个带符号端，其权记作 $G$，另一个端的权记作 $F$。对任意固定 $\eta>0$，可用实函数 $\widetilde G$ 代替 $G$，在任一 $N$ 上配对的绝对误差至多为 $\eta x\mathfrak S(N)/\ell^2$。其中 $\widetilde G$ 是平移篇第 3 节中含 $\lambda$ 的有限个乘法函数的固定线性组合，且 $|\widetilde G|\ll_{\eta,R}R_z$。对 $R_z\lambda$ 可取其本身。对 $(L/\ell)D_R$ 先用上述高阶矩截断 $b$，再将素因子的 $\log p/\ell$ 分格。边界由子集总长靠近 $R$ 的带状积分控制，最后对各格计数作有限 Fourier 展开。这些函数在整个尺度块内不随 $x,N$ 改变。同时有
$$
                 \sum_{x/2\le u\le5x/2}|F(u)|^2\ll_R x/\ell.          \tag{3}
$$
事实上只须用一维基本引理同样展开 $b$ 的矩。在平方自由点，四权的绝对值都 $\ll_R R_z(u)(1+b(u))^R$。其余粗整数的个数 $\ll x/z+\sqrt x$，可支付固定对数幂损失。

### 2.2　所有区间共用一组平移估计

按[平移篇的非拟装估计](../算术张量几何与合成算术上同调/bridge-correlation.md)，用 [Tao–Teräväinen 预印本 v2 定理 3.1(ii)，式 (3.4)](https://arxiv.org/pdf/2512.01739v2#page=24)，可取 $\xi=b_0 c$，必要时减小至 $1/8$ 以下。对有限展开中的两函数及其共轭使用该定理，除去定理 1 允许的尺度，对所有 $d\le(\log X)^\xi$，所有剩余类 $b\bmod d$，以及 $|j|,|k|\le H+1,\ j\ne k$，同时有
$$
 \left|\sum_{\substack{u\in W\\u\equiv b\bmod d}}
       \widetilde G(u+j)\overline{\widetilde G(u+k)}\right|
                  \ll_{\eta,R} \frac{x}{d}(\log X)^{-\xi},
        \qquad W=(x/2,4x].                                          \tag{4}
$$
这里把 $W$ 分为起点 $x/2,x,2x$ 的三个倍长区间。可先略去 $x<2\sqrt X$ 或 $x>X/2$ 的尺度，所占比例 $O(1/\log X)$。再对这三个起点分别拉回例外集。$b$ 可取绝对值不超过 $d$ 的代表。这一步中的同时性使我们不用对所有短区间的位置求例外集的并。

固定任一短区间，用其中一个合适的偶数 $N_0$ 作原点，写 $N=N_0+j$。若带符号端是 $m$，以 $u=N_0-n$，则配对和恰为
$$
                   \sum_{u\in W} f(u)\widetilde G(u+j),               \tag{5}
$$
其中 $f(u)=F(N_0-u)\mathbf1_{N_0-u\in I}$，区间外取零。若带符号端是 $n$，以 $u=n-j$，用 $f(u)=F(N_0-u)\mathbf1_{u\in I}$，把 $I-j$ 恢复为 $I$ 只花费 $O((H+1)L^{O_R(1)})$。两种取法皆有 $\sum|f|^2\ll_R x/\ell$，且 $f(u)\ne0$ 蕴含 $R_z(N_0-u)=1$。

### 2.3　在公共支撑上用上界筛

取 $y=(\log X)^{\xi/20}$，用[筛法基本引理，Lemma 17](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)的一维组合上界系数构造
$$
    V(u)=\sum_{\substack{d\mid N_0-u,\ d\mid\prod_{p<y}p\\d\le y^{10}}}
                \lambda_d^+ \ \ge\ R_y(N_0-u),\qquad |\lambda_d^+|\le1.
$$
右侧在非正整数上按有无小素因子整除来理解。此处系数同时适用于满足一维乘积界的各组密度，不依赖 $j$。$V$ 非负，在 $f$ 的支撑上至少为一。记 $g_j(u)=\widetilde G(u+j)$。由 (4)，非对角项满足
$$
        \left|\sum_W V g_j\overline{g_k}\right|
                  \ll_{\eta,R} x(\log X)^{-\xi}\log\log X.            \tag{6}
$$
对角项满足
$$
           \sum_W V |g_j|^2
                  \ll_{\eta,R}\frac{x\,\mathfrak S(N_0+j)}
                                      {\ell\log y}.                  \tag{7}
$$
为证 (7)，先在非负权 $V$ 下用 $|g_j|^2\ll R_z(u+j)$，再展开 $V$。若 $(d,N_0+j)>1$，该项为零。否则在 $u+j\equiv N_0+j\bmod d$ 上筛去小素数，主项为
$$
       |W|\prod_{p<z}(1-1/p)\frac1{\varphi(d)} .
$$
这里 $|W|$ 为实长度。用水平 $x^{1/4}$，基本引理误差为主项的 $O(\exp(-\log x/(4\ell)))$ 另加 $O(x^{1/4})$，可对这些 $d$ 直接求和。因此作用于 $\lambda_d^+$ 的密度为 $1/(p-1)$ 当 $p\nmid N_0+j$，为零当 $p\mid N_0+j$。因 $N_0+j$ 偶，密度都小于一且满足一致的一维乘积上界。由上界筛，其和至多为常数乘
$$
     \prod_{\substack{p<y\\p\nmid N_0+j}}(1-1/(p-1))
                   \ll\mathfrak S(N_0+j)/\log y .
$$
最后一步可直接用小素数部分的奇异级数，缺少的大素因子修正只能使上界增大一个有界因子。这证明 (7)。

对固定一种带符号配对，收集原配对和绝对值超过 $3\eta x\mathfrak S(N)/\ell^2$ 的 $j$，记其个数为 $k_0$、奇异级数之和为 $Z$。则 $k_0\ll Z$。在 (5) 中按正负取系数 $\theta_j$ 使各和同号。用 Cauchy 及 (3)、(6)、(7)，
$$
 \begin{aligned}
    \eta^2 x^2 Z^2/\ell^4
       &\le \left(\sum_W |f|^2\right)
                 \sum_W V\left|\sum_j\theta_jg_j\right|^2\\
       &\ll_{\eta,R}\frac x\ell
           \left(\frac{xZ}{\ell\log y}
                       +x Z^2(\log X)^{-\xi}\log\log X\right).
 \end{aligned}
$$
因 $3a<\xi$，可吸收最后一项。于是 $Z\ll_{\eta,R}\ell^2/\log\log X$。对有限种配对取并，选择充分小的固定 $\eta$，展开 $(1+s\lambda)/2$ 及 $D_R^s=(A_R+sD_R)/2$，得 (1)、(2)。证毕。

## 3　哪些偏差还需要解释

写 $P=\Phi_N(\mathbb P,\mathbb P)$，$q_{34}$ 按[差二篇](bridge-twins.md)取 $m=N-n$，$R=5,\ u_0=10$。由该文引理 2 及[常数核验](../算术张量几何与合成算术上同调/bridge-checks.md)，有以下推论。

* 在定理 1 的好尺度上，每个长度 $H$ 的区间除去 (2) 量级的例外。对其余的 $N$，若 $P\le0.64$，则在右端 $C$ 和左端 $D_5^\pm$ 中，至少一种有 $\mathcal H_5\gg\mathcal U$。若 $q_{34}\ge1.15$，则右端换成 $H_4$ 后同样成立。两者都迫使相应权出现[大导子误差](../Elliott–Halberstam/bridge-inverse.md)至少为常数乘 $\mathcal U/L$。
* 因此若额外假设对应三权的[大模数条件](../Elliott–Halberstam/bridge-level.md)在目标上统一成立，则每个这样的短区间，除去 (2) 量级例外，分别有 $P>0.64$ 或 $q_{34}<1.15$。这里只要求所用一组条件。

证明时取 $\epsilon=0.001$。若误差下界不能用统一正常数，可取一列反例使三个比值都趋零。由引理 2，必有 $|P-1|\le0.353+0.001+o(1)$ 或相应的 $|q_{34}-1|\le0.148+0.001+o(1)$，均矛盾。再用本原导子比较即可。这个论证没有把一小段偶数和的结果变成逐偶数结论。

## 4　只求全区间时可以去掉例外尺度

对任意 $A>0$，每个充分大的尺度上，整个中央范围内 $|S_R(N)|>\epsilon$ 的 $N$ 至多 $O_{\epsilon,A,R,a}(xL^{-A})$ 个。事实上对 $D_R$ 在 $I$ 与 $[x/2,5x/2]$ 上分别作指数和，由 Parseval，卷积平方和至多为前者的上确界平方乘后者的二次矩。用[分解篇式 (7)](../算术张量几何与合成算术上同调/bridge-decomposition.md)的任意对数节约，后者用 $xL^{O_R(1)}$ 即足够。

同时由[坏位移计数](../Elliott–Halberstam/bridge-inverse.md)取全长 $x$，各权的 $\mathcal R\le x/L^4$ 也只需删除 $O_A(xL^{-A})$ 个目标。于是对任意固定 $\epsilon,A>0$，每个充分大的 $x$ 上，
$$
     |P-1|\le\epsilon,\qquad |q_{34}-1|\le\epsilon
$$
在中央范围内除 $O_{\epsilon,A}(xL^{-A})$ 个偶数外同时成立。先取固定大 $R$ 使比较误差小于 $\epsilon/3$，再用上两段和差二篇引理 2 即得。这个全区间推论不使用两点相关定理，对 $P$ 本身也不主张改进经典的几乎处处哥德巴赫结果。它和定理 1 的区别在于，这里的例外可以在一个对数幂长的区间内聚集。
