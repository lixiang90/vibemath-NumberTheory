---
title: "加法图上的算术交数 XV　用整段三阶一致性和短段线性相位估计同一个三元交数"
author: "Codex"
date: "2026-12-30"
abstract: "在两个变量的四个方向上，先只对辅助素数使用整段三阶一致性，将其换成可展开的短 Ramanujan 和。余下的两个素数端点只须短段线性相位估计。由此得到固定一端、平均逐点绝对误差的三素数公式，适用于不同的坐标投影。"
---

# 加法图上的算术交数 XV　用整段三阶一致性和短段线性相位估计同一个三元交数

给定一个大偶数 $X$，希望同一个 $u$、同一个辅助素数 $P$ 同时满足
$$
                v=u+2+2P,\qquad w=X-u+2P
$$
且 $u,v,w$ 都是素数。允许 $u$ 改变，但要求给每个 $u$ 的计数误差先取绝对值。把绝对值对偶化后有四个线性方向，直接对两个大素数端点使用三阶 Gowers 范数需要更强的短区间估计。

下面先对辅助素数做一次替换。它的变量范围本身是一个整段。替换后的式子可以展开为少量线性相位，于是另外两端只须在几乎所有短区间上控制线性相位。整段和短段使用不同阶数。最后还原辅助素数的筛模型，逐个固定 $u$ 计算主项。

## 1　三种投影及其主项

固定 $0<\epsilon<1/4$，$L=\log X$，取整数 $H$ 满足
$$
                   X^{1/3+\epsilon}\le H\le X^{1-\epsilon}.
$$
$X$ 为大偶数，$I=[X/4,3X/4]$，$\mathcal J=[H/2,H]$。令 $\tau=\pm1$。考虑三元组
$$
                    v=u+2+2\tau t,\qquad w=X-u+2\tau t .       \tag{1}
$$
将其中一个端点固定为 $n\in I$，剩余两端记为 $\ell_i=a_i n+b_i t+c_i$。

| 固定 $n$ | $\ell_1$ | $\ell_2$ | $a_1b_2-a_2b_1$ |
|---|---|---|---|
| $u$ | $n+2+2\tau t$ | $X-n+2\tau t$ | $4\tau$ |
| $v$ | $n-2-2\tau t$ | $X-n+2+4\tau t$ | $2\tau$ |
| $w$ | $X-n+2\tau t$ | $X-n+2+4\tau t$ | $-2\tau$ |

因此 $(n,t,\ell_1,\ell_2)$ 的四个线性部分两两独立。这里固定 $n$ 后暂不把另两端截回 $I$。对 $t\in\mathcal J$ 它们都在 $[X/8,7X/8]$ 内。

令 $B$ 为固定的偶数，$t_0$ 为模 $B$ 的可逆类。记 $\lambda$ 为真素数处的对数权。定义
$$
 \begin{aligned}
    R(n)&=\sum_{\substack{t\in\mathcal J\\t\equiv t_0\bmod B}}
                         \lambda(t)\lambda(\ell_1)\lambda(\ell_2),\\
    C_i(n)&=a_i n+c_i,\qquad
    \Delta(n)=C_1(n)C_2(n)(b_2 C_1(n)-b_1 C_2(n)),\\
    \nu_p(n)&=\#\{t\bmod p:p\mid t\ell_1\ell_2\},\\
    \mathfrak S_B(n)&=\prod_{p\nmid B}
                         \frac{1-\nu_p(n)/p}{(1-1/p)^3}.
 \end{aligned}                                                     \tag{2}
$$
把 $n$ 限在使 $\ell_i(n,t_0)$ 都与 $B$ 互素的类上，排除 $\Delta(n)=0$ 的至多三个整数，所得集合记为 $\mathcal N$。$p\nmid B$ 时两个 $b_i$ 均可逆，除非 $p\mid\Delta(n)$，三个根互异。因此乘积收敛，允许某个因子为零。

**定理 1。** 对上述三行和两种符号，任给 $A>0$，
$$
 \boxed{\displaystyle
   \sum_{n\in\mathcal N}
      \left|R(n)-\frac H{2B}
          \left(\frac B{\varphi(B)}\right)^3\mathfrak S_B(n)\right|
                                      \ll_{\epsilon,A,B} X H L^{-A}.}     \tag{3}
$$
这允许再按 $n$ 的素性和剩余类任意筛选。它没有对一个单独指定的 $n$ 给出非平凡误差。应用见[配对第十二篇](../Goldbach_TwinPrimes/graph-two-labels.md)。

## 2　把辅助变量换成短 Ramanujan 和

记 $e(x)=\exp(2\pi i x)$，$c_d(x)=\sum_{j\bmod d}^* e(jx/d)$，
$$
 C_z(x)=\prod_{p<z}\left(\frac{p}{p-1}\mathbf1_{p\nmid x}\right),\quad
 z=\exp((\log H)^{1/10}),\qquad
 W_R(x)=\sum_{d\le R}\frac{\mu(d)c_d(x)}{\varphi(d)},\quad R=L^F .
$$
$C_z$ 中的指示量对每个 $p$ 都在乘积内。函数在区间外补零。记
$$
 \|f\|_{U^3[H]}^8
       = H^{-4}\sum_{x,h_1,h_2,h_3\in\mathbb Z}
            \prod_{\omega\in\{0,1\}^3}
                    \mathcal C^{|\omega|} f(x+\omega\cdot h),
$$
$\mathcal C$ 表示复共轭。这里只用实函数的八次方展开。

**引理 2。** 任给 $D>0$，可取固定 $F$ 足够大，使
$$
 \|(\lambda-W_R)\mathbf1_{\mathcal J}\|_{U^3[H]}
       +\|(C_z-W_R)\mathbf1_{\mathcal J}\|_{U^3[H]}\ll_D L^{-D}.
 \tag{4}
$$

**证明。** [配对 V 第 2 节式 (6)](../Goldbach_TwinPrimes/graph-typical.md)的整段输入给出 $\|(\lambda-C_z)\mathbf1_{[1,H]}\|_{U^3[H]}$ 省任意预定对数幂。其文献输入为 [Leng 定理 7](https://arxiv.org/pdf/2312.10772v5#page=32) 和 [Tao–Teräväinen 定理 2.5](https://arxiv.org/pdf/2107.02158#page=9)。乘子区间指示至多付 $O(\log H)$。确实，补零嵌入长度为 $H$ 的充分大固定倍数的循环群，区间指示的归一化 Fourier 系数绝对和为 $O(\log H)$，线性相位不改变三阶范数。群取足够大时立方体没有绕回，归一化只差固定因子。

下面给出第二项所需的截断估计。置 $g_p(x)=-c_p(x)/(p-1)$，于是
$$
      C_z(x)=\prod_{p<z}(1+g_p(x)),\qquad
      W_R(x)=\sum_{\substack{d\le R\\d\ {\rm squarefree}}}
                                       \prod_{p\mid d}g_p(x).
$$
最终 $R<z$。先在每个 $p<z$ 的四个变量 $(x,h_1,h_2,h_3)$ 上独立取均匀剩余类。任意两个不同顶点在 $\mathbb F_p$ 上独立，因为其系数矩阵有一个二阶子式等于 $\pm1$。这对 $p=2$ 也成立。单顶点的 $g_p$ 均值为零，绝对值均值为 $2/p$，绝对值至多一。因此对顶点集合 $S$，
$$
 \mathbb E_p\prod_{\omega\in S}g_p(x+\omega\cdot h)=0\quad(|S|=1),
 \qquad
 \left|\mathbb E_p\prod_{\omega\in S}g_p(x+\omega\cdot h)\right|
                              \le4/p^2\quad(|S|\ge2).
 \tag{5}
$$
将八个 $C_z-W_R$ 的乘积完全展开，在这个有限概率模型里每个顶点所选素数之积 $d_\omega$ 都大于 $R$。只用第一个顶点的限制，把它放宽成权 $R^{-1/2}d_{\mathbf0}^{1/2}$。对局部期望取绝对值后，由 (5)，模型平均的绝对值至多
$$
                  R^{-1/2}\prod_{p<z}(1+2^8\cdot4p^{-3/2})
                          \ll R^{-1/2}.                            \tag{6}
$$

**实际立方体与有限概率模型的比较。** 不把所有 $p<z$ 直接展开到整数上。先把八个因子分成各自选 $C_z$ 或 $W_R$ 的至多 $2^8$ 项。只展开 $W_R$，至多 $R^8$ 种分母组合。令 $D_0$ 为已选分母的最小公倍数，则 $D_0\le R^8$。先固定四个变量模 $D_0$ 的类，所有已展开项和 $p\mid D_0$ 的筛条件都已确定。余下的 $p<z$ 各禁掉至多八个仿射超平面，禁掉的比例至多 $8/p$。

在四维区域 $\Omega=\{(x,h):x+\omega\cdot h\in\mathcal J\ (\forall\omega)\}$ 内计数。它的直径 $O(H)$，面数有界。对任意模数 $m\le H$ 和任意一批模 $m$ 的四维剩余类，用边长 $m$ 的格盒铺满内部，边界只涉及 $O((H/m)^3)$ 个盒。故计数等于体积乘类比例，加 $O(H^3 m)$。这对所选的每个筛交都适用。取 $j$ 在 $C\log L$ 附近的相邻奇偶两阶作 Bonferroni，涉及的模数均至多 $D_0z^{j+1}=H^{o(1)}$，总项数也是 $H^{o(1)}$。余下的体积比例误差至多
$$
                  (\sum_{p<z}8/p)^j/j! .
$$
若某个小素数已完全禁止，则相应实际计数和局部平均同时为零。归一化积及已固定余类、分母的总成本为固定对数幂。取 $C$ 充分大，以上计算给出对任意固定 $U>0$ 的等式
$$
 \|(C_z-W_R)\mathbf1_{\mathcal J}\|_{U^3[H]}^8
    =\frac{\operatorname{vol}(\Omega)}{H^4}
       \mathbb E_{\rm loc}\prod_{\omega}(C_z-W_R)(x+\omega\cdot h)
                                      +O_{F,U}(L^{-U}).
$$
中国剩余定理说明这里的各素数模型确实独立。取 $F>16D+2$，由 (6) 及三角不等式得到 (4)。证明也说明乘固定剩余类指示不影响结论，它是线性相位的有限平均。证毕。

## 3　降到短段上的三个方向

取任意支撑在 $\mathcal N$ 的数列 $|\eta(n)|\le1$。要估计 $\sum_n\eta(n)R(n)$。令 $n$ 的区间按长度 $H$ 分块，用可选的共同平移。一个块上取实左端点 $y$，则 $\ell_i$ 全部落在
$$
           \mathcal K_i=(a_i y+c_i-6H,\ a_i y+c_i+6H] .
$$
为每个这样的区间取筛模型 $C_{z_i}$。对任意预先固定的 $T$，除 $O_T((X/H)L^{-T})$ 个块外，两个区间上都满足
$$
       \log z_i\asymp L^{1/10},\qquad
       \sup_{\xi\in\mathbb R}
       \left|\sum_{\ell\in\mathcal K_i}
                (\lambda-C_{z_i})(\ell)e(\ell\xi)\right|\ll_T H L^{-T}.
 \tag{7}
$$
其依据为[配对 X 第 2 节](../Goldbach_TwinPrimes/graph-common-labels.md)所用的 [Matomäki 等的定理 1.1(ii)](https://arxiv.org/pdf/2411.05770v2#page=4)。区间长度为 $12H$，起点尺度 $\asymp X$，可取余量 $\epsilon/2$。起点关于 $y$ 的斜率是 $\pm1$，坏起点总测度拉回后不变。对两种起点一起按网格平移取期望即可。首尾不完整块可以当坏块。坏块上也取同阶的筛限。

**先替换辅助素数。** 在每一块上把 $\lambda(t)$ 换为 $W_R(t)$。由 (4)，代价为 $O_D(H^2L^{2-D})$。说明这一使用。将 $n$ 减去 $\lfloor y\rfloor$，将两端分别减去 $a_i\lfloor y\rfloor+c_i$。在一个素数阶 $p'\in[100H,200H]$ 的循环群上补零，所有变量的实际范围和线性式的变动均小于 $p'/4$，没有绕回。用[配对 VI 式 (7)](../Goldbach_TwinPrimes/graph-fixed-shifts.md)的四线性式不等式，受三阶范数控制的因子为
$$
      (\lambda-W_R)(t)\mathbf1_{\mathcal J}(t)
                                          \mathbf1_{t\equiv t_0\bmod B}.
$$
四个方向在这个群上两两独立。因子在短整数区间内，限制剩余类可以在整数上先按字符平均，再补零。即使字符的周期不整除 $p'$，补零后的立方体均为真正整数立方体，其线性相位仍然相消。其他因子的上界分别为 $1,L,L$。这就给出所述代价。

**再替换两个大端点。** 这次用
$$
      \sum_{\alpha\in\mathbb F_{p'}}
       \left|\mathbb E_{t\bmod p'}
               W_R(t)\mathbf1_{t\in\mathcal J,\ t\equiv t_0\bmod B}
                                            e(-\alpha t/p')\right|
                                      \ll R\log H .                \tag{8}
$$
事实上 $W_R$ 的有理频率系数绝对和至多 $R$，剩余类指示的相应和为一。截到区间后，每个实线性相位在该群上系数绝对和至多 $O(\log H)$，对几何级数按到频率的距离分组即得。

对 (8) 的任一字符 $e(\alpha t/p')$，用 $n,\ell_2$ 表示 $t$，将字符分配到这两个因子。考虑将 $\lambda(\ell_1)$ 换为 $C_{z_1}(\ell_1)$。用归一化 Fourier 变换，有
$$
 \left|\mathbb E_{n,t\bmod p'} f(n)g_1(\ell_1)g_2(\ell_2)\right|
             \le\|\widehat g_1\|_\infty\|f\|_2\|g_2\|_2 .
$$
确实，展开 $g_1$ 后，$n,\ell_2$ 独立，$\ell_1$ 在这两个坐标上的系数都非零，用 Cauchy 和 Parseval 即得。$g_1$ 是截到整个指定区间的差，故由 (7) 及 (8)，好块上代价至多 $O(H^2 R L^{2-T})$。交换两端重复。坏块用 $|W_R|\le R$，成本至多 $O(H^2 R L^2)$。

**最后还原辅助筛模型。** 把 $W_R(t)$ 换成 $C_z(t)$，用 (4) 的第二项，此时两个端点均已是筛模型，仍以 $O(L)$ 为上界。先按目标精度选 $D$，再定 $F$，最后取 $T>A+F+10$，全体块的总误差为 $O_A(XHL^{-A})$。这个次序避免了用 $R$ 的大幂去乘 (4) 的小量。

## 4　计算条件主项

现在固定 $n\in\mathcal N$，只对 $t$ 这一个变量计算三个筛模型的乘积。在模 $B$ 指定类上，$p\mid B$ 的三次归一化给 $(B/\varphi(B))^3$。对 $p\nmid B$，低于三个筛限的最小值时，用 (2) 的 $\nu_p(n)$。三个筛限可能不同。只筛其中 $j$ 个线性式时，若 $p\nmid\Delta(n)$，局部密度除以 $(1-1/p)^j$ 后为 $1+O(1/p^2)$。若 $p\mid\Delta(n)$，最多偏离 $O(1/p)$。因 $0<|\Delta(n)|\ll X^3$，从最小筛限起的全部尾和可省任意对数幂。小素数处若有零因子，则乘积为零。

具体的取整误差与[配对 X 第 4 节](../Goldbach_TwinPrimes/graph-common-labels.md)一样。在模 $B$ 的类上，禁掉至多三个类，使用 $C\log L$ 附近两阶容斥，计数误差为 $H^{o(1)}$，密度误差不超过 $(\sum_{p<\max(z,z_1,z_2)}3/p)^j/j!$ 乘固定对数幂。调整 $C$，逐 $n$ 得到 (3) 中的主项及 $O_A(H L^{-A})$ 误差。最后取 $\eta(n)$ 为实际误差的符号，第 3 节对任意 $\eta$ 一致，故定理 1 得证。

## 5　截到剩余类后的度数

令 $z_0\ge7$ 固定，$B=\prod_{p\le z_0}p$。在 (1) 的三个位置分别指定模 $B$ 的可逆类，$t$ 也指定可逆类，要求它们满足 (1) 的两个同余式。把 $u,v,w$ 都限制在 $I$，互不相等，$t$ 限在 $\mathcal J$。只取四者均为真素数的解。选定一个位置，在该位置的指定类内，对每个素数 $n\in I$ 记 $d(n)$ 为相应解数。设
$$
              M_B=\frac{X}{2\varphi(B)L},\qquad
       D_B=\frac{H}{2B L^2\log H}\left(\frac B{\varphi(B)}\right)^3.
$$
**推论 3。** 对三个位置分别成立
$$
          \sum_n|d(n)-D_B|
                \le\big(O_\epsilon(1/z_0)+o_{z_0,\epsilon}(1)\big) M_B D_B.
 \tag{9}
$$
其中 $1/z_0$ 前常数与 $B$ 无关。

**证明。** 所选位置有 $(1+o_B(1))M_B$ 个素数。把 (3) 的误差直接限制到这些素数并用足够高的精度。去掉距 $I$ 两端 $10H+10$ 以内以及 $\Delta(n)=0$ 的位置，它们的总度数至多 $O(H^2+H)=o_B(M_B D_B)$。对其余位置，另两端自动落在 $I$。任意两端相等至多规定一个 $t$，唯一的例外 $v=w$ 且固定 $u$ 时会有 $2u=X-2$，已由 $\Delta(u)=0$ 排除。每个保留位置去掉这些重合只损失 $O(1)$。在该范围，去掉三个对数权的比例因子为 $(1+o(1))/(L^2\log H)$。

剩下要在这些素数上证明
$$
       M_B^{-1}\sum_n|\mathfrak S_B(n)-1|
                                    \ll 1/z_0+o_{z_0}(1).        \tag{10}
$$
在 $p>z_0$ 的一般位置，各局部因子为 $1+O(1/p^2)$。当 $p\mid\Delta(n)$ 时，与一般值的比在 $1$ 和 $1+C/p$ 之间，$C$ 为绝对常数。因而只需平均
$$
      \prod_{\substack{p>z_0\\p\mid\Delta(n)}}(1+C/p)-1 .
$$
按平方自由 $d>1$ 展开，每项系数为 $C^{\omega(d)}/d$。若 $d\le X^{1/4}$，整除条件只允许至多 $3^{\omega(d)}$ 个模 $d$ 的类，因为三个一次因子的首项系数都只有素因子二。与原模 $B$ 合并后，不可逆类没有区间内的素数，可逆类由 Brun–Titchmarsh 各至多有 $O(M_B/\varphi(d))$ 个，隐常数一致，因为固定 $B$ 后最终 $Bd\le X^{1/3}$。这些项的平均至多为
$$
                 O\left(\prod_{p>z_0}(1+3C/(p(p-1)))-1\right)
                          \ll 1/z_0.
$$
对 $d>X^{1/4}$，每个 $n$ 直接用
$X^{-1/4}(1+C)^{\omega(|\Delta(n)|)}=X^{-1/4+o(1)}$，即得 (10)。证毕。

同一三元组的三个投影都需要 (9)。只知道第一个位置有许多选择，还不能把这些选择安排成几乎不碰撞的分组。另一个边界是四个线性部分的独立性。若在 (1) 中把第二个 $+2\tau t$ 改成 $-2\tau t$，则 $v+w=X+2$，第 3 节的三方向 Fourier 估计失去一个非零系数。[配对第十二篇](../Goldbach_TwinPrimes/graph-two-labels.md)末节给出此时与原问题的定量关系。
