---
title: "加法约束下的约数反射 LXXV　重复素因子的局部常数和层数的正态分布"
author: "Codex"
date: "2026-12-29"
abstract: "把不依赖奇偶性的部分写成两个乘积之差。用一个带标记的正项展开，在任意非零移动偶数和任意增长次数上取得相对渐近，并保留中心极限定理所需的素因子标记。"
---

# 加法约束下的约数反射 LXXV　重复素因子的局部常数和层数的正态分布

[第六十三篇](repeated-mass.md)给出独立的含大因子下界，所取层数是 $\log r$ 两侧固定比例的区间。现在要同时做三件事。算出不需要奇偶相消的那部分质量，把层数区间缩短到标准差尺度，并测量大因子离平方根多远。本篇建立带素因子标记的局部公式，[下一篇](edge-cap.md)专门控制平方根右侧，[第七十七篇](large-lipschitz.md)回到原来的整数次数和连续检验。

## 1　一个可能很小的质量

采用[第六十三篇](repeated-mass.md)的 $m=h+\sigma n$，$h\ne0$ 为偶数，$\sigma=\pm1$，$n\in I$，$H=|I|\asymp X$，$m,n\in[cX,CX]$，$\lambda(m)$ 只在素数处取 $\log m$。不对 $h$ 作平均。写
$$
 L=\log X,\qquad \ell=\log L,\qquad r\to\infty,\quad r\le L,
 \qquad w=\log r,\qquad r/(2L)\le s\le 2r/L.
$$
允许 $h$ 随 $X$ 变动，隐常数可依赖区间约束。按[第六十一篇](cycle-cover.md)，Poisson 抽样后，覆盖每个素数的指定标号且还碰到一份非指定标号的概率为
$$
 U_s(n)=G_s(n)-|F_s(n)|=
     \prod_{p\mid n}(1-p^{-s})
             \left(1-(n/\operatorname{rad}n)^{-s}\right).
$$
固定 $p\nmid h$，记 $b=p^{-s}$。在 $m$ 取素数的局部模型下，$e=\nu_p(n)$ 的概率为
$$
       \Pr(e=0)=\frac{p-2}{p-1},\qquad
       \Pr(e=j)=\frac1{p^j}\quad(j\ge1).
 \tag{1}
$$
这是 $\Pr(e\ge j)=1/\varphi(p^j)$ 的差。对 $p\mid h$ 令 $e=0$。模型在各处独立。设
$$
 \begin{aligned}
  g_p(s)&=1-\frac b{p-1},&
  q_p(s)&=\frac{p-2}{p-1}+\frac{1-b}{p-b},\\
  g_h(s)&=\prod_{p\nmid h} g_p(s),&
  q_h(s)&=\prod_{p\nmid h} q_p(s),\\
  m_h(s)&=g_h(s)-q_h(s),&
  d_h(s)&=m_h(s)/s .
 \end{aligned}\tag{2}
$$
这两个乘积是 $G_s,|F_s|$ 的模型均值。引入
$$
            z=\exp(L w^4/r),\qquad y=\exp(L/w^4),
       \qquad N(n)=\#\{p\mid n:z<p\le y\}.
$$
最终 $e^{\ell^4}\le z<y=X^{o(1)}$。记
$$
   \nu(D)=\frac{1}{H m_h(s)}
                 \sum_{n\in I}\lambda(m)U_s(n)\mathbf1_D(n)
$$
为有限正测度，也用 $\nu(f)$ 表示积分。$\omega,\Omega$ 分别计不同素因子及计重数的素因子。对实区间 $J$（可无界），令 $\gamma(J)$ 表示标准正态概率。设
$$
          Z_\omega=\frac{\omega(n)-w}{\sqrt w},\qquad
          Z_N=\frac{N(n)-w}{\sqrt w}.
$$

**定理 1。** 在上述全部范围，无条件地有
$$
  \boxed{\displaystyle
    \nu(1)=1+o(1),\qquad \nu(Z_\omega\in J)=\gamma(J)+o(1),\qquad
    \nu(\Omega-\omega)\ll1 .}
 \tag{3}
$$
$Z_N$ 也有相同的分布极限。令 $t_p=(\log p)/L$。在事件 $Z_\omega\in J$ 上积分，仍用原分母，记为 $\nu_J$。给 $0<\delta<a<1/2$ 和连续函数 $f$，有
$$
        \nu_J\left(\sum_{\substack{p\mid n\\\delta<t_p\le a}}
                       f(t_p)\right)
              =\gamma(J)\int_\delta^a f(t)\frac{dt}t+o(1).
 \tag{4}
$$
若 $2a<1/2$，对有序不同素数 $p,p'$ 和两个函数的积有相应的两个积分之积，仍然只乘一次 $\gamma(J)$。在 $|f(t)|\ll t$ 时下端可取零，两变量情形同理。

这里用的分母可能比 $H$ 小若干个对数幂。尤其不能只分别把两项乘积算到相对 $o(1)$ 再相减。

## 2　常数的大小和连续性

有
$$
 \begin{aligned}
  g_p-q_p&=\frac{(1-b)^2}{(p-1)(p-b)},&
  g_h(s)&=s C_h(s),\\
  d_h(s)&\asymp C_h(s)\sum_{p\nmid h}\frac{(1-p^{-s})^2}{p^2},
       & \left|s\frac{d}{ds}\log m_h(s)\right|&\ll1 .
 \end{aligned}\tag{5}
$$
$C_h$ 见[第六十五篇](harmonic-filter.md)，第二个等式直接乘该篇的局部因子即得。记 $\delta_p=(g_p-q_p)/g_p$，则
$m_h/g_h=1-\prod(1-\delta_p)$。因 $p\ge3$，$g_p,q_p\ge1/2$，$\sum\delta_p\ll1$，故右端与 $\sum\delta_p$ 同阶。又 $s(\log(1-b))'\le1$，$|s(\log(p-b))'|,|s(\log g_p)'|\ll1$，所以 $|s\delta'_p|\ll\delta_p$，结合第六十五篇的导数界得末式。由该篇 $C_h(s)\gg1$，以及 $[L,5L]$ 中 $\gg L/\ell$ 个素数不整除 $h$，得到可供下文用的粗界
$$
                           m_h(s)\gg L^{-5}.
 \tag{6}
$$
对固定 $h$，$s\downarrow0$ 时，
$$
         d_h(s)\sim\mathfrak S(h)s^2
             \sum_{p\nmid h}\frac{(\log p)^2}{(p-1)(p-2)} .
 \tag{7}
$$
事实上 $\delta_p/s^2$ 由常数乘 $(\log p)^2/p^2$ 控制，逐项取极限即可。

## 3　如何在相减之前筛选

先只保留 $p\le z$ 的局部函数，并把 $e$ 截在 $a_p=\lfloor\log z/\log p\rfloor$。对 $p\mid h$ 直接取局部因子为一。在 $p\nmid h$ 处记
$$
   A_p(0)=B_p(0)=1,\qquad
    A_p(e)=1-b,\quad B_p(e)=(1-b)b^{e-1}\quad(e\ge1).
$$
以下以 $\bar e=\min(e,a_p)$ 为自变量。定义 $\widetilde U$ 为两个截断乘积之差。把相减写成正项和
$$
        \widetilde U(n)=\sum_{p\le z,\ p\nmid h}
       (A_p-B_p)(\bar e_p)
        \prod_{\substack{l<p\\l\nmid h}} B_l(\bar e_l)
        \prod_{\substack{p<l\le z\\l\nmid h}} A_l(\bar e_l).
 \tag{8}
$$
下文称 $p$ 为标记。关键是 $A_p-B_p$ 从零开始非降，只从 $e\ge2$ 起有贡献。其他局部因子均从一开始非增。这使得每一项都能用正概率的方式筛选。

说明截断误差。对 $p>z$ 有
$$
         \sum_{p\mid n,\ p>z}p^{-s}\ll (r/w^4)e^{-w^4/2}.
$$
如果这些素数没有平方整除 $n$，只须乘一个与一相差 $O_A(w^{-A})$ 的因子，$A$ 任取。对 $p\le z$，若 $p\mid h$ 则 $p\mid n$ 与 $m$ 为素数不相容。改变幂次及丢失大平方因子的例外，均在某个 $p^j\mid n,\ j\ge2,\ p^j>z$ 上。因
$$
       \sum_{p^j>z,\ j\ge2}p^{-j}
              \le z^{-1/4}\sum_{p,\ j\ge2}p^{-3j/4}\ll z^{-1/4},
$$
实际 $\lambda$ 质量为 $O(XLz^{-1/4})$，可支付任意固定的 $L$ 的幂。在独立模型中也可用这个尾和，另有
$\sum_{p>z}p^{-1-s}\ll e^{-s\log z}/(s\log z)$，由素数上界及分部求和得到。模型中两个素数范围独立，故大素数部分的共同因子按相对误差处理。由 (6)，
$$
         \widetilde m:=\mathbb E_{\rm loc}\widetilde U
                        =(1+O_A(w^{-A}))m_h(s).
 \tag{9}
$$
实际比较同样先用截断权，恢复时用上面的逐点比值和小例外，毋须把 $O_A(w^{-A})$ 当成 $O_A(L^{-A})$。

## 4　带任意附加大素因子的平均

给定 $\eta>0$。令 $d$ 取所有平方自由、素因子大于 $z$ 的整数，$d\le X^{1/2-\eta}$，包括 $1$。记 $\kappa(d)=\mathbf1_{(d,h)=1}/\varphi(d)$。有
$$
 \sum_{n\in I,\ d\mid n}\lambda(m)\widetilde U(n)
     =H\widetilde m\,\kappa(d)(1+O_A(w^{-A}))+O(E_d),\qquad
                  \sum_d E_d\ll_{A,\eta}XL^{-A},\qquad E_d\ge0 .
 \tag{10}
$$
两种误差的精度可以独立选取。若 $(d,h)>1$，直接为零。其余情形作如下展开。

对 (8) 的标记，取非负增量
$$
       (A_p-B_p)(\bar e)=\sum_{2\le j\le a_p}c_{p,j}\mathbf1_{p^j\mid n},
         \qquad \sum c_{p,j}\le1.
$$
其他每个局部因子 $C_l$ 可写成
$1-\sum_{1\le j\le a_l}b_{l,j}\mathbf1_{l^j\mid n}$，其中 $b_{l,j}\ge0$，$\sum b_{l,j}\le1$。独立地以概率 $b_{l,j}$ 选择禁令 $l^j\nmid n$，剩余概率不加禁令。固定选择时每个 $l$ 只出现一次。分组按所选**幂** $l^j$ 落入
$$
             z^{2^{-i-1}}<l^j\le z^{2^{-i}},\qquad i=0,1,\ldots
$$
决定。组内禁令的模型概率之和有绝对上界，且通过概率有绝对正下界。对 $j=1$ 用 Mertens 估计，$j\ge2$ 用收敛的平方和，每一项至多为 $1/2$。

按[第六十二篇第 3 节](large-share.md)的分组容斥，每组取 $2k_i$ 阶上界和末阶误差，
$$
         k_i=\lfloor\sqrt{L/\log z}\rfloor+i .
$$
在模型内，末阶相对误差之和为 $O_A(w^{-A})$，因为 $k_0\asymp\sqrt r/w^2$，各组有阶乘分母。所有小模数（含标记）的对数总长至多
$\log z+\sum 2k_i 2^{-i}\log z=o(L)$。强制标记和 $d$ 后，各项的模数至多为 $X^{1/2-\eta/2}$，素数主项按 (1) 独立相乘。由 [Bombieri–Vinogradov 定理](https://kskedlaya.org/18.785/bombieri.pdf) 处理余项。确切地，固定最后的模数后，大于 $z$ 的素因子给出 $d$，标记的选择至多 $O(L)$ 种，指数由模数确定。固定标记和随机选择后，每个其余素数幂在容斥项里至多出现一次。末阶误差只多 $O(1+\ell)$ 个组的选择。对随机选择取期望不会增加该上界。因此绝对余项的总和只付固定对数幂，得到 (10)。

## 5　计数的正态极限及外部因子

对 $N$ 的每个固定阶乘矩展开，用 (10)，因为 $y^j=X^{o(1)}$ 对固定 $j$ 成立。归一化时先用 $\widetilde m$。各阶矩等于独立 Bernoulli 变量之和的相应矩，误差 $O_A(w^{-A})$，概率为 $\kappa(p)$，$z<p\le y$。确实模型中 $j$ 阶阶乘矩是 $O_j(w^j)$，(6) 允许在绝对余项中多取固定精度。其均值和方差都是
$$
                   \log\frac{\log y}{\log z}+O(1)
                              =w-8\log w+O(1).
$$
此处 $\sum_{p\mid h,\ p>z}1/p\ll L/z$。除以 $\sqrt w$ 后中心差趋零。独立模型的高阶累积量每一固定阶都是 $O_j(w)$，由各 Bernoulli 变量的对数生成函数在零点展开即得。故标准化的全部矩收敛到正态矩。正态分布由矩唯一确定，得到 $Z_N$ 的结论。由 (9) 和第 3 节的比较可恢复 $U_s$。

附加一个或两个在 (4) 内的素数时，先取固定 $\delta>0$。它们都大于 $y$，与原 $j$ 个素数不重合。取 $\eta$ 使 $a<1/2-2\eta$ 或 $2a<1/2-2\eta$。展开后仍可用 (10)，每个模数的有序重数只依赖 $j$。对非负的 $f$ 重复以上矩计算，极限各多乘一次
$\lim\sum\kappa(p)f(t_p)=\int_\delta^a f(t)\,dt/t$。重复的外部素数在乘积主项中只付 $O_f(\sum_{p>X^\delta}p^{-2})$。若积分为零，零阶矩已足够。一般函数分解为正负部即可。

## 6　从中段素数个数到实际层数

先证
$$
 \nu(\omega-N)\ll 1+\log w,\qquad
 \nu(\Omega-\omega)\ll1,\qquad
 \nu\left(\sum_{p\mid n}(\nu_p(n)-1)\log p\right)\ll1+\ell .
 \tag{11}
$$
最后一式保留了标记素数可能随目标增大的代价。

对 $p>y$ 到 $X^{1/4}$ 用 (10) 一次，得到不同因子数均值 $O(1+\log w)$，更大因子至多五个。对 $l\le z$，标记本身只计一次。其他素数若要求 $l\mid n$，可拿掉相应局部因子，换为 $(1-l^{-s})\mathbf1_{l\mid n}$ 作上界。第 4 节的证明多一个至多为 $z$ 的强制因子，模数重复数至多再乘 $O(L)$。原局部均值至少为 $1/2$，故相对代价至多常数乘
$$
          \sum_{l\le z}\frac{1-l^{-s}}l\ll 1+\log w ,
$$
按 $\log l\le 1/s$ 与否分段即得。对于非标记处的额外重数，强制 $l^j\mid n,\ 2\le j\le a_l$ 并去掉对应因子即可。代价 $\ll\sum_{l,j\ge2}l^{-j}\ll1$，即使再乘 $\log l$ 也收敛。高于截断的重复已由第 3 节处理。

在标记处，$(A_p-B_p)(e)\le(e-1)(1-b)^2$ 对 $e\ge2$ 成立。把 $(e-1)(A_p-B_p)(e)$ 以
$\sum_{j=2}^{a_p}(j-1)^2(1-b)^2\mathbf1_{p^j\mid n}$ 上控（此处 $e$ 已截断）。同一展开给局部代价 $\ll(1-b)^2/p^2$，由标记在 $e=2$ 的均值即可支付。因此第二式成立。加入 $\log p$ 时，$p$ 可随 $h$ 增大，不能直接用绝对常数。对 $p\le L^{12}$ 至多多付 $12\ell$，对其余标记用 $\sum_{j>L^{12}}(\log j)/j^2\ll L^{-12}(1+\ell)$ 和 (6)。这就给出 (11) 的最后一式，右端为 $o(L)$。

由第一式和 Markov 不等式，$Z_\omega-Z_N$ 依测度趋于零，故 (3) 成立。固定下端时 (4) 中的和有界，因此可替换相应的计数。若 $|f(t)|\ll t$，对 $p\le z$ 用 $(\log z)/L$ 乘以小因子个数均值，对 $z<p\le X^\delta$ 再用 (10)，总共为 $o(1)+O(\delta)$。两函数情形另一个和一致有界。这就允许 $\delta\downarrow0$，证明完成。
