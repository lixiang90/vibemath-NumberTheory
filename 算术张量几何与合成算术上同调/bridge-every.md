---
title: "奇偶偏差与联合交数 V　用三角反演处理每个尺度的差二"
author: "Codex"
date: "2027-01-01"
abstract: "在 OpenAI 普通两点相关预印本的谱估计下，把素因子计数放进测试向量。放大两端时，附加因子使两边的计数同时平移。所得方程可按总次数反演，给出固定差二在每个充分大尺度的合数交数估计。单列增长参数的补充论证。"
---

# 奇偶偏差与联合交数 V　用三角反演处理每个尺度的差二

[第三篇](bridge-correlation.md)使用 Tao–Teräväinen 的定量相关，在一组对数意义下几乎所有尺度上工作。本篇给出另一条推导，目标是去掉尺度例外。两篇使用的外部输入不同。

**依据与审定范围。** 本文以 OpenAI 2026 年 9 月 24 日预印本 [Ordinary two-point correlations of multiplicative functions，第一部分](https://github.com/openai/math/tree/main/preprints/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026) 的有限分布、删边及谱估计为输入，下称原文，另有 [PDF](https://mathcommunity.github.io/oai-math-revised/papers/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf)。原文定量主定理处理固定仿射式上的 Liouville 函数。定性主定理未给随尺度改变的乘法函数所需的速度。因此须回到原文第 2 至 8 节的证明。以下推导不复证其高阶迹估计，亦未经独立审定。第 1 至 5 节只需原文的固定参数范围。第 6 节给出本稿对增长参数的额外核对，不能把该一致性直接归于原文的定理陈述。

## 1　要估计的量

取前缀长度 $Y\to\infty$。令 $R\ge4$ 固定，$z=e^\ell$，$1<\ell\le 2(\log Y)^a$。对 $[z,z^R)$ 的素数作固定有限数目的不交分组，记 $c(n)$ 为各组素因子个数向量，**按重数计**。令
$$
       f_i(n)=\lambda(n)R_z(n)\mathbf1_{c(n)=i}
$$
其中 $i$ 是固定非负整数向量，$\lambda=(-1)^\Omega$。给定正整数 $h,l$ 和剩余类 $b\bmod l$，记
$$
 F_{ik}(Y)=\frac1Y\sum_{\substack{n\le Y\\n\equiv b\bmod l}}
   \frac{f_i(n)f_k(n+h)+f_k(n)f_i(n+h)}2 .                           \tag{1}
$$
下标有负坐标时取零。改变前缀长度时先保持函数、位移和剩余类不变。

**命题 1。** 在上述谱输入下，存在绝对常数 $\xi>0$，取 $0<a<\xi/8$，对每个固定 $h,l$，每一组固定 $i,k$ 有
$$
                     |F_{ik}(Y)|\ll_{R,i,k,h,l}(\log Y)^{-2\xi}.    \tag{2}
$$
常数允许依赖分组数，对分组位置一致。特别地，这给出任一固定有限实线性组合与自身的平移相关界。这里只断言对称组合，矩阵的无向性不会给出任一指定方向的混合相关。

## 2　原谱估计实际控制的测试向量

以下把原文参数 $X,L$ 分别改记为 $Y,\mathcal L$。按原文第 2、8.4 节的次序选定绝对常数 $A\ge1000,W\ge10$，令
$$
 \mathcal L=(\log Y)^{1/A},\quad \kappa=\frac{1}{1200W},\quad
 J=\lfloor\kappa\log\mathcal L\rfloor,\quad
 \eta=e^{-J},\quad K=e^{4J},\quad \xi=\kappa/(4A).
$$
用原文的素数集合 $P_1,\ldots,P_J,Q$。前者的素数均至少为 $\exp(\mathcal L^{0.995})$，各取一个素数相乘为 $d$，令 $V_*=\sum_d1/d$。$Q$ 是不超过 $\exp(\mathcal L)$ 且不等于 $1\bmod5$ 的素数，排除 $hl$ 的素因子。两类素数互不相交，均与 $hl$ 互素。令 $q$ 遍历由 $Q$ 组成的平方自由数，
$$
 u(q)=4^{\omega(q)},\quad S=\sum_q u(q)/q,\qquad
 w(n)=\sum_{q\mid n,\ q\text{ 如上}}u(q).
$$
在 $\omega(q)\le100\log\mathcal L$ 下，按 $j\eta\le\log(dq)<(j+1)\eta$ 分箱，$0\le j\eta\le100\mathcal L$，记为 $\mathcal S_j$，$Y_j=Ye^{j\eta}$。

对任意实函数 $|f|\le1$，定义
$$
 \begin{aligned}
 C_j(f)=\frac1{Y_j}\sum_{n\le Y_j}\sum_{(d,q)\in\mathcal S_j}
  &u(q)\mathbf1_{q\mid n}\mathbf1_{n\equiv bqd\bmod l}\\
  &{}\cdot\prod_{p\mid d}(\mathbf1_{p\mid n}-1/p)\, f(n)f(n+hqd).
 \end{aligned}
$$
原文的证明在使用短指数和之前给出以下**中心化二次型**估计，
$$
                    \sum_j |C_j(f)|\ll_{h,l} SV_* e^{-J}.           \tag{3}
$$
说明这一提取为何成立。原文 [Lemma 4.6](https://mathcommunity.github.io/oai-math-revised/papers/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf#page=19) 的删边代价先逐项取绝对值，故对 $f$ 原样适用。在 [Proposition 8.3 及 8.4](https://mathcommunity.github.io/oai-math-revised/papers/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf#page=41) 中矩阵与被测试的函数无关。把向量中的 $\lambda(n)$ 改成 $f(n)$，截断后的平方范数平均仍至多为 $2MS$，$M=\lceil e^{103\mathcal L}\rceil$。确定性行界和端点丢失只用 $|f|\le1$。因此每箱删边后的绝对值仍为
$$
           O\big(S K(C_3\sqrt W)^J/\mathcal L+e^{-\mathcal L}\big).
$$
对 $O(\mathcal L/\eta)$ 箱求和，用 $V_*\ge W^J$、$e^5 C_3/\sqrt W\le e^{-1}$，加上原文的总删边界即得 (3)。这一步不能推出未经中心化的任意有界函数相关小。下文才使用 $f_i$ 的算术结构。

把 $f(n)f(n+hqd)$ 换成 (1) 中相应的对称配对，记为 $C_j(i,k)$。取 $(f_i+f_k)/2$ 和 $(f_i-f_k)/2$ 的二次型作差即可对它使用 (3)。

## 3　去中心化的误差

要把原文的短指数和论证用于 $f_i$。对任意
$$
  \tfrac12 e^{\mathcal L^{0.995}}\le D\le e^{2\mathcal L},
      \qquad Z\ge \exp(\mathcal L^A/2),
$$
其中 $D$ 取整数，有
$$
 \sup_\theta\sum_{v\le Z}
    \left|\sum_{m=1}^D f_i(v+m)e(\theta m)\right|
                           \ll_R ZD\mathcal L^{-0.8}.                \tag{4}
$$
先用圆环上的 Fourier 积分抽取精确计数 $i$。被积的完全乘法函数为
$$
         g(n)=R_z(n)\lambda(n)e(\alpha\cdot c(n)),\qquad
                         e(t)=\exp(2\pi i t).
$$
写 $g=\lambda*r$，则 $r(p^j)=g(p)^{j-1}(g(p)+1)$ 于 $j\ge1$，按 $0^0=1$ 约定。故 $r$ 只含 $p<z^R$ 的素因子，且
$$
 \sum_b |r(b)|/b\ll_R(1+\ell)^2,\qquad
 \sum_{b>\sqrt D}|r(b)|/b\ll_R
      (1+\ell)^{O(1)}
         \exp\left(-\frac{\log D}{2R\ell}\right).
$$
第一式用 $\prod_{p<z^R}(1+2/(p-1))$，第二式给每项加上 $(b/\sqrt D)^{1/(R\ell)}$ 再作 Euler 乘积。大 $b$ 在 (4) 中只损失这个尾和乘 $O(ZD)$，因为每个整数被至多 $D$ 个窗口覆盖。

当 $b\le\sqrt D$，对 $v$ 按 $b$ 分余数，内层写成 $\lambda$ 在长度 $\lfloor D/b\rfloor$ 或 $\lceil D/b\rceil$ 的连续窗口上的指数和，频率 $b\theta$。每种余数的起点连续。由 [Matomäki–Radziwiłł–Tao 定理 1.3](https://arxiv.org/pdf/1503.05121#page=3)，对这些余数求和得到
$$
      \ll \frac{ZD}{b}
       \left(\frac{\log\log D}{\log D}
                            +(\log Z)^{-1/700}\right).
$$
可在积分定理中将上端取 $2Z/b+2$，覆盖初末余数段。因 $Aa<\kappa/32$，乘 $(1+\ell)^2$ 后仍得 (4)。附加任一剩余类限制只须作加性角色展开，其系数绝对值和为一。

现展开中心化乘积，若有非空一些位置取 $-1/p$，记其素数之积为 $r_0$，令 $d'=d/r_0$。写 $n=qd'v$。若 $R_z(q)=0$，该项为零。否则，因 $d'$ 无小于 $z^R$ 的因子，两个 $f$ 的下标同时减去 $c(q)$，而 $\lambda(qd')^2=1$。在抽出 $u(q)/(qd')$ 和符号后，余项是以下形式及交换两函数后的平均，$Z=Y_j/(qd')$，
$$
 \frac1Z\sum_{v\le Z}\sum_{r_0}
    \frac{\mathbf1_{v\equiv b r_0\bmod l}}{r_0}
          f_{i-c(q)}(v) f_{k-c(q)}(v+hr_0).
$$
按照 $r_0\bmod l$ 及至多两个倍长区间 $[D,2D)$ 分开。令 $B(\theta)=\sum_{r_0}e(hr_0\theta)/r_0$ 为每片的和。[原文第 4.1 节](https://mathcommunity.github.io/oai-math-revised/papers/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf#page=13) 的粗整数 Fourier 界给出
$$
         \|B\|_\infty\ll\mathcal L^{-0.99},\qquad
            \int |B|^4\ll D^{-1}\mathcal L^{-3.96}.
$$
平移 $v$ 一至 $D$ 步取平均，首尾代价 $O(D/Z)$。用正交性写成 $B$ 与两个短和的乘积积分后除以 $ZD$，两个短和长度为 $D,(2h+1)D$。在 $|B|\le\mathcal L^{-1.05}$ 处用 Parseval 得 $O(\sqrt h\,\mathcal L^{-1.05})$。其余频率测度 $\ll D^{-1}\mathcal L^{0.24}$，用 (4) 和第二个短和的平凡界得 $O(h\mathcal L^{-1.55})$。因此合计所有非空位置、所有箱，误差不超过
$$
        O_R\left(SV_*\, l h\,2^J\eta^{-1}\mathcal L^{-1/20}\right). \tag{5}
$$
这里每箱的提取权之和至多 $S\prod_{i\notin I_0} V_i$，其中 $I_0$ 是取 $-1/p$ 的位置集合，$V_i=\sum_{p\in P_i}1/p\ge W$。故上界可用 $SV_*$。若一片非空，必有 $Z>Ye^{-\eta}r_0$，足以使用 (4)。

## 4　完整整除项的三角反演

把所有位置都取整除指标，令 $n=qdv$。同样有 $R_z(q)=1$ 的必要条件，原剩余类变成 $v\equiv b\bmod l$。令
$$
     B_s=\sum_j\sum_{\substack{(d,q)\in\mathcal S_j\\
                       R_z(q)=1,\ c(q)=s}}\frac{u(q)}{qd}.
$$
前缀 $Y_j/(qd)$ 介于 $Ye^{-\eta}$ 与 $Y$，可按有界性换回 $Y$，归一化损失至多 $O(SV_*(\eta+Y^{-1}))$。由 (3)、(5) 得
$$
       \left|\sum_{s\ge0}B_s F_{i-s,k-s}(Y)\right|
                          \ll_{R,h,l} SV_* e^{-J}.                   \tag{6}
$$
这是下三角方程。若把 $c(q)$ 忽略，主项就错了。

令 $S_y=\prod_{p\in Q,\ p\ge y}(1+4/p)$。有
$$
     B_0\ge\tfrac12 V_*S_{z^R},\qquad
     \sum_sB_s\le V_*S_z\ll_R V_*S_{z^R},\quad
     S/S_{z^R}\ll_R (1+\ell)^4.                                    \tag{7}
$$
第一式用原文第 2.2 节的选择法，但只在 $p\in Q,\ p\ge z^R$ 中按概率 $4/(p+4)$ 独立选取。删去小素数后 $\log q$ 与 $\omega(q)$ 的期望仍至多是 $4\mathcal L$ 与 $4\log\mathcal L$。因 $\log d\le2\mathcal L$，Markov 不等式保证一半以上的质量满足分箱条件。其余两式从素数倒数和直接得到。这里没有改变矩阵或删边规则，只在完整整除项中下界其中一部分。

将 (6) 除以 $B_0$。每个 $s\ne0$ 的有效项都使两端计数之和严格降低，且全部系数之和有固定上界。对 $|i|_1+|k|_1$ 归纳得
$$
        |F_{ik}(Y)|\ll_{R,i,k,h,l}(1+\ell)^4 e^{-J}.                \tag{8}
$$
因 $e^{-J}\ll(\log Y)^{-4\xi}$，这就证明了 (2)。此处只在固定有限计数范围使用归纳，不断言常数在增长的总次数下一致。

## 5　用于固定差二

**推论 2。** 在固定参数谱输入下，取 $0<a<\xi/8$，对每个固定非零偶数 $h$，[第三篇定理 1](bridge-correlation.md)的两个结论对每个充分大尺度成立。该篇第 5 节按 $\lambda$ 符号计不重复整数对的结论也如此。此处没有对数测度例外。

先说明双符号项。在第三篇的分格逼近中，直接把真实总数大于固定常数的表值置零，无须对计数取模。重复因子已在误差中处理，可按重数计。这样 $(L/\ell)D_R$ 的逼近是有限个 $f_i$ 的实线性组合。对同一组合的自相关用 (2) 于两个前缀之差，乘 $\ell^2/\mathfrak S(h)$ 仍趋零。$R_z\lambda$ 本身只需用空的标记集合，即不标记任何素数。形式上可将命题中的分组改为只标记 $[z,z^R)$ 的子集，(7) 第一式仍是下界，其他证明不变。负位移可交换两端，端点移位代价可忽略。以上适用于 $\sqrt X\le x\le X,\ \ell=(\log X)^a$，因为 $Y$ 与 $x$ 同阶。固定逼近后取极限，再让逼近误差趋零。

无符号项由第三篇的同余计数给出。还要验证只有一端带符号的项。记该端为 $K=(L/\ell)D_R$ 或 $R_z\lambda$。它的区间总和小于 $x$ 除以任意固定对数幂，前者见[第一篇 (7)](bridge-decomposition.md)，后者用同篇的 $\mu R_z$ 卷积和重复素因子界。两者对 $q\le x^{1/3}$ 也有任意对数节约的 Bombieri–Vinogradov 型绝对误差和。前者见[分布篇定理 1](../Elliott–Halberstam/bridge-level.md)，后者说明如下。

对平方自由的粗合数 $u$ 分出一个素因子 $p$，另写 $v=u/p>1$，则
$$
     R_z(u)\lambda(u)=
       \sum_{\substack{pv=u\\ p\ge z,\ p\text{ 为素数}\\v>1}}
                   \frac{-R_z(v)\lambda(v)}{1+\Omega(v)} .
$$
按同一分布篇把 $p,v$ 分盒，用素数段的 Siegel–Walfisz 性质和[卷积型分布定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)。素数另加负的素数指标。重复大素因子按该篇第 2 节处理即可。也可将 $K$ 按正负分成两项，各项有相同类型的误差和界，因合数时只须再限制 $\lambda(v)$ 的符号。

另一端无符号权若为 $(L/\ell)A_R$，按第三篇第 1 节的误差证明，可改成
$$
 R_z(m)\sum_{\substack{1<v<z^R,\ v\mid m\\
                 \mu^2(v)=1,\ R_z(v)=1}}\frac{\log v}{\ell}.
$$
若为 $R_z(m)$ 则只用 $v=1$、系数一。对各 $v$，固定 $v\mid m$ 后用水平 $x^{1/4}$ 的基本引理筛去 $m$ 的小素因子。用非负两部分分别作上下界。合并模数 $vd\le x^{1/3}$ 唯一，因 $d$ 只含小于 $z$ 的素数。跳过 $p\mid h$，互素质量可换成全质量，误差按[第二篇第 2 节](bridge-transfer.md)估计。两部分的筛主项相减后只剩 $K$ 的总和，基本引理误差因 $\log x/\ell\to\infty$ 有任意对数节约。用 $\sum_v1/\varphi(v)\ll_R1$ 即得所需的单符号小量。换端同理。由 $D_R^\pm=(A_R\pm D_R)/2$ 即得到四种交数。素数端点为 $O(x/L)$，在不带权的四种 $\lambda$ 计数中可删去。证毕。

对 $h=2$，将此推论代入[差二应用的引理 2](../Goldbach_TwinPrimes/bridge-twins.md)，可将该篇的条件比较从多数尺度改为每个满足相应分布小量的目标序列。特别地，若 $P\le0.64$ 在一条趋于无穷的序列上发生，沿此序列三种合数权中的最大指定类误差 $\mathcal H_5$ 至少为常数乘 $\mathcal U$。这依然没有证明该误差足够小。

## 6　若位移和模数一起增长

这一节与固定差二的推论分开。要对[每个短区间的偶数和](../Goldbach_TwinPrimes/bridge-goldbach.md)去掉例外尺度，所需的附加输入可准确表述为

> 在 $1\le h,l\le 2(\log Y)^\xi$ 时，(3) 对全部剩余类和实函数 $|f|\le1$ 一致成立。

**由这一输入推出的结论。** (5) 中 $lh\ll\mathcal L^{\kappa/2}$，因 $(2+\log 2+1/2)\kappa<1/20$，(5) 仍为 $O(SV_*e^{-J})$，故 (2) 在上述范围一致。对反射篇取 $\beta<\xi/2,\ a<\beta/4$，使用第 5 节的精确有限表逼近。在反射篇式 (4) 中，把 $u+j,u+k$ 中较小者作为首变量，两端是同一实函数，剩余类相应平移。对两个前缀用 (2)，相差 $O(H)$ 的区间端点也可直接删去。总界 $O(x(\log X)^{-2\xi})$ 足以支付式 (4) 中 $d\le(\log X)^\xi$ 需要的因子 $1/d$。故在上述一致输入下，反射篇定理 1 的例外尺度可取空集。每个短区间内的例外**偶数**仍然存在于上界中。

**对一致输入的核对。** 原文把 $h,l$ 固定。下面列出把原证明的参数放宽所需的检查，供独立审阅。这一推广只涉及原文中心化的图估计，未要求一般乘法函数的统一两点定理。

1. 在原文第 2 节，$hl\le 4\mathcal L^{\kappa/2}$ 远小于 $P_i$ 中最小的素数，故 $W\le V_i\le2W$ 不变。对 $Q$ 的正和上界可直接不排除 $hl$ 的素因子。原文第 3 节有限分布比较把 $l$ 作为单独坐标。编码误差中有 $2^{1-\lceil\mathcal L^{15}\rceil}(l+\sum p)$，取 $t=\lceil\mathcal L^{C_1}\rceil$ 个坐标的周期至多 $l e^{t\mathcal L}$。这两个界在 $A>C_1+20$ 下仍满足原阈值。剩余类的代表值不影响误差。
2. 原文第 4.2 节的辅助约数对数差的特征函数估计要作修正。去掉 $hl$ 的素因子，余弦和的损失至多 $2\sum_{p\mid hl}1/p=O(1+\log\log\mathcal L)$，由 $p\le hl$ 即得。因此特征函数在 $|t|\le2$ 的上界改为 $(\log\mathcal L)^{O(1)}(1+\mathcal L|t|)^{-6/5}$，二次集中界改为 $(\log\mathcal L)^{O(1)}/\mathcal L$。这只把第 4.3 节的 $2^J/K$ 项乘以 $(\log\mathcal L)^{O(1)}$，仍为 $O(e^{-J})$。稀有事件的二次矩上界可以用全部 $Q$ 候选素数。
3. 原文第 5 至 7 节中位移为 $\pm hqd$。控制素数取自 $P_i$，均不整除 $h$。余数坐标的平移及字的个数不随 $h$ 增加。第 6 节秩估计中需控制的非零整数上界 $2\lfloor\mathcal L\rfloor h e^{103\mathcal L+1}$ 仍为 $e^{O(\mathcal L)}$，可用同一素因子个数界。剩余类坐标在有限分布比较后独立于这些素数，作上界时仅使用指标至多为一。图中每个方向的辅助权行和由原来的截断保证，无需缩小 $Q$ 或改变迹估计的矩阵。
4. 原文第 8 节拼接区间的相对边界为 $h e^{100\mathcal L+1}/M$，乘固定多项式后仍为 $O(e^{-\mathcal L})$。以上检查保留了得到 (3) 的余量。

据此，本稿提出上述一致推广的证明。使用时可分别核对第 2 节的固定参数输入与本节的参数跟踪。即使暂不采用这项推广，反射篇依托 Tao–Teräväinen 的版本以及本篇的固定差二推导都不依赖它。
