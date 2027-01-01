---
title: "素数端的截断内积 V　按不同素因子之积截断的双线性主项"
author: "Codex"
date: "2027-01-01"
abstract: "用 Kloosterman 分式的双线性估计同时处理两个略越过平方根的截断。把重复素因子展开为平方满数修正，计算所有局部主项及素数端的低截断平均。"
---

# 素数端的截断内积 V　按不同素因子之积截断的双线性主项

为分开两个合数端的奇偶性，取
$$
       F_a(w)=\sum_{d\mid w}\mu(d)
                  (a\log\operatorname{rad}(w)-\log d)_+ .
$$
这里 $\operatorname{rad}(w)$ 是不同素因子的乘积。需要在略高于平方根和略低于平方根的位置同时计算两个这样的权。困难有两处。两个模数相乘可能超过区间长度，而截断本身随重复素因子移动。

取 $n\in(x,2x],\ m=h+\sigma n$，$m\in[x/2,5x/2]$，$\sigma=\pm1$，$h$ 为非零偶数，$|h|\le5x$。要求整个像区间都在上述范围。记 $L=\log(4x)$，取[前文](../Elliott–Halberstam/prime-window.md)的 $\mathfrak S(h)$，并定义有方向的双线性型
$$
          J(U,V)=\frac{1}{x\mathfrak S(h)}
              \sum_{\substack{x<n\le2x\\(n,h)=1}}U(n)V(m).
$$
因为 $(m,h)=(n,h)$，约化条件对两端相同。

**定理 1。** 固定 $\epsilon>0,\ A>0$。一致地有
$$
 \begin{aligned}
    J(F_a,F_b)&=1+O_{\epsilon,A}(L^{-A})
             &&(\epsilon\le a,b\le0.5005),\\
    J(F_a,\Lambda),\ J(\Lambda,F_a)&=1+O_{\epsilon,A}(L^{-A})
             &&(\epsilon\le a\le1/2-C_A(\log L)/L).                 \tag{1}
 \end{aligned}
$$
第二行取 $C_A$ 充分大，可依赖 $\epsilon$。第一行可同时有 $a,b>1/2$。第二行只需低截断。这里没有假设更高水平的素数分布定理。

## 1　短约数多项式的双线性求和

以下用 [Duke、Friedlander、Iwaniec 定理 2 式 (1.5)](https://www.math.ucla.edu/~wdduke/preprints/bilinear.pdf#page=2)。把这一定理用于哥德巴赫上两个约数多项式的做法，可参照 [Wakid 第 2 节式 (23) 的证明](https://hexagonmath.org/pdf/2612.07344v1#page=4)。先说明适合这里的未平滑区间、两种方向和任意整数约数的版本。

设 $P(n)=\sum_{d\mid n}p_d,\ Q(m)=\sum_{e\mid m}q_e$，系数绝对值为 $x^{o(1)}$，支撑在 $d,e\le x^{0.501}$。对 $(x,2x]$ 的任何子区间 $I$，有
$$
 \sum_{\substack{n\in I\\(n,h)=1}}P(n)Q(m)
   = |I|\frac{\varphi(|h|)}{|h|}
       \sum_{\substack{(de,h)=1\\(d,e)=1}}\frac{p_d q_e}{de}
                        +O(x^{1-\delta})                           \tag{2}
$$
其中 $\delta>0$ 绝对，对所用各族系数须有一致的 $o(1)$。

先要求 $(de,h)=(d,e)=1$，这是入选点的必要条件。再展开 $\mathbf1_{(n,h)=1}$，对 $l\mid h$ 带系数 $\mu(l)$。限制 $l\le x^{0.0005}$，更大 $l$ 的实际贡献为 $O(x^{1-0.0005+o(1)})$，因为每点两个约数和的绝对值均为 $x^{o(1)}$ 且 $\#\{l\mid h\}=x^{o(1)}$。相同的尾界适用于主项。

把 $\mathbf1_I$ 换成 $W(n/x)$，在区间两端各 $O(x^{1-\eta})$ 长度内过渡，$\eta=10^{-5}$。可用非负光滑核卷积，使 $\|W^{(j)}\|_\infty\ll_j x^{j\eta}$。实际和与预期主项的改动均为 $O(x^{1-\eta+o(1)})$。写 $n=ldv$，则 $v\equiv-\sigma(h/l)\bar d\bmod e$。令 $\mathrm e(z)=e^{2\pi iz}$，对该类用 Poisson 求和，得
$$
    \frac{x}{lde}\sum_{\nu\in\mathbb Z}
       \widehat W\left(\frac{\nu x}{lde}\right)
                    \mathrm e\left(\frac{-\nu\sigma(h/l)\bar d}{e}\right),
$$
其中 $\widehat W(y)=\int W(z)\mathrm e(-yz)\,dz$。零频给出 (2) 的主项。由 $lde/x\le x^{0.0025}$ 和任意多次分部积分，$|\nu|>x^{0.005}$ 部分在求和后仍有任意固定幂节约。

对余下非零频率，振幅为 $|\nu|^{-1}G(|\nu|x/(lde))$，$G(v)=v\widehat W(\pm v)$。在 $\log v$ 上傅里叶反演分开 $d$ 与 $e$。两次分部积分所需的变换绝对积分为 $O(x^{6\eta})$。确实 $j\le2$ 时
$$
        |(v\partial_v)^jG(v)|\ll x^{6\eta}\min(v,v^{-2})
$$
由小 $v$ 的直接界和大 $v$ 时对 $z^i W(z)$ 至多五次分部积分得到。分离后的纯虚幂不改变系数范数。

在 $d\asymp D,\ e\asymp E$ 上，所引定理给出的界为
$$
    \ll_\xi x^{o(1)}(DE)^{1/2}
       (|\nu h/l|+DE)^{3/8}(D+E)^{11/48+\xi}.
$$
分子为非零整数，负号用共轭处理。单独的模一或指标一可直接估计。取 $\xi$ 足够小，未计 $\xi$ 的指数至多
$$
       0.501+1.005\cdot3/8+0.501\cdot11/48+6\eta<0.993 .
$$
频率只再花费调和和，约数 $l$ 及二倍段数为 $x^{o(1)}$。这证明 (2)，例如可用 $\delta=\eta/3$。论证未要求 $|h|$ 与 $x$ 同阶。

## 2　用平方满数展开重复因子修正

写 $j(v)=v/\operatorname{rad}(v)$。对任意函数 $f$，有
$$
     f(j(w))=\sum_{k\mid w}\sum_{v\mid k}\mu(k/v) f(j(v)).          \tag{3}
$$
若 $k$ 有某个素因子只出现一次，内和按有无该素因子配对为零。故只需平方满数 $k$，即每个出现的素因子次数至少为二，包括一。取
$$
       f(j)=(a\log(w/j)-\log d)_+
$$
时 (3) 逐点成立，$w,d$ 在这一步固定。

给定所需的误差 $L^{-A}$，先取 $K=L^B$，$B$ 充分大。含有平方满约数 $k>K$ 的 $w$ 至多 $O(xK^{-1/2})$ 个。因为平方满数可写成 $s^2 t^3$，其中 $t$ 平方自由，故到 $Y$ 只有 $O(\sqrt Y)$ 个。删去 (3) 中 $k>K$ 的项，对两端总和的影响为 $O(xL^{-A-5})$。具体地，单端原权及截断的展开均 $\ll L\tau(w)^3$。由 Cauchy 以及 $\sum_{w\le 4x}\tau(w)^j\ll_j x L^{O_j(1)}$ 的固定次矩，例外集节约 $K^{-1/4}$，足以支付全部损失。

再把 $n$ 所在区间切成 $O(L^M)$ 个长度至多 $x/L^M$ 的小区间。每段用代表值 $w_0$ 替换 $\log w$ 中的 $w$。由正部函数的 Lipschitz 界，逐点改动至多 $O(L^{-M}\tau(w)^3)$。在取 $M$ 足够大后，按同样的矩估计吸收。每段的约数条件为
$$
      [k,d]_{\rm lcm}\mid w,\quad k\le K,\quad
      d\le (w_0/j(v))^a .
$$
故模数 $\le x^{0.501}$，系数是至多固定约数幂乘 $O(L)$，满足 (2)。多段相加仍有幂节约。

## 3　双线性主项的计算

固定左右的平方满数 $k,l$ 及 $v\mid k,\ v'\mid l$，记
$$
       Y=(n_0/j(v))^a,\qquad Z=(m_0/j(v'))^b .
$$
它们均至少为 $x^{\epsilon/2}$。只有 $(kl,h)=(k,l)=1$ 时主项非零。由 (2)，除去区间长度与 $\varphi(|h|)/|h|$ 的主项系数，等于下列二变量 Dirichlet 级数的系数对 $\log_+(Y/d)\log_+(Z/e)$ 的和，其中 $\log_+y=(\log y)_+$，
$$
  \begin{aligned}
  &\sum_{\substack{D=[k,d]_{\rm lcm},\ E=[l,e]_{\rm lcm}\\
                   (DE,h)=(D,E)=1}}
        \frac{\mu(d)\mu(e)}{DE\,d^s e^t}\\
  &\quad=\frac1{kl}
    \prod_{p\mid k}(1-p^{-s})\prod_{p\mid l}(1-p^{-t})
    \prod_{p\nmid hkl}(1-p^{-1-s}-p^{-1-t}).                        \tag{4}
  \end{aligned}
$$
左侧对 $d,e$ 求和，$D,E$ 由它们确定。$p\mid k$ 时，$p\mid d$ 不再增加模数，$p\mid e$ 则被禁止，因而得到 $1-p^{-s}$。这正是重复因子修正的消失机制。

将 (4) 写为 $A_{kl}(s,t)/(\zeta(1+s)\zeta(1+t))$。用
$$
   \sum_{d\le y}\frac{\mu(d)}d\log(y/d)=1+O_D((1+\log y)^{-D})
                     \qquad(y\ge1)
$$
及卷积可将所求系数换成 $A_{kl}(0,0)$，误差对任意 $D$ 为 $O_{\epsilon,B,D}(L^{-D})$。给出一致性细节。对 $\theta=1/\log L$，余因子以两指标乘积的 $\theta$ 次幂加权的绝对系数和至多
$$
      \ll \frac{1}{kl}
       \prod_{p\mid hkl}(1-p^{-1+\theta})^{-2}
       \prod_{p\mid kl}(1+p^\theta)
                             \ll_B L^{O_B(1)} .
$$
其余局部因子的线性项相消，增量为 $O(p^{-2+2\theta})$。首乘积按[主项估计](../Elliott–Halberstam/signed-local.md)第 1 节控制，第二乘积用 $kl\le L^{2B}$。卷积指标任一超过 $x^{\epsilon/4}$ 即有因子 $x^{-\epsilon\theta/4}$，否则用上面的一维公式并预留任意对数节约。这也允许将误差对所有 $k,l,v,v'$ 相加。

只要 $kl>1$ 就有 $A_{kl}(0,0)=0$。唯一留下 $k=l=1$。乘回约化密度，其值为
$$
  \frac{\varphi(|h|)}{|h|}
        \prod_{p\mid h}(1-1/p)^{-2}
        \prod_{p\nmid h}(1-2/p)(1-1/p)^{-2}=\mathfrak S(h).
$$
在所有区间上相加即得 (1) 第一行。

## 4　一个素数端

同样使用 (3)，先取 $B,M$，再按所需的模数余量选择 $C_A$。素数端若不与 $h$ 互素，只可能是底数整除 $h$ 的真素数或素数幂，这些点即使用约数幂平凡界也只贡献 $x^{o(1)}$。当 $D=[k,d]_{\rm lcm}$ 与 $h$ 互素时，$D\mid w$ 使素数端落在模 $D$ 的一个可逆类。否则在约化条件下无点。对每段使用[经典 Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)。模数至多 $K(4x)^a$，可使其小于 $\sqrt x$ 除以所需的固定对数幂。固定约数幂由 Cauchy、每类的平凡界和约数函数矩吸收。段数及所需对数节约预先固定。

于是把主项中的 $1/D$ 换为 $1/\varphi(D)$，无须另乘约化密度。对 $(k,h)=1$，相应单变量级数是
$$
     \frac1{\varphi(k)}\prod_{p\mid k}(1-p^{-s})
                       \prod_{p\nmid hk}(1-p^{-s}/(p-1)).
$$
同第 3 节，分离 $1/\zeta(1+s)$ 后只留 $k=1$，值为 $\mathfrak S(h)$，两个方向相同。这就证明了 (1)。

第一行利用的是任意系数的双线性和。将其中一端换成素数时没有同样的任意系数分解。[双端奇偶交数](../Goldbach_TwinPrimes/prime-joint.md)会组合两次第一行的计算，使第二行只用在较低的截断。
