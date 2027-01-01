---
title: "素数的带符号模数平均　平方根两侧的上确界与短区间积分"
author: "Codex"
date: "2027-01-01"
abstract: "控制每个固定目标的带符号前缀，得到有界的归一化最大平方和。在对数长度为对数小幂的区间上给出积分节约，把一类截断对数权的渐近式延伸到平方根之上。"
---

# 素数的带符号模数平均　平方根两侧的上确界与短区间积分

在[上一组的最大平方和](signed-maximal.md)中，若直接使用素数对数权，右侧是 $O(\log x)$。这里把这个损失替换为截距的局部因子。还将证明在平方根以上一个随 $x$ 增长的范围内，带一个对数的检验有主项精度的节约。

## 1　逐目标的读数

令 $n\in(x,2x],\ m=h+\sigma n,\ \sigma=\pm1$，其中 $h$ 为非零偶数，$|h|\le5x$，两端均在 $[x/2,5x/2]$ 内。固定一端为 $u\in J$，另一端记作 $w$，则 $u=t+\sigma w$，$t=h$ 或 $-\sigma h$。记 $T=4x,\ L=\log T$，
$$
 \begin{aligned}
  \mathfrak S(h)&=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
         \prod_{p\mid h,\ p>2}\frac{p-1}{p-2},\\
  \Delta_q(F)&=\sum_{u\in J,\ u\equiv t\bmod q}F(u)
             -\frac1{\varphi(q/b)}\sum_{u\in J,\ (u,q)=b}F(u),
                              \qquad b=(t,q),\\
  \mathcal P_F(r)&=\frac1x\sum_{q\le r}\mu(q)\Delta_q(F),
      \qquad \mathcal B_i=[e^i,e^{i+1}]\cap[1,T]\quad(0\le i\le L).
 \end{aligned}
$$
段编号取整数。由逐素数比较，$\mathfrak S(h)\asymp\mathcal H(h)=|h|/\varphi(|h|)$。取 $\Theta(u)=\mathbf1_{u\ {\rm prime}}\log u$，或取[上一组第 2 节](../算术张量几何与合成算术上同调/signed-identity.md)的非负合数权 $C=W-\Theta$。$W$ 是 $\log u$ 乘以筛限 $x^{1/10}$ 的 Selberg 平方。

**定理 1。** 对 $F=\Theta,C$，有
$$
  \boxed{\displaystyle
        \sum_{0\le i\le L}\sup_{r\in\mathcal B_i}
                          |\mathcal P_F(r)|^2\ll\mathfrak S(h).}     \tag{1}
$$
并且设 $0\le s_0\le L,\ H=1+\min(s_0,L-s_0)$。对 $|s-s_0|\le K H^{1/20},\ s\in[0,L]$，
$$
                 |\mathcal P_F(e^s)|\ll_K \mathfrak S(h)H^{-1/40}.  \tag{2}
$$
在此范围中任一区间 $I$ 上，
$$
   \left|\int_I\mathcal P_F(e^s)\,ds\right|
         \ll_K\mathfrak S(h) H^{-1/40}\sqrt{1+|I|}.                \tag{3}
$$
两端交换后取平均也成立。这里先固定 $h$，所有界都允许随 $x$ 改变这个目标。特别地，对 $\epsilon>0$，存在子段 $(a,b]\subset\mathcal B_i$ 使
$$
       \left|\sum_{a<q\le b}\mu(q)\Delta_q(F)\right|
                          >\epsilon x\mathfrak S(h)
$$
的编号至多 $O(1/(\epsilon^2\mathfrak S(h)))$ 个。由 (2)，固定 $\epsilon$ 时这样的子段只能在端部出现，小模数端还可用经典分布定理排除。

## 2　证明及更一般的素数权

设 $D_r(w)=\sum_{q\mid w,\ q\le r}\mu(q)$。若 $G$ 支撑在素数上，则有
$$
 \sum_i\sup_{r\in\mathcal B_i}
   \left|\frac1x\sum_{u\in J}G(u)D_r(w)\right|^2
                 \ll \frac{\mathfrak S(h)}{xL}\sum_{u\in J}|G(u)|^2. \tag{4}
$$
在每段选取一个使绝对值最大的 $r_i$，按段编号奇偶分组。同组 $\log r_i$ 的间距至少为一，故对[素数端的内积界](../算术张量几何与合成算术上同调/prime-restriction.md)取对偶即得。这里尚未减去参考类。取 $G=\Theta$，则 $\sum|G|^2\ll xL$。

当 $r\ge x^{1/4}$ 时，[带符号的类平均](signed-local.md)第 1 节给出
$$
          \mathcal P_\Theta(r)=
           \frac1x\sum_{u\in J}\Theta(u)D_r(w)+O_A(L^{-A})          \tag{5}
$$
对每个固定 $A>0$ 成立。当 $r\le x^{1/4}$ 时，$\mathcal P_\Theta(r)\ll_A L^{-A}$ 由素数的 Bombieri–Vinogradov 定理给出。非互素类只能读到素数 $b$ 本身。故 (1) 成立。把 (5) 代入[支撑估计 (5)、(6)](../算术张量几何与合成算术上同调/prime-support.md)，取预先固定的积分区间，得 (2)、(3)。跨越 $x^{1/4}$ 时分开即可。

对于 $C$，只需 $\mathcal P_W(r)\ll_A L^{-A}$ 在所有 $r$ 上一致成立。把筛平方展开成 $d\mid u,\ d\le x^{1/5}$ 的权，其系数的上界及变差均 $\ll L\tau(d)^2$。当 $r\le x^{1/2}$，固定 $d,q$ 的类计数主项相同，计数误差总量至多 $x^{7/10}L^{O(1)}$。当 $r>x^{1/2}$，参考类由 [类平均估计第 1 节](signed-local.md)控制。实际项改用
$$
         D_r(w)=-\sum_{v\mid w,\ v<w/r}\mu(w/v).
$$
对每个 $v\le 4\sqrt x$，另一个因子长度参数为 $x/v\gg\sqrt x$，所需模数 $d\le x^{1/5}$ 处在其平方根以内并有固定幂余量。用[同文第 2 节式 (2) 及任意模数推广](signed-local.md)，先对 $d/(d,v)$ 求和，再对 $(d,v)\mid v$ 求和。损失的约数幂及 $\sum_{v\le4\sqrt x}\tau(v)^{O(1)}/v$ 可由任意对数节约吸收。于是 $\mathcal P_C=-\mathcal P_\Theta+O_A(L^{-A})$，定理得证。

## 3　跨越平方根的对数权

**推论 2。** 任给固定 $K>0$，当 $1\le Y\le\sqrt x\exp(KL^{1/25})$，有
$$
   \boxed{\displaystyle
    \frac1x\sum_{q\le Y}\mu(q)\log(Y/q)\Delta_q(F)
                    \ll_K \mathfrak S(h)L^{-1/200}.}                \tag{6}
$$
若再有 $Y\ge x^{1/4}$，则
$$
 \frac1x\sum_{u\in J}\Theta(u)
       \sum_{q\mid w,\ q\le Y}\mu(q)\log(Y/q)
        =\mathfrak S(h)\big(1+O_K(L^{-1/200})\big).                 \tag{7}
$$

**证明。** 式 (6) 左端是 $\int_0^{\log Y}\mathcal P_F(e^s)\,ds$。先取 $Q_0=\sqrt x/L^{B_0}$，$B_0$ 充分大。一直到 $Q_0$ 的素数前缀由[经典 Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)控制为 $O(L^{-4})$，$C$ 同理。从 $\log Q_0$ 到 $\log Y$ 若有剩余，长度为 $O_K(L^{1/25})$，中心的 $H\asymp L$。代入 (3)，指数为 $-1/40+1/50=-1/200$。最后由[类平均公式 (1)](signed-local.md)，对 $F=\Theta$ 加回参考项为 $x\mathfrak S(h)+O_A(xL^{-A})$，即得 (7)。

这里的对数权在 $Y$ 附近趋于零。不能从 (6) 直接推得把所有模数改用 $\log(T/q)$ 的同样结论，额外项为 $\log(T/Y)\mathcal P_F(Y)$。

## 4　与 EH 及配对常数的距离

取 $Y=T$，(7) 中的内和会变为 $\Lambda(w)$，此时归一化后的主项问题正是[素数对问题](../Goldbach_TwinPrimes/prime-center.md)。目前的区间没有到那里。对固定的 $\theta>1/2$，$\sqrt x\exp(KL^{1/25})<x^\theta$ 最终总成立。

还可以定量看出 (1) 到 (3) 留下了什么自由。设 $\psi$ 是支撑在 $(0.6,0.9)$ 的光滑函数，积分为一。抽象函数
$$
         f_x(s)=\frac{\mathfrak S(h)}L\,\psi(s/L)
$$
满足上述三种界和 (6) 的低端条件。其单位段最大平方和仅 $O(\mathfrak S(h)^2/L)$，全区间积分却恰为 $\mathfrak S(h)$。这里用 $\mathfrak S(h)\ll\log(2L)$。这只是对估计强度的检验，未构造实际素数偏差的反例。

EH 要求在逐模数取绝对值并允许逐模选择可逆类之后仍有很强的节约。本文固定同一个目标，保留 Möbius 符号，在求和之后取绝对值。式 (6) 没有给出 EH 所需的分布水平。
