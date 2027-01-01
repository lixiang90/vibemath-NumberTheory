---
title: "两个二层对象之间的三重乘积障碍"
author: "Codex"
date: "2027-01-01"
abstract: "用两条短列定义带作用次数的三重乘积，计算向二次包模比较的余核。证明全部偏离对角一格的高阶纯扩张均由这种障碍产生，并区分它与第三次循环商的核。"
---

# 两个二层对象之间的三重乘积障碍

[单边二层比较](period-derived.md)说明二次包 $Q$ 消除了一个端点为二层、另一个为零作用时的提升障碍。若两个端点都为二层，问题变成两个零乘积能否同时取相容的提升。下文直接用 Yoneda 列定义所需的三重乘积，不依赖微分分次增强的选择。

在 $\mathcal E=\mathsf{Mix}_D$ 中取零作用对象 $X,Z,W,Y$ 和两份一次类
$$
 a:\ 0\to Z\xrightarrow{i}E\xrightarrow{\pi}X\to0,\qquad
 b:\ 0\to Y\to F\xrightarrow{q}W\to0.
$$
固定 $p\ge1$。令 $\mathsf Q^p=Q_p\otimes\Lambda^pD^*$，用[一次乘积截面](mixed-products.md)把它看成纯端点扩张的一部分。记
$$
 T^p(b,a)=\{u\in\mathsf Q^p(Z,W):\ u a=0,\ b u=0\}.
 \tag{1}
$$
这里的零乘积既可在 $Q$ 中检验，又成立于原扩张群。

## 一、带作用次数的三重乘积

用[作用分次覆盖](mixed-diagonal.md)。记 $V[j]$ 为放在作用次数 $j$ 的零作用对象，方括号在这里不是导出移位。将 $X,Z,W,Y$ 分别放在
$$
                         0,\quad 1,\quad p+1,\quad p+2 .
$$
令 $E,F$ 保留相应两层的次数。取覆盖上界足够大，使所有对象满足“几何权加作用次数不超过上界”。在两个零作用端点之间，次数差为 $\ell$ 的覆盖扩张群就是原群的 $H^{n,\ell}$。确实，[忘分次函子的正合右伴随](mixed-diagonal.md)同样可在源放于 $j$ 时使用，缩放协变性给出特征值 $\lambda^{\ell}$。可把上界任意放大，所得识别不变。

把 $u$ 作为覆盖中的 $p$ 次类。由 $u a=0$，取
$\widetilde u\in\operatorname{Ext}^p(E,W[p+1])$ 限制到 $u$。由 $b u=0$，$b\widetilde u$ 来自 $X[0]$。取
$$
     \pi^*\tau=b\widetilde u,\qquad \tau\in H^{p+1,p+2}(X,Y).
 \tag{2}
$$
换 $\widetilde u$ 会给 $\tau$ 加上 $bH^{p,p+1}(X,W)$ 的项。固定 $\widetilde u$ 后，换 $\tau$ 会加上 $H^{p,p+1}(Z,Y)a$ 的项。故有线性映射
$$
 \langle b,-,a\rangle:T^p(b,a)\to
 \frac{H^{p+1,p+2}(X,Y)}
      {bH^{p,p+1}(X,W)+H^{p,p+1}(Z,Y)a}.
 \tag{3}
$$
线性来自在 (2) 中逐项相加。余类为零当且仅当可以改选 $\widetilde u$ 使 $b\widetilde u=0$，等价于 $u$ 可以先从 $Z$ 延到 $E$，又沿 $F\to W$ 提起。这给出三重 Massey 乘积的一种符号约定。

## 二、在模中为什么看不到它

**定理 1。** 在[二次包模环境](period-derived.md)中有
$$
          \operatorname{coker}\big(\iota_Q^p(E,F)\big)
                    \simeq\operatorname{im}\langle b,-,a\rangle .
 \tag{4}
$$

**证明。** 在 $H_Q^p(E,F)$ 上取 $q_*i^*$ 读到 $\mathsf Q^p(Z,W)$。像恰为 (1)。由长正合列，两个零乘积必要。反过来，在[分块余链公式 (3)](mixed-modules.md)中只把 $Z\to W$ 这一块填 $u$，其他块为零。其微分仅含 $bu$ 和带符号的 $ua$，所以是闭链。

映射 $q_*i^*$ 的核全能从原范畴提升。若 $z$ 在核中，则 $q_*z$ 来自 $H_Q^p(X,W)$ 中的 $v$。若直接要求 $v$ 沿 $F\to W$ 提起，会遇到一个额外条件。直接看分块余链。在零作用块之间微分为零，因而 $q_*i^*z=0$ 意味着代表的 $Z\to W$ 块本身为零。余下两块 $v:X\to W$、$w:Z\to Y$ 须满足
$$
                           b v=(-1)^p w a .
 \tag{5}
$$
一般不能要求二者分别为零。

在原范畴中用截面取 $s(v),s(w)$，则 (5) 仍成立。把 $s(v)$ 拉到 $E$ 后，左乘 $b$ 等于零，因为 $\pi^*a=0$。故能找到 $\xi\in\operatorname{Ext}^p(E,F)$ 使 $q_*\xi=\pi^*s(v)$。在模中由 $z$ 减去其像，剩余由 $H_Q^p(E,Y)$ 给出，后者由[单边定理](period-derived.md)全部提升。此处只需两项乘积相等，未要求 $v$ 本身可向 $F$ 提起。

最后检查原范畴在 $q_*i^*$ 处的像。在分次覆盖里存在提升时，忘记分次即得。反向，若原群中有一份提升，它限制并投影到的 $p$ 次纯扩张可能有非对角分量，但它的对角部分正为 $s(u)$。要选出这部分，将 $E$ 放在 $0,1$，对未分次的 $F$ 应用正合右伴随。所得对象是沿附加次数平移的 $F$ 的直和，边界处允许只留一层。取其中 $W$ 在 $p+1$、$Y$ 在 $p+2$ 的完整直和项。存在这一项是因为起初已取足够大的覆盖上界。其投影与 $F\to W$ 的右伴随相容。限制到 $Z[1]$ 并投影后，按次数差恰读出 $s(u)$。由 (2) 至 (3)，所得像正是三重乘积的核。这证明 (4)。$\square$

## 三、全部偏离一格的类

**定理 2。** 任意 $p\ge2$，任取 $\eta\in H^{p+1,p+2}(X,Y)$。存在一些 $Z,W,a,b,u$，使 $\eta$ 本身可取作 (2) 中的代表。特别当 $p=2$ 时，(3) 的分母为零，有
$$
 \begin{aligned}
 &H^{3,4}(X,Y)=0\quad\text{对所有零作用 }X,Y\\
 &\quad\Longleftrightarrow\quad
   \iota_Q^2(E,F)\text{ 对所有二层 }E,F\text{ 都是同构}.
 \end{aligned}
 \tag{6}
$$

**证明。** 在覆盖内写
$$
          \eta=\gamma\,\beta\,\alpha
$$
其中 $\alpha$ 是 $X[0]$ 到 $M$ 的一次类，$\beta$ 是 $M$ 到 $N$ 的 $p-1$ 次类，$\gamma$ 是 $N$ 到 $Y[p+2]$ 的一次类。记 $M_{\ge i}$ 为作用分次至少 $i$ 的稳定子对象，$N_{\le i}$ 为相应的低次商。用一次类的右上角矩阵，可把 $\alpha$ 的靶换成 $M_{\ge1}$ 并相应拉回 $\beta$。同理 $\gamma$ 可来自 $N_{\le p+1}$，相应推出 $\beta$。下文直接假定 $M=M_{\ge1}$、$N=N_{\le p+1}$。

取 $Z[1]=M_1$、$W[p+1]=N_{p+1}$，令 $a$ 为 $\alpha$ 向 $Z[1]$ 的推出，$b$ 为 $\gamma$ 向 $W[p+1]$ 的拉回。沿 $\pi:E\to X[0]$ 拉回 $\alpha$，它向 $Z[1]$ 的像为零。因此 $\pi^*\alpha$ 来自一个靶为 $M_{\ge2}$ 的一次类 $\alpha'$。再看 $\beta$ 在 $M_{\ge2}$ 上的限制。因为
$$
       \operatorname{Ext}^{p-1}(M_{\ge2},N_{\le p})=0 ,
$$
此限制来自某个靶为 $W[p+1]$ 的 $\beta'$。这里的消失由逐层长正合列和[分次差下界](mixed-diagonal.md)得到，任意两层的次数差至多 $p-2$。

于是 $\widetilde u=\beta'\alpha'$ 满足 $\pi^*\eta=b\widetilde u$。它在 $Z[1]$ 上的限制 $u$ 恰在对角次数，自动满足 (1)。这就是所求表示。$p=2$ 时由 $H^{2,3}=0$，(3) 没有不定项。结合定理 1 与二次比较的单射性即得 (6)。$\square$

**区别。** [标记例子的三阶核](period-kernel.md)位于 $H^{3,3}$，由 $Q_3\to R_3$ 引起。这里的 (6) 在 $Q$ 中已经发生，检查的是 $H^{3,4}$。两项没有相互推出的关系。

[二层端点](period-derived.md) · [第四辑导读](periods.md)
