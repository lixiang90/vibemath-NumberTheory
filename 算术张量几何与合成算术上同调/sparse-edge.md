---
title: "合数次数的稀疏检验 III　漏掉的振荡与临界误差"
author: "Codex"
date: "2026-12-31"
abstract: "给出两族有界正系数。第一族在取样公比过大时隐藏非奇偶振荡。第二族用 Laguerre 多项式给出临界误差的显式渐近式，说明把任意小常数改成一个固定正数就足以破坏系数唯一性。"
---

# 合数次数的稀疏检验 III　漏掉的振荡与临界误差

沿用[第二篇](sparse-sampling.md)的 $D(v)=\sum_{k\ge1}(c_k-1)b_k(v)$。本篇两种构造都可取 $1/2\le c_k\le3/2$，且都不满足 $c_k=1+\theta(-1)^k$。结论涉及数列反演。以下没有把这些系数认作某条实际整数直线的极限。

## 1　公比达到临界值

设 $v_n=Ve^{dn}$，$d\ge\pi$。取 $\tau=\pi/d,\ z=i\tau$，令
$$
        c_k=1+\delta\,\Im\frac{z^k}{A(z)V^z},
               \qquad 0<\delta\le |A(z)V^z|/2 .
$$
$\tau\le1$，故系数在所给范围。扰动每隔两项乘上 $-\tau^2$，并且头两项不能同时为零。它不可能是二周期列。由[第一篇定理 1](sparse-kernel.md)，
$$
       D(v)=\delta\sin\left(\tau\log(v/V)\right)+O_{d,V}(\delta/v).
$$
在全部 $v_n$ 上正弦项都为零，满足上一条定理的误差要求。在相邻两点的对数中点上，它则交替等于 $\pm\delta$。因此单条等比数列取样要保证第二篇的结论，公比上限 $e^\pi$ 不能包含端点。

## 2　在任意密的筛限上仍会漏掉的系数

**定理 1。** 对每个 $\beta>0$，存在上述非奇偶系数，在所有实 $v\ge2$ 上满足
$$
               |D(v)|\ll_\beta v^{-1}e^{\beta\sqrt{\log v}}.          \tag{1}
$$
并可要求 $c_1\ne c_3$。

取 $0<a\le1/2,\ 2\sqrt a\le\beta$，使用普通 Laguerre 多项式的有限和
$$
 L_k(a)=\sum_{j=0}^k\binom kj\frac{(-a)^j}{j!},\qquad
                  c_k=1+\delta(-1)^k L_k(a),\qquad
                  0<\delta\le e^{-a}/2 .
$$
直接算得 $L_1(a)-L_3(a)=2a-3a^2/2+a^3/6>0$。为核对界，令
$$
 J(x)=\frac1{2\pi}\int_{-\pi}^{\pi}e^{2i\sqrt x\cos\theta}\,d\theta
     =\sum_{j\ge0}\frac{(-x)^j}{(j!)^2}.
$$
展开两个指数 $e^{i\sqrt x e^{\pm i\theta}}$ 即得右式。于是
$$
       \int_0^\infty e^{-u}\frac{u^k}{k!}J(au)\,du
         =\sum_{j\ge0}\binom{k+j}j\frac{(-a)^j}{j!}
         =e^{-a} L_k(a).
$$
末式用 $\binom{k+j}j=\sum_r\binom kr\binom jr$。逐项绝对积分收敛。由 $|J|\le1$ 得 $|L_k(a)|\le e^a$。

## 3　偏差的确切主项

对任意 $r>0$，直接取常数项得到
$$
        \frac{D(v)}{\delta}
          =\frac1{2\pi}\int_{-\pi}^\pi
              \exp\left(\frac a r e^{-i\theta}\right)
                 F_{-1+r e^{i\theta}}(v)\,d\theta .                   \tag{2}
$$
确实，在 $(-1+r e^{i\theta})^k$ 中展开，保留下来的正是 $(-1)^k L_k(a)$。写 $t=\log v,\ r=\sqrt{a/t},\ U=\sqrt{at}$。由第一篇式 (1)，代入复参数主项后
$$
 \frac{D(v)}{\delta}
   =\frac{1}{2\pi v}\int_{-\pi}^\pi
        e^{2U\cos\theta}A(-1+r e^{i\theta})\,d\theta
              +O_a\left(v^{-2}\frac{e^{2U}}{\sqrt U}\right).
$$
误差使用同一积分，因为 $v^{r\cos\theta}=\exp(U\cos\theta)$。由 Gamma 的递推关系，$A'(-1)=-e^\gamma$。故积分中的 $A$ 为 $-e^\gamma r e^{i\theta}+O(r^2)$。对 $m=0,1$，
$$
 \frac1{2\pi}\int_{-\pi}^\pi e^{2U\cos\theta}e^{im\theta}\,d\theta
                 \sim\frac{e^{2U}}{2\sqrt{\pi U}} .
$$
这是令 $y=\sqrt U\theta$，用 $1-\cos\theta\gg\theta^2$ 作支配得到的高斯积分。合并给出
$$
 \boxed{\displaystyle D(v)\sim
      -\frac{\delta e^\gamma a^{1/4}}{2\sqrt\pi}\,
         \frac{\exp(2\sqrt{a\log v})}{v(\log v)^{3/4}} .}             \tag{3}
$$
这同时证明 (1) 与该构造的实际增长率。特别是即便要求 $D(v)=O_\epsilon(v^{-1+\epsilon})$ 对每个固定 $\epsilon>0$ 都成立，也不足以判定奇偶性。第二篇要求的是根号对数前的系数可以任意小，两者量级不同。

## 4　对检验设计的限制

两个反例可以分别使用。将容差保持在 $1/v$，第一例限制公比。即使拿到全部实参数，第二例也限制容差。第二篇和本篇共同给出的界限是某一类总量不等式对**非负系数列**的辨认能力。若加入带素数位置的更多读数，或加入真实配对必须满足的其他恒等式，需要重新分析。[复核稿](sparse-checks.md)列出可用整数核对的例子。
