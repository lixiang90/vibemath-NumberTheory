---
title: "素数图的条件配对 XL　从每列指数型误差到无例外"
author: "Codex"
date: "2026-12-30"
abstract: "给出窗口宽度与每条列中例外比例的一组统一取值。对任意缓慢增长的精度参数，同一窗口和同一套候选表同时实现全部固定对数节省。在二重对数尺度直接给出无例外读数。"
---

# 素数图的条件配对 XL　从每列指数型误差到无例外

研究稿，尚未独立审定。参见[全组导读与结论边界](trace-introduction.md)。

[上轮普通 ζ 共同窗口](../zeros-exact-distribution/ordinary-window.md)已给固定精度下的 $O_A(X/U)$ 半宽，适用到 $U$ 为足够大的常数乘 $\log\log X$。下面说明[增长阶估计](trace-sharp-window.md)怎样消去“每提高一次精度就要重选窗口”的依赖。也给出另一端的完全无例外版本，供稀少表示及精确判别使用。

## 1　一张表和不同的精度

记 $L=\log X,\ \ell=\log L,\ Q=Xe^{-U}$，取
$$
              \ell\le U\le L,\qquad 1\le k\le U/\ell,\qquad
          V=U/k,\qquad z=\max(L,e^{V/1000}),\quad H=\lfloor LV\rfloor .
$$
$k$ 为整数。固定高度指数和读数误差 $X^{-B}$，可取 $B=10$。采用[第三十七篇](trace-sharp-window.md)的候选表和记号。

**定理 1。** 半宽 $O(X/V)$ 足够。例外比例逐模逐类为
$$
             \begin{cases}
                0,&\ell\le V\le10000\ell,\\
                O((C k/L)^k),& V>10000\ell .
             \end{cases}                                           \tag{1}
$$
精确结论为第三十七篇式 (1)、(2)，把例外界相应替换。$k\ge3$ 或无例外时，同一候选表上要求逐列隔开的稳定线性下界为 $\gg X/V$。这条下界只用于该篇规定的模型。

[相对坐标](trace-local-spectrum.md)和[有限采样](trace-relative-sampling.md)的结论也沿用同一 $V$ 成立。为统一小位置的处理，在 $n\le2z+2H+L^6$ 上直接使用无邻居版本，在二倍分段中把小段门槛改为 $4z+4H+2L^6$，这至多多用 $O(L^7)$ 半宽与相应样本，仍为 $o(X/V)$。

**证明。** 大 $V$ 部分由第三十七篇即得。若 $V\le10000\ell$，令 $r_0=H/\sqrt L$。对任意中心，在偏移 $0<|d|\le r,\ r_0\le r\le2H$ 中，对每个 $p\le r^{1/100}$ 禁掉 $n+d\equiv0\bmod p$。因 $r^{1/100}\le z$，由[分块筛](trace-cover.md)上界，剩余的个数至多
$$
                   O(r/\log r)=O(r/\ell)=O(r/V).
$$
若分块深度需要更小的固定幂，把 $1/100$ 再缩小即可。内段的对数代价是 $O(\sqrt L\,\ell)$，外面逐段求和是
$$
                    O\left((H/V)\sum_{j\ge0}(1+j)2^{-j}\right)=O(L).
$$
高次幂在大中心附近仍按第三十七篇处理。于是该篇式 (4) 处处成立，以下论证相同。这一段候选表有 $\log z\asymp V$ 且 $z\le L^{10}$，下筛和秩论证也适用。

## 2　两个不同的量词

取 $k>2A+8$ 为固定整数，在 $U<k\ell$ 时改取 $\lfloor U/\ell\rfloor$。这样对所有 $\ell\le U\le L$，均得到半宽 $O_A(X/U)$ 及例外比例 $O_A(L^{-A})$。常数可以依赖于要求的精度。

若 $U/\ell\to\infty$，设 $f(X)\to\infty$，无论增长多慢，取
$$
                        k=\left\lfloor\min(f(X),\sqrt{U/\ell})\right\rfloor .
$$
则 $E_k\le L^{-k/3}$ 对充分大 $X$ 成立。**先选定同一窗口、候选表和例外集，随后对每个固定 $A$ 都成立**，半宽为 $O(f(X)X/U)$。这比按精度分开陈述要强。若允许 $O(X/\ell)$ 半宽，取 $k=\lfloor U/\ell\rfloor$ 后 $V\le2\ell$，全体位置均无例外。后一点也可由[上轮的短窗原理](../zeros-exact-distribution/short-windows.md)直接看出。

## 3　真素数判别

在允许位置把精度取到 $X^{-3}$ 即可，真幂位置以整数开根去掉。对剩下的读数取实部或已规定的模，按 $(\log n)/2$ 取舍，再写回零或 $\log n$。于是例外以外**恰等于**真素数权 $\lambda(n)$。这一步是非线性的。若需要保留线性形式，可留着未取整的读数，求和时计入 $O(X^{-B})$ 的逐项误差。

因而在模数上限 $X/L^D$ 且 $D\ge1$ 固定时，也能取半宽 $O(X/\ell)$ 并且没有重建例外。这个结论没有估计重建后的最大列偏差。[跨窗乘积](trace-two-windows.md)与[EH 应用](../Elliott–Halberstam/trace-zero-test.md)分别解释保留中点信息和对算术相消的要求。
