---
title: "一族仿射三次五维簇的七维周期对象"
author: "Codex"
date: "2027-01-01"
abstract: "用五点吹起和两条二次方程，将三次五维簇的 H⁵(3) 识别为椭圆曲线与六个标记点的相对上同调。算出全部 de Rham–Betti 向量，并在轨道与一动机比较输入下算出周期超越次数。"
---

# 一族仿射三次五维簇的七维周期对象

[三次归约](period-cubic.md)中的首个维数是五。在这个维数中，以下一族既有非平凡的纯部分，也能有五个独立的点扩张。我们将直接算出其[单向量检验](period-vector.md)的答案。几何同构和向量结论均不使用算术张量曲线的周期泛性。

## 1. 从一条平面三次曲线写出五维簇

在 $k=\overline{\mathbf Q}$ 上取光滑平面三次曲线 $E$。选屈曲点 $O$ 为原点，取异于 $O$ 的五个互异点 $P_1,\ldots,P_5$，任意三个不共线。记 $Z=\{O,P_1,\ldots,P_5\}$。将平面在这五点吹起，得曲面 $S$。记直线拉回类为 $H$，例外曲线为 $D_i$。仍用 $E$ 表示严格变换。它是反典范曲线
$$
               E\sim 3H-\sum_i D_i.
$$
由[四次 del Pezzo 曲面的反典范嵌入](https://mathweb.ucsd.edu/~jmckerna/Teaching/13-14/Spring/203C/l_23.pdf#page=3)，$S$ 在 $\mathbf P^4$ 中是两个二次曲面的完全交，$E$ 是一个超平面截面。取此超平面为无穷远，得到
$$
 T=S\setminus E=\{f(x)=g(x)=0\}\subset\mathbf A^4 .
$$
于是定义光滑仿射五维簇
$$
      Y=\{u f(x)+v g(x)=1\}\subset\mathbf A^6 .
 \tag{1}
$$
至少有一个方程保留了二次项，否则射影完全交会在无穷远包含整张超平面。所有数据允许在数域上定义。若平面曲线和五点的无序集合在 $\mathbf Q$ 上定义，嵌入及 (1) 可取有理系数。单个点的编号及屈曲点可在 $k$ 上选取。

**定理 1。** 有有理 Nori 动机同构
$$
             \boxed{\ H^5(Y)(3)\simeq H^1(E,Z).\ }
 \tag{2}
$$
于是其维数为七。这个断言包含扩张信息，不能只由两个对象的权分次相同得到。

## 2. 从曲面相对类到开曲线

由[单方程公式 (5)](period-cubic.md)，这里 $c=2$，故 $H^5(Y)(3)=H^2(T)(1)$。取对偶，得到
$$
                   A=H^2(S,E)(1).
$$
由对的长正合列和吹起公式，
$$
 0\longrightarrow H^1(E)(1)\longrightarrow A
      \longrightarrow \ker\big(\operatorname{Pic}(S)_{\mathbf Q}
                           \xrightarrow{\cdot E}\mathbf Q\big)
      \longrightarrow0 .
 \tag{3}
$$
右边看作五份单位。这里 $H^1(S)=0$，直线及五条例外曲线的类给 $H^2(S)(1)$ 的一组基，均由代数类给出。取核的一组基
$$
                          L_i=3D_i-H,\qquad 1\le i\le5.
$$
其在 $E$ 上有除子代表 $3P_i-3O$，因为屈曲切线给出 $3O$。

令 $A_i$ 为 (3) 沿第 $i$ 条基线的拉回。写 $P=\mathcal O_S(L_i)^\times$ 为去零截面的线丛，$P_E$ 为在 $E$ 上的限制。我们证明
$$
                        A_i\simeq H^1(P_E)(1).
 \tag{4}
$$
先看对的拉回 $H^2(S,E)\to H^2(P,P_E)$。它是单射。确实，相对圆丛 Gysin 序列给出核来自 $H^0(S,E)(-1)=0$。这项单射性只需在 Betti 端检验，可用线丛圆盘与圆周的相对 Thom 序列，或对两条底空间的 Gysin 复形取同伦纤维。又 $H^1(P)=0$，因为 $H^1(S)=0$ 且 $c_1(L_i)\ne0$。故
$$
               H^1(P_E)\longrightarrow H^2(P,P_E)
$$
是单射，像是到 $H^2(P)$ 的核。$c_1(L_i)$ 在 $P$ 上由非零截面平凡化，故 $A_i$ 的像就在这个核内。这给 (4) 中的单射，它在公共子对象 $H^1(E)(1)$ 上是通常拉回，由连接映射的自然性可知。因 $L_i|_E$ 度数为零，$H^1(P_E)$ 的维数恰为三，等于 $A_i$ 的维数。于是 (4) 成立。这些箭头由代数对给出，因而通过核分解和取逆仍为 Nori 箭头。

在 $E\setminus Z$ 上取除子为 $3P_i-3O$ 的有理截面，得到到 $P_E$ 的态射。对 (4) 作拉回，得
$$
                  A_i\to H^1(E\setminus Z)(1).
$$
各映射在公共子对象上都为相同的包含。其在右端一维商上的像恰为留数向量 $3(P_i-O)$ 的张成。为见此，在一点附近平凡化线丛，截面沿小圆在纤维方向的绕数等于该点的阶。$H^1(P_E)$ 在纤维上的限制满射到 $H^1(\mathbf G_m)$，故读到这些绕数的非零公倍，不会得到零向量。

现在从 $\bigoplus_i A_i$ 相加到 $A$，核只由公共子对象各份之间的差生成，因为右端五条线已构成基。上述映射因而合成一个 $A\to H^1(E\setminus Z)(1)$。左端为同构，右端为同构，因为 $3(P_i-O)$ 张成全部次数零的有理点除子空间。中项也为同构。用[开补与相对对偶](period-suspension.md)再取对偶即得 (2)。$\square$

## 3. 完成这个族的单向量检验

设 $U=H^5(Y)(3)$。由 (2)，
$$
 0\to H^0(Z)/H^0(E)\longrightarrow U
                              \longrightarrow H^1(E)\to0 .
 \tag{5}
$$
左端由点的差给五份单位。若一条有理 Betti 直线的逆比较在 $k$ 上有定义，其投影到 $H^1(E)$ 仍是这种直线或零。前一种不可能。由 [André–Bost–Wüstholz 的一次上同调定理，见 Kreutz–Shen–Vial 定理 5.4](https://arxiv.org/pdf/2206.08618#page=17)，阿贝尔簇一次实现的 de Rham–Betti 子对象仍来自阿贝尔簇，维数必为偶数。对偶约定不影响这个结论。

故**所有通过直线检验前提的有理直线都在 (5) 左端**。反过来，左端每个有理向量都来自单位，符合向量检验。特别
$$
 \{v\in B(U):P_U^{-1}v\in\omega_{\rm dR}(U)\}
                         = \mathbf Q^{Z}/\mathbf Q\mathbf1 .
$$
这是具体族的五维答案。尚未使用针对全部三次超曲面的向量判据假设。

## 4. 群维数和联合周期

写 $D=\operatorname{End}^0(E)$，$r$ 为 $P_1,\ldots,P_5$ 在 $E(k)\otimes\mathbf Q$ 中张成的 $D$ 空间的维数。$D$ 是 $\mathbf Q$ 或虚二次域。

**定理 2。** 对象 $U$ 的 Nori 群维数为
$$
          \dim G_U =
       \begin{cases}4+2r& E\text{ 无复乘},\\
                     2+2r& E\text{ 有复乘}.
       \end{cases}
 \tag{6}
$$
在[联合一动机结论所用的 O 和一动机群比较](period-joint.md)下，$U$ 满足 GPC，$k(P_U)$ 的超越次数就是 (6)。再取 R、RN 及共同的 Kummer 识别，可同时加入所有混合 Tate 对象。

**证明。** 对偶对象是 $H_1(E,Z)$，即一动机
$$
        [\mathbf Z^5\longrightarrow E],\qquad e_i\longmapsto P_i
$$
的实现，见 [Ayoub–Barbieri-Viale，§§5–6](https://arxiv.org/pdf/1206.5923)。它是五份单位被 $V=H_1(E)$ 扩张。由[一动机的群比较](https://arxiv.org/abs/1807.09121)，纯商为椭圆曲线的 Mumford–Tate 群，且幺幂核为 $V^5$ 的子表示。纯群在无复乘时是 $\operatorname{GL}_2$，有复乘时是复乘域的乘法环面。也可直接看二维简单极化 Hodge 结构，纯群含标量。若导出群非平凡，其复化在二维表示中含 $\operatorname{SL}_2$。若为环面，交换代数必须比标量大，且在复乘时 Hodge 余特征标和共轭余特征标分别给两个坐标。两情形的交换子代数均为 $D$。

设幺幂核为 $N$。因为纯群约化，$V$ 简单，确定 $N$ 只须知道哪些行 $\lambda\in D^5$ 杀掉 $N$。条件等价于对应的五份扩张经 $\lambda$ 合成后分裂。的确在 $N$ 上这正是非对角平移为零，余下的纯群表示半单。由一动机的全忠实性和加法，这又等价于 $\sum_i\lambda_iP_i=0$ 于 $E(k)\otimes\mathbf Q$。故消去行空间维数为 $5-r$，$N\simeq V^r$，得 (6)。最后的周期结论由一动机的联合比较得到。$\square$

例如五点全为挠点时，五个点方向都不增加群的维数。若无复乘且五点独立，则维数为十四。这里没有从七维上同调本身的维数推算独立周期数。对同一条 $E$ 的有限多组标记，公式中 $r$ 改为所有标记点合起来的秩，纯群只计一次，证明不变。

## 5. 可以直接代入的有理三次方程

取 $E:y^2=x^3-x+1$，$O$ 为无穷远点，五点为
$$
                  (-1,\pm1),\quad(0,\pm1),\quad(3,5).
$$
它们都在曲线上，三点行列式逐个非零。取经过五点的三次式，以下按仿射坐标写出，使用时齐次化到次数三。
$$
\begin{aligned}
 s_0&=1+2x-y^2+2x^2,&
 s_1&=5-y-5y^2+y^3,\\
 s_2&=3-x-3y^2+xy^2,&
 s_3&=5-5y^2+2xy+2x^2y,\\
 s_4&=1-x-y^2+x^3 .
\end{aligned}
$$
它们线性无关，五点施加五个独立条件，故形成反典范线性系的一组基。$s_4=0$ 切出 $E$。在 $s_4=1$ 的仿射图令 $a,b,c,d$ 为前四个坐标。式 (1) 的一组参数为
$$
\begin{aligned}
     f&=2ab-5ac-2b+cd,\\
     g&=-a^2+5ab-10ac-bd+2c^2-4c+d^2 .
\end{aligned}
$$
将两式齐次化后代入 $s_i$ 得零。它们线性无关，故张成四次 del Pezzo 的两条二次方程。[复算脚本](verify_period_cubic.py)从平面三次式的求值核和十五个乘积的关系核分别求出这两组数据。

令 $B=(1,1)$。由直线 $y=x$ 在 $B$ 相切、直线 $y=1$ 的三交点、直线 $y=x+2$ 在 $(-1,1)$ 相切，依次得
$$
         (-1,1)=2B,\qquad (0,1)=-3B,\qquad (3,5)=-4B .
$$
曲线在 $5,13$ 处约化良好，点数分别为 $8,19$。由[好约化处的素数外挠点单射](https://www.mathe2.uni-bayreuth.de/stoll/teaching/ElliptischeKurven-SS2023/Notes-EllipticCurves-pub-screen.pdf#page=82)，有理挠点群平凡。故 $B$ 非挠且 $r=1$。又 $j=-6912/23$ 不是代数整数，由[复乘 $j$ 不变量的整性](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec_full.pdf#page=220)知无复乘。因此 $G_U$ 维数为六，在定理 2 的周期输入下
$$
                 \operatorname{trdeg}_k k(P_U)=6 .
$$
这里所有点关系都来自三条显式直线，无需测量周期再猜测秩。

[三次超曲面](period-cubic.md) · [向量判据](period-vector.md) · [联合周期](period-joint.md) · [第四辑导读](periods.md)
