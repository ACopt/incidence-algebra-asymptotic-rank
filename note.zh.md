# 有限偏序集的关联代数乘法何时具有最小渐近秩？

**研究短稿 v0.1 · 供复核**

[英文概述](README.md) · [有限算例的复核程序](check.mjs)

设 $Q$ 是非空有限偏序集，$K$ 是任意域。记

$$
D=\#\{(i,j)\in Q^2:i\le j\}.
$$

给两个定义在这些区间上的函数 $f,g$，我们要同时计算

$$
(f*g)(i,k)=\sum_{i\le j\le k}f(i,j)g(j,k).
$$

这是关联代数 $I_K(Q)$ 的乘法，记其张量为 $\mu_Q$。在 $Q^n$ 上按分量比较大小，每个区间就是 $n$ 个区间的组合，故 $\mu_{Q^n}\simeq \mu_Q^{\boxtimes n}$。于是下面的问题有直接的算法含义。计算 $Q^n$ 上的全部 $D^n$ 个输出，能否只用 $D^{n+o(n)}$ 次双线性乘法？

**定理 1.** 在任意域上，

$$
\boxed{\widetilde R_K(\mu_Q)=D\quad\Longleftrightarrow\quad Q\text{ 是反链}.}
$$

这里反链指任意两个不同的元素都不可比。若有一对不同的可比元素，则存在只依赖于 $D$ 的 $\epsilon_D>0$，使每个 $n\ge 1$ 都有

$$
R_K(\mu_{Q^n})\ge (D+\epsilon_D)^n.
$$

最小的非平凡例子是二元链。此时 $I_K(Q)$ 是二阶上三角矩阵代数，$Q^n$ 是布尔格。推广到一般偏序集时，单独取出一条二元链只能给出一个与 $D$ 无关的下界。下面保留全部 $D$ 个输出，只把乘法的右输入限制到三维。

## 1. 三维的右输入

用 $R(T)$ 表示允许任意局部线性变换时的张量秩，记 $T^n=T^{\boxtimes n}$。由次乘性，

$$
\widetilde R(T)=\lim_{n\to\infty}R(T^n)^{1/n}
=\inf_{n\ge1} R(T^n)^{1/n}.
$$

把乘法的输出与对偶变量 $z$ 配对，得到三线性型。乘以单位元给出恒等映射，所以任意 $D$ 维含幺代数的乘法张量都有一个秩为 $D$ 的展平。对每个幂应用这个观察，得到渐近秩下界 $D$。对 $D\ge3$ 定义

$$
F_D=x_0y_0z_0+\sum_{i=1}^{D-1}x_i y_1 z_i+x_0y_2z_1.
\tag{1}
$$

它的三个展平秩分别为 $D,3,D$。我们要证明的核心结论是

**定理 2.** 对任意整数 $D\ge3$ 和任意域 $K$，有 $\widetilde R_K(F_D)>D$。

先说明它如何推出定理 1。设 $A$ 是有限维含幺结合代数，存在幂等元 $e$ 满足

$$
Ae=Ke,\qquad eA(1-e)\ne0.
\tag{2}
$$

取 $0\ne u\in eA(1-e)$。由于 $e,1-e,u$ 线性无关，$D=\dim A\ge3$。由 $A=Ae\oplus A(1-e)$，可在 $A(1-e)$ 中选一组以 $v_1=u$ 开头的基。对于

$$
x=x_0 e+\sum_{i=1}^{D-1}x_i v_i,\qquad
y=y_0e+y_1(1-e)+y_2u,
$$

有 $xe=x_0e$ 和 $xu=(xe)u=x_0u$，故

$$
xy=x_0y_0e+y_1\sum_{i=1}^{D-1}x_i v_i+x_0y_2 v_1.
$$

这正是 (1)。因此满足 (2) 的代数都有 $\widetilde R_K(\mu_A)\ge\widetilde R_K(F_D)$。

对关联代数，用 $e_{ij}$ 表示区间 $(i,j)$ 对应的矩阵单位。若 $Q$ 有严格可比对，沿较小元素向下选取极小元 $a$，并取 $b>a$。令 $e=e_{aa}$ 和 $u=e_{ab}$。极小性保证 $Ae=Ke$，而 $eu(1-e)=u$。这就验证了 (2)。若 $Q$ 是反链，乘法是 $D$ 个标量乘法的直和，渐近秩恰为 $D$。结合定理 2 的定量形式和渐近秩的下确界公式即得定理 1。

## 2. 一个输出坐标共用多少次？

以下在无限域上证明定理 2。有限域的情形可先扩张到代数闭包，原域上的秩逐幂不小于扩域后的秩，因而相同的下界仍然成立。

取整数 $0<l<m$，令 $n=Dm$。把 $F_D^n$ 的三组坐标看作长度为 $n$ 的字。在第一、第二组中分别只保留下列重数的字，其余变量置零。

| 坐标 | 各个字母的出现次数 |
| --- | --- |
| $x$ | $0$ 出现 $m+l$ 次，$1$ 出现 $m-l$ 次，每个 $i\ge2$ 出现 $m$ 次 |
| $y$ | $0$ 出现 $m$ 次，$2$ 出现 $l$ 次，$1$ 出现 $n-m-l$ 次 |

由 (1)，在每个非零项中，$x$ 取值为 $0$ 的位置集合 $S$ 恰好是 $y$ 取值为 $0$ 或 $2$ 的位置集合。以 $S$ 分块，块数为

$$
M=\binom{Dm}{m+l}.
$$

不同块的两组输入分别互不相交。固定 $S$ 后，$x$ 在 $S$ 外有 $r$ 种排法，$y$ 在 $S$ 内有 $s$ 种排法，其中

$$
r=\frac{((D-1)m-l)!}{(m-l)!(m!)^{D-2}},
\qquad s=\binom{m+l}{l}.
$$

任意两种排法均可配对。在 $S$ 外，输出字母等于 $x$ 的字母。在 $S$ 内，$y$ 的 $0,2$ 分别产生 $0,1$。因而每个块内部有 $rs$ 个互异输出，块内运算是 $r\times s$ 的外积。

所有输出字中，每个字母都恰好出现 $m$ 次。反过来，任给这样的输出字，$S$ 必须包含全部 $m$ 个零的位置，再从 $m$ 个一的位置中任选 $l$ 个。每个选择唯一确定两组输入。因此输出总数和每个输出出现的块数分别为

$$
N=\frac{(Dm)!}{(m!)^D},\qquad d=\binom{m}{l}.
$$

按块或按输出数非零项，得

$$
\boxed{Mrs=Nd.}\tag{3}
$$

例如 $D=3,m=2,l=1$ 时，共有 $20$ 块，每块是 $3\times3$ 的外积。每个输出恰好被两块使用，故 $20\cdot 3\cdot 3=90\cdot 2$。下一步只要按 $2$ 控制插值长度，就能避免为全部 $20$ 块分别付费。

## 3. 按坐标重叠数分离外积

这一节的引理独立于上节的计数。暂时用 $m$ 表示要引入的内积维数。

用 $\Delta_q=\sum_{i=1}^q x_i y_i z_i$ 表示对角张量，故 $\Delta_q\boxtimes T$ 就是 $q$ 份 $T$ 的直和。记 $E_{12}(m)$ 为前两条腿之间的 $m$ 维内积，第三条腿是一维的。

写 $S\unlhd T$ 表示 $T$ 可以退化到 $S$。本文用到的退化都可写成含参数 $\varepsilon$ 的局部线性变换，变换后的张量形如

$$
\varepsilon^a S+\varepsilon^{a+1}S_1+\cdots+\varepsilon^{a+b}S_b.
$$

在无限域上，$\widetilde R(S)\le\widetilde R(T)$。事实上，对这个式子取 $N$ 次幂，除去公因子 $\varepsilon^{aN}$ 后，用 $bN+1$ 个非零参数值插值就可以取出最低次项，开 $N$ 次根后这个因子趋于一。

下面的引理沿用 Lü [1，命题 2.1] 的多项式分离构造。原命题用块的总数控制插值长度。如果知道共享坐标的支撑，还可以少用一些点。

**引理（按坐标重叠数分离）。** 设 $K$ 为无限域，

$$
T=\sum_{b=1}^M T_b,\qquad
T_b=\sum_{j\in S_b}L_{b,j}(x_b,y_b)z_j,
$$

其中 $L_{b,j}$ 是双线性型。不同块的 $x_b,y_b$ 各自独立，第三条腿允许共享。设

$$
d=\max_j\big|\{b:j\in S_b\}\big|\ge1.
$$

那么对任意正整数 $m$ 有

$$
\boxed{
\bigoplus_{b=1}^M\bigl(T_b\boxtimes E_{12}(m)\bigr)
\ \unlhd\ \Delta_{d+m-1}\boxtimes T.
}
\tag{4}
$$

左边是完整直和。即使两个块原来用了同一个 $z_j$，现在也分别使用独立变量 $z_{b,j}$。

**证明。** 取互异的 $\alpha_1,\ldots,\alpha_M$。对每个 $j$ 单独插值，取次数小于 $d$ 的多项式 $p_j(t)$，满足

$$
p_j(\alpha_b)=z_{b,j}\qquad (j\in S_b).
$$

约束数至多是 $d$。由拉格朗日插值，$p_j$ 的系数可以取为 $z_{b,j}$ 的线性形式。

我们希望第 $b$ 块在分离后输出

$$
\sum_{j\in S_b}\sum_{r=0}^{m-1}
L_{b,j}(x_{b,r},y_{b,r})z_{b,j}.
\tag{5}
$$

为此，把第一条腿的 $m$ 组输入装进一个向量值多项式

$$
X_b(t)=\sum_{r=0}^{m-1}
\varepsilon^{m-1-r}(t-\alpha_b)^r x_{b,r}.
$$

这样选幂次的好处是，令 $t=\alpha_b+\varepsilon u$ 后，所有项恰好带同一个因子，

$$
X_b(\alpha_b+\varepsilon u)
=\varepsilon^{m-1}\sum_{r=0}^{m-1}u^r x_{b,r}.
\tag{6}
$$

记 $[u^s]$ 为取 $u^s$ 的系数。考虑

$$
G_b=\sum_{j\in S_b}\sum_{s=0}^{m-1}
[u^s]\bigl(
p_j(\alpha_b+\varepsilon u)
L_{b,j}(X_b(\alpha_b+\varepsilon u),y_{b,s})
\bigr).
$$

由 (6)，$G_b$ 中次数低于 $m-1$ 的项全部消失，$\varepsilon^{m-1}$ 的系数正是 (5)。因为要取这个最低次项，$p_j$ 只能贡献常数项 $p_j(\alpha_b)$，随后取 $[u^s]$ 恰好把第一条腿的第 $s$ 组输入和第二条腿的第 $s$ 组输入配起来。

还要检查，所有 $G_b$ 能否用同一批 $T$ 算出。取 $d+m-1$ 个不同的求值点 $\beta_h$，相应的拉格朗日基多项式记为 $\ell_h$。由于 $p_j(t)X_b(t)$ 的次数至多为 $d+m-2$，

$$
p_j(t)X_b(t)=
\sum_{h=1}^{d+m-1}
\ell_h(t)p_j(\beta_h)X_b(\beta_h).
$$

代回去并令

$$
Y_{b,h}=\sum_{s=0}^{m-1}
\bigl([u^s]\ell_h(\alpha_b+\varepsilon u)\bigr)y_{b,s},
$$

就得到

$$
\sum_b G_b=
\sum_{h=1}^{d+m-1}
T\bigl((X_b(\beta_h))_b,\ (Y_{b,h})_b,\ (p_j(\beta_h))_j\bigr).
$$

右端每一项恰是对一份 $T$ 作三组线性代换。第三组代换只依赖于 $j,h$，不需要知道正在处理哪个块。取最低次项即得 (4)。$\square$

## 4. 从外积到矩阵乘法

恢复第 2 节的记号。用 $\langle r,d,s\rangle$ 表示 $r\times d$ 与 $d\times s$ 矩阵相乘的张量。一个 $r\times s$ 的外积逐点乘上 $E_{12}(d)$ 正是

$$
\sum_{i=1}^r\sum_{j=1}^s\sum_{k=1}^d X_{ik}Y_{kj}Z_{ij}.
$$

在 (4) 中取内积维数为 $d$，便得到

$$
\Delta_M\boxtimes\langle r,d,s\rangle
\ \unlhd\ \Delta_{2d-1}\boxtimes F_D^{Dm}.
$$

这里已把第 2 节的置零限制复合进去。由 Strassen 对偶 [2]，渐近秩是谱泛函的最大值。这给出

$$
\widetilde R(\Delta_a\boxtimes T^b)=a\widetilde R(T)^b
$$

对正整数 $a,b$ 成立，因为每个谱泛函在 $\Delta_a$ 上都取值 $a$。这里只用到了相同张量的多份直和。

于是

$$
(2d-1)\widetilde R(F_D)^{Dm}
\ge M\widetilde R(\langle r,d,s\rangle).
$$

用 (3) 消去 $M$，得

$$
\boxed{\widetilde R(F_D)^{Dm}
\ge\frac N2\,\frac{\widetilde R(\langle r,d,s\rangle)}{rs}.}
\tag{7}
$$

由 Stirling 公式，$N^{1/(Dm)}\to D$。要让 (7) 给出严格间隙，只需证明右侧的矩阵乘法渐近秩比它的输出数 $rs$ 大一个指数因子。

## 5. 一个严格的指数间隙

以下 $\log$ 均以 $2$ 为底。对正实数权重，记 $\omega_K(x,y,t)$ 为边长按 $L^x,L^y,L^t$ 增长的矩阵乘法算术复杂度指数。这里计入加减乘，要求算法给出形式多项式恒等式。我们使用矩形矩阵乘法指数公式 [3]。将权重从大到小排列为 $x\ge y\ge t>0$ 后，

$$
\omega_K(x,y,t)=x+y+\frac{\max\{0,(x+y)t-xy\}^2}{4xyt}.
\tag{8}
$$

先交代从算术复杂度到秩所需的不等式。若 $r,d,s>1$，则

$$
\log\widetilde R_K(\langle r,d,s\rangle)
\ge\omega_K(\log r,\log d,\log s).
\tag{9}
$$

事实上，固定 $k\ge1$，取 $\langle r^k,d^k,s^k\rangle$ 的一个秩为 $B$ 的算法。用它递归做分块乘法，递归深度 $j$ 时的代价满足

$$
C_j\le B C_{j-1}+O_k\bigl(\max\{rd,ds,rs\}^{k(j-1)}\bigr).
$$

秩分解给出双线性算法，所有左右输入乘积均按先左后右的顺序计算，因而可用于矩阵块。三个展平秩给出 $B\ge\max\{rd,ds,rs\}^k$，故 $C_j=O_k(jB^j)$。取 $L=2^{kj}$，其余规模向上补零，得到算术复杂度指数至多为 $(\log B)/k$。再对 $k$ 取下确界即得 (9)。

现在固定有理数 $0<p<1/2$，令 $l=pm$，让 $m$ 沿分母的倍数趋于无穷。由第 2 节的计数和 Stirling 公式，

$$
\begin{aligned}
x&=\lim\frac{\log r}{m}
=(D-1-p)\log(D-1-p)-(1-p)\log(1-p),\\
y&=\lim\frac{\log s}{m}
=(1+p)\log(1+p)-p\log p,\\
t&=\lim\frac{\log d}{m}
=-p\log p-(1-p)\log(1-p).
\end{aligned}
$$

这里 $x\ge y\ge t>0$。事实上，$x$ 随 $D$ 增大而增大，随 $p$ 增大而减小，$y$ 随 $p$ 增大而增大。在 $D=3,p=1/2$ 处有 $x=y$。又

$$
g(p):=y-t=(1+p)\log(1+p)+(1-p)\log(1-p)
$$

满足 $g(0)=g'(0)=0$，且在 $[0,1/2]$ 上

$$
0<g''(p)=\frac{2}{(1-p^2)\ln 2}<4.
$$

故 $0\le y-t\le2p^2$。

**关键在于 $y$ 与 $t$ 的差小到二阶。** 要使 (8) 中的额外项为正，只须

$$
yt>x(y-t).
$$

左边至少为 $p^2\log^2(1/p)$，右边至多为 $2p^2(D-1)\log(D-1)$。对每个固定的 $D$ 都可以选到合适的 $p$。例如令

$$
H=(D-1)\log(D-1),\qquad
q=\lceil\sqrt{2H}\rceil+1,\qquad p=2^{-q},
$$

则 $yt-x(y-t)\ge p^2(q^2-2H)>0$。置

$$
\delta_D=\frac{(yt-x(y-t))^2}{4xyt}>0.
$$

由 (9) 和 (8) 的连续性及一次齐次性，

$$
\liminf_{m\to\infty}\frac1m
\log\frac{\widetilde R_K(\langle r,d,s\rangle)}{rs}
\ge \omega_K(x,y,t)-x-y=\delta_D.
$$

这里先对每个固定的 $m$ 应用 (9)，然后才令 $m$ 趋于无穷。将 (7) 取对数并除以 $Dm$，得到

$$
\boxed{\widetilde R_K(F_D)\ge D\,2^{\delta_D/D}>D.}
$$

定理 2 得证。定理 1 中可取 $\epsilon_D=D(2^{\delta_D/D}-1)$。$\square$

## 6. 界的意义和一个后续问题

上述参数只为保证严格性而选取。例如 $D=3$ 时，可以直接令 $p=1/2$，此时 $x=y=\tfrac32\log 3-1$，$t=1$，上面的推导仍成立，得到

$$
\widetilde R_K(F_3)\ge 3\cdot 2^{(2-x)^2/12}.
$$

专门针对二元链还可改变输出字的重数来优化下界。对于一般 $D$，由 (1) 直接有 $R(F_D)\le D+1$，因此定理 2 同时给出 $R(F_D)=D+1$。这也说明，仅靠这个三维右输入限制，能够证明的相对间隙至多为 $1/D$。

**问题。** 记 $Q_h$ 为一个二元链与 $h$ 个孤立点的不交并。它的乘法张量是 $F_3\oplus\Delta_h$，故由 Strassen 对偶有 $\widetilde R(\mu_{Q_h})=\widetilde R(F_3)+h$。这给出了维数 $D=h+3$ 时一个固定大小的加性间隙。在所有有严格可比对、关联代数维数同为 $D$ 的偏序集中，这个例子是否达到最小渐近秩？

## 参考文献与复核范围

1. Houxi Lü，[Polynomial Separation of a Shared Tensor Leg and Matrix Multiplication in Arbitrary Characteristic](https://arxiv.org/abs/2610.18914)，命题 2.1。第 3 节沿用其分离构造，改为按每个共享坐标实际出现的块数插值。
2. Matthias Christandl、Koen Hoeberechts、Harold Nieuwboer、Péter Vrana、Jeroen Zuiddam，[Asymptotic tensor rank is characterized by polynomials](https://arxiv.org/abs/2411.15789)，第 3 节所述的 Strassen 对偶。
3. OpenAI，[Exact square and rectangular matrix multiplication exponents over every field](https://github.com/openai/math/blob/main/lean/docs/107.md)，矩形指数公式及其算术计算模型，另见 [The matrix multiplication exponent is nine fourths](https://github.com/openai/math/tree/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026)。
4. David Ganz，[The rank of masked matrix multiplication tensors: cores, Bini bundles, gluing laws and NP-hardness](https://hexagonmath.org/pdf/2612.07615v2)，第 10 节讨论偏序集关联代数的普通秩。其引理 10.1 给出 $R(\mu_{Q^n})\ge 2D^n-|Q|^n$，这个下界开 $n$ 次根的极限仍为 $D$。

ChatGPT 参与了命题的推广、证明的推导、文献检索、文字整理和验证程序的编写。本文尚未经独立审阅。第 2 节的计数已在 $(D,m,l)$ 为 $(3,2,1),(3,3,1),(3,3,2),(4,2,1),(5,2,1)$ 时枚举核对。程序还在 $29,101,1009$ 三个素数阶有限域上，对 $(3,2,1)$ 这一例子逐项检查了式 (4) 的退化。有限算例只能验证相应的代换。引理的插值过程、式 (7) 的推导以及式 (8) 的适用范围是独立复核时的重点。未对首创性作出认定。