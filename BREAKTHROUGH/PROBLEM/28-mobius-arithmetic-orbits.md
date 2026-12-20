# M28｜谱集的 Möbius 不变性与新的线性阶提升族

## 1. 记号与结果

以下所有矩阵均为实对称矩阵，所有提升都是**精确的**；文中“尺寸 $(s,m)$”意指一个 $s\times s$ 的 LMI 矩阵和 $m$ 个辅助实变量，不限制系数为有理数，也不含任何近似误差。

令
\[
E=\{a_1<\cdots<a_t\},\qquad P_E=\operatorname{conv}\{(a_i,a_i^2):1\le i\le t\}.
\]
对射影直线上的 Möbius 变换
\[
\phi(u)=\frac{\alpha u+\beta}{\gamma u+\delta},\qquad
\Delta:=\alpha\delta-\beta\gamma\ne0,
\]
只要 $\phi(a_i)$ 对所有 $i$ 都有限，就记 $F=\phi(E)$（元素的排列不影响 $P_F$）。

**定理 A（一般 LMI 提升的射影传递）。** 若 $\gamma a_i+\delta\ne0$ 对每个 $i$ 成立，则 $P_E$ 的任一尺寸 $(s,m)$ 提升可显式变成 $P_F$ 的尺寸 $(s+1,m)$ 提升；特别地 $s(F)\le s(E)+1$。再假设 $\gamma u+\delta$ 在整个闭区间 $[a_1,a_t]$ 上不为零，则还有精确等式
\[
s(F)=s(E).
\]
这里 $F$ 是否递增排列均允许；递减情形在边松弛的证明中显式反转索引。

**定理 B（平方证书空间维数完全不变，单调情形）。** 在 $\gamma u+\delta$ 于整个闭区间 $[a_1,a_t]$ 上不为零的同一假设下，题述定义的最小平方证书函数空间维数满足
\[
b(F)=b(E).
\]

这些定理没有对顶点原像作对角化、光滑参数化、共同单项式、辅助变量数目或矩阵块结构的任何附加假设。

作为直接的新谱族，取 $N=2^n$ 和
\[
F_{\alpha,\beta,\gamma,\delta;n}
 =\left\{\frac{\alpha k+\beta}{\gamma k+\delta}:0\le k\le N-1\right\},
 \qquad \alpha\delta-\beta\gamma\ne0,
\]
并要求分母在所有 $k$ 处非零。[M7](<07-local-moments.md>)的二进制等距谱 $\{0,1,\ldots,N-1\}$ 有 $s=O(n)$ 的一般提升；因此定理 A 对这个三维射影系数族中的每个 $F$ 都只多一个标量块，特别地
\[
s(F_{\alpha,\beta,\gamma,\delta;n})=O(n).
\]
该显式锥传递不增加辅助变量数；若极点也不在整个等差区间内，则由单调情形的等式可知，新谱的最小矩阵阶与原谱完全相同。

一个完全具体的非仿射例子是**调和等距谱的射影像**
\[
H_{n,c}=\{1/(k+c):0\le k\le 2^n-1\},\qquad c>0.
\]
（更一般地，只需 $-c\notin\{0,1,\ldots,2^n-1\}$。）对 $c>0$，定理 A、B 给出 $s(H_{n,c})=s(\{0,\ldots,2^n-1\})=O(n)$ 及 $b(H_{n,c})=b(\{0,\ldots,2^n-1\})$；只排除谱点极点而允许极点跨越区间时，也仍有 $s(H_{n,c})\le s(\{0,\ldots,2^n-1\})+1=O(n)$。它不是等差谱的仿射像：对 $N\ge3$，
\[
\frac1x-\frac2{x+1}+\frac1{x+2}=\frac{2}{x(x+1)(x+2)}\ne0,
\]
故相邻差并不恒定。这里的新内容由 Möbius 传递，而不是由等间距或低代数次数推出。

## 2. 齐次锥引理：证明定理 A

### 2.1 有界多面体的提升可无损齐次化

暂设一个有界非空 $P\subset\mathbb R^2$ 有精确提升
\[
P=\{(x,y):\exists z\in\mathbb R^m,\
  L_0+xL_x+yL_y+\sum_{j=1}^m z_jM_j\succeq0\}.
\]
把 $(x,y)\in P$ 齐次化为射线 $\mathbb R_+(1,x,y)$，并令
\[
C(P)=\{u(1,x,y):u\ge0,\ (x,y)\in P\}.
\]
齐次矩阵
\[
\mathcal L(u,x,y,z):=uL_0+xL_x+yL_y+\sum_jz_jM_j
\]
与标量约束 $u\ge0$ 一起给出这个锥的精确提升。具体证明如下。即采用块对角矩阵 $\mathcal L(u,x,y,z)\oplus(u)$，阶为 $s+1$。

* 若 $u>0$，则 $\mathcal L(u,x,y,z)\succeq0$ 当且仅当
  $L_0+(x/u)L_x+(y/u)L_y+\sum_j(z_j/u)M_j\succeq0$；这正是 $(x/u,y/u)\in P$。
* 若 $u=0$ 且 $(x,y)\ne0$，假设某个 $z$ 使 $\mathcal L(0,x,y,z)\succeq0$。任取 $(x_0,y_0)\in P$ 及其提升变量 $z^0$。对任何 $\lambda\ge0$，两个半定矩阵之和给出
  \[
  \mathcal L(1,x_0+\lambda x,y_0+\lambda y,z^0+\lambda z)\succeq0.
  \]
  因而 $(x_0+\lambda x,y_0+\lambda y)\in P$ 对所有 $\lambda\ge0$ 成立，与 $P$ 有界矛盾。故 $u=0$ 时只有零射线会出现，恰好属于 $C(P)$。

这个论证同时表明，齐次化没有引入 recession ray。标量 $u\ge0$ 是必要的：仅写 $\mathcal L\succeq0$ 时，$u<0$ 可能有与原多面体无关的额外区域。因此本步的精确计数是多一个矩阵阶，而辅助变量仍只有原来的 $m$ 个。

### 2.2 用可逆线性坐标变换得到射影像

令 $T\in GL_3(\mathbb R)$。在坐标 $(u',x',y')=T(u,x,y)$ 下，替换
\[
\mathcal L_T(u',x',y',z)=\mathcal L(T^{-1}(u',x',y'),z).
\]
若 $(u,x,y)=T^{-1}(u',x',y')$，再加入同一个标量块 $u\ge0$，则块对角矩阵 $\mathcal L_T\oplus(u)$ 正是锥 $T C(P)$ 的尺寸 $(s+1,m)$ 提升。切取 $u'=1$ 不改变可行辅助变量数，故所得的平面有界多面体有尺寸 $(s+1,m)$ 提升。

现在对 Möbius 变换使用矩阵
\[
T_\phi=
\begin{pmatrix}
\delta^2&2\gamma\delta&\gamma^2\\
\beta\delta&\alpha\delta+\beta\gamma&\alpha\gamma\\
\beta^2&2\alpha\beta&\alpha^2
\end{pmatrix}.
\]
直接算得
\[
\det T_\phi=\Delta^3\ne0,
\]
并且，记 $d(a)=\gamma a+\delta$，有
\[
T_\phi(1,a,a^2)^T
 =\bigl(d(a)^2,\ d(a)(\alpha a+\beta),\ (\alpha a+\beta)^2\bigr)^T
 =d(a)^2\bigl(1,\phi(a),\phi(a)^2\bigr)^T. \tag{1}
\]
公式 (1) 是三个坐标的直接展开，不要求 $\phi$ 单调，只要求 $d(a)\ne0$。

锥 $C(P_E)$ 由其 $t$ 个顶点射线生成。由 (1)，$T_\phi$ 把这些射线一一变为 $C(P_F)$ 的顶点射线，而且缩放因子 $d(a_i)^2>0$。所以
\[
T_\phi C(P_E)=C(P_F),
\]
切取首坐标为 $1$ 后正是 $P_F$。于是 2.2 的传递把 $P_E$ 的任意尺寸 $(s,m)$ 提升变成 $P_F$ 的尺寸 $(s+1,m)$ 提升，证明定理 A 的第一部分。矩阵中的 $T^{-1}$ 只是实数系数的线性替换，不触碰辅助变量，近似量也从未出现。单调情形的精确等式将在第 3 节由完整边松弛矩阵直接证明。

## 3. 全部边松弛的显式缩放：证明定理 B

以下涉及边证书的推导取 $t\ge3$。$t\le2$ 时 $P_E$ 是点或线段；任意两个这样的点集或线段可由平面可逆仿射变换互映，故直接代入 LMI 即知矩阵阶与辅助变量数均不变。下面不再单独展开这些退化的边空间定义。

对任意有序集 $E$ 写
\[
q_j^E(u)=(u-a_j)(u-a_{j+1})\quad(1\le j<t),\qquad
q_t^E(u)=(u-a_1)(a_t-u).
\]
Möbius 差的基本恒等式为
\[
\phi(u)-\phi(v)=\frac{\Delta(u-v)}{d(u)d(v)}. \tag{2}
\]

先设 $\phi$ 在 $[a_1,a_t]$ 上递增，并令 $b_i=\phi(a_i)$、$d_i=d(a_i)$。由 (2)，对 $1\le i\le t$ 和 $1\le j<t$，
\[
q_j^F(b_i)=\frac{\Delta^2}{d_i^2d_jd_{j+1}}q_j^E(a_i), \tag{3}
\]
对上边则有
\[
q_t^F(b_i)=\frac{\Delta^2}{d_i^2d_1d_t}q_t^E(a_i). \tag{4}
\]
因各 $d_i$ 同号，所有列缩放因子均为正。

若 $\phi$ 递减，令排序后的 $F=\{b_1<\cdots<b_t\}$，并写
\[
\rho(i)=t+1-i,\qquad b_i=\phi(a_{\rho(i)}),\qquad \widetilde d_i=d(a_{\rho(i)}).
\]
第 $k$ 条下边 $(b_k,b_{k+1})$ 对应原谱第 $\widehat k=t-k$ 条下边。再次使用 (2)，得统一形式
\[
q_k^F(b_i)=\frac{\Delta^2}{\widetilde d_i^2\widetilde d_k\widetilde d_{k+1}}
 q_{\widehat k}^E(a_{\rho(i)}),\qquad
 q_t^F(b_i)=\frac{\Delta^2}{\widetilde d_i^2d_1d_t}q_t^E(a_{\rho(i)}). \tag{5}
\]
所有分母同样给出正的缩放。递增情形也可纳入此记号，只需令 $\rho(i)=i$、$\widehat k=k$。

现在设 $V\subset\mathbb R^E$ 是任一为 $E$ 的所有 $q_j^E$ 提供有限平方和证书的函数空间。定义运输空间 $W\subset\mathbb R^F$：
\[
(Uf)(b_i):=\frac{f(a_{\rho(i)})}{|\widetilde d_i|},\qquad
W=\{Uf:f\in V\}.
\]
因为 $\widetilde d_i\ne0$ 且 $\rho$ 是双射，$U:\mathbb R^E\to\mathbb R^F$ 是同构，故 $\dim W=\dim V$。

若 $q_j^E(a_i)=\sum_{\ell=1}^r f_\ell(a_i)^2$，则 (3)--(5) 给出对应新边 $k$ 的恒等式
\[
q_k^F(b_i)=\sum_{\ell=1}^r
 \left(\frac{|\Delta|}{\sqrt{\widetilde d_k\widetilde d_{k+1}}}
       (Uf_\ell)(b_i)\right)^2.
\]
右边每个函数都在 $W$ 中；上边时把列因子换成 $\sqrt{d_1d_t}$。因而 $W$ 是 $F$ 的完整平方证书空间，得到 $b(F)\le b(E)$。对 $\phi^{-1}$（在原像区间上仍无零点分母）重复同一论证得反向不等式，故 $b(F)=b(E)$。

等价地，(3)--(5) 表明完整的 $t\times t$ 边松弛矩阵 $S$ 仅在顶点和边上作置换，并作正的对角行、列缩放。更精确地，若
\[
 S_{ij}=\langle A_i,B_j\rangle,\qquad A_i,B_j\succeq0\quad(1\le i,j\le t)
\]
是阶 $r$ 的实对称 PSD 分解，则在递减情形取
\[
 A_i'=\frac{\Delta^2}{\widetilde d_i^2}A_{\rho(i)},\qquad
 B_k'=\frac1{\widetilde d_k\widetilde d_{k+1}}B_{\widehat k}\ (k<t),\qquad
 B_t'=\frac1{d_1d_t}B_t;
\]
递增情形只需把 $\rho(i)=i$、$\widehat k=k$ 代入同一公式。所有新因子仍为 $r\times r$ 半定实对称阵，且由 (3)--(5) 其迹内积逐条等于 $S^F_{ik}$。

按题述第 (6) 条所列的“完整边松弛矩阵的 PSD 分解与提升等价”，该 $r$ 阶分解对应 $r$ 阶实对称 LMI 提升。故 $s(F)\le s(E)$；对 $\phi^{-1}$ 重复得反向不等式，即 $s(F)=s(E)$，补全定理 A 的单调情形。这并不需要把矩阵预先对称化，也不需要秩一原像。由此还得到 $b(F)\le b(E)$ 的另一种 PSD 解释，但上面 $U$ 的构造函数直接证明了定理 B 所需的具体平方证书。

## 4. 与 [M20](<20-projective-regular-spectra.md>)的严格区分

为避免把新谱族误认为已有的正则射影像，再证明一个独立的小分类事实。

**命题 C。** 对任何 $N\ge4$，等差集 $\{0,1,\ldots,N-1\}$ 不是正 $N$ 边形在射影直线上的 Möbius 像。因而它的一般 Möbius 像（包括上述调和谱）也不是这种正则射影像。

证明如下。把实射影直线看成一个圆，等差集按整数顺序排列，再接上经过 $\infty$ 的最后一段。定义四点交比
\[
\operatorname{cr}(x_0,x_1,x_2,x_3)
 =\frac{(x_0-x_2)(x_1-x_3)}{(x_0-x_3)(x_1-x_2)}.
\]
它在 Möbius 变换下不变，在整段顺序反转时也不变。

在正则轨道上，可取四个循环相邻点 $x_k=\cot(\theta+k\pi/N)$（$k=0,1,2,3$），其平移 $\theta$ 和无穷远极限均不影响以下计算。由
\[
\cot(\theta+i\epsilon)-\cot(\theta+j\epsilon)
 =\frac{\sin((j-i)\epsilon)}{\sin(\theta+i\epsilon)\sin(\theta+j\epsilon)},
\qquad \epsilon=\frac{\pi}{N},
\]
得到
\[
R_N:=\operatorname{cr}(x_0,x_1,x_2,x_3)
 =\frac{\sin^2(2\pi/N)}{\sin(\pi/N)\sin(3\pi/N)}
 =\frac{4\cos^2(\pi/N)}{4\cos^2(\pi/N)-1}. \tag{6}
\]
当 $N\ge4$ 时 $R_N>4/3$；当 $N>4$ 时还有 $R_N<2$，而 $N=4$ 时 $R_4=2$。

若两个集合由 Möbius 变换相等同，则四个循环相邻的正则点被送到等差集的四个循环相邻点，因为没有中间谱点可以消失。对后者只有三种情况：
1. 四个点不跨过 $\infty$，即 $(p,p+1,p+2,p+3)$，交比为 $4/3$；
2. $\infty$ 间隔位于四点的中间相邻对，反转后形如 $(N-2,N-1,0,1)$，交比为
   \[
   B_N=\frac{(N-2)^2}{(N-3)(N-1)}\le\frac43;
   \]
3. $\infty$ 间隔位于四个点两端之一的相邻对；一个代表为 $(N-1,0,1,2)$（另一外侧位置直接展开得同值），其交比为
   \[
   A_N=\frac{2(N-2)}{N-3}.
   \]
   $N>4$ 时 $A_N>2$，而 $N=4$ 时 $A_4=4$。
三种可能都与 (6) 的严格范围比较相斥。每个循环间隔位置已由平移和反转覆盖，故命题成立。该论证只使用四点集合与循环次序，不依赖任何数值搜索。

## 5. 该部分结论解决的与未解决的问题

定理 A、B 是精确分类/传递定理：区间无极点的同一 Möbius 轨道具有相同的 $s(E)$ 和 $b(E)$。固定三个不同锚点后，Möbius 变换的剩余数据就是其余点的交比（递减排序时同时反转索引）。对只排除谱点极点的任意轨道，原提升仍可传递为至多 $s+1$ 阶、$m$ 个辅助变量的提升。所以，在已证明的单调轨道内复杂度完全是射影轨道的函数；在一般轨道内也有与绝对间距无关的至多一阶差控制。

最主要的新尺寸结论是：所有题述二进制等距谱的无谱点极点 Möbius 像都具有同样的一般提升尺寸，特别是 $s=O(n)$；调和谱 $H_{n,c}$ 是明确的非仿射例子。

这**没有**证明任意有限 $E$ 的次立方根上界，也没有证明任意 5-局部统一的 $R_n=2^{o(n)}$，更没有指数一般下界。精确剩余缺口是：如何把射影传递与一种能逐渐减小一般轨道的基构造结合，或如何证明不属于已知小尺寸谱之 Möbius 轨道的 5-局部输入族的一般下界。本文不把上述轨道结论当作全局问题的解答。
