# M68｜真实 PSD 完成的秩一收费定理及饱和缺陷分解

## 结论和范围

本文使用 M55 中保留的真实 PSD 因子，而不假定三维骨架代表正定。得到两项结果。

1. **四阶秩一收费定理。** 对任意满维 $t$ 边形及其任意实对称四阶 PSD 松弛因子分解，全部 $2t$ 个真实因子中至少 $t$ 个秩一；等价地，其秩总和至多 $3t$。这个界是紧的。特别地，M56 的射影正则八谱实例总秩为 $24=3\cdot8$，恰为极值。
2. **一般饱和缺陷分解。** 在 M40 的记号下，饱和缺陷精确分成“交空间距三维的缺陷”和“联合张成的正交补维数”。饱和时还强制 $t\ge\lceil(T_s+3)/2\rceil$。

第一项只给出秩剖面的普适障碍，不证明任何多边形的最小矩阵阶，也不改进 $R_n,B_n$ 的渐近界。第二项是尺寸/跨度剖面的必要条件，不宣称不定骨架总可以直接当作 PSD 因子。

## 1. 记号与真实因子的秩上限

令 $P$ 是满维紧 $t$ 边形，$v_i\in\mathbb R^3$ 是循环排列的齐次顶点向量，$\ell_j$ 是第 $j$ 条边的规范化边泛函，其两个零顶点恰为 $v_j,v_{j+1}$（下标循环）。设有实对称 PSD 因子分解

$$
\ell_j(v_i)=\langle U_i,W_j\rangle, \qquad U_i,W_j\succeq0,
\qquad U_i,W_j\in\mathbb S^4. \tag{1}
$$

因子均非零。相邻的 $U_j,U_{j+1}$ 不成比例：否则由全部 $k$ 的配对和 $\ell_k$ 张成 $(\mathbb R^3)^*$ 可知 $v_j,v_{j+1}$ 成比例，违背其为不同顶点射线。同理，同一顶点 $v_i$ 所关联的两个边因子 $W_{i-1},W_i$ 不成比例，因为不同的 $\ell_{i-1},\ell_i$ 不成比例。

由于 (1) 在入射配对上为零，PSD 正交性在**真实因子**上给出

$$
W_jU_j=W_jU_{j+1}=0,
\qquad U_iW_{i-1}=U_iW_i=0. \tag{2}
$$

这里不需要骨架矩阵 $Y_j$ 为 PSD。记 $r_i=\operatorname{rk}U_i$、$\rho_j=\operatorname{rk}W_j$，再记

$$
R_j=\operatorname{range}U_j+\operatorname{range}U_{j+1},
\qquad d_j=\dim R_j.
$$

由 (2)，$\operatorname{range}W_j\subseteq R_j^\perp$。非比例的两个 PSD 矩阵的像空间之和至少二维，故 $d_j\ge2$。同样的论证用于一个顶点的两个入射边因子。因此

$$
1\le r_i,\rho_j\le2,
\qquad \rho_j+d_j\le4. \tag{3}
$$

## 2. 每条边的代价

定义

$$
c_j:=4-\rho_j-\frac{r_j+r_{j+1}}2.
$$

由于 $\operatorname{rk}(A+B)=\dim(\operatorname{range}A+\operatorname{range}B)$ 对 PSD 矩阵成立，且维数至少为 $(\operatorname{rk}A+\operatorname{rk}B)/2$，所以

$$
c_j\ge4-\rho_j-d_j\ge0. \tag{4}
$$

令 $D=\sum_{j=1}^t c_j$。由循环求和及所有秩至多二得到

$$
D=4t-\sum_i r_i-\sum_j\rho_j
 =\#\{U_i:\operatorname{rk}U_i=1\}
  +\#\{W_j:\operatorname{rk}W_j=1\}. \tag{5}
$$

故待证结论恰为 $D\ge t$。

由 (3)，一条边只有以下可能：

| $r_j+r_{j+1}$ | $\rho_j=1$ | $\rho_j=2$ |
|---|---:|---:|
| $4$ | $c_j=1$ | $c_j=0$ |
| $3$ | $c_j=3/2$ | $c_j=1/2$ |
| $2$ | $c_j=2$ | $c_j=1$ |

称 $c_j<1$ 的边为**低代价边**。所以低代价边只有代价 $0$ 和 $1/2$ 两类。

### 低代价边的二维支撑

若第 $j$ 条边低代价，则 $\rho_j=2$。由 $\rho_j+d_j\le4$ 及 $d_j\ge2$ 得 $d_j=2$，且二维空间互相正交补的关系饱和：

$$
\boxed{\operatorname{range}W_j=R_j^\perp,\qquad \dim R_j=2.} \tag{6}
$$

两个端点的像空间均含于 $R_j$。若 $c_j=0$，两个端点秩均为二，故它们的像空间都等于 $R_j$；若 $c_j=1/2$，一个端点秩二、其像空间等于 $R_j$，另一个端点秩一、其像空间含于 $R_j$。

由 (6) 得到反复使用的**跨界正性规则**：若 $k$ 不是第 $j$ 条边的端点，则 $\operatorname{range}U_k$ 不能含于 $R_j$；否则 $W_jU_k=0$，与 $\langle U_k,W_j\rangle=\ell_j(v_k)>0$ 矛盾。

## 3. 相邻低代价边

**引理 A。** 若两条相邻边 $e=(h,i)$、$f=(i,k)$ 都低代价，则公共顶点因子 $U_i$ 秩一，而且两条边的代价均为 $1/2$。特别地，两条外边 $e,f$ 的另一端点 $h,k$ 的因子秩二。

**证明。** 若 $U_i$ 秩二，则由 §2，$R_e$ 和 $R_f$ 都等于 $\operatorname{range}U_i$。而 $\operatorname{range}U_h\subseteq R_e=R_f$，且 $h$ 不是 $f$ 的端点，违反跨界正性规则。故 $U_i$ 秩一。代价零的边的两个端点都秩二，不能出现在这里，故两边都只能代价 $1/2$；其另一端点随之秩二。证毕。

**引理 B。** 不可能有三条相继连接的低代价边。

**证明。** 若三条边依次为 $(v_0,v_1),(v_1,v_2),(v_2,v_3)$，对前两条和后两条分别用引理 A，得 $U_{v_1},U_{v_2}$ 都秩一。这与中间的低代价边必有一个秩二端点矛盾。证毕。这里及引理 A 在 $t=3$ 时也成立，因为所涉及的三个顶点仍互异。

因此，只要存在非低代价边，环上的低代价边就分成长度为一或二的极大连通段。各段只有三类：

| 段型 | 段内代价总和 $C$ | 相对每边代价 $1$ 的节省 $S=\ell-C$ | 段的秩二外端数 |
|---|---:|---:|---:|
| 一条代价 $0$ 边 | $0$ | $1$ | $2$ |
| 一条代价 $1/2$ 边 | $1/2$ | $1/2$ | $1$ |
| 两条相邻代价 $1/2$ 边 | $1$ | $1$ | $2$ |

“秩二外端”指连接段外边的秩二端点。第二行利用代价 $1/2$ 边恰有一个秩二端点；第三行利用引理 A。

## 4. 秩二外端不能接代价恰为 $1$ 的边

**引理 C。** 设 $e=(h,i)$ 是低代价边，且 $U_i$ 秩二。若 $f=(i,k)$ 是另一条边，则不可能有 $c_f=1$。

**证明。** 假设 $c_f=1$。因为 $r_i=2$，§2 的表迫使 $r_k=2$ 且 $\rho_f=1$。简写 $U=U_i$、$V=U_k$，以及 $R=\operatorname{range}U+\operatorname{range}V$。由零积关系，$\operatorname{range}W_f\subseteq R^\perp$，故 $\dim R\le3$。

* 若 $\dim R=2$，两个秩二像空间都等于 $R$。又因 $e$ 低代价且 $U_i$ 秩二，$R_e=\operatorname{range}U_i=R$。于是 $\operatorname{range}U_k=R_e$，而 $k$ 不是 $e$ 的端点，违反跨界正性规则。
* 若 $\dim R=3$，秩一的 $W_f$ 的像空间恰为 $R^\perp$。低代价边 $e$ 给 $\operatorname{range}U_h\subseteq R_e=\operatorname{range}U_i\subseteq R$。但 $h$ 不是 $f$ 的端点，故 $W_fU_h=0$ 再次与非入射严格正性矛盾。

两种情形均不可能。证毕。

## 5. 循环收费证明

若全部边均低代价，就与引理 B 矛盾。若全部边均非低代价，则每条至少贡献 $1$，已得 $D\ge t$。以下设两种边都存在。

对每个低代价段的每个秩二外端，取该端连接段外的那条边。该边非低代价，而引理 C 排除其代价恰为 $1$，故其代价至少 $3/2$。称这条边被该外端**指定**。

一个段外边不可能被指定两次。否则其两个端点均秩二，且各自在另一侧都连有低代价边；由 §2 的表，该边代价只能为 $0$ 或 $1$。为零则它本身是低代价边，矛盾；为一则被引理 C 排除。故不同指定对应不同的段外边。

对每条非低代价边 $f$ 写 $x_f=c_f-1\ge0$。被指定的边有 $x_f\ge1/2$。由 §3 的表，每个段的秩二外端数恰为 $2S$，故指定边的单射性给出

$$
\sum_{f:c_f\ge1}x_f
 \ge \frac12\sum_{\text{段}}(2S)
 =\sum_{\text{段}}S. \tag{7}
$$

另一方面，把低代价边的代价写成 $1$ 减去该段的节省 $S$，得到

$$
D=t+\sum_{f:c_f\ge1}x_f-\sum_{\text{段}}S\ \ge\ t. \tag{8}
$$

结合 (5)，完成定理证明：

$$
\boxed{\sum_i\operatorname{rk}U_i+\sum_j\operatorname{rk}W_j\le3t},
\qquad
\boxed{\#\{2t\text{ 个因子中的秩一因子}\}\ge t}. \tag{9}
$$

## 6. 紧性、M56 及饱和四阶的直接推论

### 6.1 一个一般紧性构造

若某多边形已有一个三阶 PSD 因子分解 $(U_i,W_j)$，则秩上限 $s-2=1$ 使其所有因子秩一。任取 $a_i>0$，定义四阶因子

$$
\widetilde U_i=U_i\oplus(a_i),\qquad
\widetilde W_j=W_j\oplus(0).
$$

所有配对不变，而 $\operatorname{rk}\widetilde U_i=2$、$\operatorname{rk}\widetilde W_j=1$。秩一因子数恰为 $t$，总秩恰为 $3t$。所以 (9) 不能统一提高。

### 6.2 M56 的精确极值性

M56 的八个顶点因子秩二、八个边因子秩一，总秩

$$
8\cdot2+8\cdot1=24=3\cdot8.
$$

故它不是仅有 $(u,w,\dim I)=(5,7,2)$ 的近平衡例，也精确达到任意四阶真实 PSD 完成都必须遵守的秩一收费下界。该结论不声称 M56 的四阶是最小矩阵阶，也不限制另一个不同阶数的提升。

### 6.3 对 M55 真实完成项及均匀秩二一侧的限制

在 M55 的饱和分解 $U_i=X_i+A_i$、$W_j=Y_j+B_j$ 中，(9) 直接写成

$$
\sum_i\operatorname{rk}(X_i+A_i)+
\sum_j\operatorname{rk}(Y_j+B_j)\le3t.
$$

所以两个正交补空间虽可含不定方向，补全后的 $2t$ 个矩阵中仍至少 $t$ 个秩一；这约束的是实际可取的 $A_i,B_j$，不是对 $X_i,Y_j$ 错加 PSD 假设。

若某个四阶分解的全部 $t$ 个顶点因子秩二，则顶点一侧没有秩一因子；(9) 迫使全部 $t$ 个边因子秩一。反过来，若全部边因子秩二，则全部顶点因子秩一。

因此，在 M55 的饱和四阶情形 $u+w=T_4+3=13$ 中，如额外要求顶点一侧全部秩二，真实完成只能是“顶点全秩二、边全秩一”的极值秩剖面；等价地，每个边补全 $Y_j+B_j$ 都必须秩一。M56 自身是近饱和 $\delta=1$ 的例子；本句没有把它误称为饱和实例。

## 7. 任意阶的饱和缺陷分解

现在令矩阵阶 $s$ 任意，沿用 M40/M55 的

$$
\mathcal U=\operatorname{span}\{U_i\},\quad
\mathcal W=\operatorname{span}\{W_j\},\quad
u=\dim\mathcal U,\quad w=\dim\mathcal W,\quad
\mathcal I=\mathcal U\cap\mathcal W,
$$

并写 $\kappa=\dim\mathcal I\le3$、$T_s=s(s+1)/2$。定义饱和缺陷

$$
\delta=T_s+3-u-w\ge0.
$$

由维数公式，

$$
\dim(\mathcal U+\mathcal W)^\perp
=T_s-(u+w-\kappa)
=\delta-(3-\kappa).
$$

所以精确地

$$
\boxed{\delta=(3-\dim\mathcal I)+\dim(\mathcal U+\mathcal W)^\perp.} \tag{10}
$$

右侧两项均非负。饱和 $\delta=0$ 因而同时强制 $\dim\mathcal I=3$ 和 $\mathcal U+\mathcal W=\mathbb S^s$，即 M55 的起点；这不是把不定骨架当成 PSD。M56 中 $\delta=1$、$\kappa=2$、联合张成满空间，正好落在另一种单维缺陷分支。

此外，$t$ 个因子张成各自空间，故 $u\le t$、$w\le t$。结合 $\delta=(T_s+3)-u-w$ 得一般剖面约束

$$
\boxed{(3-\dim\mathcal I)+\dim(\mathcal U+\mathcal W)^\perp
=\delta\ge T_s+3-2t.} \tag{11}
$$

特别地，饱和时

$$
\boxed{t\ge\max\{u,w\}\ge\left\lceil\frac{T_s+3}{2}\right\rceil.} \tag{12}
$$

例如四阶饱和至少需七个顶点/边。式 (11)–(12) 是任意真实 PSD 因子的跨度必要条件，不依赖所选补空间，也不对一般候选提升声称最小复杂度。

## 8. 与主问题的边界

本证明真正使用了相邻零配对对应的矩阵乘积为零、非入射严格正性及循环拼接，克服了“只能对不确定三维骨架取迹正交”的首个障碍。但它没有证明：

* 饱和三维骨架代表本身必可换成 PSD；
* 任意低阶提升都有较低的 $u$ 或 $w$；
* 四阶秩剖面界能推广为关于 $s$ 的顶点数下界；
* 任意 5 局域输入的 $R_n$ 或 $B_n$ 新渐近上下界。

所以这是一项完整但有限的结构定理及 M56 型实例的精确极值证书，主问题仍开放。
