# M70｜magnitude 子锥的线性可选带分类与一般 Hadamard 开方屏障

## 0. 范围

本文证明两个独立、限定范围的结论。

1. 对未开根的 magnitude 三矩锥，完整刻画哪些根子锥能从原输出的线性截面得到，并给出增加一个输出方程时的精确通用尺寸开销。
2. 对完全一般的非负矩阵，证明不能由其 Hadamard 平方的小 PSD 分解反向控制原矩阵的 PSD 分解尺寸；分离可以是任意大的。

第一部分不把“面”混同于“可被输出方程选出”：非相邻两点虽不构成面，仍可由一个输出方程选出。第二部分的矩阵一般不是平面多边形的松弛矩阵，故绝不给出 $R_n$ 或 $B_n$ 下界。主问题仍未解决。

## 1. 一个输出方程的尺寸引理

设 $C\subset\mathbb R^d$ 已有实对称 LMI 表示
\[
C=\{x:\exists z\in\mathbb R^m,\ L(x,z)\succeq0\},
\]
其中 $L$ 是 $k$ 阶仿射对称铅笔。取任意线性或仿射函数 $\ell(x)$，令
\[
C_\ell=C\cap\{x:\ell(x)=0\}.
\]
则 $C_\ell$ 有不增加辅助变量的 $(k+1,m)$ 表示。

**证明。** 在 $L$ 的最后一行和最后一列的第一个交叉位置放 $\ell(x)$，其余新交叉项为零，右下角强制为零；也就是
\[
\widetilde L(x,z)=
\begin{pmatrix}
L(x,z)&\ell(x)e_1\\
\ell(x)e_1^T&0
\end{pmatrix},
\qquad e_1=(1,0,\ldots,0)^T\in\mathbb R^k. \tag{1}
\]
若 $\widetilde L\succeq0$，取含最后一行及原矩阵第 $i$ 行的二阶主子矩阵。对角元为 $L_{ii}$ 和 $0$，交叉元在 $i=1$ 时为 $\ell$、其余时候为零，故其行列式非负迫使 $\ell=0$。于是新交叉列为零，而 $L\succeq0$。反向，若 $L\succeq0$ 且 $\ell=0$，则 (1) 就是 $L\oplus[0]$，显然半正定。输出恰为 $C_\ell$，矩阵阶增加一，辅助数不变。证毕。

这里不是免费附加等式的约定，而是显式的 $(k+1)$ 阶 LMI。

## 2. 三矩锥中全部输出线性可选子锥

固定有限集 $U=\{u_1,\ldots,u_N\}$，点互异，记
\[
C(U)=\operatorname{cone}\{(1,u,u^2):u\in U\}\subset\mathbb R^3.
\]
对 $W\subseteq U$ 写 $C_W=\operatorname{cone}\{(1,w,w^2):w\in W\}$，并约定 $C_\varnothing=\{0\}$。称 $C_W$ **输出线性可选**，如果存在线性子空间 $H\subseteq\mathbb R^3$ 使
\[
C_W=C(U)\cap H. \tag{2}
\]
这恰好涵盖“在完整原锥的既有输出上增加一个或多个线性方程”。它不包含只在隐藏辅助变量上加方程的做法。

### 定理 1（完整分类）

输出线性可选的情形恰为
\[
W=U,\qquad W=\varnothing,\qquad |W|=1,\qquad |W|=2.
\]
因此，当 $N\ge3$ 时，任何满足 $3\le|W|<N$ 的带都不能由完整原输出的线性截面得到。对任意 $|W|\le2$，一个方程即足够；给定 $C(U)$ 的任意 $(k,m)$ 齐次 LMI，均可由引理给 $C_W$ 一个 $(k+1,m)$ 表示，系数选自原实数域。

**证明。** $W=U$ 无需方程；$W=\varnothing$ 取质量坐标 $m_0=0$，而 $C(U)$ 中质量为零的非负组合只能是零，故得到零锥。

### 单点

设 $W=\{a\}$。取 $q(t)=(t-a)^2$ 及其在矩坐标上的配对
\[
Q(m_0,m_1,m_2)=m_2-2am_1+a^2m_0.
\]
每个 $m\in C(U)$ 都是有限非负组合 $m=\sum_{u\in U}\omega_u(1,u,u^2)$，故
\[
Q(m)=\sum_u\omega_u(u-a)^2.
\]
它在 $C(U)$ 上非负，且为零当且仅当所有 $u\ne a$ 的权为零。于是 $C_W=C(U)\cap\ker Q$。

### 任意两点，包括非相邻点

设 $W=\{a,b\}$，$a<b$。取
\[
q(t)=(t-a)(t-b),\qquad Q(m)=m_2-(a+b)m_1+abm_0.
\]
由于 $q(a)=q(b)=0$，有 $C_W\subseteq C(U)\cap\ker Q$。

证明反向包含。取 $m\in C(U)\cap\ker Q$。质量 $m_0=0$ 时 $m=0$，已属于 $C_W$。否则将 $m$ 除以 $m_0$，并把质量归一到一，记所得点为 $(x,y)\in P_U$，其中
\[
P_U=\operatorname{conv}\{(u,u^2):u\in U\},\qquad y=(a+b)x-ab. \tag{3}
\]
抛物线在 $t=a$ 的切线 $y=2ax-a^2$ 支撑整个 $P_U$，因为
\[
u^2-2au+a^2=(u-a)^2\ge0
\]
对所有谱顶点成立，进而对凸组合成立。代入 (3) 的直线方程得
\[
(a+b)x-ab\ge2ax-a^2\quad\Longrightarrow\quad x\ge a.
\]
同理，$t=b$ 的切线给出 $y\ge2bx-b^2$，代入得 $x\le b$。所以 $a\le x\le b$，而 (3) 的直线在这一段上恰是 $(a,a^2)$ 与 $(b,b^2)$ 之间的线段。故 $(x,y)$ 是这两点的凸组合，撤销质量归一化即得 $m\in C_W$。注意这里从不需要 $q$ 在非相邻点的区间内非负；可能有不同谱权产生的同一弦点，但不影响输出等式。

### 至少三个不同根不能再被输出线性切出

假设 $W$ 为真子集且 $|W|\ge3$。取其中三个不同点 $a,b,c$。三条向量 $(1,a,a^2),(1,b,b^2),(1,c,c^2)$ 的行列式为非零 Vandermonde 行列式，故张满 $\mathbb R^3$。若 (2) 成立，则 $H$ 包含整个 $C_W$ 的线性包，只能是 $H=\mathbb R^3$，于是 $C(U)\cap H=C(U)\ne C_W$，矛盾。证毕。

### 与“面”的精确区别

在上述两点情形中，只有当 $a,b$ 在排序后的 $U$ 中**全局相邻**时，$q(t)=(t-a)(t-b)$ 才在所有 $U$ 上非负；这时 $Q$ 暴露一个二维面。非相邻时，$q$ 在中间谱点为负，所以 $C_W$ 不是面，但仍如定理所示能被一个输出等式选出。单点总由平方 $(t-a)^2$ 暴露。至少三个根时，任何在它们上都为零的二次式必恒为零，因而也不存在二次式暴露的真面。

这给出 M52 遗留问题的明确分界：任意两点 magnitude 基锥都能直接从完整基锥以一个输出方程、矩阵阶加一取得，无需另给该两点基锥的提升；三点或更多的真带则必须改变辅助表示，或另给带锥构造，不能只切完整输出。

### 推论 1（只假设完整基锥提升的两点根带公式）

令 $U\subset[0,\infty)$，$h>0$，$E=\{\pm\sqrt{h^2+u^2}:u\in U\}$，并设完整的齐次 $C(U)$ 有尺寸 $(k,m)$ 的实对称 LMI。把 $U$ 任意分成 $G=\lceil N/2\rceil$ 个至多两点的互不相交子集。则 $C(E)$ 有精确齐次 LMI，满足
\[
\boxed{S\le 6G(k+2),\qquad M\le G(6m+10)-3.}\tag{4}
\]

**接口记数。** 定理 1 给每个子集 $U_g$ 的基锥尺寸 $(k+1,m)$。M52 定理 2 的两点条件 $r_2\le r_1+r_2$ 自动成立，单点退化情形由 M42 已含在内；其每带尺寸为 $(6+6k_g,7+6m_g)$。M42 第 4 节将各带三维输出相加，并计入 $3G-3$ 个核辅助变量，立即得到 (4)。这是把两条已证明接口代入后的完整尺寸公式，没有隐藏的新放大。它随 $G$ 线性增长，所以对谱点数随参数指数增长的一般受控根谱仍不给出次指数结论；三点以上带仍是不可跳过的任务。

## 3. 一般矩阵的反向 Hadamard 开方没有尺寸函数

对非负矩阵 $M$，写 $\operatorname{rank}_{\rm psd}M$ 为最小实对称 PSD 因子分解阶数，$M\circ M$ 为逐项平方。

### 引理 2（逐项平方会抹掉复杂性）

若 $N$ 是任意实矩阵且 $\operatorname{rank}N=r$，则
\[
\operatorname{rank}_{\rm psd}(N\circ N)\le r. \tag{5}
\]
若 $N$ 非负，则右边仍是同一非负矩阵。

**证明。** 取秩分解 $N_{ij}=u_i^Tv_j$，其中 $u_i,v_j\in\mathbb R^r$。定义实对称 PSD 矩阵
\[
X_i=u_iu_i^T,\qquad Y_j=v_jv_j^T.
\]
则
\[
\operatorname{Tr}(X_iY_j)=(u_i^Tv_j)^2=N_{ij}^2.
\]
这就是 $N\circ N$ 的 $r$ 阶实对称 PSD 因子分解。证毕。

反向不存在任何仅依赖 $\operatorname{rank}_{\rm psd}(N\circ N)$ 的函数来控制 $\operatorname{rank}_{\rm psd}N$。下面给出显式整数值平方矩阵，而非参数计数或非构造性存在证明。

### 定理 2（无界分离）

存在一列非负矩阵 $N_k$，使
\[
\operatorname{rank}(N_k)=k,\qquad
\operatorname{rank}_{\rm psd}N_k\ge\sqrt{k},\qquad
\operatorname{rank}_{\rm psd}(N_k\circ N_k)\le2. \tag{6}
\]

**构造与证明。** 选取递增奇素数 $3=p_1<p_2<\cdots$，令 $n_i=(p_i+1)/2$，故 $2n_i-1=p_i$。定义
\[
(Q_k)_{ij}=n_i+n_j-1\quad(1\le i,j\le k),\qquad
N_k=(\sqrt{(Q_k)_{ij}})_{i,j=1}^k,
\]
全部取正平方根，故 $Q_k=N_k\circ N_k$。

先有显式二阶 PSD 分解。因 $n_i\ge2$，
\[
(Q_k)_{ij}=(n_i-1)+n_j
=\operatorname{Tr}\!\left[
\operatorname{diag}(n_i-1,1)\operatorname{diag}(1,n_j)
\right],
\]
两个对角因子均二阶实对称 PSD，故 $\operatorname{rank}_{\rm psd}Q_k\le2$。

再证 $\operatorname{rank}N_k=k$。固定 $k$，令
\[
F_k=\mathbb Q(\sqrt p:p\text{ 为小于 }p_k\text{ 的素数}).
\]
$N_k$ 的右下角是 $\sqrt{p_k}$。其余每个条目都在 $F_k$ 中：旧对角元是 $\sqrt{p_i}$，$i<k$；而非对角整数 $n_i+n_j-1$ 在 $i=k$ 或 $j=k$ 时也小于 $p_k$，因为另一指标严格更小。其素因子分解只含小于 $p_k$ 的素数，故其正平方根属于 $F_k$。

对 $k$ 归纳。$k=1$ 显然满秩。设 $N_{k-1}$ 满秩。把 $N_k$ 的右下角换为变量 $x$，记所得矩阵为 $M_k(x)$，按最后一行展开行列式，得到
\[
\det M_k(x)=x\det N_{k-1}+\beta,
\]
其中 $\beta\in F_k$且$\det N_{k-1}\in F_k\setminus\{0\}$。若 $N_k$ 奇异，则
\[
\sqrt{p_k}=x=-\frac{\beta}{\det N_{k-1}}\in F_k,
\]
与 $p_k$ 在 $\mathbb Q$ 的平方类中独立于所有较小素数矛盾。故 $N_k$ 满秩。

最后，若某个 $r$ 阶 PSD 因子分解给 $N_{ij}=\operatorname{Tr}(X_iY_j)$，把各实对称矩阵条目向量化即表明 $\operatorname{rank}N\le r^2$。因此 $r\ge\sqrt{k}$，得到 (6)。证毕。

特别地，不可能有函数 $f$ 对所有非负 $N$ 给出
\[
\operatorname{rank}_{\rm psd}N\le f(\operatorname{rank}_{\rm psd}(N\circ N)),
\]
这里只能证明一般矩阵机制被封死，不能直接推出抛物线谱的两种不同反射边乘积也有此分离，更不能把 $N_k$ 当作某个谱多边形的三秩松弛矩阵。

## 4. 对主问题的限量含义

- M52 的两点带判据没有带宽障碍。定理 1 说明，任何两点基锥都能从完整 magnitude 锥以一个方程、增加一阶得到；需要分别估计的困难只从至少三点的带开始。
- 三点以上带的失败量词是“原输出的线性截面”。并非所有带辅助变量的任意 LMI 都不能提取，也不是一般 LMI 下界。若继续此路线，首个不可省略步骤正是构造非输出线性的辅助选择，或直接处理带内三矩几何。
- 定理 2 只排除“把平方谱松弛矩阵当一般 Hadamard 平方来开方”的通用矩阵归约。实际开方谱使用两条不同的反射边因子而非同一个矩阵，且抛物线松弛矩阵普通秩为三；必须利用这些特殊代数和零配对，不能套用一般矩阵尺寸关系。
- 以上均未改变 $R_n,B_n$ 的已知全局上下界，也未给出任意三点以上带的次指数估计。

素数平方构造是对 Fawzi–Gouveia–Parrilo–Robinson–Thomas, arXiv:1407.4095v1 §5.1、§5.3 中平方根秩装置的独立重推和 PSD 反向比较；本文全部不等式与满秩论证已在上面自包含给出，不依赖文献中的黑箱定理。
