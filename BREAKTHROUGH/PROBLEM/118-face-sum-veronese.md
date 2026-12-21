# M118｜整面秩一 Minkowski/Veronese 接口：一般障碍与饱和二分法

## 0. 结论与范围

本文研究一种比“为每个因子选定一个有限秩一展开”更强的接口：把每个顶点因子值域上的**整条秩一 Veronese 轨迹**同时放入一个公共线性空间，并要求一个公共线性投影保持全部边配对。允许任意有限矩阵阶、任意实系数和任意有限辅助变量；不要求 Slater、共同对角化或因子秩一。

结论是：

1. 在共同核为零时，这种接口自动给出连续有限像和抛物线非负四次截面，可直接使用 M115；但它也迫使不同顶点的因子值域两两交为零。
2. 对 M82 的整体饱和分解，若共同核为零，则该接口存在当且仅当所有顶点因子的共同秩 $k$ 等于 $1$。$k\ge2$ 时根本不存在；$k=1$ 时原因子空间已经可用，只恢复 M115 的 $t\le N_s$，没有额外的秩剖面收益。
3. 任意 $t\ge4$ 的抛物线多边形都有直接对角饱和分解，满足 $k=t-2\ge2$ 且共同核为零。因此第二部分不是空条件，并给出任意阶、任意增长秩的精确反例族。

这里的“整面/整 Veronese”假设不可删去。本文**不**排除只为每个高秩因子精心挑选有限个秩一块的嵌入，也不排除换到另一支因子分解；故不改变 $R_n$ 或 $B_n$。

## 1. 全部量词和接口定义

先令 $P\subset\mathbb R^2$ 为任意满维紧 $t$ 边形，齐次顶点为 $\bar v_i\in\mathbb R^3$，边泛函为 $\ell_j$，并令
$$C_P=\{x\in\mathbb R^3:\ell_j(x)\ge0\ (1\le j\le t)\}.$$
选取规范化使 $\bar v_i$ 是 $C_P$ 的不同极射线，且边泛函张成 $(\mathbb R^3)^*$。固定任意 order-$S$ 实对称 PSD 松弛因子分解
$$\langle U_i,W_j\rangle=\ell_j(\bar v_i),\qquad
U_i,W_j\in\mathbb S_+^S. \tag{1}$$
记
$$R_i=\operatorname{range}U_i,\qquad r_i=\dim R_i,\qquad
K=\bigcap_{j=1}^t\ker W_j.$$
本文所称**非退化整 Veronese 嵌入**由以下数据组成：

* 一个实线性子空间 $V\subseteq\mathbb S^S$；
* 对每个 $i$，$U_i\in V$，且
  $$zz^T\in V\qquad\hbox{对每个 }z\in R_i; \tag{2}$$
* 一个线性映射 $\Lambda:V\to\mathbb R^3$，对**所有** $X\in V$ 和**所有**边 $j$ 满足
  $$\ell_j(\Lambda(X))=\langle X,W_j\rangle; \tag{3}$$
* 非退化性 $K=\{0\}$。

条件 (2) 等价于把每个 $\mathbb P(R_i)$ 的二阶 Veronese 像都放进 $V$。它比“存在一组谱分解的秩一项属于 $V$”强，正是本文所审计的整面 Minkowski/Veronese 接口。条件 (3) 是公共仿射投影保持所有边的精确量词，不只是形式 Kronecker 展开。

若 $K\ne0$，可向 $K^\perp$ 压缩全部矩阵。由于 $W_j$ 的支撑已在 $K^\perp$ 内，(1) 和 (3) 所见的配对不变；因此共同核正是可以先删除的冗余方向。以下把 $K=0$ 明确保留在定理中，而不暗中省略压缩后秩和饱和性可能改变这一事实。

## 2. 一般整面定理

**定理 A.** 对上述任意非退化整 Veronese 嵌入，以下成立。

(i) 对任意 $i\ne k$，
$$\boxed{R_i\cap R_k=\{0\}.}\tag{4}$$
等价地，两个矩阵面 $\operatorname{face}(U_i)$ 与 $\operatorname{face}(U_k)$ 没有共同的非零秩一元。

(ii) 若 $P=P_E$ 是抛物线谱多边形，$\bar v_i=(1,a_i,a_i^2)$，则 M115 的全部几何输入在 $V$ 上成立，并给总顶点数界
$$\boxed{t\le N_S,}\tag{5}$$
其中 $N_S=\mathcal B_{S-1}/2$ 与 M115 相同，闭式为
$$N_S=\frac{3^S+4S-4+3(-1)^S}{8};$$
特别地 $S=5$ 时为 $32$。

**证明.** 首先，由 (3) 及 $W_j\succeq0$，任意 $X\in V\cap\mathbb S_+^S$ 都满足 $\Lambda(X)\in C_P$。又对 $X=U_i$，(1)、(3) 给
$$\ell_j(\Lambda(U_i))=\ell_j(\bar v_i)\quad\hbox{对所有 }j,$$
而边泛函张成对偶空间，故 $\Lambda(U_i)=\bar v_i$。

固定 $z\in R_i$。存在 $\varepsilon>0$ 使
$$0\preceq \varepsilon zz^T\preceq U_i.$$
事实上写 $z=U_i^{1/2}y$，则
$$\varepsilon(x^Tz)^2=\varepsilon(y^TU_i^{1/2}x)^2
\le \varepsilon\|y\|^2x^TU_ix,$$
取 $\varepsilon\|y\|^2\le1$ 即可。由 (2)，$Z:=\varepsilon zz^T$ 和 $U_i-Z$ 都属于 $V\cap\mathbb S_+^S$。于是
$$\bar v_i=\Lambda(U_i)=\Lambda(U_i-Z)+\Lambda(Z)$$
是 $C_P$ 中两个点的和。因为 $\bar v_i$ 所在射线是极射线，必有
$$\Lambda(Z)=q_i(z)\bar v_i,\qquad q_i(z)\ge0. \tag{6}$$
这正是暴露面的 face-sum 恒等式：秩一项不能分流到别的顶点、边或内部。结合 (3)，它还给出逐块的精确比例方程
$$\langle Z,W_j\rangle=q_i(z)\,\ell_j(\bar v_i)\qquad(1\le j\le t). \tag{6a}$$
事实上，这一局部结论不需要整 Veronese 假设：只要某个秩一 $Z\in V\cap\mathbb S_+^S$ 满足 $Z\preceq U_i$ 且 $U_i-Z\in V$，同一证明就给出 (6) 和 (6a)。所以任意受控 Minkowski 秩一分解都必须是“顶点对齐”的，不能产生不同顶点子多边形之间的非平凡面合并。

若 $z\in R_i\cap R_k$，同一个 $Z$ 同时给出
$$\Lambda(Z)=q_i(z)\bar v_i=q_k(z)\bar v_k.$$
不同顶点的极射线不同，故 $q_i(z)=q_k(z)=0$，即 $\Lambda(Z)=0$。由 (3)，对所有 $j$ 都有
$$0=\ell_j(\Lambda(Z))=\langle Z,W_j\rangle.$$
两个矩阵均 PSD，故 $ZW_j=W_jZ=0$，从而 $\operatorname{range}Z\subseteq K$。非退化性 $K=0$ 给 $Z=0$，所以 $z=0$，证明 (i)。

下面令 $P=P_E$。定义实射影二次轨迹
$$X_V=\{[z]\in\mathbb{RP}^{S-1}:zz^T\in V\}.$$
若 $[z]\in X_V$ 且 $\Lambda(zz^T)=0$，刚才相同的 PSD 零配对论证给 $z\in K=0$，不可能。因此 $\Lambda(zz^T)$ 是 $C_P$ 中非零点，可唯一写成
$$\Lambda(zz^T)=D_0(z)(1,x(z),y(z)),\qquad D_0(z)>0,\quad (x(z),y(z))\in P_E.$$
三个坐标 $D_0,D_1=D_0x,D_2=D_0y$ 都是 $z$ 的实二次齐次型，故
$$\Phi([z])=(x(z),y(z))$$
在整个 $X_V$ 上连续。四次型
$$F=D_0D_2-D_1^2$$
在 $X_V$ 上非负，因为 $P_E\subset\{y\ge x^2\}$。当 $F=0$ 时，$\Phi([z])$ 属于有限集 $P_E\cap\{(a,a^2):a\in E\}$，所以 $\Phi$ 在该零集的每个连通分量上为常数。

对任意顶点 $i$，任取 $0\ne z\in R_i$。式 (6) 和 $D_0(z)>0$ 给 $q_i(z)>0$，故 $[z]\in X_V\cap\{F=0\}$ 且 $\Phi([z])=v_i$。不同顶点因而占据不同的零集连通分量。M115 引理 B 直接给
$$t\le b_0(X_V\cap\{F=0\})\le N_S,$$
证明 (ii)。$\square$

**接口含义.** 非负截面与连续有限像不是额外猜测，而是 (2)–(3) 和 $K=0$ 的后果；真正的新限制是 (4)。此外，每个整个 $\mathbb P(R_i)$ 都在 $F=0$ 中并映到同一个顶点，所以 M115 仍只按“每顶点一个连通分量”收费，并不自动产生 $\sum_i r_i$ 或按 $r_i$ 加权的更强拓扑界。

## 3. M82 整体饱和类的精确二分

沿用 M76/M82 的总秩
$$R=\sum_i r_i+\sum_j\operatorname{rk}W_j.$$
假设当前 order-$s$ 分解整体饱和，$R=(s-1)t$，且 $K=0$。M82 定理 2 给出整数 $1\le k\le s-2$，使
$$r_i=k,\qquad \operatorname{rk}W_j=s-k-1,$$
并且每条边的联合值域维数为 $k+1$。因而相邻顶点值域交空间维数为
$$\dim(R_j\cap R_{j+1})=2k-(k+1)=k-1. \tag{7}$$

**定理 B（饱和二分法）。** 在上述量词下，原阶非退化整 Veronese 嵌入存在当且仅当 $k=1$。

* 若 $k\ge2$，式 (7) 与定理 A(i) 矛盾，故不存在这样的嵌入。
* 若 $k=1$，每个 $R_i$ 都是一维，取 $V=\mathcal U:=\operatorname{span}\{U_i\}$ 即满足 (2)。M40 的唯一线性映射 $L:\mathcal U\to\mathbb R^3$ 满足 (3)，所以原空间已经给出所需嵌入。

在后一情形，定理 A(ii) 只给 $t\le N_s$，即原 M115 的秩一顶点界；没有覆盖新秩档。在前一情形，接口完全不可用。故对非退化整体饱和类，整面 Minkowski/Veronese 机制**精确地只能恢复原界或失败**，不存在介于两者之间的秩剖面计费。

增大环境阶也不能绕过值域障碍：若把原 $U_i$ 等距嵌入更高阶空间，原非零值域交仍为非零值域交；对任何保持全部边配对且共同核为零的新环境，定理 A(i) 同样适用。若新环境有共同核，则须先压缩，不能把压缩后消失的交空间当作原分解已经通过整面检验。

## 4. 任意阶精确反例族及秩一紧例

取任意整数谱 $E=\{a_1<\cdots<a_t\}$，使用相邻下边及首尾上边的标准松弛 $S_{ij}=\ell_j(\bar v_i)$。直接对角分解为
$$U_i=\operatorname{diag}(S_{i1},\ldots,S_{it}),\qquad W_j=E_{jj},\qquad S=t. \tag{8}$$
因为每个顶点恰有两条入射边，
$$r_i=t-2,\qquad \operatorname{rk}W_j=1,\qquad R=t(t-1)=(S-1)t,$$
所以 (8) 整体饱和，$k=t-2$。又 $\cap_j\ker E_{jj}=0$。对 $t\ge4$，定理 B 排除整 Veronese 嵌入。更具体地，对相邻顶点 $v_1,v_2$，式 (7) 给出维数 $t-3\ge1$ 的值域交；取一条同时非入射于这两个顶点的边 $f$，则 $e_f$ 是交空间中的非零向量，而 $W_f e_f=e_f$ 明确排除了它落入共同核。

同一多边形也有秩一顶点侧的饱和分解，说明上述障碍是对**固定因子侧和固定整面接口**的，而不是多边形本身的提升下界。交换 (8) 的两侧，令
$$\widetilde U_i=E_{ii},\qquad
\widetilde W_j=\operatorname{diag}(S_{1j},\ldots,S_{tj}). \tag{9}$$
则
$$\langle\widetilde U_i,\widetilde W_j\rangle=S_{ij},\qquad
\operatorname{rk}\widetilde U_i=1,$$
且 (9) 仍整体饱和并有共同核零。对任意对角矩阵 $X=\operatorname{diag}(x_1,\ldots,x_t)$，定义
$$\Lambda(X)=\sum_{i=1}^t x_i\bar v_i.$$
于是
$$\ell_j(\Lambda(X))=\sum_i x_i\ell_j(\bar v_i)
=\langle X,\widetilde W_j\rangle,$$
所以 (9) 明确实现定理 B 的 $k=1$ 分支。这也证明不能由本文推出“该多边形没有其他可控秩一表示”。

## 5. 与有限展开、M116 及主问题的边界

* 若只要求每个 $U_i$ 的某一个有限谱分解进入 $V$，逐块比例方程 (6a) 仍成立，但不同值域可以在没有共同有限秩一项的情况下相交，故定理 A(i) 的值域交结论不再适用。本文不声称排除这种较弱接口。
* 矩形参数化 $U=ZZ^T$ 的秩档 Betti 计数（M116）不需要把整条 $\mathbb P(R_i)$ 嵌入原空间，也不受本文障碍影响。
* 定理 A(ii) 是在整 Veronese 嵌入已经存在的强假设下恢复 $t\le N_S$；它不是对一般 order-$S$ 提升的新顶点界。
* 直接对角反例族覆盖所有 $t\ge4$，并有任意大的矩阵阶和顶点秩；它不是单个固定小例。但交换因子后的 (9) 同时说明，本文不能推出任何一般 LMI 阶下界。

因此本文不改变 $R_n$、$B_n$，也不改变 M116 的 order-5 数值界。其新内容是一个任意秩的 face-sum 交空间障碍，以及非退化整体饱和类中“仅 $k=1$ 可用、$k\ge2$ 完全不可嵌入”的精确接口分类。

## 6. 可运行核验

随附 `verify-face-sum-veronese.py` 用 SymPy 有理数精确构造 $E=\{1,\ldots,t\}$，对 $4\le t\le12$ 核验：

1. (8) 的全部松弛配对、饱和秩预算、$k=t-2$、共同核零，以及相邻值域交维数 $t-3$；
2. 显式公共向量 $e_f$ 满足 $W_fe_f=e_f$，故确实触发定理 A 的障碍；
3. (9) 的全部配对、$k=1$ 饱和预算、共同核零，以及 $\Lambda$ 对一般对角矩阵保持所有边恒等式。

脚本只核验显式构造；一般定理由上述 face-sum 证明承担。
