# M53｜四点谱的统一有理双次数障碍与显式二局域实现

## 结论与范围

对任意固定四节点，目标谱 $(-R,-r,r,R)$ 的内外比 $r/R\to1$ 时，所需的严格单调有理插值双次数无界。一个三量子位二局域 Hermitian 族精确实现这种目标，因此即使固定 $n=3$，也不存在覆盖全部实系数 5-局域输入的统一有理双次数。

这只否定 M44–M50 的统一次数归约，不反驳逐输入公式，也不是 $s$、$R_n$ 或 $B_n$ 下界。

## 1. 固定双次数不能一致逼近异号分段常值

固定 $x_1<x_2<x_3<x_4$，令
$$
K=[x_1,x_2]\cup[x_3,x_4],\qquad
S_X=-1\ \text{于 }[x_1,x_2],\qquad S_X=+1\ \text{于 }[x_3,x_4].
$$
$\mathcal Q_N$ 表示分子、分母次数均至多 $N$ 且在 $K$ 上无极点的实有理函数，并定义
$$
e_N(X)=\inf_{H\in\mathcal Q_N}\max_{x\in K}|H(x)-S_X(x)|.
$$

**引理。** 对每个 $N$ 都有 $e_N(X)>0$。

**证明。** 反设存在 $H_k=f_k/g_k\in\mathcal Q_N$ 使 $\max_K|H_k-S_X|\le1/k$。给每组 $(f_k,g_k)$ 的联合系数向量作范数一归一，取子列得次数至多 $N$ 的极限多项式 $f,g$。足码充分大时 $|H_k|\le3$ 于 $K$。

若 $g\equiv0$，固定 $x\in K$，由 $g_k(x)\to0$ 和 $|f_k(x)/g_k(x)|\le3$ 得 $f_k(x)\to0$；在 $N+1$ 个不同点应用即得 $f\equiv0$，违背联合范数一。故 $g\not\equiv0$。在每个 $g(y)\ne0$ 的 $y\in K$ 上，$H_k(y)\to f(y)/g(y)$，其绝对值至多 $3$。若 $x_0\in K$ 是 $g$ 的零点，则 $f$ 在 $x_0$ 的零点重数至少与 $g$ 相同，否则邻域内的 $|f/g|$ 无界。消去全部这类公因子，得到次数不增且在 $K$ 上无极点的有理函数 $Q$，并在稠密集上有 $H_k\to Q$。

另一方面 $H_k\to S_X$ 一致成立，所以 $Q=S_X$ 在两个闭区间上成立。可是有理函数若在 $[x_3,x_4]$ 上恒为 $+1$，分子减分母在该区间恒零，故它作为有理函数恒为 $+1$，不可能又在 $[x_1,x_2]$ 上恒为 $-1$。矛盾。证毕。

## 2. 从四点插值到一致逼近

设 $F\in\mathcal Q_N$ 在 $J=[x_1,x_4]$ 上严格递增并插值 $(-R,-r,r,R)$。由节点值 $F(x_1)=-R$、$F(x_4)=R$ 和单调性得 $|F|\le R$ 于 $J$。在首末两段分别有
$$
-1\le F/R\le-r/R,\qquad r/R\le F/R\le1.
$$
故
$$
\max_K|F/R-S_X|\le1-r/R,
\qquad e_N(X)\le1-r/R.
$$
若此族插值的双次数统一不超过 $N$，则 $r/R\uparrow1$ 与 $e_N(X)>0$ 矛盾。因此最小双次数 $\rho(X,Y_{r,R})\to\infty$。

## 3. 合法的三量子位二局域实例

对 $0<\varepsilon<1/2$ 定义
$$
H_\varepsilon=Z_0+X_0(\varepsilon Z_1+\varepsilon^2Z_2).
$$
两项至多二局域。由反对易关系，
$$
H_\varepsilon^2=I_0\otimes\left(1+(\varepsilon Z_1+\varepsilon^2Z_2)^2\right).
$$
后部 $\varepsilon Z_1+\varepsilon^2Z_2$ 的取值为 $\pm(\varepsilon+\varepsilon^2)$ 和 $\pm(\varepsilon-\varepsilon^2)$，所以 $H_\varepsilon$ 恰有四个不同特征值，每个二重：
$$
-R_\varepsilon,\quad-r_\varepsilon,\quad r_\varepsilon,\quad R_\varepsilon,
$$
其中
$$
R_\varepsilon=\sqrt{1+(\varepsilon+\varepsilon^2)^2},
\qquad
r_\varepsilon=\sqrt{1+(\varepsilon-\varepsilon^2)^2}.
$$
有 $0<r_\varepsilon<R_\varepsilon$、$r_\varepsilon/R_\varepsilon\to1$ 且 $R_\varepsilon-r_\varepsilon\sim2\varepsilon^3$。所以对任意固定四节点 $X$，
$$
\boxed{\rho(X,\sigma(H_\varepsilon))\longrightarrow\infty
\qquad(\varepsilon\downarrow0).}
$$
这已经排除了固定 $n=3$ 的统一有理 $D_3$，更排除整个实系数类的统一 $2^{o(n)}$ 次数序列。
