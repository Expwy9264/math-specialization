# M59｜抛物线循环支撑的最优 support-only 实 PSD 下界为 3

## 结论与量词

对非负矩阵 $S$，定义同支撑类上的最小实对称 PSD 秩
$$
\rho(\operatorname{supp}S)=
\min\{\operatorname{rank}_{\rm psd}^{\mathbb R}(T):
T\ge0,\ \operatorname{supp}T=\operatorname{supp}S\}.
$$
本文证明 $\rho(\operatorname{supp}S)\le\operatorname{rank}S$，并对简约抛物线 $t$ 边形的循环 facet–vertex 支撑 $M_t$ 证明 $\rho(M_t)=3$（$t\ge3$）。

因此，只依赖零模式、且对全部同支撑非负矩阵有效的下界证书至多给常数 $3$，正行列缩放也不改变该上限。**这不是**原谱松弛矩阵 $S_E$ 的 PSD 秩上界；一般思想及 constructive bound 来源于 [Lee–Theis, arXiv:1203.3961v4, Theorem 1.1、Lemmas 4.1–4.4](https://arxiv.org/pdf/1203.3961v4)，本文给出所需自包含证明和循环剖面。

## 1. 行空间投影构造

令 $q=\operatorname{rank}S$，把第 $k$ 行记为 $r_k$，其行空间为 $W$（维数 $q$）。定义
$$
U_k=\operatorname{span}\{r_k\},\qquad
V_\ell=\operatorname{span}\{r_j:S_{j\ell}=0\}.
$$
若 $S_{k\ell}=0$，显然 $U_k\subseteq V_\ell$；反之若 $r_k=\sum_{j:S_{j\ell}=0}\lambda_jr_j$，取第 $\ell$ 个坐标，右端为零、左端为 $S_{k\ell}$。故
$$
U_k\subseteq V_\ell\iff S_{k\ell}=0.
$$
取 $A_k$ 为到 $U_k$ 的正交投影，$B_\ell=I-\operatorname{proj}_{V_\ell}$，并定义
$$
T_{k\ell}=\langle A_k,B_\ell\rangle
=\operatorname{Tr}(A_kB_\ell).
$$
这些都是 $q$ 阶实对称 PSD 矩阵，所以 $T\ge0$。PSD 因子迹内积为零当且仅当 $A_kB_\ell=0$，本例等价于 $U_k\subseteq V_\ell$，故 $T$ 与 $S$ 支撑完全一致。由此
$$
\boxed{\rho(\operatorname{supp}S)\le q=\operatorname{rank}S.}
$$

## 2. 循环支撑的二阶排除与精确值

将 $M_t$ 的行、列按 $\mathbb Z/t\mathbb Z$ 编号，设第 $k$ 行恰在第 $k,k+1$ 列为零；这是抛物线全部下边与凹上边按循环顺序排列后的支撑。任取同支撑非负 $T$，每行每列都既有零又有正项。任何进行 PSD 分解的行、列因子当然非零。

- **阶一不可能**：所有一阶因子均由正项而为正，任何乘积都不应出现零。
- **阶二不可能**：若 $\langle A_k,B_i\rangle=0$，两个非零二阶 PSD 因子都必须为秩一，且像空间互为正交补；否则非零迹内积必正。

第 $i$ 列在第 $i-1,i$ 两行为零，所以 $A_{i-1},A_i$ 都是秩一，且像空间都等于 $\operatorname{im}(B_i)^\perp$，即互为正标量倍数。绕整个循环联结，存在单位向量 $u$ 与正数 $\alpha_k$ 使
$$
A_k=\alpha_kuu^T\qquad(k\in\mathbb Z/t\mathbb Z).
$$
但每列总有零项，故 $u^TB_iu=0$ 对每个 $i$ 成立。于是该列所有 $\langle A_k,B_i\rangle=0$，与每列都有正项矛盾。因此每个同支撑 $T$ 都需阶至少 $3$，即 $\rho(M_t)\ge3$。

任一简约抛物线 $t$ 边形的松弛矩阵具有该支撑，且每列因子由 $1,a,a^2$ 的仿射函数值组成，普通秩恰为 $3$。用第 1 节构造得反向上界，所以
$$
\boxed{\rho(M_t)=3\qquad(t\ge3).}
$$

## 3. 对主问题的作用边界

二阶谱矩多边形松弛矩阵普通秩至多 $3$，故本文件封顶一切 support-wide 下界证书为常数 $3$，不能让矩形覆盖、fooling set、二部图或 poset 嵌入单独产生随 $n$ 增长的 PSD 下界。对角 PSD 秩与非负秩的不等式方向也不能用于把非负秩下界直接搬进一般 PSD 提升。

这不排除使用正项数值大小、$(1,a,a^2)$ 列空间、谱隙代数关系或提升铅笔几何的方法；也不排除仅对抛物线松弛子类有效、因而不覆盖本构造 $T$ 的公式。实际谱矩多边形可有 $s(E)>3$，与本文无冲突，主问题仍未改变。
