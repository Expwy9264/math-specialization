# M32｜逐提升的极对偶与双侧秩—顶点剖面

## 结论及先行限制

令 $P\subset\mathbb R^2$ 是满维紧多边形且 $0\in\operatorname{int}P$，给定一个 Slater 实对称提升
$$P=\{(x,y):\exists z,\ A_0+xA_1+yA_2+Bz\succeq0\},\qquad Bz=\sum_{j=1}^m z_jB_j, \tag{1}$$
其中 $(B_j)$ 取其张成空间的基。记 $T_s=s(s+1)/2$。

1. **逐提升极对偶（不取最小剖面）**：$P^\circ=\{(u,v):ux+vy\le1\ \forall(x,y)\in P\}$ 有尺寸 $(s,T_s-m-3)$ 的实对称 LMI 提升。这只是一项存在性；三角形与它的极体同为 $(3,0)$ 表示，已说明最小辅助数不按公式互补。
2. **极值因子秩界**：先用 [M4 §1.1](<04-lift-bounds.md>) 删除辅助 PSD 方向，使原始整个提升有界而不改变矩阵阶、辅助数或投影。此时每个最优纤维都可取极值点，能选择因子满足
$$T_{\operatorname{rank}Y_j}\le m+3,\qquad T_{\operatorname{rank}Z_i}\le T_s-m,$$
并形成同一谱松弛 PSD 因子分解。
3. **双侧顶点计数**：若 $\rho,\sigma$ 为满足 $T_\rho\le m+3$、$T_\sigma\le T_s-m$ 的最大整数，则任意有 $(s,m)$ Slater 提升的 $t$ 边形满足
$$\boxed{t\le\min\!\left\{\prod_{i=s-\rho+1}^s\frac{3^i+1}{2}-1,
\prod_{i=s-\sigma+1}^s\frac{3^i+1}{2}-1\right\}.} \tag{2}$$

本文不宣称改进 [M4](<04-lift-bounds.md>)/[M19](<19-local-spectral-dimension.md>) 的常数或全局 $R_n,B_n$。它只是逐提升的结构限制，离全局次指数问题仍有一个平衡的辅助/张成维数压缩缺口。

## 1. 独立性与极提升

$A_0,A_1,A_2$ 模 $W:=\operatorname{span}\{B_j\}$ 必线性独立。两个输出方向模 $W$ 相关会让投影含直线；常数项额外相关会把 (1) 化为输出平移下的正齐次锥，和 $P$ 的有界满维性矛盾。故 $m+3\le T_s$，并且 $\langle A_0,\cdot\rangle$ 在 $W^\perp$ 上非零。

Slater 与 $P$ 的紧性给强 SDP 对偶：
$$h_P(u,v)=\min\{\langle A_0,Y\rangle:Y\succeq0,
 \langle A_1,Y\rangle=-u,\ \langle A_2,Y\rangle=-v,\ Y\in W^\perp\}.$$
在边界归一化 $\langle A_0,Y\rangle=1$，再对非零方向使用齐次性；$u=v=0$ 单独由紧性和正权组合处理，得到
$$P^\circ=\{-\langle Y,(A_1,A_2)\rangle:Y\in W^\perp\cap\mathbb S_+^s,\ \langle A_0,Y\rangle=1\}. \tag{3}$$
归一化空间的方向维数为 $T_s-m-1$，输出秩为 $2$，故辅助纤维维数恰为 $T_s-m-3$。用这些坐标仿射参数化 $Y\succeq0$，即得所需尺寸。只保留“有一个这样的极提升”，不再宣称最小剖面对合。

## 2. 双侧因子秩界

先用 [M4 §1.1](<04-lift-bounds.md>) 的辅助方向去冗余，让原始 lifting polytope 紧。因而对每个顶点的原像纤维、每个对偶最优面都能选极值点，不必额外假设无界最优面有极值点。

对第 $j$ 条边方向 $(u_j,v_j)$，在对偶最优面取极值 $Y_j\succeq0$。对第 $i$ 个顶点 $v_i=(a_i,a_i^2)$，在其原始纤维取极值 $Z_i\succeq0$。剔除辅助变量的配对后，
$$S(a)_{ji}=\langle Y_j,Z_i\rangle
=\langle Y_j,A_0+a_iA_1+a_i^2A_2\rangle. \tag{4}$$

**面侧。** $Y_j$ 的仿射约束空间在 $\mathbb S^s$ 中余维 $m+3$。若 $R=\operatorname{range}Y_j$，$\rho_j=\dim R$，并且 $\mathcal F_R=\{H:\operatorname{range}H\subset R\}$ 与该方向空间有非零交，则 $Y_j\pm\varepsilon H$ 在小范围内仍可行、PSD，违背极值性。由维数论得
$$T_{\rho_j}+(T_s-m-3)\le T_s,\qquad\text{即}\quad T_{\rho_j}\le m+3. \tag{5}$$

**顶点侧。** $Z_i$ 的纤维方向为 $B(\mathbb R^m)$，维数为 $m$。同样，极值性使该方向空间与 $\mathcal F_{\operatorname{range}Z_i}$ 无非平凡交，故
$$T_{\sigma_i}+m\le T_s,\qquad\text{即}\quad T_{\sigma_i}\le T_s-m. \tag{6}$$

这里不能用先前错误的 $m+1$ 或 $T_s-m-2$；三项独立的对偶、输出配对均已计入。

## 3. 双侧秩敏感计数

对 $P_E$ 的固定因子分解 (4)，每个顶点因子 $Z_i$ 的秩至多 $\sigma$。Bhardwaj 的 [Theorem 1.1](https://arxiv.org/html/2610.04498v2#S1.Thmtheorem1) 给出该项乘积上界。

对 $P^\circ$，边面与顶点角色对调；在选定的三面归一化下，其松弛矩阵与 $S(a)$ 的转置只差正行列缩放及排列。二维多边形的每个面都暴露，故所关心的每个极体顶点都由相应 $Y_j$ 表示且秩至多 $\rho$。对同一 Theorem 1.1 再应用一次，得另一乘积。合并即 (2)。

定理给的是全体所列顶点的秩，不是抽样少数顶点。方程 (2) 的右边不存在空乘积问题，因为 $m+3\ge3$、$T_s-m\ge3$，故 $\rho,\sigma\ge2$。

## 4. 与其他界的区别及未证压缩

由 [M4 §2](<04-lift-bounds.md>)/[M19 §5](<19-local-spectral-dimension.md>) 的参数计数，已有 $d\le(m+3)T_s$。对 §1 的极提升再用同一计数给 $d\le(T_s-m)T_s$。这重述已有下界的量级，并不新改进常数。

由乘积的对数可记作
$$\log t\le O\!\left(s\sqrt{\min\{m+3,T_s-m\}}\right). \tag{7}$$
若一个候选提升还能转化为 $\min\{m+3,T_s-m\}\le O(s^\alpha)$，则上面的双侧参数不等式给 $d=O(s^{2+\alpha})$，进而 $s=\Omega(n^{5/(2+\alpha)})$。$\alpha=1$ 给 $\Omega(n^{5/3})$，$\alpha=0$ 给 $\Omega(n^{5/2})$。**这个压缩步骤是未证的新假设，不是本文定理。** 没有它，(2) 没有改变全局 $R_n,B_n$；主问题继续开放。
