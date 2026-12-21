# M116｜任意秩抛物线 PSD 因子的矩形参数化 Betti 界及 order-5 总顶点界

## 0. 结论与量词

令 $E=\{a_1<\cdots<a_t\}\subset\mathbb R$，$t\ge3$，并令
$$P_E=\operatorname{conv}\{(a_i,a_i^2):1\le i\le t\}.$$
固定 $P_E$ 的任意一支 order-$s$ 实对称 PSD 松弛因子分解
$$\ell_e(v)=\langle U_v,W_e\rangle,\qquad
U_v,W_e\in\mathbb S_+^s,$$
其中 $v$ 遍历全部 $t$ 个谱顶点，$e$ 遍历全部 $t$ 条边。这里允许任意实系数和任意有限辅助变量；不要求 Slater、极值因子、共同对角化、连续性或有理性。以下论证始终使用这一支固定分解，不换代表。

沿用 M115、M80 的记号。对 $q\ge3$，令 $Y_{q-1}\subset\mathbb{CP}^{q-1}$ 为任一非奇异复四次超曲面，$\mathcal B_{q-1}$ 为其总 Betti 数，并记
$$N_q:=\frac12\mathcal B_{q-1}.$$
等价地，若
$$\chi_m=4\sum_{j=0}^{m-1}(-4)^{m-1-j}\binom{m+1}{j},$$
则 $\mathcal B_m=\chi_m$（$m$ 奇）且 $\mathcal B_m=2m-\chi_m$（$m$ 偶）。又令
$$C(s,k)=\prod_{j=s-k+1}^{s}\frac{3^j+1}{2}-1
\quad(1\le k\le s-2),\qquad C(s,0)=0.$$

**定理 A（秩至多 $r$ 的矩形 Betti 界）。** 对每个整数 $1\le r\le s-2$，
$$\boxed{\#\{v:\operatorname{rk}U_v\le r\}\le N_{sr}.}$$
这里左边包含所有秩 $1,2,\ldots,r$ 的顶点因子，不要求它们是秩一 Veronese 轨迹上的点。证明不是把 $U_v$ 的谱分解各项分别加入原线性空间，而是统一参数化 $U=ZZ^T$，$Z\in\mathbb R^{s\times r}$。

**定理 B（覆盖全部秩档的总顶点界）。** 对每个整数 $1\le r\le s-2$，
$$\boxed{t\le N_{sr}+C(s,s-r-2).}$$
因而
$$t\le\min_{1\le r\le s-2}\bigl(N_{sr}+C(s,s-r-2)\bigr).$$
第一项计低秩顶点，第二项计全部高秩顶点；没有遗漏秩二及以上因子，也没有对偶化 M110/M115 的 rank-one 顶点定理。

**推论 C（order 5）。** 任意 order-5 上述分解都有
$$\boxed{t\le5033.}$$
等价地，若 $t\ge5034$，则 $P_E$ 没有 order-5 实对称 PSD 提升，故其最小实对称 LMI 阶至少为 $6$。这把 M80 在同一 order-5 情形给出的 $5122$ 严格降低 $89$，也小于 M4 的 $2^{15}=32768$。它不声称 $5033$ 可达或最优。

## 1. M40 锥表示的齐次二次坐标

记 $\mathcal U=\operatorname{span}_{\mathbb R}\{U_v:v\}$。M40 定理 A 给出唯一线性映射
$$L:\mathcal U\longrightarrow\mathbb R^3,$$
使 $L(U_v)=(1,a_v,a_v^2)$（乘以本文所选齐次规范），并且
$$L(\mathcal U\cap\mathbb S_+^s)=C_{P_E}
=\{\lambda(1,x,y):\lambda\ge0,\ (x,y)\in P_E\}.$$
将 $L$ 的三个坐标写成 $L_0,L_1,L_2$。若 $0\ne Z\in\mathcal U\cap\mathbb S_+^s$，则 $L_0(Z)>0$ 且
$$\Bigl(\frac{L_1(Z)}{L_0(Z)},\frac{L_2(Z)}{L_0(Z)}\Bigr)\in P_E. \tag{1}$$
此外 $P_E\subset\{(x,y):y\ge x^2\}$，故
$$L_0(Z)L_2(Z)-L_1(Z)^2\ge0. \tag{2}$$
等号成立时，(1) 中的点位于 $P_E$ 与抛物线 $y=x^2$ 的交集中，因而必为某个谱顶点 $(a_i,a_i^2)$。

## 2. 定理 A：任意秩的二次底轨迹与非负四次型

固定 $1\le r\le s-2$。把 $s\times r$ 实矩阵 $Z$ 的 $sr$ 个条目作为仿射坐标，定义实射影代数集
$$X_r:=\{[Z]\in\mathbb{RP}^{sr-1}:ZZ^T\in\mathcal U\}.$$
此条件在 $Z\mapsto\lambda Z$ 下不变。取 $\mathcal U^\perp\subset\mathbb S^s$ 的一组基 $B_1,\ldots,B_h$，则
$$X_r=\{[Z]:q_1(Z)=\cdots=q_h(Z)=0\},\qquad
q_j(Z):=\langle B_j,ZZ^T\rangle.$$
每个 $q_j$ 都是实二次齐次型；底轨迹可以奇异、可约、非约化或含孤立实点，后文不需要任何光滑假设。

在 $X_r$ 上定义三个二次齐次型
$$D_i(Z):=L_i(ZZ^T),\qquad i=0,1,2.$$
若 $[Z]\in X_r$，则 $ZZ^T$ 是 $\mathcal U$ 中的非零 PSD 矩阵，故由 (1) 有 $D_0(Z)>0$，并且
$$\Phi([Z]):=\Bigl(\frac{D_1(Z)}{D_0(Z)},\frac{D_2(Z)}{D_0(Z)}\Bigr)\in P_E.$$
所以 $\Phi$ 在整个 $X_r$ 上有定义，不依赖 $Z$ 的列秩，也不依赖选取 $Z$ 还是 $-Z$。令
$$F(Z):=D_0(Z)D_2(Z)-D_1(Z)^2.$$
这是实四次齐次型，并由 (2) 得
$$F(Z)\ge0\qquad([Z]\in X_r).$$
记 $\mathcal Z=X_r\cap\{F=0\}$。在 $\mathcal Z$ 上，$\Phi$ 的像属于有限集 $\{(a_i,a_i^2)\}$。连续性迫使 $\Phi$ 在 $\mathcal Z$ 的每个连通分量上为常数，所以每个连通分量至多对应一个谱顶点。

若 $\operatorname{rk}U_v\le r$，取 $U_v$ 的实谱分解并去掉零特征值、再补零列，可得 $Z_v\in\mathbb R^{s\times r}$ 使 $U_v=Z_vZ_v^T$。顶点因子非零，故 $[Z_v]\in X_r$；又因 $\Phi([Z_v])=v$ 位于抛物线上，故 $[Z_v]\in\mathcal Z$。两个不同谱顶点不可能属于同一连通分量，否则该分量上的常值 $\Phi$ 要同时等于两个不同点。因此
$$\#\{v:\operatorname{rk}U_v\le r\}\le b_0(\mathcal Z). \tag{3}$$

最后对 $m=sr-1$ 应用 M115 引理 B：任意实二次型公共实射影零轨迹上的非负实四次型，其零集连通分量数至多 $N_{m+1}$。这里 $m+1=sr$，结合 (3) 即得定理 A。$\square$

**量词说明。** $Z_v$ 只用于给出每个低秩顶点的一个原像；没有断言其秩一谱项仍属于 $\mathcal U$，也没有把不同顶点放到一条秩一曲线中。正性来自 $ZZ^T\in\mathcal U\cap\mathbb S_+^s$ 的整体锥表示，故对所有实点、包括列秩小于 $r$ 的点同时成立。

## 3. 定理 B：高秩顶点的真实入射边收费

固定 $r$，置
$$\mathcal H_r=\{v:\operatorname{rk}U_v>r\},\qquad
\ell=s-r-2.$$
若 $v\in\mathcal H_r$，M80 的入射秩互补给出其任一真实入射边 $e$ 的秩约束
$$\operatorname{rk}W_e\le s-1-\operatorname{rk}U_v
\le s-1-(r+1)=\ell.$$
当 $\ell=0$ 时 $\mathcal H_r=\varnothing$，因为所有顶点因子本就有秩至多 $s-2$。当 $\ell\ge1$ 时，令 $\mathcal E_\ell$ 为当前固定分解中秩至多 $\ell$ 的边集合。每个高秩顶点贡献两条入射关联，每条边至多接收两条，故
$$2|\mathcal H_r|\le2|\mathcal E_\ell|.$$
M80 引理 1 的极体版本（Bhardwaj 的任意固定分解低秩计数）给
$$|\mathcal E_\ell|\le C(s,\ell).$$
于是 $|\mathcal H_r|\le C(s,\ell)$；$\ell=0$ 时同一结论由空集和 $C(s,0)=0$ 成立。将全部顶点按秩至多 $r$ 或大于 $r$ 分割，代入定理 A，得
$$t\le N_{sr}+C(s,s-r-2).$$
这里没有把极体当成抛物线，也没有对极体使用 M115；抛物线 Betti 只用于原侧低秩顶点，高秩边计数完全使用对任意多边形成立的极体定理。$\square$

## 4. order-5 精确算术与比较

M115 给 $N_5=32$，而
$$C(5,2)=\frac{3^4+1}{2}\frac{3^5+1}{2}-1
=41\cdot122-1=5001.$$
定理 B 取 $r=1$ 得
$$t\le32+5001=5033.$$
为确认这是三个允许秩阈值中的最小者，其余两项为
$$r=2:\quad N_{10}+C(5,1)=7386+121=7507,$$
$$r=3:\quad N_{15}+C(5,0)=1793620.$$
M80 在 $s=5$ 的最小值为
$$C(5,1)+C(5,2)=121+5001=5122.$$
所以新界恰好把该阈值分支中一般的 rank-one 顶点数 $121$ 换成抛物线专用的 $32$，而高秩部分仍完整保留。M4 则给 $\log_2t\le5\cdot6/2=15$。

## 5. 可运行核验与范围

随附 `verify-rank-profile-betti.py` 只用 Python 整数精确展开 Chern 类和 $C(s,k)$，核验 $N_5,N_{10},N_{15}$、三个 order-5 阈值、与 M80/M4 的差值，并输出 $3\le s\le10$ 的对照表。运行：
```bash
python3 verify-rank-profile-betti.py
```
脚本只核验显式整数算术，不替代 M40、M115 引理 B 或本文的投影／收费证明。

本结果不改变 $R_n$ 或 $B_n$。它提供的是固定阶、任意秩剖面的总顶点不等式及 order-5 的有限常数改进；没有给出 $\log t=O(s)$，渐近上也不替代 M4 的 $\log_2t\le s(s+1)/2$。它尤其不推出共同 SOS 空间维数 $b(E)$ 的新界，不声称 rank-one facet 有同样的抛物线 Betti 界，也不给出任何 order-5 构造的可达性。
