# M25｜有界射影变换的公共平方维数守恒及正则谱应用

## 1. 一般射影不变量

设 $K\subset\mathbb R^2$ 是满维多边形，顶点集为 $\mathcal V(K)$，边松弛为 $\ell_j$。定义 $\beta(K)$ 为最小整数 $b$，使存在一个 $b$ 维实函数空间 $V$（函数定义在有限集 $\mathcal V(K)$ 上），并且每个 $\ell_j|_{\mathcal V(K)}$ 都是 $V$ 中有限个函数的平方和。这就是 [M10](<10-moment-reductions.md>)的 $b(E)$ 在一般多边形上的形式；不要与 LMI 的辅助变量数混同。

**定理 A.** 若 $F$ 是 $K$ 上处处有界的实射影变换，记其仿射分母为 $W$，则
$$\boxed{\beta(F(K))=\beta(K).}$$

**证明.** 以 $-G$ 代替齐次矩阵可令 $W>0$。$F$ 将源顶点一一对应到目标顶点。对目标边松弛 $\ell_j'$，因射影变换保持边直线，存在 $\kappa_j>0$ 使
$$\ell_j'(F(p))=\kappa_j\frac{\ell_j(p)}{W(p)} \tag{1}$$
在源顶点成立。若 $\ell_j=\sum_q f_{jq}^2$，则目标顶点上的平方证书为
$$\ell_j'=\sum_q\left(\sqrt{\kappa_j}\frac{f_{jq}}{\sqrt W}\right)^2,$$
其中 $f_{jq}/\sqrt W$ 是先拉回源顶点再作用于 $F$ 的有限函数，不要求它在平面上有光滑延拓。

所以从源空间 $V$ 得到目标空间 $\widetilde V=\{f/\sqrt W:f\in V\}$，维数相同，因为 $W$ 在每个顶点非零。对 $F^{-1}$ 重复使用，得 $\beta$ 双向不增，故相等。这里的边松弛缩放宽 $\kappa_j>0$ 无关紧要。证毕。

特别地，[M20](<20-projective-regular-spectra.md>)中有界射影正则谱 $E$ 满足 $b(E)=\beta(P_E)=\beta(K_N)$，其中 $K_N$ 是相应正 $N$ 边形。[M21](<21-projective-profile-invariance.md>)的完整 $(s,m)$ 剖面不变性与本定理是两个独立守恒律：一个由 PSD 松弛分解给出，另一个由函数平方证书给出。

## 2. 正 $2^r$ 边形的共同低维证书

令 $N=2^r$、$r\ge2$，$\alpha=\pi/N$，$K_N$ 的顶点为 $e^{2\mathrm i k\alpha}$。第 $j$ 条边的法向角为 $\phi_j=(2j+1)\alpha$，正齐次缩放后边松弛可写
$$\ell_j(\theta)=\cos\alpha-\cos(\theta-\phi_j).$$
定义三角函数空间
$$V_0=\operatorname{span}\{1,c_{2^\ell},s_{2^\ell}:0\le\ell\le r-2\},\qquad c_\nu(\theta)=\cos\nu\theta,\ s_\nu(\theta)=\sin\nu\theta.$$
这些指数频率在 $N$ 个根上线性独立，故 $\dim V_0=2r-1$。

**引理 B.** 每条 $\ell_j$ 限制于顶点集后都是 $V_0$ 中 $r-1$ 个函数的平方和。具体地，
$$\ell_j=\sum_{\ell=0}^{r-2}\eta_\ell
 \bigl(\cos(2^\ell\alpha)-c_{2^\ell}(\theta-\phi_j)\bigr)^2,
\qquad
\eta_\ell=\frac{\sin\alpha}{2^\ell\sin(2^{\ell+1}\alpha)}>0. \tag{2}$$
通过 $c_\nu(\theta-\phi)=\cos\nu\phi\,c_\nu(\theta)+\sin\nu\phi\,s_\nu(\theta)$，每一项的平方根确属于 $V_0$。

**证明.** 令 $F(\delta,\psi)=(\cos\delta-\cos\psi)/\sin\delta$。直接展开并用倍角公式得
$$F(\delta,\psi)=\frac{(\cos\delta-\cos\psi)^2}{\sin(2\delta)}+\frac12F(2\delta,2\psi). \tag{3}$$
从 $\ell_j=\sin\alpha F(\alpha,\theta-\phi_j)$ 开始，逐层使用 (3)，恰得 (2) 中各项，余下
$$-\frac{\sin\alpha}{2^{r-1}}\cos\bigl(2^{r-1}(\theta-\phi_j)\bigr).$$
在顶点 $\theta_i=2i\alpha$ 上，其余弦自变量为 $(2i-2j-1)\pi/2$，故余项恒零。又 $0<2^{\ell+1}\alpha\le\pi/2$，所有 $\eta_\ell>0$。证毕。

结合定理 A，对任意 $N=2^r$ 点射影正则谱 $E$ 均有
$$\boxed{b(E)\le2r-1,\qquad s(E)\le b(E)\le2r-1.} \tag{4}$$
这只证明上界，不声称 $b(E)=2r-1$。

## 3. 保留全部矩关系的单块提升

设 $\widetilde V$ 是定理 A 给的目标函数空间，$b=\dim\widetilde V=2r-1$，令 $\mathcal W=\operatorname{span}\{f_pf_q\}$，基为 $f_1,\ldots,f_b$。在射影像中，分母 $W$、$WX$、$WY$ 在源顶点上都是 $1,c_1,s_1$ 的实线性组合。取前三个基函数 $1,c_1,s_1$ 分别除以 $\sqrt W$，可见
$$1,\ X,\ Y\in\mathcal W. \tag{5}$$
例如常数函数是 $W/W$，分子分母因子的乘积化为上述基函数乘积；对 $X,Y$ 同理。

对 $z\in\mathcal W^*$ 定义对称矩阵 $M(z)_{pq}=z(f_pf_q)$。考虑
$$\mathcal S=\{(z(X),z(Y)):z\in\mathcal W^*,\ z(1)=1,\ M(z)\succeq0\}. \tag{6}$$

**提升精确性.** 若 $M(z)\succeq0$，每个目标边松弛是 $\widetilde V$ 中的平方和，所以 $z(\ell_j')$ 是若干 $u^TM(z)u\ge0$ 之和。由 (5) 和 $z(1)=1$，它正是输出点 $(z(X),z(Y))$ 的相应仿射边松弛，故输出属于 $P_E$。反之，对 $P_E$ 中一点，取目标顶点的概率凸组合并令 $z$ 为相应评估泛函的凸组合，则 $M(z)$ 是秩一向量外向积的非负和，且归一化、输出均吻合。因此 $\mathcal S=P_E$，没有近似或放大。

矩阵阶为 $2r-1$。满维平面紧体的辅助方向最多取到 $T_s-3=s(s+1)/2-3$ 个（[M2](<02-size-profile.md>)），故可将辅助变量数压到
$$\boxed{m\le2r^2-r-3} \tag{7}$$
而矩阵阶保持 $2r-1$。这来自坐标空间的线性消元，不能把 $\mathcal W$ 的全部矩坐标独立化；删除 (6) 中坐标关系通常会放大影子。[M23](<23-rotated-regular-chain.md>)另给块链 $(3r-3,2r-3)$，与 (4)、(7) 的优点不同，不应合并为 $(2r-1,2r-3)$。

## 4. 文献和核心问题边界

公式 (2) 就是 H. Fawzi、J. Saunderson、P. A. Parrilo 的 [*Equivariant semidefinite lifts of regular polygons*，Proposition 8](https://arxiv.org/html/1409.4379v1#Thmprop8) 的代数内容，§3.2 使用同一函数空间；这里不主张该周期证书为文献首创。本文明确补出并证明一般的有界射影 $\beta$ 守恒、射影后 $1,X,Y\in\mathcal W$ 的检查及精确矩映射恢复。

本结果适用于全部射影正则谱，但不声称一般 5 局部谱属于该类。一般 $R_n,B_n$ 的次指数问题并未因此解决。
