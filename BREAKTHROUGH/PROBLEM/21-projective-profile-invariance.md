# M21｜有界实射影变换保持多边形的完整 LMI 尺寸剖面

## 结论

设 $K\subset\mathbb R^2$ 是任意满维多边形。令 $\Pi(K)\subset\mathbb Z_{\ge0}^2$ 为所有使 $K$ 具有题面精确尺寸 $(s,m)$ 实对称 LMI 描述的数对。设 $G\in GL_3(\mathbb R)$，并令射影变换
$$F(p)=\frac1{\rho(p)}(g_1(p,1),g_2(p,1)),\qquad
\rho(p)=g_3(p,1),$$
其中 $g_1,g_2,g_3$ 是 $G$ 的三个行向量。假设 $\rho$ 在 $K$ 上处处非零，则
$$\boxed{\Pi(F(K))=\Pi(K).}$$
因此 $F(K)$ 与 $K$ 的最小矩阵阶、每一固定矩阵阶所需的最少辅助变量，以及全部 Pareto 最优尺寸对都分别相同。

这里假设分母在多边形上无零点；只有顶点像有限但分母在多边形内部有零点时，$F(K)$ 未必有界，不在本定理的断言内。

## 1. 齐次锥和松弛矩阵

取顶点 $v_1,\ldots,v_t$，边支撑仿射形式 $\ell_1,\ldots,\ell_t$，即 $K=\{p:\ell_j(p)\ge0\quad\forall j\}$ 且每个 $\ell_j=0$ 给一条边。选择内点 $b$ 并将各 $\ell_j$ 归一化为 $\ell_j(b)=1$。松弛矩阵为 $S_{ij}=\ell_j(v_i)\ge0$（相应边的两个端点处为零）。

定义三维齐次锥
$$C=\operatorname{cone}\{(v_i,1):1\le i\le t\},\qquad
C'=\operatorname{cone}\{(F(v_i),1):1\le i\le t\}.$$
因为 $\rho$ 在连通的 $K$ 上不变号，以 $-G$ 代替 $G$ 可设 $\rho>0$。由 $G(p,1)=\rho(p)(F(p),1)$ 得 $GC=C'$。特别地，射影归一化的凸组合恒等式给出 $C'\cap\{z=1\}=(F(K),1)$，故 $F(K)$ 正是顶点 $F(v_i)$ 的多边形。线性同构 $G$ 还把 $C$ 的每个二维边面映为 $C'$ 的相应二维边面，顶点射线及边面的循环次序只可能重排。

对任意多边形，[M2 §2](<02-size-profile.md>)和 [M3 (5)](<03-spectral-moments.md>)的充要判据为：$(s,m)\in\Pi(K)$ 当且仅当存在 $U_i,W_j\in\mathbb S_+^s$ 使
$$S_{ij}=\operatorname{Tr}(U_iW_j),\qquad
\dim\operatorname{span}\{U_i\}\le m+3.$$
右边使用归一化松弛矩阵。把各列做正缩放是无关紧要的，因为可用相同缩放作用于 $W_j$；下文因此允许不同内点归一化产生的常数因子。

## 2. 射影变换只做正的行列缩放

记 $\rho_i=\rho(v_i)>0$。对旧边面，$\ell_j^h(x,z)=z\ell_j(x/z)$ 是其齐次支撑形式。拉回 $\ell_j^h\circ G^{-1}$ 是 $C'$ 的相应边面形式。新内点选 $b'=F(b)$。由于
$$(\ell_j^h\circ G^{-1})(b',1)
=\ell_j^h\bigl(\rho(b)^{-1}(b,1)\bigr)=\rho(b)^{-1},$$
在新内点归一化的边面形式是 $\rho(b)\ell_j^h\circ G^{-1}$。

其在新顶点射线 $(F(v_i),1)=\rho_i^{-1}G(v_i,1)$ 上的取值为
$$\widetilde S_{ij}
=\frac{\rho(b)}{\rho_i}\,\ell_j^h(v_i,1)
=\frac{\rho(b)}{\rho_i}S_{ij}.$$
这里 $i,j$ 已按相应面重排。因此，在所述重排后，新松弛矩阵只对旧矩阵做了正的行缩放和一个全局正因子。

若 $S_{ij}=\operatorname{Tr}(U_iW_j)$，则
$$\widetilde S_{ij}
=\operatorname{Tr}\!\left(\frac{\rho_i}{\rho(b)}U_i\;W_j\right).$$
正数缩放保持半正定性、矩阵阶数和左因子张成维数。反向对 $G^{-1}$ 使用同一论证。于是 §1 的充要判据给出 $\Pi(F(K))=\Pi(K)$。证毕。

## 3. 对谱矩多边形和 M20 的直接后果

**射影正则谱的改进尺寸。** 若 $N=2^r$、$r\ge2$，且有限实集 $E$ 满足 [M20](<20-projective-regular-spectra.md>)的射影正则谱定义，则 $P_E=F(K_N)$ 且 $F$ 在正 $N$ 边形 $K_N$ 上有界。[M20 §1–2](<20-projective-regular-spectra.md>)已给 $K_N$ 一个精确实对称提升
$$s=3r-1,\qquad m=2r-3.$$
由本文定理，
$$\boxed{P_E\text{ 有精确 }(3r-1,\,2r-3)\text{ 提升},
\qquad \Pi(P_E)=\Pi(K_N).}$$
特别地，对相应的 $n$ 位 5 局部输入，$N\le2^n$ 给 $s\le3n-1$。这改进 [M20](<20-projective-regular-spectra.md>)中的 $(3r,2r-3)$；不是阶或辅助数的最优性断言。

**Möbius 协变性。** 设 $a_1<\cdots<a_t$，$t\ge3$，令 $E=\{a_i\}$。对任意实 Möbius 变换
$$\tau(a)=\frac{\alpha a+\beta}{\gamma a+\delta},
\qquad \Delta=\alpha\delta-\beta\gamma\ne0,$$
若它在 $P_E$ 上有界，则 $P_{\tau(E)}=F_\tau(P_E)$，从而 $\Pi(P_{\tau(E)})=\Pi(P_E)$。明确的齐次矩阵可取
$$G_\tau=\begin{pmatrix}
\delta^2&2\gamma\delta&\gamma^2\\
\beta\delta&\alpha\delta+\beta\gamma&\alpha\gamma\\
\beta^2&2\alpha\beta&\alpha^2
\end{pmatrix},
\qquad \det G_\tau=\Delta^3,$$
其坐标次序为 $(z,x,y)$，并满足
$$G_\tau(1,a,a^2)^T=(\gamma a+\delta)^2(1,\tau(a),\tau(a)^2)^T.$$
所以“有界”只对应 $\gamma x+\delta$ 在 $P_E$ 上无零点（$x$ 为第一坐标）这一通常条件；不需要同时合同对角化、正则参数化或有界辅助变量假设。

## 4. 与核心问题的边界

本定理是所有平面多边形及所有有界实射影变换的尺寸守恒分类。它可以无损转移已有上、下界，并加强射影正则谱类；但它不显示任意 5 局部谱属于这些类，也不改变一般界 $R_n=O(2^{n/3})$。完整 $R_n,B_n$ 次指数问题仍开放。
