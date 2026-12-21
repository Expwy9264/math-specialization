# M112｜反序 Möbius 对称谱的正 Hadamard 平方根：奇异性与双秩一提升

## 0. 结论与范围

固定 $t\ge4$ 个实数 $a_1<\cdots<a_t$，记
$$P_E=\operatorname{conv}\{(a_i,a_i^2):1\le i\le t\}.$$
边函数为
$$q_j(z)=(z-a_j)(z-a_{j+1})\quad(j<t),\qquad q_t(z)=(z-a_1)(a_t-z).$$
令 $M=(q_j(a_i))_{i,j}$ 及其**正** Hadamard 平方根
$$L=(L_{ij}),\qquad L_{ij}=\sqrt{q_j(a_i)}\ge0.$$
本文证明：

1. $L$ 的普通秩在任一于 $E$ 上有限的 Möbius 变换下不变；用任意正数逐行缩放也不改变它。
2. 若 $t=2m$ 且存在 Möbius 对合 $\tau$ 使 $\tau(a_i)=a_{t+1-i}$，则
   $$\boxed{\det L=0,\qquad \operatorname{rank}L\le t-1.}$$
   这包括所有中心反射对称谱和适当的倒数对称谱。任意四点谱都满足该条件，故此时 $\operatorname{rank}L\le3$。
3. 因而这类每个偶数阶对称谱都有 order $r=\operatorname{rank}L\le t-1$ 的实对称 PSD 松弛分解，全部顶点因子和全部边因子均为秩一；并可补成辅助变量至多 $t-3$ 的精确 Slater 提升。四点时阶恰为 $3$。

这不是任意谱的结论，也不是任意符号 Hadamard 平方根（phaseless rank）的结论；它不声称 $r=t-1$ 对全部对称谱成立，更不给出一般 PSD 提升的线性下界。该特殊构造不优于 M15 的渐近 $O(t^{1/3})$，故**不改变 $R_n$ 或 $B_n$**。与 M102 的 order-$(t-1)$、边秩至多二不同，这里边因子也为秩一，且四点不受 M102 的退化边界影响。

## 1. Möbius 缩放恒等式与秩不变量

令
$$T(x)=\frac{\alpha x+\beta}{\gamma x+\delta},\qquad \Delta=\alpha\delta-\beta\gamma\ne0,\qquad \kappa_x=\gamma x+\delta,$$
并假定 $\kappa_x\ne0$ 对 $x\in E$ 成立。由
$$T(z)-T(a)=\frac{\Delta(z-a)}{\kappa_z\kappa_a}$$
可知，对任一下边 $e=(a,b)$，
$$q_e'(T(z))=\frac{\Delta^2q_e(z)}{\kappa_z^2\kappa_a\kappa_b},\qquad q_e'(Z)=(Z-T(a))(Z-T(b)).$$
首尾上边也满足同一绝对值比例公式（两个因子交换会自动处理负号）。对排序后的下边或首尾上边，左右两边都取非负根，故下面只出现正比例常数。因此，若 $T(E)=F$，排序置换为 $\rho$，相应边置换为 $\sigma$，则新正平方根矩阵 $L(F)$ 满足
$$L(F)_{\rho(i),\sigma(e)}=r_i c_eL(E)_{ie},\qquad
r_i=|\kappa_{a_i}|^{-1}>0,\quad c_e>0.$$
这里 $c_e$ 是相应端点分母和 $\Delta$ 的正函数。于是
$$L(F)=D_1RL(E)CD_2$$
对置换矩阵 $R,C$ 和正对角阵 $D_1,D_2$ 成立，普通秩不变。任意正权 $h_i$ 的加权矩阵 $(\sqrt{q_e(a_i)/h_i})$ 只是 $D_h^{-1/2}L$，秩也相同。

## 2. 偶数阶反序对合迫使行列式为零

设 $t=2m$，$\tau^2=\mathrm{id}$ 且 $\tau(a_i)=a_{\rho(i)}$，其中 $\rho(i)=t+1-i$。则 $\tau$ 把第 $j$ 条下边映到第 $\sigma(j)=t-j$ 条下边，并保持首尾上边，即 $\sigma(t)=t$。对 $T=\tau$ 使用第1节，得
$$RLC=D_1LD_2,\tag{1}$$
其中 $R,C$ 分别实现 $\rho,\sigma$，$D_1,D_2$ 为正对角阵。

$R$ 是 $m$ 个对换的积，故 $\det R=(-1)^m$。在列集合 $\{1,\ldots,t\}$ 上，$\sigma$ 固定中央下边 $j=m$ 和首尾边 $j=t$，其余列组成 $m-1$ 个对换，故 $\det C=(-1)^{m-1}$。于是
$$\det R\det C=(-1)^{2m-1}=-1.$$
对(1)取行列式得到
$$-\det L=(\det D_1)(\det D_2)\det L.$$
两个对角行列式均严格为正，所以 $\det L=0$。

奇数阶不推出该结论：若 $t=2m+1$，则 $\det R=(-1)^m$、$\det C=(-1)^m$，乘积为 $+1$。本文不对奇数阶作满秩断言。

## 3. 任意四点都有所需对合

设四点为 $a<b<c<d$。若 $a+d=b+c=S$，取 $\tau(x)=S-x$。否则置
$$\alpha=\frac{ad-bc}{a+d-b-c},\qquad
\beta=ad-\alpha(a+d),\qquad
\tau(x)=\frac{\alpha x+\beta}{x-\alpha}.$$
直接代入得 $\tau(a)=d,\tau(b)=c$。相应矩阵 $\begin{pmatrix}\alpha&\beta\\1&-\alpha\end{pmatrix}$ 满足
$$\alpha^2+\beta=\frac{(a-b)(a-c)(b-d)(c-d)}{(a+d-b-c)^2}>0,$$
故其行列式 $-(\alpha^2+\beta)<0$，确为反序 Möbius 变换；其迹为零，故 $\tau^2=\mathrm{id}$，从而 $\tau(d)=a,\tau(c)=b$。分母在四点均不为零，因为上述四个像均为有限实数。第2节因此给出 $\det L=0$。这里允许 $\alpha=0$ 或 $\beta=0$，所以没有遗漏 $ad=bc$ 的情形。

## 4. 双秩一 PSD 因子与完整提升

取 $r=\operatorname{rank}L$ 和任意普通秩分解
$$L=UV^T,\qquad U\in\mathbb R^{t\times r},\quad V\in\mathbb R^{t\times r},$$
并设 $U,V$ 都满列秩（先选独立列即可）。记 $u_i^T$、$v_e^T$ 为相应行，定义
$$X_i=u_iu_i^T\succeq0,\qquad W_e=v_ev_e^T\succeq0.$$
则
$$\operatorname{Tr}(X_iW_e)=(u_i^Tv_e)^2=L_{ie}^2=q_e(a_i).\tag{2}$$
故 $X_i,W_e$ 都是秩一，且给出全部原始边松弛。

下面自包含地补出铅笔。令 $m_i=(1,a_i,a_i^2)^T$，在仿射权向量 $c=(c_i)$ 上施加
$$\sum_i c_im_i=(1,x,y)^T.$$
该线性映射秩为三。取任一仿射特解 $\alpha_i(x,y)$ 及其核基 $\kappa^{(1)},\ldots,\kappa^{(t-3)}$，写
$$c_i(x,y,u)=\alpha_i(x,y)+\sum_{\ell=1}^{t-3}u_\ell\kappa_i^{(\ell)},$$
$$X(x,y,u)=\sum_i c_i(x,y,u)X_i.\tag{3}$$
这是 order $r$、辅助变量 $t-3$ 的实对称仿射铅笔。

若 $X\succeq0$，与 $W_e$ 配对并由(2)得到第 $e$ 条原始仿射边不等式，所以 $(x,y)\in P_E$。反之，若 $(x,y)\in P_E$，取 $\beta_i\ge0$ 使 $\sum_i\beta_im_i=(1,x,y)$；由核基的完整性，存在 $u$ 使 $c_i=\beta_i$，于是 $X=\sum_i\beta_iX_i\succeq0$。故(3)的投影恰为 $P_E$，无额外等式。

最后在均匀质心取 $\beta_i=1/t$，有
$$X_0=\frac1t\sum_iX_i=\frac1tU^TU\succ0,$$
因为 $U$ 满列秩。故 Slater 成立。辅助维数也可用 $\dim\operatorname{span}\{X_i\}-3\le r(r+1)/2-3$ 进一步压缩；本文保留统一的 $t-3$ 上界。四点时任何满维二维多边形的 PSD 阶至少为三，而 $r\le3$，所以 $r=3$ 且所得提升阶数精确。

## 5. 精确例子与边界

- $E=\{-x_1,\ldots,-x_m,x_1,\ldots,x_m\}$（排序后）使用 $\tau(x)=-x$。
- $E=\{c/x_1,\ldots,c/x_m,x_1,\ldots,x_m\}$ 且所有点同号、集合适当排序，使用 $\tau(x)=c/x$。等比谱 $a_i=a_1q^{i-1}$（$q>0$）是 $\tau(x)=a_1a_t/x$ 的特例。
- 等差偶数点谱、几何偶数点谱及关于原点对称的 Chebyshev 点均满足定理。一般随机谱不满足本文假设。

该机制只利用**正**平方根及行列缩放，和 M107/M108 的统一多项式矩核无关；但输出仍是线性的特殊谱构造，不能被表述成对所有 $t$ 点谱的渐近改进，也不能推出一般 $\operatorname{rank}_{\rm psd}M\ge t-1$。

## 6. 可运行核验

`verify-mobius-positive-root.py` 使用 SymPy 精确完成：

1. 四点非等距谱的对合公式、矩阵恒等式(1)、$\det L=0$ 和 $\operatorname{rank}L=3$；
2. 一个非反射、非等比的六点对合谱的 $RLC=D_1LD_2$ 与奇异性；
3. 四点实例的普通秩分解 $L=UV^T$、全部双秩一 slack 恒等式、完整仿射铅笔、所有边配对、凸组合纤维以及精确 LDL Slater 检查。

这些有限计算只核验恒等式；第1–4节是全部量词下的证明。
