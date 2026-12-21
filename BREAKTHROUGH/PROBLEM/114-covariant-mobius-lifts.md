# M114｜有限实 Möbius 群轨道的算术阶协变 SOS 提升

## 0. 结果和量词

本文把 M25 的二倍频恒等式推广为任意整数倍频，并由此对**每一个至少含三点的有限实 Möbius 群轨道**给出公共群协变平方空间、全谱边证书和精确实对称 PSD 提升。所有构造都是精确的，不作数值近似。

对整数 $N\ge3$，定义算术函数
$$
\beta_{\mathrm c}(N)=
\begin{cases}
1+2\displaystyle\sum_{q^a\|N/2}a(q-1),&N\text{ 为偶数},\\[6pt]
p_0+2\displaystyle\sum_{q^a\|N/p_0}a(q-1),&N\text{ 为奇数},
\end{cases}
$$
其中 $q$ 遍历素数，$q^a\|M$ 表示 $q^a$ 是 $q$ 在 $M$ 中的精确幂；奇数分支中 $p_0$ 是 $N$ 的最大素因子。对 $n\ge2$ 再写
$$
\beta_{\mathrm d}(n)=1+2\sum_{q^a\|n}a(q-1).
$$

**定理 A（正则循环轨道）。** 设 $E\subset\mathbb R$ 是单位圆上正 $N$ 边形的顶点在抛物线上的有界实射影像，$N\ge3$。则 $P_E$ 有一个 order-$\beta_{\mathrm c}(N)$ 的单块实对称 PSD 提升，辅助变量数
$$
m\le \min\left\{N-3,\ \frac{\beta_{\mathrm c}(N)(\beta_{\mathrm c}(N)+1)}2-3\right\},
$$
并有 Slater 点。其底层公共函数空间由选定 Fourier 频率组成，对循环旋转及反射均协变；顶点因子为秩一。

**定理 B（一般二面体轨道）。** 对 $n\ge2$ 和 $0<u<\pi/n$，令圆上顶点为
$$
\theta_{k,\pm}=\pm u+\frac{2\pi k}{n},\qquad 0\le k<n. \tag{1}
$$
这是长短边交替的一般二面体 $2n$ 边形，不必是正则 $2n$ 边形。其任意有界实射影抛物线谱 $E$ 都有 order-$\beta_{\mathrm d}(n)$ 的精确单块提升，
$$
m\le\min\left\{2n-3,\ \frac{\beta_{\mathrm d}(n)(\beta_{\mathrm d}(n)+1)}2-3\right\},
$$
并有 Slater 点。公共 Fourier 空间对整个二面体群协变，全部 $2n$ 条边均有 SOS 证书。

第 1 节证明：对至少三点的实谱，单个有限 Möbius 群轨道经实 Möbius 共轭后恰是定理 A 的正则轨道，或定理 B 的一般轨道；二面体的特殊轨道也含于定理 A。故两定理合起来覆盖全部非退化实群轨道。复 Möbius 群中的 $A_4,S_4,A_5$ 不产生额外此类实轨道。

两个直接推论为（$r\ge1$）：
$$
N=3^r:\quad \beta_{\mathrm c}(N)=4r-1;\qquad
\beta_{\mathrm d}(3^r)=4r+1. \tag{2}
$$
更一般地，固定允许出现的素因子集合后，这些轨道的矩阵阶为 $O(\log N)$。当 $N=2^r$ 时，定理 A 取 $r-1$ 次 $p=2$，恰恢复 M25 的 $2r-1$ 阶及其频率
$\{1,2,4,\ldots,2^{r-2}\}$。所以这不是只重算二次幂正多边形。

辅助数不得与 M23 的块链辅助数混合：本文是 M25 型单块构造，不声称同时取得 M23 的 $(3r-3,2r-3)$。这些谱类也没有在本文中被证明可由短的 5-局域输入实现，因此**不改变 $R_n$ 或 $B_n$ 的区间**。

## 1. 有限实 Möbius 轨道的完整分类

一个 Möbius 变换若把三个不同实点送到三个实点，则其系数比为实数，故属于 $PGL_2(\mathbb R)$。因此，若一个有限群的某个轨道含至少三个实数，则群中每个元素都实化，整个群是 $PGL_2(\mathbb R)$ 的有限子群。

有限子群经实 Möbius 共轭后只有循环群和二面体群。可用双曲平面一句话核实：有限等距群在双曲平面有公共不动点，该点的稳定子为正交圆群，其有限子群正是循环或二面体。下面写出本文所需的显式轨道，而不只引用群名。

用 $x=\tan(\theta/2)$ 把圆角 $\theta\in\mathbb R/2\pi\mathbb Z$ 与 $\mathbb{RP}^1$ 标识。循环旋转为 $\theta\mapsto\theta+2\pi/n$，其非单位元在圆上没有不动点，所以每个轨道是
$$
C_N=\{2\pi k/N:0\le k<N\}. \tag{3}
$$
二面体群再加入一个反射 $\theta\mapsto-\theta$。若轨道在反射下与某个旋转轨道相同，则它是正则 $N$ 边形（或退化的至多两点轨道）。否则可取代表 $0<u<\pi/n$，轨道就是 (1)，有 $2n$ 个点。特殊二面体轨道的两种相位 $\theta=2\pi k/n$ 和 $\theta=(2k+1)\pi/n$ 都是 (3) 的旋转，故无需另建证书。

$|E|=1,2$ 的退化轨道不涉及上述“三个实点”推理，分别用点、线段的既有小提升即可。以下均设顶点数至少三。由圆到抛物线的固定射影同构取
$$
[U:V:W]\longmapsto[U:W+V:W-V].
$$
无穷远直线的逆像与圆相切。若所有选定顶点的像均有限，切点就不是选定顶点，因而该切线不与顶点的凸包相交；射影分母在整个凸包上不变号。故这里“顶点像有限”自动给出 M21/M25 所需的有界射影变换。

## 2. 任意整数倍频的切比雪夫 SOS 引理

记第一类、第二类切比雪夫多项式为 $T_p,U_{p-1}$：
$$
T_p(\cos t)=\cos pt,\qquad U_{p-1}(\cos t)=\frac{\sin pt}{\sin t},
$$
并写
$$
F(\delta,\psi)=\frac{\cos\delta-\cos\psi}{\sin\delta}.
$$

**引理 1。** 对任意整数 $p\ge2$ 和 $0<\delta<\pi/p$，有
$$
F(\delta,\psi)=H_p(\delta,\psi)+\frac1pF(p\delta,p\psi), \tag{4}
$$
其中
$$
H_p(\delta,\psi)=(\cos\delta-\cos\psi)^2R_p(\cos\delta,\cos\psi),
$$
$R_p(x,y)$ 对固定的 $x=\cos\delta$ 是 $y$ 的次数至多 $p-2$ 的多项式，并满足
$$
R_p(x,y)\ge0\qquad(-1\le y\le1).
$$
因而 $H_p(\delta,\psi)$ 是两个次数至多 $p-1$ 的实三角多项式的平方和；这两个三角多项式的系数只依赖于 $\delta,p$。

**证明。** 令 $x=\cos\delta,y=\cos\psi$。由 $T_p'(x)=pU_{p-1}(x)$ 直接通分得
$$
H_p(\delta,\psi)=\frac{E_p(x,y)}{p\sin(p\delta)},\qquad
E_p(x,y)=T_p(y)-T_p(x)-T_p'(x)(y-x). \tag{5}
$$
所以 $E_p$ 恰是 $T_p$ 在 $x$ 处的一阶切线余项。

置 $x_0=\cos(\pi/p)$。先证 $T_p$ 在 $[x_0,1]$ 上凸。写 $y=\cos\theta$，$0\le\theta\le\pi/p$，则
$$
T_p''(\cos\theta)=p\frac{\sin(p\theta)\cos\theta-p\cos(p\theta)\sin\theta}{\sin^3\theta}. \tag{6}
$$
当 $\pi/(2p)\le\theta\le\pi/p$ 时分子显然非负。当 $0<\theta<\pi/(2p)$ 时，函数 $t\cot t$ 在 $(0,\pi/2)$ 上严格递减，因为导数为 $(\sin t\cos t-t)/\sin^2t<0$；故
$$
p\cot(p\theta)<\cot\theta,
$$
同样给出 (6) 非负。又 $T_p'(x)=p\sin(p\theta)/\sin\theta\ge0$。

对 $y\in[x_0,1]$，凸性给 $E_p(x,y)\ge0$。对 $y\in[-1,x_0]$，切线斜率非负，故切线在 $y$ 处的值不超过它在 $x_0$ 处的值；后者由凸性不超过 $T_p(x_0)=-1$，而 $T_p(y)\ge-1$。故仍有 $E_p(x,y)\ge0$。泰勒余项公式
$$
E_p(x,y)=(y-x)^2\int_0^1(1-t)T_p''(x+t(y-x))\,dt
$$
说明 $(y-x)^2$ 在多项式环中整除 $E_p$，商 $Q_p(x,y)$ 关于 $y$ 的次数为 $p-2$。由 $E_p\ge0$ 及连续性得 $Q_p(x,y)\ge0$ 于 $-1\le y\le1$。取
$$
R_p(x,y)=\frac{Q_p(x,y)}{p\sin(p\delta)}
$$
即得除 SOS 外的全部断言。

最后，$R_p(x,\cos\psi)\ge0$ 是次数至多 $p-2$ 的非负三角多项式。Fejér–Riesz 定理（将单位圆上的根按 $z\mapsto1/\bar z$ 配对）把它写成 $|A(e^{i\psi})|^2$，其中 $A$ 是次数至多 $p-2$ 的代数多项式。取实部、虚部，得到两个实三角平方；再乘 $(\cos\delta-\cos\psi)$，总次数至多 $p-1$。证毕。$\square$

$p=2$ 时 $Q_2=2$，于是
$$
H_2(\delta,\psi)=\frac{(\cos\delta-\cos\psi)^2}{\sin2\delta},
$$
恰为 M25 的二倍频恒等式。

## 3. 正则轨道的全谱证书

令 $\alpha=\pi/N$，顶点为 $\theta_j=2\pi j/N$，第 $e$ 条边的法向中角为 $\phi_e=(2e+1)\pi/N$。其圆内接边松弛可缩放为
$$
\ell_e(\theta)=\cos\alpha-\cos(\theta-\phi_e)=\sin\alpha\,F(\alpha,\theta-\phi_e). \tag{7}
$$
在顶点上它非负，且恰在该边两个端点为零。

取素因子序列 $q_1,\ldots,q_k$，置
$$
M_0=1,\qquad M_i=\prod_{h\le i}q_h.
$$
反复使用 (4)，对任意最终乘积 $M_k$ 有
$$
\begin{aligned}
\ell_e(\theta)
={}&\sum_{i=1}^k\frac{\sin\alpha}{M_{i-1}}
 H_{q_i}(M_{i-1}\alpha,M_{i-1}(\theta-\phi_e))\\
&+\frac{\sin\alpha}{M_k}F(M_k\alpha,M_k(\theta-\phi_e)). \tag{8}
\end{aligned}
$$
每一步的倍频条件由下面两个终端条件自动保证。第 $i$ 项的两个平方根在变量 $\theta$ 中只含频率
$$
M_{i-1}\nu,\qquad 0\le\nu\le q_i-1.
$$
相位 $\phi_e$ 的平移只是把正弦、余弦系数作正交旋转，不离开相应 Fourier 空间。

### 3.1 偶数 $N$

取 $q_1\cdots q_k=N/2$，即取 $N/2$ 的全部素因子（重数计入）。此时 $M_k\alpha=\pi/2$，并在全部顶点上有
$$
M_k(\theta_j-\phi_e)=\left(j-e-\frac12\right)\pi,
\qquad F\left(\frac\pi2,M_k(\theta_j-\phi_e)\right)=0. \tag{9}
$$
所以 (8) 的余项在全部谱点消失。公共函数空间取
$$
V=\operatorname{span}\{1,c_{M_{i-1}\nu},s_{M_{i-1}\nu}:
1\le i\le k,\ 1\le\nu<q_i\}, \tag{10}
$$
其中 $c_\nu(\theta)=\cos\nu\theta,s_\nu(\theta)=\sin\nu\theta$。其维数至多 $\beta_{\mathrm c}(N)$，并且每条边至多 $2k$ 个平方。

### 3.2 奇数 $N$

令 $p_0$ 为最大素因子，取 $q_1\cdots q_k=N/p_0$。则 $M_k\alpha=\pi/p_0$，并且
$$
M_k(\theta_j-\phi_e)=\frac{(2j-2e-1)\pi}{p_0}. \tag{11}
$$
当 $j$ 变化时，(11) 遍历正 $p_0$ 边形的顶点（每个重复 $M_k$ 次）；最后一项因此恰是正 $p_0$ 边形的一条边松弛的正常数倍数。对这个小基例取全部 $p_0$ 个顶点函数，任何边函数当然可写成平方和。用离散 Fourier 基表示，这些函数只增加频率
$$
M_k\nu,\qquad 1\le\nu\le(p_0-1)/2,
$$
及已有的常数项。将它们与 (10) 合并，得到维数至多
$$
1+2\sum_{i=1}^k(q_i-1)+(p_0-1)
=p_0+2\sum_{i=1}^k(q_i-1)
$$
的公共协变空间。选择最大 $p_0$ 使此表达式在本递归公式内最小。

上述频率均严格小于 $N/2$。一个非零实三角多项式若最高频率小于 $N/2$，不可能在 $N$ 个不同圆角上全为零，故求值矩阵满列秩。这一点后面用于 Slater。

## 4. 非正则二面体轨道的全谱证书

对 (1) 的 $2n$ 边形，只有两类边，其余边由群作用得到：

* A 类边连接 $-u$ 与 $u$，中角 $0$，半间隙 $\delta_A=u$；
* B 类边连接 $u$ 与 $2\pi/n-u$，中角 $\pi/n$，半间隙 $\delta_B=\pi/n-u$。

其边松弛分别为 $\sin\delta_eF(\delta_e,\theta-\phi_e)$。取 $q_1\cdots q_k=n$ 的全部素因子，并对每条边使用与 (8) 相同的递推，只是将 $\alpha$ 换成该边的 $\delta_e$。因为
$$
0<n\delta_A=nu<\pi,\qquad0<n\delta_B=\pi-nu<\pi,
$$
每一步都有 $q_iM_{i-1}\delta_e<\pi$，引理 1 全部适用。

最后余项在所有 $2n$ 个顶点均为零。A 类边上，$n\theta_{k,\pm}=\pm nu\pmod{2\pi}$，故
$$
\cos(n\theta_{k,\pm})=\cos nu=\cos(n\delta_A).
$$
B 类边上，$n\phi_B=\pi$ 且 $n\delta_B=\pi-nu$，故
$$
\cos(n(\theta_{k,\pm}-\phi_B))=-\cos nu=\cos(n\delta_B).
$$
两类的 $F(n\delta_e,n(\theta-\phi_e))$ 因而在全部顶点为零。公共频率空间仍取 (10)，只是现在 $M_k=n$；维数至多为 $\beta_{\mathrm d}(n)$。它对旋转和反射都不变，全部 $2n$ 条边均由同一空间认证。最高频率小于 $n$，而轨迹有 $2n$ 个点，故求值矩阵也满列秩。

这里不要求 $u=\pi/(2n)$；后者恰好是正则 $2n$ 边形。一般 $u$ 的长短边交替情形是 M20/M25 正则谱之外的实质新增部分。

## 5. 从公共 SOS 到完整 LMI、aux 和 Slater

第 3–4 节给出了源圆内接多边形全部边的公共 SOS 空间。M25 的有界射影变换公式把每个目标边松弛写成 $f/\sqrt W$ 的平方和，其中 $W$ 在全部顶点严格正，故空间维数不变。下面自包含地写出随后所需的提升，避免把“边证书存在”误当成“投影已经精确”。

设目标顶点为 $v_i=(X_i,Y_i)$，$1\le i\le t$，公共空间维数为 $b$（取上述 $\beta$ 或删去重复频率后的实际维数），基函数在顶点上的值组成 $t\times b$ 矩阵 $B$。写 $B$ 的第 $i$ 行为 $b_i^T$，并令
$$
U_i=b_ib_i^T\succeq0.
$$
边证书等价于实 PSD 矩阵 $W_e$ 使
$$
\ell_e(v_i)=\operatorname{Tr}(U_iW_e)\qquad(1\le i\le t). \tag{12}
$$
令 $m_i=(1,X_i,Y_i)^T$，选取仿射特解 $\alpha_i(x,y)$ 及线性方程
$$
\sum_i c_i m_i=(1,x,y)^T \tag{13}
$$
的核基 $\kappa^{(1)},\ldots,\kappa^{(t-3)}$，写
$$
c_i(x,y,z)=\alpha_i(x,y)+\sum_{j=1}^{t-3}z_j\kappa_i^{(j)},\qquad
X(x,y,z)=\sum_i c_i(x,y,z)U_i. \tag{14}
$$
若 $X\succeq0$，与 $W_e$ 配对并由 (12)–(13) 得每条目标边不等式，故 $(x,y)\in P_E$。反之，任取 $(x,y)\in P_E$ 和非负凸系数 $\beta_i$ 使其表示该点；任意两个 (13) 的解只相差核中的向量，故可选 $z$ 使 $c_i=\beta_i$，从而 $X=\sum_i\beta_iU_i\succeq0$。所以 (14) 的投影恰为 $P_E$，没有遗漏或放大。

$B$ 满列秩，故质心处的均匀凸组合给出
$$
X_0=\frac1t\sum_iU_i=\frac1tB^TB\succ0,
$$
即 Slater 点。若只需要本文的统一辅助界，(14) 已有 $t-3$ 个变量。再在线性张成 $\operatorname{span}\{U_i\}$ 中取基并消去冗余坐标，辅助数变为 $\dim\operatorname{span}\{U_i\}-3$，因而不超过
$$
\min\left\{t-3,\ \frac{b(b+1)}2-3\right\}.
$$
阶数、PSD 性、全部边恒等式和质心严格正性在这一线性消元中均不变。

群协变也没有通过对 PSD 矩阵作不受控平均来“证明”。源空间是完整的实 Fourier 子空间，旋转与反射以正交表示作用；若 $f_e$ 是一条边的平方根，则 $f_e\circ g^{-1}$ 给出边 $g e$ 的平方根且仍属于同一空间。因此 $U_{g i}$、$W_{g e}$ 的协变性在因子层面成立。射影传递只增加逐顶点正权，不改变这一论证或投影。

## 6. 公式比较、核验与边界

* $N=2^r$（$r\ge2$）：偶数公式给 $1+2(r-1)=2r-1$，逐项恢复 M25。
* $N=3^r$：奇数公式给 $p_0=3$ 和 $r-1$ 个三倍频步骤，故阶 $\le4r-1$。
* $N=5^r$：奇数公式给阶 $\le8r-3$。
* 一般 $D_{3^r}$ 轨道：阶 $\le4r+1$，顶点数为 $2\cdot3^r$，且可非正则。
* 例如正则 $27$ 轨道阶 $\le11$，低于 M96 的 $15$；正则 $24$ 轨道阶 $\le9$，低于 M96 的 $13$。这些比较只针对所列构造，不宣称最优。

脚本 `verify-covariant-mobius.py` 做两类检查：

1. 用 SymPy 对 $p=2,\ldots,8$ 精确验证 (5)、切线余项恒等式及 $(y-x)^2$ 多项式整除；
2. 对正则 $12,27$ 边形和非正则 $D_4,D_9$ 轨道，逐边独立求 PSD Gram 矩阵，并检查所有边松弛、完整仿射铅笔、辅助核和 Slater。

运行：
```bash
python3 verify-covariant-mobius.py
```
输出保存在 `verify-covariant-mobius-output.txt`。数值 SDP 只作独立核验；定理 A/B 的证明完全由第 1–5 节给出。

本文没有证明这些算术光滑轨道的任意大实例可由至多 5-局域 Hamiltonian 实现，也没有给出任意谱的协变阶下界。因此不能由此改善最坏值 $R_n,B_n$；它所增加的是一般有限实 Möbius 轨道的精确构造及其显式素因子阶数公式。
