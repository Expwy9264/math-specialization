# M20｜射影正则谱的精确对数阶实对称 LMI 提升

## 结果与适用边界

本文证明一个输入级构造定理，而不声称解决所有 5 局域 Hamiltonian 的主问题。

对整数 $N\ge 4$，写
$$K_N=\operatorname{conv}\{(\cos(2\pi k/N),\sin(2\pi k/N)):0\le k<N\}.$$
考虑实射影变换 $F:[u:v:1]\mapsto G[u:v:1]$，其中 $G\in GL_3(\mathbb R)$。称具有 $N$ 个不同点的实集 $E$ 为 **$N$ 点射影正则谱**，如果 $F$ 把单位圆映到抛物线 $Y=X^2$（齐次写法 $YZ=X^2$），把 $K_N$ 的 $N$ 个顶点分别映到点 $(e,e^2)$（$e\in E$），并且所有像点都是有限点。下面证明，“顶点像均有限”保证 $F$ 在整个 $K_N$ 上有界，且 $P_E=F(K_N)$。

记 $r=\log_2N$，记 $m$ 为辅助实变量个数。主要结论为：

* **定理 1（射影正则谱）**：若 $N=2^r$，$r\ge2$，且 $E$ 是 $N$ 点射影正则谱，则 $P_E$ 有精确实对称 LMI 提升
  $$s=3r,\qquad m=2r-3.$$
  因而 $s(E)\le3\log_2N$，且同一个提升满足 $\max\{s,m\}\le3\log_2N$。
* **定理 2（正则分量之外的附加谱点）**：若 $E=\bigcup_{i=1}^kE_i\cup F_0$，每个 $E_i$ 是 $N_i=2^{r_i}$ 点射影正则谱（$r_i\ge2$），而 $F_0$ 是任意 $q$ 点实集，则精确提升可取
  $$s=3\sum_{i=1}^kr_i+k+4q,\qquad m=3q+2\sum_{i=1}^kr_i-3,$$
  这里 $K=k+q\ge2$。若 $k=1,q=0$，直接使用定理 1 更优。
* **局域条件化结论**：若 5 局域 $A$ 的不同本征值个数为 $N=2^r$，且 $\sigma(A)$ 射影正则，则定理 1 给出 $s(\sigma(A))\le3r\le3n$。更一般地，定理 2 给出逐输入多项式尺寸判据。本文没有证明渐近 5 局域族必有这种分解；这就是与主问题之间仍留着的缺口。

所有构造都是精确的，不是近似提升；不使用共同对角化、光滑参数化、低次共同单项式或有界辅助变量假设。

## 1. 正多边形的精确倍增引理

把 $m=x+iy$ 与 $q=u+iv$ 看成复数，定义实对称矩阵
$$T(m,q)=\begin{pmatrix}
1&x&y\\
x&(1+u)/2&v/2\\
y&v/2&(1-u)/2
\end{pmatrix}.$$

**倍增引理。** 对每个整数 $N\ge2$（其中 $K_2=[-1,1]\times\{0\}$），有
$$K_{2N}=\{m\in\mathbb C:\exists q\in K_N,\ T(m,q)\succeq0\}. \tag{1}$$

**证明。** 先取 $m\in K_{2N}$。写 $m=\sum_\ell p_\ell z_\ell$，其中 $p_\ell\ge0$，$\sum p_\ell=1$，而 $z_\ell$ 是 $2N$ 次单位根。令 $q=\sum_\ell p_\ell z_\ell^2\in K_N$。若 $z=e^{i\theta}$，则
$$T(z,z^2)=(1,\cos\theta,\sin\theta)^T(1,\cos\theta,\sin\theta)\succeq0,$$
因为 $(\cos^2\theta,\cos\theta\sin\theta,\sin^2\theta)$ 等于 $((1+\Re z^2)/2,\Im z^2/2,(1-\Re z^2)/2)$。加权平均得 $T(m,q)\succeq0$。

反方向是关键代数恒等式。$K_{2N}$ 的边法向和支撑常数为
$$\lambda_j=e^{(2j+1)\pi i/(2N)},\qquad c=\cos\frac\pi{2N},\qquad0\le j<2N.$$
固定 $\lambda=\lambda_j$，令 $m'=\lambda^{-1}m$、$q'=\lambda^{-2}q$。矩阵 $T(m',q')$ 只是 $T(m,q)$ 在同一正交变换下的共轭，所以仍 PSD。且 $q\in K_N$ 蕴含
$$\Re q'\le\cos\frac\pi N, \tag{2}$$
因为 $\lambda^2=e^{(2j+1)\pi i/N}$，故式 (2) 是 $K_N$ 的第 $j$ 个边不等式。

记 $c_N=\cos(\pi/N)=2c^2-1$，令 $w=(-c,1,0)^T$。直接展开得
$$w^TT(m',q')w=c^2-2c\Re m'+\frac{1+\Re q'}2.$$
从而
$$c-\Re m'
=\frac{w^TT(m',q')w}{2c}+\frac{c_N-\Re q'}{4c}\ge0. \tag{3}$$
等式只用 $c_N=2c^2-1$，右端两项分别由 PSD 与 (2) 非负。故 $\Re(\lambda^{-1}m)\le c$ 对每个 $j$ 成立，即 $m\in K_{2N}$。证毕。$\square$

**最小非退化例 $N=2$。** 此时 $q=(u,0)$，$-1\le u\le1$，且
$$T(m,q)=\begin{pmatrix}1&x&y\\x&(1+u)/2&0\\y&0&(1-u)/2\end{pmatrix}.$$
对 $|u|<1$，PSD 等价于 $2x^2/(1+u)+2y^2/(1-u)\le1$。对 $u$ 取并恰得 $|x|+|y|\le1=K_4$。

## 2. 正 $2^r$ 边形的尺寸

设 $r\ge2$，输出为 $m_r=x+iy$。引进内部变量
$$m_1=u_1\in[-1,1]\quad(\text{看成 }u_1+0i),\qquad m_2,\ldots,m_{r-1}\in\mathbb C.$$
取约束
$$1-u_1\ge0,\qquad1+u_1\ge0,\tag{4}$$
以及
$$T(m_k,m_{k-1})\succeq0\qquad(2\le k\le r).\tag{5}$$
把 (4) 放进一个 $2$ 阶对角块，把 (5) 的 $r-1$ 个 $3$ 阶块取直和，得到一个实对称 LMI。

由倍增引理，可行时逐层有 $m_k\in K_{2^k}$，所以输出在 $K_{2^r}$ 中。反之，对目标 $m_r\in K_{2^r}$，反复用倍增引理依次选 $m_{r-1},\ldots,m_1$，故所有层同时可行。这是精确提升，且
$$s_0=2+3(r-1)=3r-1,\qquad m_0=1+2(r-2)=2r-3. \tag{6}$$

## 3. 有界射影变换下的提升公式

设有界集 $K\subset\mathbb R^2$ 有 $(s,m)$ 提升
$$K=\{m:\exists z,\ A(m,z)=A_0+m_xA_x+m_yA_y+\sum_jz_jM_j\succeq0\}.$$
齐次化为 $A^h(m,\tau,z)=\tau A_0+m_xA_x+m_yA_y+\sum_jz_jM_j$。设 $F$ 由 $G\in GL_3(\mathbb R)$ 给出，在 $K$ 上有限且有界。用 $-G$ 代替 $G$ 后可设 $G(m,1)$ 的第三坐标在 $K$ 上严格为正。

作代换
$$(m_x,m_y,\tau)^T=G^{-1}(v_x,v_y,1)^T. \tag{7}$$
则
$$F(K)=\{v:\exists z,\ A^h(m(v),\tau(v),z)\succeq0,\ \tau(v)\ge0\}. \tag{8}$$
所以阶数只增加 $1$，辅助变量数不变。

**证明式 (8)。** 若 $v=F(p)$，取 $p$ 的旧证书 $z_p$，写 $G(p,1)=W(v,1)$，$W>0$。取 $\tau=W^{-1}$、$m=W^{-1}p$、$z=W^{-1}z_p$，即可行。

反之设右端可行。若 $\tau=0$ 而 $m\ne0$，把方向 $(m,0,z)$ 加到任意旧可行点上，齐次 LMI 保持 PSD，却会使旧输出沿 $m$ 无界，违背 $K$ 有界。所以 $\tau=0$ 时 $m=0$；这与 (7) 及 $G$ 可逆矛盾。故 $\tau>0$。把 LMI 除以 $\tau$，就有 $p=m/\tau\in K$；由 (7)，$G(m,\tau)=(v,1)$，从而 $v=F(p)$。证毕。$\square$

将第 2 节提升代入 (7)–(8)，得定理 1：$s=s_0+1=3r$，$m=m_0=2r-3$。

## 4. 射影正则谱的显式参数化

圆 $U^2+V^2=W^2$ 到抛物线 $YZ=X^2$ 的固定射影同构可取
$$\Phi:[U:V:W]\mapsto[X:Y:Z]=[U:W+V:W-V],$$
因为 $U^2=(W+V)(W-V)$。在圆的有限坐标 $W=1$ 上，有限像的横坐标为 $a=U/(1-V)=X/Z$。单位根对应的抛物线参数（在 $\mathbb{RP}^1$ 中允许为 $\infty$）可写成
$$a_k=\cot(\pi/4+\pi k/N),\qquad0\le k<N,$$
这里把顶点重编号 $k\mapsto-k$ 以消去无关符号。

任意圆锥曲线之间的实射影同构都可写成 $F=B\circ\Phi$，其中 $B$ 是抛物线的射影自同构。抛物线参数化为 $[a:a^2:1]$，其自同构群在参数 $a$ 上恰是实 Möbius 群。因此 $N$ 点射影正则谱等价于如下集合（最后按实数大小排序）：
$$E=\{\tau(a_k):0\le k<N\},\qquad
\tau(a)=\frac{\alpha a+\beta}{\gamma a+\delta},\quad\alpha\delta-\beta\gamma\ne0, \tag{9}$$
其中 $\tau$ 在 $\mathbb{RP}^1$ 上延拓，并要求每个 $\tau(a_k)$ 都为有限实数。中间 $a_k$ 可以为 $\infty$。例如 $N=4$ 时 $(a_0,a_1,a_2,a_3)=(1,0,-1,\infty)$。取 $\tau(a)=1/(a-2)$，便得到非等差谱
$$E=\{-1,-1/2,-1/3,0\},$$
而定理 1 给出 $(s,m)=(6,1)$ 的精确提升。这也直接说明该族不是空定义。

核实有限性条件：抛物线的无穷远直线与抛物线相切。射影变换保持切线，所以该直线在 $F^{-1}$ 下的像 $L$ 与单位圆相切。若切点是某个被选顶点，则该顶点映到无穷远，已经排除；否则切点不在 $K_N$ 中，故 $L\cap K_N=\varnothing$。于是 $F$ 在紧集 $K_N$ 上连续且有界。对任意凸组合，记各顶点的像分母为 $W_\ell$，则
$$F\Big(\sum_\ell p_\ell z_\ell\Big)=\sum_\ell\frac{p_\ell W_\ell}{\sum_hp_hW_h}F(z_\ell).$$
分母在 $K_N$ 上不改变符号，故右端权重非负且和为 $1$。所以 $F(K_N)$ 就是顶点像的凸包 $P_E$，完成参数化和适用性证明。

## 5. 凸包拼接与定理 2

设有界集 $K_i\subset\mathbb R^2$ 各有 $(s_i,m_i)$ 提升。对 $K_\ast=\operatorname{conv}(\bigcup_{i=1}^KK_i)$，使用
$$A_i^h(x_i,\lambda_i,z_i)\succeq0,\qquad\lambda_i\ge0,\qquad\sum_i\lambda_i=1,\qquad m=\sum_ix_i. \tag{10}$$
当 $\lambda_i>0$ 时，$x_i/\lambda_i\in K_i$；当 $\lambda_i=0$ 时，有界性迫使 $x_i=0$。所以输出恰为 $K_\ast$。消去一个 $x_i$ 和一个 $\lambda_i$ 后，尺寸为
$$s=\sum_i(s_i+1),\qquad m=\sum_im_i+3(K-1). \tag{11}$$

单点 $P_{\{a\}}=\{(a,a^2)\}$ 有 $3$ 阶、无辅助变量表示
$$\begin{pmatrix}0&x-a&y-a^2\\x-a&0&0\\y-a^2&0&0\end{pmatrix}\succeq0,$$
因为 $2\times2$ 主子式迫使两个非对角量都为零。

最后把定理 1 的 $(3r_i,2r_i-3)$ 与单点的 $(3,0)$ 代入 (11)，并使用 $P_E=\operatorname{conv}(\bigcup_iP_{E_i}\cup\bigcup_{a\in F_0}P_{\{a\}})$，得到定理 2。

## 6. 已证结论与精确缺口

定理 1 是逐输入精确构造，不依赖数值寻优。它给出一大族任意多个顶点、任意实系数的谱集，其矩阵阶数与辅助变量数都是对数级。定理 2 说明添加 $q$ 个任意额外谱点只付出 $O(q)$ 的额外代价。

对主问题，尚缺谱组合结构：需要证明所关心的 5 局域谱能由少量射影正则分量和少量额外点覆盖，或找到不能如此覆盖且仍有任意低阶 LMI 的输入。本文没有证明这种覆盖存在于所有 5 局域谱，也没有据此宣称 $R_n=2^{o(n)}$，更不声称指数下界。
