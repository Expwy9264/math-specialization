# M109｜非多项式整代数特征的范数次数障碍

## 1. 结论与量词

固定 $t\ge3$ 个实数 $a_1<\cdots<a_t$，取下边
$$q(x)=(x-a_j)(x-a_{j+1}),\qquad 1\le j<t.$$
设 $m(x,Y)=Y^\delta+\sum_{h=0}^{\delta-1}m_h(x)Y^h\in\mathbb R[x,Y]$ 在 $\mathbb R(x)$ 上不可约，并令
$$\mu=\max_{0\le h<\delta}\deg_xm_h$$
（$\delta=1$ 时此最大值仍按实际系数计算；下面的 $\delta-1$ 因子使其不影响结论）。设 $y$ 是 $m(x,y)=0$ 在区间 $I\supseteq[a_1,a_t]$ 上的一个连续实分支，不需要可微。对整数 $d\ge0$ 定义实函数空间
$$W_{d,m}=\left\{\sum_{k=0}^{\delta-1}A_k(x)y^k:\ A_k\in\mathbb R[x],\ \deg A_k\le d\right\},$$
其形式实维数为 $N=\delta(d+1)$。零多项式的次数约定不妨碍下列界。

**定理 A（逐边、允许偶然关系）。** 若存在有限个 $\psi_1,\ldots,\psi_\ell\in W_{d,m}$，使
$$q(a_i)=\sum_{\nu=1}^\ell\psi_\nu(a_i)^2\qquad(1\le i\le t),$$
则必有
$$\boxed{\quad t\le \Delta_{d,m}:=\delta\big(\max(2d,2)+2(\delta-1)\mu\big).\quad}$$
平方数 $\ell$ 任意，$\psi_\nu$ 不必张满 $W_{d,m}$，也不假定任何公共幂矩核、全特征空间关系或跨边一致性。因而完整多边形证书的每个下边分别满足这个界；不同边也可使用不同的 $(m,d)$，只要逐边满足相应条件。

**推论 B（纯根式环境）。** 若 $m=Y^\delta-R(x)$，$\rho=\deg R\ge0$，则同一假设下
$$\boxed{\quad t\le2(\rho+1)N^2,\qquad N=\delta(d+1).\quad}$$
故固定 $\rho$ 时环境维数 $N=\Omega(\sqrt t)$。一般地，只要 $(\rho+1)N^2=o(t)$ 就不可能给出这种全谱证书；特别地，固定 $\rho$ 时 $N=o(\sqrt t)$ 不可能，而 $\rho=O(t^{1/3})$ 且 $N=o(t^{1/3})$ 也不可能。

这不是任意 $V\subset\mathbb R^E$ 的维数下界：一个很小的真子空间可以位于高次数环境中。它限制的是所写代数特征的环境次数/支持复杂度。任意有限函数都有次数小于 $t$ 的多项式插值，所以不对全局代数复杂度设限时，本结论不适用，也不改变 $R_n,B_n$。

## 2. 约化与范数次数引理

在 $K=\mathbb R(x)[Y]/(m)$ 中用 $1,y,\ldots,y^{\delta-1}$ 作 $\mathbb R(x)$-基。由首一关系 $y^\delta=-\sum_hm_hy^h$，每次把 $y^v$（$v\ge\delta$）约化到更低 $Y$-次数时，$x$-次数至多增加 $\mu$；至多约化 $\delta-1$ 次即可处理下文最高 $Y^{2\delta-2}$ 的项。因此：

1. 若 $\psi,\phi\in W_{d,m}$，则 $\psi\phi$ 约化后的基系数次数至多 $2d+(\delta-1)\mu$。
2. 若 $F\in K$ 的基系数次数至多 $D$，则“乘以 $F$”在上述基下的矩阵条目次数至多 $D+(\delta-1)\mu$。故
$$\deg_x N_{K/\mathbb R(x)}(F)\le\delta\big(D+(\delta-1)\mu\big).$$
这里范数就是乘法矩阵的行列式，所以确为 $x$ 的多项式；$F\ne0$ 时它是非零多项式。

## 3. 定理 A 的证明

令
$$F=\sum_{\nu=1}^\ell\psi_\nu^2-q\in K.$$
由第 2 节，$F$ 的约化基系数次数至多
$$D=\max(2d,2)+(\delta-1)\mu,$$
从而
$$\deg N(F)\le\delta\big(D+(\delta-1)\mu\big)=\Delta_{d,m}.$$

在实分支上 $\sum_\nu\psi_\nu(x)^2\ge0$。但在开区间 $(a_j,a_{j+1})\subset I$ 上 $q(x)<0$，故 $F(x)>0$。所以 $F$ 不是 $K$ 中的零元素，$N(F)$ 不是零多项式。

另一方面，证书给出 $F(a_i)=0$（在所选实分支上）对每个 $i$ 成立。把乘法矩阵在 $x=a_i$ 处特化；到所选根 $y(a_i)$ 的求值泛函湮灭左乘 $F(a_i)$ 的整个像，所以该乘法矩阵奇异，等价地 $N(F)(a_i)=0$。这也适用于 $m(a_i,Y)$ 有重根的情形，无需另选光滑分支。

于是非零多项式 $N(F)$ 有 $t$ 个不同实根，得到 $t\le\deg N(F)\le\Delta_{d,m}$。证毕。$\square$

## 4. 推论 B 的计算

纯根式时 $\mu=\rho$。因 $N=\delta(d+1)$，有 $\delta\le N$ 及 $\delta\max(2d,2)\le2N$。定理 A 给出
$$t\le2N+2\delta(\delta-1)\rho
 \le2N+2\rho N^2
 \le2(\rho+1)N^2,$$
最后用了 $N\ge1$。证毕。$\square$

当 $\delta$ 固定时，定理 A 实际给出更强的线性环境界 $N\ge t/2-O_m(1)$；推论 B 的价值是允许根式次数 $\delta$ 随谱变化。

## 5. 精确范围

* 这是非多项式代数函数的障碍，证明不使用 Lagrange 首段幂矩，也不要求关系对 $\deg R\le D$ 的整个空间统一成立。逐边有限平方和及真子空间均被允许。
* 非整代数函数、分母、不同不可约方程的任意混合、三角/指数函数不在定理 A 的直接量词内。把各分支合成一个共同代数扩域通常会增大 $\delta,\mu$，不能免费绕过。
* 定理不声称完整 LMI 阶或 $b(E)$ 的一般下界，不给出新提升，也不改变
  $c_0n^{5/4}\le R_n\le C2^{n/3}$ 或 $c_1n^{5/3}\le B_n\le24\,2^{n/2}$。

## 6. 可运行核验

同目录 `verify-algebraic-norm-obstruction.py` 用 SymPy 精确检查：

1. 对多组首一不可约 $m$、多个 $d$ 和逐边平方和，构造约化乘法矩阵，核对范数非零及定理 A 的次数上界；
2. 对 $y^2=x$ 直接核对 $N(A+By)=(A^2-xB^2)$，并在所选正根分支的零点上核对范数为零；
3. 对纯根式的大量整数参数核对 $N=\delta(d+1)$ 与推论 B；
4. 给出一个 $\delta=2,d=1,m=Y^2-x$ 的显式环境：定理 A 给 $t\le8$，故任意九个正谱点上的下边不可能由该环境的有限平方和精确认证。

运行：
```bash
python3 verify-algebraic-norm-obstruction.py
```
计算只核验代数次数公式和有限实例；第 2–4 节是全称证明。
