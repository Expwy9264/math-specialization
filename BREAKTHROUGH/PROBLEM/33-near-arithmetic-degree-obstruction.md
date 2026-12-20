# M33｜近等差谱的低次布尔 SOS 障碍

## 结论和限制

存在一个绝对常数 $c_0>0$，使对所有充分大的 $n$ 与任意 $\eta>0，都可选取 $|\varepsilon_i|<\eta$ 的实权重 $\lambda_i=1+\varepsilon_i$，满足：

1. $E_\lambda=\{\sum_i\lambda_ix_i:x\in\{0,1\}^n\}$ 恰有 $2^n$ 个点，且按 Hamming 级数 $|x|=r$ 分隔成严格有序的 $n+1$ 个簇。
2. 若 $k=\lfloor n/2\rfloor$，$a=\max E_k$、$b=\min E_{k+1}$，则 $a,b$ 是 $E_\lambda$ 的相邻点。对应松弛拉回后
$$Q_\varepsilon(x)=\bigl(L_\varepsilon(x)-a\bigr)\bigl(L_\varepsilon(x)-b\bigr),
\qquad L_\varepsilon(x)=\sum_i(1+\varepsilon_i)x_i,$$
对所有 $d<c_0n$ 都不是次数至多 $d$ 的布尔多项式的平方和。

因此，全部谱矩边的公共平方函数空间 $V$ 也不可能包含于这些有次数限制的布尔多项式空间。**本文只排除这种结构化低度证书，不排除任意实函数空间、非秩一因子或一般 LMI；没有 $R_n,B_n$ 的下界。**

## 1. 外部精确次数界及闭锥

令 $|x|=\sum_ix_i$，$f_k(x)=(|x|-k)(|x|-k-1)$。Lee–Prakash–de Wolf–Yuen 的 [Theorem 2.5](https://arxiv.org/html/1601.02311v2#S2.SS2) 对整数 $1\le k\le n-2$ 证明
$$\operatorname{sosdeg}(f_k)=\Omega\!\bigl(\sqrt{k(n-k)}\bigr).$$
除以收敛常数并取 $k=\lfloor n/2\rfloor$，可取绝对 $c_0>0$ 使 $f_k$ 不属于下列任何 $1\le d<c_0n$ 的锥：
$$C_d=\Bigl\{\sum_\alpha g_\alpha(x)^2\pmod{x_i^2=x_i}:\deg g_\alpha\le d\Bigr\}.$$

$C_d$ 闭合。取所有次数至多 $d$ 的多线性单位向量基 $v_d$，其元素就是 $v_d(x)^TQv_d(x)$ 的约化，$Q\succeq0$。迹为一的 PSD Gram 矩阵组成紧集，其连续像亦紧，故有限维锥是闭集。于是对每个 $d<c_0n$，存在分离超平面 $\ell_d$ 使 $\ell_d(C_d)\ge0$ 而 $\ell_d(f_k)=-1$。在统一的多线性多项式系数范数下，这些有限个 $\ell_d$ 的算子范数有公共上界 $M_{\max}<\infty$。

## 2. 小扰动仍保持同一分离泛函

固定 $n$，先要求 $n\eta_0<1/8$。对 $|\varepsilon_i|\le\eta_0$，第 $r$ 层的值落在 $[r-1/8,r+1/8]$，故簇严格有序，且必有 $a<k+1/8<k+1-1/8<b$，即 $a,b$ 是相邻谱点。

另有 $a=k+O(n\eta_0)$、$b=k+1+O(n\eta_0)$。展开并约去 $x_i^2=x_i$，得
$$\|Q_\varepsilon-f_k\|_{\rm coeff}\le Cn^2\eta_0,$$
其中 $C$ 为绝对常数。取 $\eta_0$ 满足 $Cn^2\eta_0M_{\max}<1/2$，对所有 $d<c_0n$ 便有
$$\ell_d(Q_\varepsilon)\le-1+\|\ell_d\|\,\|Q_\varepsilon-f_k\|_{\rm coeff}<0.$$
所以 $Q_\varepsilon\notin C_d$。

最后，避开所有等基数的非平凡超平面方程
$$\sum_{i\in S}\varepsilon_i=\sum_{j\in T}\varepsilon_j\qquad(|S|=|T|,\ S\ne T),$$
同一盒子内仍有可选点。不同基数的两个子集和因 $n\eta_0<1/8$ 不能相等，故全部 $2^n$ 个子集和互异。

若某个公共 $V$ 含于次数至多 $d<c_0n$ 的布尔多项式拉回空间，把它的 $ab$ 边 SOS 证书代入 $z=L_\varepsilon(x)$ 就会给 $Q_\varepsilon\in C_d$，与上述严格分离矛盾。因此单个中间边已排除整个低次公共证书，而不是仅排除这组候选权重的特殊见证。

## 3. 与主问题的边界

本结论覆盖任意小扰动的 1-局域对角 Hamiltonian $H=\sum_i\lambda_iZ_i$，但并未计算 $s(E_\lambda)$ 或 $b(E_\lambda)$。要绕过它，必须采用非低度布尔多项式的簇定位函数、遍历大量不同基组的函数空间，或更高秩的 PSD 因子。这三个选项仍是全局构造或下界必须处理的候选机制；没有任何全局 $R_n,B_n$ 数值由此得到。
