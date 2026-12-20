# M62｜鲁棒有理 LMI 的 MAX-CUT 复杂性后果；不是任意实 $R_n$ 的下界

## 0. 结论范围

本文只讨论带有完整有限计算证书的 LMI。结论是：

1. 整数对角二局域 Hamiltonian 的谱最小值编码 MAX-CUT。
2. 若能由图 $G$ 统一生成总比特长度 $T(n)$ 的**鲁棒有理标准形 SDP 证书**，则 MAX-CUT 可在 $\operatorname{poly}(T(n))$ 时间求解。特别地，$T(n)=n^{O(1)}$ 推出 $\mathrm P=\mathrm{NP}$；$T(n)=2^{o(n)}$ 给出以顶点数计的 $2^{o(n)}$ MAX-CUT 算法。
3. 原问题的 $R_n,B_n$ 允许逐输入任意实矩阵、任意辅助变量，而且不要求有理比特长度或定量内外球。故上述条件结论**不是** $R_n$ 的几何尺寸下界，也不判定 $\limsup_n(\log_2R_n)/n$。

## 1. 本文所说的鲁棒有理 SDP 证书

固定 Hamiltonian $A$ 和输出线性函数 $c(x,y)$。把在 $K(A)=\operatorname{conv}\{(\lambda,\lambda^2):\lambda\in\sigma(A)\}$ 上优化该函数写成一个标准形 SDP：

$$
\operatorname{val}=\inf_X\{\langle C,X\rangle:
X\in\mathbb S^s,\ X\succeq0,\ \langle C_j,X\rangle=b_j\ (1\le j\le q)\},
\tag{1}
$$

并要求 $\operatorname{val}=\min_{(x,y)\in K(A)}c(x,y)$。令可行集为 $\mathcal F$，其仿射方向的线性子空间为

$$
\mathcal L=\{X\in\mathbb S^s:\langle C_j,X\rangle=0\ (1\le j\le q)\}.
$$

一个**鲁棒有理证书**包含 (1) 的全部有理数据，以及有理矩阵 $X_0$ 和正有理数 $r,R$，满足

$$
X_0+(B(0,r)\cap\mathcal L)\subseteq \mathcal F-X_0
\subseteq B(0,R)\cap\mathcal L .
\tag{2}
$$

球采用 Frobenius 范数。证书的比特长度包括 $s,q$、全部矩阵和右端项、目标矩阵 $C$、$X_0,r,R$ 的二进有理编码长度。原来的带辅助变量斜 LMI 若能被这样翻译到标准形，当然也适用；但本文不假设每支任意实 LMI 都免费附带这些翻译和常数。

以下定理是 Grötschel–Lovász–Schrijver 的弱优化结果；这里采用 de Klerk–Vallentin 论文 v2 的 Theorem 1.1 的原样量词。给定 (2)，对任意正有理 $\varepsilon$，可在关于证书比特长度及 $\log(1/\varepsilon)$ 的多项式时间内，找到有理 $X^*\in\mathcal F$，使

$$
\langle C,X^*\rangle-\operatorname{val}\le\varepsilon .
\tag{3}
$$

定理的复杂性参数是 $s,q,\log(R/r),\log(1/\varepsilon)$ 及输入比特长度，均受本文的证书总长度（和 $\log(1/\varepsilon)$）多项式控制。特别要注意：仅有“有理 SDP”而没有 (2) 之类的条件，不在该定理的假设内。

来源：E. de Klerk and F. Vallentin, *On the Turing model complexity of interior point methods for semidefinite programming*, arXiv:1507.03549v2, [Theorem 1.1](https://arxiv.org/html/1507.03549v2#S1.Thmdefin1)。

## 2. 二局域对角谱与 MAX-CUT

设 $G=(V,E)$ 是有 $n$ 个顶点的简单无向图，写 $\mu(G)=\operatorname{MAXCUT}(G)$。在 $n$ 量子位上取

$$
A_G=\sum_{\{i,j\}\in E}Z_iZ_j .
\tag{4}
$$

这是对角整数 Hermitian 矩阵，每项至多二局域。对 $s\in\{\pm1\}^n$，相应计算基态的本征值是

$$
E_G(s)=\sum_{\{i,j\}\in E}s_is_j
=|E|-2\operatorname{cut}_G(s),
$$

因为一条边在 $s_is_j=1$ 时不被割、贡献 $1$，在 $s_is_j=-1$ 时被割、贡献 $-1$。由于 $A_G$ 的全部本征向量就是计算基态，立即得到精确恒等式

$$
\boxed{\ \lambda_{\min}(A_G)=|E|-2\mu(G)\ },
\qquad
\boxed{\ \mu(G)=\frac{|E|-\lambda_{\min}(A_G)}2\ } .
\tag{5}
$$

另一方面，$\min\{x:(x,y)\in K(A_G)\}=\lambda_{\min}(A_G)$，所以求谱最小值就是在二维谱矩多边形上做一次线性支撑优化；不需要高阶矩或联合矩体。

经典复杂性事实：简单无向图上的 MAX-CUT 判定问题是 NP-完全的（Garey–Johnson–Stockmeyer, *Some simplified NP-complete graph problems*, TCS 1 (1976), 237–267，[出版页面](https://www.sciencedirect.com/science/article/pii/0304397576900591)）。

## 3. 主要限量定理

**定理。** 假设存在一个确定性算法，对每个 $n$ 顶点简单图 $G$，在时间 $T(n)$ 内生成 $A_G$ 的谱最小值优化问题的第 1 节意义下鲁棒有理 SDP 证书，且证书总比特长度至多 $T(n)$。则 MAX-CUT 可以在 $\operatorname{poly}(T(n))$ 的确定性时间内精确求解。

**证明。** 由第 1 节的弱优化定理，取常数 $\varepsilon=1/4$，得到标准形可行点 $X^*$。其目标值 $q=\langle C,X^*\rangle$ 满足

$$
\lambda_{\min}(A_G)=\operatorname{val}\le q\le\lambda_{\min}(A_G)+1/4.
\tag{6}
$$

由 (4)，$\lambda_{\min}(A_G)$ 是整数。所以把有理数 $q$ 四舍五入到最近的整数就精确恢复 $\lambda_{\min}(A_G)$：到下方目标整数的距离至多 $1/4$，到任何其他整数的距离至少 $3/4$。代入 (5) 精确得到 $\mu(G)$。生成证书之外的时间关于证书比特长度是多项式，故总时间为 $\operatorname{poly}(T(n))$。证毕。

**推论 1（多项式证书）。** 若 $T(n)=n^{O(1)}$，则 MAX-CUT 属于 $\mathrm P$，因而 $\mathrm P=\mathrm{NP}$。

**推论 2（亚指数证书）。** 若 $T(n)=2^{o(n)}$，所给算法也在 $2^{o(n)}$ 时间运行。事实上，若 $T(n)=2^{f(n)}$、$f(n)=o(n)$，则任一固定次数多项式 $T(n)^d=2^{df(n)}$ 仍为 $2^{o(n)}$。这给出 MAX-CUT 以图顶点数计的精确亚指数算法。这里的参数是顶点数，不是 $2^n$ 维 Hamiltonian 矩阵的显式条目长度。

同样的陈述适用于把 $A_G$ 的精确 LMI、标准形翻译、目标函数以及 (2) 的全部数据统一输出的构造。构造或翻译若采用不可计算的实数选择、未给比特长度的代数数，或只给定性 $R\succ0$ 而没有 (2)，便不在定理的量词内。

## 4. 为什么不能据此宣称 $R_n$ 下界

以下四点缺一不可，也正好标出本方向与原全局问题之间的缺口：

1. **任意实数不是有限输入。** $R_n$ 对每个输入分别最小化，不要求提升条目可计算，更不要求由 $G$ 统一生成。所以即使 NP-完全性成立，也不强迫那个离散数 $R_n$ 超多项式或非次指数。
2. **最小尺寸不等于短证书。** 一个小矩阵可以含有极高代数次数、极长有理比特长，或不可压缩的实常数。定理把这些长度全部计入 $T(n)$；仅给 $s,m=2^{o(n)}$ 不能推出 $T(n)=2^{o(n)}$。
3. **定性可行性不等于鲁棒性。** M2 的严格可行化、紧提升或消元结论不自动给 (2) 中可计算、短写的 $r,R$。椭圆法的关键复杂性参数恰是这些条件数和输入长度。
4. **近似优化只在最后用于整数取整。** 本文的输入 LMI 必须精确描述 $K(A_G)$；不能用近似谱体或非负秩近似替代。最后的 $1/4$ 是 SDP 弱优化误差，不是 $K(A_G)$ 的几何近似。

因此，本结果排除的是一类“统一、短有理、良好条件化”的构造路线，而不是任意实半正定因子路线。原问题的首个未跨越缺口仍然是：在不附加有限计算证书与鲁棒常数的情况下，把局部 Hamiltonian 的代数/组合结构转成一般实对称 PSD 提升的尺寸控制，或给出一般尺寸下界。本文没有改变已知的 $cn^{5/4}\le R_n\le C2^{n/3}$。
