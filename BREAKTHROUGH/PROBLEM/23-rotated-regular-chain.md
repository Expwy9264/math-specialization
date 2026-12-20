# M23｜旋转正多边形的三阶块链及射影正则谱的修正尺寸

## 结论

令 $N=2^r$、$r\ge2$。把正 $N$ 边形的顶点取为
$$z_{N,k}=\exp\!\left(\mathrm i\left(\frac\pi N+\frac{2\pi k}{N}\right)\right),
\qquad 0\le k<N,$$
并记其凸包为 $Q_N$。则 $Q_N$ 有一个精确实对称 LMI 提升，恰好用 $r-1$ 个三阶块和 $2r-3$ 个辅助实变量。由 [M21](<21-projective-profile-invariance.md>)的完整尺寸剖面不变性，任意满足 [M20](<20-projective-regular-spectra.md>)定义的 $N$ 点射影正则谱 $E$ 同样有
$$\boxed{(s,m)=(3r-3,\,2r-3)} \tag{1}$$
的精确提升，而且 $\Pi(P_E)=\Pi(Q_N)$。这修正了 [M20](<20-projective-regular-spectra.md>)、[M21](<21-projective-profile-invariance.md>)中同类的 $(3r-1,2r-3)$ 上界；旋转基例已经省掉原先额外的二阶块。

对相应 $n$ 位 5 局部输入，若 $N$ 个不同谱点射影正则，则 $r\le n$，可取 $s\le3n-3$、$m\le2n-3$。这不是一般 $R_n$ 上界或最优性断言。

## 1. 旋转后的倍增引理

仍写 $m=x+\mathrm iy$、$q=u+\mathrm iv$，并沿用
$$T(m,q)=\begin{pmatrix}
1&x&y\\x&(1+u)/2&v/2\\y&v/2&(1-u)/2
\end{pmatrix}.$$

对 $N\ge2$ 有
$$Q_{2N}=\{m:\exists q\in Q_N,\ T(m,q)\succeq0\}. \tag{2}$$

这是 [M20 §1](<20-projective-regular-spectra.md>)的倍增引理经合同旋转后的形式。明确写一下旋转，以免方向颠倒。令 $\lambda=e^{\mathrm i\pi/(2N)}$。未旋转多边形的顶点写成 $\lambda^{-1}z_{2N,k}$ 和 $\lambda^{-2}z_{N,k}$。若 $\bar m=\lambda^{-1}m$、$\bar q=\lambda^{-2}q$，则
$$T(\bar m,\bar q)=D_\lambda^TT(m,q)D_\lambda,
\qquad D_\lambda=\begin{pmatrix}1&0\\0&R_{-\arg\lambda}\end{pmatrix}, \tag{3}$$
其中 $R_{-\arg\lambda}$ 是二维旋转矩阵。于是 (2) 正、反两个包含都逐项化为 [M20 §1](<20-projective-regular-spectra.md>)中已验证的秩一分解和边不等式恒等式，没有新增近似步骤。

特别地 $Q_2=\mathrm i[-1,1]$，即复平面中从 $-\mathrm i$ 到 $\mathrm i$ 的线段。

## 2. 最低层不再需要额外矩阵块

引入 $m_r$ 为输出，内部变量为 $m_2,\ldots,m_{r-1}\in\mathbb C$，并令最低层 $m_1=\mathrm i u_1$，$u_1\in\mathbb R$。只施加
$$T(m_k,m_{k-1})\succeq0\qquad(2\le k\le r). \tag{4}$$

当 $k=2$ 时，(4) 的右下二阶主子式为
$$\frac12\begin{pmatrix}1&u_1\\u_1&1\end{pmatrix}\succeq0,$$
故自动有 $|u_1|\le1$，即 $m_1\in Q_2$。随后用 (2) 从 $k=2$ 到 $k=r$ 归纳得 $m_k\in Q_{2^k}$，输出属于 $Q_{2^r}=Q_N$。反过来，若输出属于 $Q_N$，逐次使用 (2) 选择 $m_{r-1},\ldots,m_1$，最低层也有 $m_1\in Q_2$。故 (4) 整个可行集的输出恰为 $Q_N$。

矩阵总阶为 $3(r-1)$，辅助变量数为 $2(r-2)+1=2r-3$。[M20](<20-projective-regular-spectra.md>)的基块 $2$ 阶在这里已被最低三阶块吸收，并没有改变倍增引理或输出集合。

## 3. 传递到射影正则谱和分量拼接

$Q_N$ 与 [M20](<20-projective-regular-spectra.md>)中零相位正 $N$ 边形只相差一个实正交旋转变换。若 $F$ 是 [M20](<20-projective-regular-spectra.md>)定义中的射影变换，则 $F$ 在旋转前后的紧多边形上都没有分母零点。[M21](<21-projective-profile-invariance.md>)给出完整尺寸剖面相等，因而将 (1) 无损传给 $P_E=F(K_N)$。

代入 [M20 §5](<20-projective-regular-spectra.md>)的有界凸包拼接公式，若
$$E=\bigcup_{i=1}^kE_i\cup F_0,$$
每个 $E_i$ 是 $N_i=2^{r_i}$ 点射影正则谱，$F_0$ 是任意 $q$ 点实集且 $k+q\ge2$，则可取
$$\boxed{s=3\sum_{i=1}^kr_i+4q,
\qquad m=2\sum_{i=1}^kr_i+3q-3.} \tag{5}$$
这里沿用 [M20](<20-projective-regular-spectra.md>)中单点三阶表示，未另行优化常数。$q=0,k=1$ 时直接使用 (1) 更好。

## 4. 文献定位与不主张的内容

H. Fawzi、J. Saunderson、P. A. Parrilo 的 [*Equivariant semidefinite lifts of regular polygons*，§3.1](https://arxiv.org/html/1409.4379v1#S3.SS1) 已经给出本质上相同的三阶块链（其 (25)），所以正多边形块链不是文献首创。这里的新增工作是本仓库中的自包含旋转核算、对前面编号的尺寸修正，以及利用 [M21](<21-projective-profile-invariance.md>)对全部有界实射影像保持整套尺寸剖面的结论。

同一文献 [§3.2](https://arxiv.org/html/1409.4379v1#S3.SS2) 还给出一个 $2r-1$ 阶的不同正则多边形提升。本文没有证明 $2r-1$ 阶与 $2r-3$ 个辅助变量能同时取得，也没有把二者混为一对。若只关心矩阵阶，§3.2 经 [M21](<21-projective-profile-invariance.md>)给出更好的 $s\le2r-1$ 上界；若关心本文明确写出的整块 $(s,m)$ 构造，则 (1) 成立。[M20](<20-projective-regular-spectra.md>)/[M21](<21-projective-profile-invariance.md>)的较强上界虽成立但不是最佳，本文不声称最小尺寸。

一般 5 局部谱是否属于射影正则或少量此类分量的并仍未解决；[M22](<22-geometric-shift-obstruction.md>)的无限平移障碍也没有被本文规避。
