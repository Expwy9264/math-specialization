# M49｜固定正多边形基底下小提升与指数单调插值次数的分离

## 结论与范围

M46 已否定任意固定基底上的统一有限插值次数。本文进一步给出一个整数系数的一局域显式序列：在固定的正切正多边形节点上，插值次数以 $2^{2n-O(1)}$ 增长，而同一谱集由 M27 有 $O(n^2)$ 的精确实对称 PSD 提升。

因此，M44 的插值上界可以极度有损，大的插值次数不意味着大的 LMI 阶。本文不是 $R_n,B_n$ 下界，也不把次数结论转移到未说明的其他 Möbius 选座。

## 1. 正多边形正切节点与一局域谱

固定 $n\ge2$，令 $N=2^n$ 和
$$
X_j=\tan\!\left(\frac{(j-(N-1)/2)\pi}{N}\right),
\qquad 0\le j<N.
$$
若 $\theta_j=(j-(N-1)/2)\pi/N$，则
$$
\left(\frac{2X_j}{1+X_j^2},\frac{1-X_j^2}{1+X_j^2}\right)
=(\sin2\theta_j,\cos2\theta_j)
$$
遍历正 $N$ 边形顶点；分母严格为正，故这是 M44 允许的保凸射影抛物线底座。记该点列为 $\mathcal R_N^{\tan}$。

定义整数 Pauli 系数的一局域 Hermitian 矩阵
$$
C_n=6^{n-1}Z_{n-1}+\sum_{i=0}^{n-2}6^iZ_i,
\qquad B=6^{n-1},\qquad T=\sum_{i=0}^{n-2}6^i=\frac{B-1}{5}<B.
$$
其特征值为 $Bz_{n-1}+\sum_{i=0}^{n-2}6^iz_i$。内部的 $6$ 进展开使每簇有 $N/2$ 个不同值；$T<B$ 又使负 $B$ 簇整体先于正 $B$ 簇，故全谱恰有 $N$ 点。极值、中央相邻点和归一化中央跳跃比例分别为
$$
-B-T,\quad B+T,\qquad -B+T,\quad B-T,
$$
$$
r:=\frac{B-T}{B+T}=\frac{4B+1}{6B-1}>\frac23,
\qquad \lim_{n\to\infty}r=\frac23.
$$

## 2. Bernstein 次数下界

令
$$
h=\frac{\pi}{2N},\qquad a=\cot h,\qquad u=\tan^2h.
$$
正切节点端点为 $\pm a$，中央相邻节点为 $\pm\tan h$，在 $y=x/a$ 坐标下恰为 $\pm u$。

取任意允许单调插值 $F$，定义
$$
G(y)=\frac{F(ay)}{B+T},\qquad y\in[-1,1].
$$
由 $F(-a)=-B-T$、$F(a)=B+T$ 和严格递增性得 $|G|\le1$，且
$$
G(-u)=-r,\qquad G(u)=r.
$$
均值定理给出 $|\xi|<u$ 使 $G'(\xi)=r/u$。次数至多 $d=\deg F$ 的 Bernstein 不等式给
$$
\frac ru\le\frac d{\sqrt{1-\xi^2}},
\qquad\text{从而}\qquad
d>\frac{r\sqrt{1-u^2}}u.
$$

因 $n\ge2$ 时 $h\le\pi/8<\pi/4$，而 $\tan x/x$ 在 $(0,\pi/4]$ 递增，
$$
u=\tan^2h\le\frac{16h^2}{\pi^2}=\frac4{N^2}\le\frac14.
$$
于是 $\sqrt{1-u^2}>3/4$、$1/u\ge N^2/4$，结合 $r>2/3$ 得
$$
\boxed{\quad
\delta(\mathcal R_N^{\tan},\sigma(C_n))>\frac{N^2}{8}=2^{2n-3}.\quad}
$$
再用 $u=h^2(1+o(1))$、$r\to2/3$ 得到更精确的
$$
\boxed{\quad
\liminf_{n\to\infty}\frac{\delta(\mathcal R_{2^n}^{\tan},\sigma(C_n))}{2^{2n}}
\ge\frac8{3\pi^2}.\quad}
$$

## 3. 同一谱的多项式阶提升

对 $0\le i<n$ 取 M27 的权重 $w_i=2\cdot6^i$。有 $w_1=12>w_0=2$，且 $j\ge2$ 时
$$
w_0+2\sum_{1\le i<j}w_i
=2+4\frac{6^j-6}{5}
=\frac{4\cdot6^j-14}{5}<2\cdot6^j=w_j.
$$
故 M27 适用于
$$
H_n=\sum_{i=0}^{n-1}w_i\frac{I-Z_i}{2}
=\left(2\sum_{i=0}^{n-1}6^i\right)I-C_n.
$$
谱的整体平移不改变 PSD 阶，所以
$$
\boxed{\quad s(\sigma(C_n))=s(\sigma(H_n))
\le1+n+\binom n2=O(n^2).\quad}
$$

这给出严格分离
$$
s(\sigma(C_n))=O(n^2),
\qquad
\delta(\mathcal R_{2^n}^{\tan},\sigma(C_n))>2^{2n-3}.
$$
M44 对最优次数的 $O(n^3\delta)$ 上界在这里至少为 $2^{2n+O(\log n)}$，而别的公共二次布尔证书只需 $O(n^2)$。因为 M44 没有关于 $\delta$ 的反向尺寸不等式，不能从这个分离倒推出任何 $R_n,B_n$ 下界。主问题仍保持原状。
