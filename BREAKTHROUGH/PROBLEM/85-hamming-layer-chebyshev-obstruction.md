# M85｜Hamming 切片的 Chebyshev/SOS 次数精确归约与层多项式空间障碍

## 0. 结论范围

本文只研究布尔层增强多项式空间
\[
P_d=\operatorname{span}\{x^S:S\subseteq[2m],\ |S|\le d\},\qquad
W_d=\sum_{r=0}^{2m}\chi_r P_d,
\]
其中 \(\chi_r\) 是总 Hamming 重量 \(r\) 的指示函数。结论是：

1. 对 \(2m\) 位、固定层 \(X_m=\{|x|=m\}\)，存在两段常权的一局部谱，使其中一条**真实全谱相邻下边**的层内平方证书次数 \(d\) 与 Lee–Prakash–de Wolf–Yuen 的对称二次函数 SOS 次数**逐点相等**。
2. 该次数满足
   \[
   c\sqrt{k(m-k)}\le d_m(k)\le
   \min\!\left\{m,\ C\sqrt{m(k+1)}\log(m+2)\right\}
   \]
   （\(1\le k\le m/2-1\)），其中下界用 Lee–Prakash–de Wolf–Yuen 定理 2.5，上界用 Kurpisz–Potechin–Wirth 定理 1 的 Chebyshev 证书。特别地，取 \(k=\lfloor m/2\rfloor\) 得 \(d_m(k)=\Theta(m)=\Theta(n)\)。
3. 因而固定次数（或任何 \(o(n)\) 次）的层多项式空间 \(W_d\) 不能服务于全部真实全谱相邻边。任何能做全部边的 \(W_d\) 必有 \(d=\Omega(n)\)，故 \(\dim W_d\ge \dim P_d=2^{\Omega(n)}\) 是指数维的；这条自然共同空间路线不可能给出次指数共同空间。这否定 M73 §4 所留“固定 \(d\ge3\)”的层定位猜测。
4. 另一方面，M77 的具体跨层边 \(Q_n=(|x|-2)(|x|-3)\) 在 \(P_d\) 中有次数 \(O(\sqrt n\log n)\) 的平方证书，故它在 \(2^{O(\sqrt n\log^2 n)}=2^{o(n)}\) 维空间内可证。M77 只排除了固定 \(P_3\)，并不排除该单边的次指数维共同空间。真正无法用次线性次数应付的是中层内的双 split。

**与 M33 的区别：** M33 已经用同一个 Lee–Prakash–de Wolf–Yuen 下界排除了**不含层指示函数的**低次布尔多项式空间 \(C_d\)（在严格按 Hamming 层分隔的近等差全谱上），并明确指出“簇定位函数”是它没有控制的漏洞。本文正是处理 M73 的层定位空间 \(W_d=\sum_r\chi_rP_d\)：证明即使允许全部 \(\chi_r\) 定位因子，固定/次线性 \(d\) 仍在**同层中层双 split**上失败，且逐层自适应次数也要指数维。我们的两段常权切片例与 M33 的 \(2^n\) 互异谱扰动互补：其谱值只有 \(O(n^2)\) 个，却仍强制 \(W_d\) 次数 \(\Omega(n)\)。本文不重复 M33 的闭锥扰动论证。

**边界：** 本文只排除逐层多项式空间 \(W_d\) 的固定/次线性次数路线，不排除任意实函数空间，也不改进主问题 \(R_n,B_n\) 的现有区间。

---

## 1. 层切片与对称二次函数的精确等价

记 \(n_{\mathrm{var}}=m\ge4\)，布尔立方体 \(\{0,1\}^m\) 上的对称二次函数
\[
f_k(y)=(|y|-k)(|y|-k-1)=\left(\sum_{i=1}^m y_i-k\right)
\left(\sum_{i=1}^m y_i-k-1\right),\qquad 1\le k\le m-2.
\]
定义其布尔 SOS 次数
\[
d_m(k):=\min\Bigl\{d:\ \exists p_1,\ldots,p_\nu\in P_d,\quad
f_k(y)=\sum_{j=1}^\nu p_j(y)^2\quad\forall y\in\{0,1\}^m\Bigr\}.
\]

现在取 \(2m\) 位，把后 \(m\) 位记为 \(B\)。在总重量层 \(X_m=\{|x|=m\}\) 上令
\[
j(x)=\sum_{i=m+1}^{2m}x_i,\qquad
L(x)=|x|+\delta\,j(x)=\sum_{i=1}^m x_i+(1+\delta)\sum_{i=m+1}^{2m}x_i,
\]
其中选 \(\delta=1/(2m+2)\)。在 \(X_m\) 上 \(L=m+\delta j\)。置
\[
a=m+\delta k,\qquad b=m+\delta(k+1),\qquad
Q_k(x)=(L(x)-a)(L(x)-b).
\]

### 引理 1（切片等价）

对任意 \(1\le k\le m-2\)，有
\[
\min\Bigl\{d:\ Q_k|_{X_m}=\sum_{\ell=1}^{\nu}p_\ell^2
\text{ on }X_m,\ p_\ell\in P_d\Bigr\}=d_m(k). \tag{1}
\]

**证明。** 令 \(\Psi:\{0,1\}^m\to X_m\) 为
\[
\Psi(y)=(1-y_1,\ldots,1-y_m,\ y_1,\ldots,y_m).
\]
则 \(|\Psi(y)|=m\)，且 \(j(\Psi(y))=|y|\)，所以
\[
Q_k(\Psi(y))=\delta^2(j-k)(j-k-1)=\delta^2 f_k(y). \tag{2}
\]

若 \(Q_k|_{X_m}=\sum p_\ell(x)^2\) 且 \(\deg p_\ell\le d\)，把 \(x=\Psi(y)\) 代入即得
\(f_k(y)=\sum (p_\ell(\Psi(y))/\delta)^2\)。代入仿射式 \(x_i=1-y_i\) 或 \(x_i=y_i\) 并用 \(y_i^2=y_i\) 约化不增加多线性次数，故 \(d_m(k)\le d\)，得到 (1) 的 \(\ge\) 方向。

反之，若 \(f_k(y)=\sum q_\ell(y)^2\) 在 \(\{0,1\}^m\) 上成立且 \(\deg q_\ell\le d\)，定义
\(p_\ell(x)=q_\ell(x_{m+1},\ldots,x_{2m})\)。每个 \(p_\ell\in P_d\)，且由 (2) 在 \(X_m\) 上
\(Q_k=\sum (\delta p_\ell)^2\)。于是另一方向成立。证毕。

### 引理 2（这是真实全谱相邻下边）

对 \(0\le k\le m-1\) 与 \(0<\delta<1/(m+1)\)，取 \(L(x)=\sum_{i=1}^m x_i+(1+\delta)\sum_{i=m+1}^{2m}x_i\) 作为对角一局部 Hermitian 矩阵 \(A_L\) 的计算基特征值。则：

1. \(a=m+\delta k\) 与 \(b=m+\delta(k+1)\) 都是 \(L\) 在全部 \(2^{2m}\) 个布尔点上的取值，且中间没有别的取值；
2. \(Q_k(x)=(L(x)-a)(L(x)-b)\ge0\) 对所有 \(x\in\{0,1\}^{2m}\) 成立。

**证明。** 对任意布尔点 \(x\)，写 \(r=|x|\in\{0,\ldots,2m\}\)、\(j=j(x)\)，则
\(L(x)=r+\delta j\)，其中 \(0\le j\le m\)，且在同一 \(r\) 内 \(j\) 取遍允许的整数。

若 \(r\le m-1\)，则
\[
L(x)\le m-1+\delta m < m+\delta k=a
\]
因为 \(\delta(m-k)<m/(m+1)<1\)。若 \(r\ge m+1\)，则 \(L(x)\ge m+1>b=m+\delta(k+1)\)，因为 \(\delta(k+1)<1\)。若 \(r=m\)，则 \(L=m+\delta j\)，只有 \(j=k,k+1\) 给出 \(a,b\)，其余 \(j\le k-1\) 或 \(j\ge k+2\)。故在全部谱值中 \(a,b\) 相邻，且 \(Q_k\) 在 \(a,b\) 为零、在其余谱值严格为正。证毕。

于是直线 \(y=(a+b)x-ab\) 是抛物线点集
\(\operatorname{conv}\{(\lambda,\lambda^2):\lambda\in\sigma(L)\}\) 的一条真实下边：因为
\(\lambda^2-(a+b)\lambda+ab=(\lambda-a)(\lambda-b)\ge0\) 对所有谱值成立，且在 \(a,b\) 取等号。取脚本所用的 \(\delta=1/(2m+2)<1/(m+1)\) 即满足引理 2。


### 一般 \(t\) 点抛物线的单变量多项式障碍（补充）

先记一个完全初等的事实，用于说明为什么在层切片上必须利用布尔多点结构而不是单变量多项式。设
\(E=\{a_1<\cdots<a_t\}\subset\mathbb R\)，\(t\ge3\)，并令
\(V_d=\{p|_E:\deg p\le d\}\)（这是维数至多 \(d+1\) 的普通多项式空间）。对任意相邻边
\[
q_j(z)=(z-a_j)(z-a_{j+1})\qquad(1\le j<t),
\]
若 \(q_j|_E=\sum_{\ell=1}^{\nu}p_\ell^2\) 且 \(\deg p_\ell\le d\)，则
\[
d\ge\frac{t-1}{2}. \tag{U1}
\]
证明：令 \(H(z)=q_j(z)-\sum_\ell p_\ell(z)^2\)。则 \(\deg H\le\max\{2,2d\}\)，且 \(H\)
在 \(t\) 个不同点 \(a_1,\ldots,a_t\) 上为零。若 \(2d<t\)（当 \(d=0\) 时也直接有
\(\deg H\le2<t\)），则 \(H\equiv0\)。但取任一 \(z\in(a_j,a_{j+1})\) 得 \(q_j(z)<0\) 而
\(\sum p_\ell(z)^2\ge0\)，矛盾。故 (U1) 成立；共同空间的维数至少
\(d+1\ge(t+1)/2\)。

因此对一般 \(t\) 点谱，单变量多项式共同空间至少需要线性维数，远大于 M15 的任意函数空间构造
\(O(t^{1/3})\) 阶/\(O(t^{2/3})\) 维。（这里限制的是稠密多项式次数 \(d\)；M10 §2 限制的是共同单项式指数支撑数 \(b_0\)，给的是较弱的 \(t\le T_{b_0}+2\)，两者不同。）下面在 Hamming 切片上，因允许依赖 \(2m\) 个布尔变量而不是单个
谱参数，次数界变成 Chebyshev/Paturi 型的 \(\Omega(\sqrt{k(m-k)})\)，但在中层仍为 \(\Omega(m)\)，足以排除次线性次数。

---

## 2. 次数上下界：Chebyshev / Paturi 型障碍

### 下界（Lee–Prakash–de Wolf–Yuen）

Lee–Prakash–de Wolf–Yuen（arXiv:1601.02311v2，Theorem 2.5）证明：对每个整数 \(m\ge3\) 与
\(1\le k\le m-2\)，函数
\[
f_k(y)=(|y|-k)(|y|-k-1)
\]
的精确布尔 SOS 次数满足
\[
d_m(k)=\Omega\!\left(\sqrt{k(m-k)}\right). \tag{3}
\]
其证明先用 Blekherman 的对称 SOS 结构定理把任意低次 SOS 写成一元展开，再用 Paturi 的 Chebyshev/Markov 型近似度下界（对次数 \(d\) 的多项式，在 \(0,\ldots,m\) 上从
常值 1 跳变到 0 需要 \(d=\Omega(\sqrt{k(m-k)})\)）。因此 (3) 的常数是绝对正的。

由引理 1 与 (3)，
\[
Q_k|_{X_m}\in\Sigma^2(P_d|_{X_m})\quad\Longrightarrow\quad
d\ge c\sqrt{k(m-k)}. \tag{4}
\]

### 上界（Kurpisz–Potechin–Wirth 的 Chebyshev 证书）

Kurpisz–Potechin–Wirth（ICALP 2021，Theorem 1 / Theorem 8）证明：对每个
\(2\le k'\le\lfloor m/2\rfloor\)，对称二次函数
\[
q_{k'}(y)=(|y|-k'+1)(|y|-k')
\]
在整个布尔立方体上有次数
\[
O\!\left(\sqrt{m k'}\,\log(m+2)\right)
\]
的平方证书。取 \(k'=k+1\) 即 \(q_{k'}=f_k\)，得
\[
d_m(k)=O\!\left(\sqrt{m(k+1)}\,\log(m+2)\right),
\qquad 1\le k\le m/2-1. \tag{5}
\]
他们的构造正是用 Chebyshev 多项式 \(T_d\) 使一个多项式在远离根处极快衰减，再与第一个只依赖层内的低次证书相乘。

另一方面，在单层 \(X_m\) 上任意非负函数都可写成次数至多 \(m\) 的平方和：点指示函数
\(\mathbf 1_{\{x=S\}}=\prod_{i\in S}x_i\)（\(|S|=m\)）在 \(X_m\) 上等于 1 仅在 \(x=S\)，且其平方仍等于自身；等价地，在 \(m\) 维立方体上标准点指示函数
\(\prod_{i\in S}y_i\prod_{j\notin S}(1-y_j)\) 次数为 \(m\)。结合引理 1 得
\[
d_m(k)\le m. \tag{6}
\]
结合 (3)–(6)：
\[
c\sqrt{k(m-k)}\ \le d_m(k)\le\
\min\!\left\{m,\ C\sqrt{m(k+1)}\log(m+2)\right\}. \tag{7}
\]
特别地，
\[
k=\lfloor m/2\rfloor:\qquad c' m\le d_m(k)\le m. \tag{8}
\]
所以中层切片的次数精确为 \(\Theta(m)=\Theta(n_{\mathrm{qubit}})\)；固定 \(k\)（如 \(k=2\)）时为
\(\Theta(\sqrt{m}\log m)\) 到 \(\Theta(\sqrt m)\) 的对数级差。

---

## 3. 对层多项式空间 \(W_d\) 的严格障碍

回忆 \(W_d=\sum_{r=0}^{2m}\chi_r P_d\)。若某条边 \(Q_k\) 在完整立方体上有 \(W_d\) 平方证书
\[
Q_k=\sum_\ell f_\ell^2,\qquad f_\ell\in W_d,
\]
把两边限制到 \(X_m\)。因为 \(\chi_m=1\)、\(\chi_r=0\)（\(r\ne m\)），每个 \(f_\ell|_{X_m}\in P_d|_{X_m}\)，所以由引理 1 得 \(d\ge d_m(k)\)。于是 (4) 给：

**定理 3（层多项式空间的次数障碍）。** 对每个 \(m\ge4\)、\(1\le k\le m-2\)，若存在任意子空间 \(V\subseteq P_d|_{X_m}\) 使上述真实全谱相邻边 \(Q_k\) 在 \(X_m\) 上是 \(V\) 中函数的平方和，则
\[
d\ge c\sqrt{k(m-k)}.
\]
特别地这对完整层空间 \(W_d\) 成立。取 \(k=\lfloor m/2\rfloor\)，任何能处理该类全部边的 \(W_d\)（或任何包含于 \(P_d\) 的共同空间）必须满足
\[
d\ge c_0 m=c_0 n_{\mathrm{qubit}}/2\qquad(c_0>0).
\]
因此：

1. 对任意固定 \(d\)（包括 M73 所问的每个 \(d\ge3\)），当 \(m\) 充分大时都存在一个一局部对角输入和一条真实相邻下边不属于 \(\Sigma^2(W_d)\)；
2. 更强地，任何 \(d=o(n_{\mathrm{qubit}})\) 的 \(W_d\) 都不够；
3. 若 \(W_d\) 要覆盖全部这类边，则 \(d=\Omega(n_{\mathrm{qubit}})\)，从而
   \[
   \dim W_d\ge\dim P_d=\sum_{i=0}^{d}\binom{2m}{i}=2^{\Omega(n_{\mathrm{qubit}})}.
   \]
   故 \(W_d\) 路线不能产生次指数维共同空间。
4. 即使允许逐层选次数 \(\mathbf d=(d_0,\ldots,d_{2m})\)，令
   \(W_{\mathbf d}=\sum_{r=0}^{2m}\chi_rP_{d_r}\)，要同时处理这一族全部 \(k\) 仍须 \(d_m\ge c_0m\)。限制到
   \(\Psi(\{0,1\}^m)\subset X_m\) 时，\(P_{d_m}\) 的像包含所有只依赖于后 \(m\) 位、次数至多 \(d_m\) 的函数，因此
   \[
   \dim W_{\mathbf d}\ge\dim\bigl(P_{d_m}|_{X_m}\bigr)
   \ge\sum_{i=0}^{d_m}\binom{m}{i}=2^{\Omega(m)}=2^{\Omega(n_{\mathrm{qubit}})}.
   \]
   所以逐层自适应次数也不能挽救这条多项式空间路线。注意这里算的是**完整** \(P_{d_r}\) 的像；一个高次但低维的子空间（例如只依赖某个两段统计量的函数）不会被这个维数计算排除，这正是 §5 留下的任意函数空间量词。

这完全定位了 M73 §4 所留缺口的首个不可控处：**同一 Hamming 层内部、且两侧都远离层边界的双 split**。M73 的 \(n=8\) 例子正是本族 \(m=4,\ k=1\)（其 \(j=|x_{\{4,5,6,7\}}|\)、\(q_0=(j-1)(j-2)\)）的 \(d=2\) 情形；本文把该有限实例推广为所有固定/次线性 \(d\) 的渐近反例族。注意该输入的全部互异谱值至多 \((m+1)^2=O(n_{\mathrm{qubit}}^2)\)（每个允许的 \((r,j)\) 给一个值，而 \(\delta=1/(2m+2)\) 保证它们互异），所以障碍不是来自谱点数目，而是来自层内布尔结构。M73 的 \(W_1\) 只处理跨层单边；M74 的三次证书只处理一个特定非对称权边；M77 只排除固定 \(P_3\) 的跨层空间。固定低次的层空间仍失败于上述中层双 split。

---

## 4. 对 M77 单边的更正性解释

M77 取均匀权 \(L_n(x)=|x|\) 与 \(Q_n=(|x|-2)(|x|-3)=f_2\)（\(n\ge6\)），并证明 \(Q_n\notin\Sigma^2(P_3)\)。但上述 Kurpisz–Potechin–Wirth 定理（\(k'=3\)）给
\[
Q_n\in\Sigma^2(P_d),\qquad
d=O(\sqrt n\log n). \tag{9}
\]
此时
\[
\dim P_d\le \left(\frac{en}{d}\right)^d
=\exp\!\bigl(O(\sqrt n\log^2 n)\bigr)=2^{o(n)}. \tag{10}
\]
所以 M77 的固定三次障碍并不排除该单边的次指数维共同多项式空间；它只说明统一常数次数不够。另一方面，(9) 的边是跨层的，M73 的 \(W_1\) 已经用 \(O(n^2)\) 维处理它；真正使 \(W_d\) 失败的是 §3 的同层中层边。

---

## 5. 明确未解决量词

1. 本文只排除多项式次数空间 \(P_d/W_d\) 的次线性次数。它并不排除任意实函数空间 \(V\subseteq\mathbb R^{X}\) 的次指数维表示。对上述两段常权输入，全部 \(2^{2m}\) 个点的 \(L\) 值只有 \((m+1)^2=O(n_{\mathrm{qubit}}^2)\) 个互异取值（每个允许的 \((r,j)\) 给一个值）；对每条相邻下边直接取函数
   \(\chi_{\{|x|=r\}}\sqrt{(L-a)(L-b)}\) 即可。故全部边可由维数至多边数 \(O(m^2)=O(n_{\mathrm{qubit}}^2)\) 的任意实函数空间平方表示。因此该例本身不可能给出任意函数空间的指数维下界；次数下界严格依赖于“共同空间是逐层多项式”的限制。
2. 要推出 \(R_n\) 或 \(B_n\) 的次指数上界，仍需对所有至多 5-局部 Hermitian 谱构造统一共同函数空间，并同时证明全部边和整体 PSD 拼接。本文未做到。
3. 要推出 \(R_n\) 指数下界，需要任意实函数空间的维数下界；本文的层次数下界不能替代它。由 M10，\(s\le b\le T_s\)，但这里只对受限多项式子空间 \(P_d/W_d\) 给界。

---

## 6. 文献与量词核对

- T. Lee, A. Prakash, R. de Wolf, H. Yuen, *On the Sum-of-Squares Degree of Symmetric Quadratic Functions*, CCC 2016, LIPIcs 50, 17:1–17:31；arXiv:1601.02311v2，Theorem 2.5（该定理的 \(f_k=(|x|-k)(|x|-k-1)\)，\(1\le k\le n-2\)，结论 \(\operatorname{sos-deg}(f_k)=\Omega(\sqrt{k(n-k)})\)）。原文用 Blekherman 对称 SOS 结构定理与 Paturi 近似度引理；不依赖数值优化。
- A. Kurpisz, A. Potechin, E. S. Wirth, *SoS Certification for Symmetric Quadratic Functions and Its Connection to Constrained Boolean Hypercube Optimization*, ICALP 2021, LIPIcs 198, 90:1–90:20，Theorem 1、Theorem 8（对 \(k\in\{2,\dots,\lfloor n/2\rfloor\}\)，\(q_k=(|x|-k)(|x|-k+1)\) 有次数 \(O(\sqrt{nk}\log n)\) 的布尔 SOS 证书）。其证书的平方因子次数就是本文的 \(d\)。
- 本仓库 M33（`BREAKTHROUGH/PROBLEM/33-near-arithmetic-degree-obstruction.md`）已用 LPdWY 定理排除不含 \(\chi_r\) 的低次布尔多项式空间；本文只新增层定位空间 \(W_d\) 与同层切片的精确归约及 Chebyshev 上界，不复述其扰动证明。M33 所引 Theorem 2.5 编号正确。

上述两篇均给出实系数、整个布尔立方体上的精确恒等式；本文只做层切片嵌入与限制，不改变量词。
