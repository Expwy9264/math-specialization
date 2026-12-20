# M27｜强二进序子集和谱的多项式阶精确提升

## 结论

对整数 $n\ge2$，设实数 $c_0,\ldots,c_{n-1}$ 满足 $c_0>0$，并令 $A_k=\sum_{i<k}c_i$。假设

$$c_1>c_0,\qquad c_j\ge c_0+2\sum_{1\le i<j}c_i\qquad(2\le j<n). \tag{1}$$

考虑 $n$ 量子位哈密顿量

$$H=\sum_{i=0}^{n-1}c_i\frac{I-Z_i}{2}.$$

它是 1 局部的（故也是 5 局部的），且

$$\sigma(H)=E_c:=\left\{\sum_{i=0}^{n-1}c_ix_i:x\in\{0,1\}^n\right\}$$

恰有 $2^n$ 个不同点。对这个谱有

$$b(E_c)\le 1+n+\binom n2,\qquad\boxed{\ s(E_c)\le 1+n+\binom n2=O(n^2)\ }.$$

这里 $s$ 是题设中的精确实对称 LMI 提升最小阶，$b$ 是[M10](<10-moment-reductions.md>)中公共平方函数空间的最小维数。谱有 $D=2^n$ 个顶点，而提升阶只有 $O((\log D)^2)$。这不解决任意 5 局部输入的 $R_n$，只建立一个新输入类的多项式上界。

例如 $(c_0,c_1,c_2,c_3)=(1,2,6,18)$ 满足 (1)，其谱非等差，有 16 个点，且 $s\le11$。

## 1. 一个仿射函数的 PSD 引理

设 $e(x)$ 是 $\{0,1\}^N$ 上任一二进值仿射函数（例如一个字面值 $x_p$ 或 $1-x_p$），并设仿射函数

$$K(x)=\alpha+\sum_i\beta_ix_i$$

在整个超立方体上非负。记 $\beta=(\beta_i)$，$m_i=\min(\beta_i,0)$。在以函数

$$e,\quad ex_i\quad(i=1,\ldots,N)$$

为坐标的 Gram 表示中，取矩阵

$$B=\begin{pmatrix}\alpha&m^T\\m&\operatorname{diag}(|\beta_i|)\end{pmatrix}. \tag{2}$$

利用 $e^2=e$ 和 $x_i^2=x_i$，直接计算得

$$(e,ex_1,\ldots)B(e,ex_1,\ldots)^T=e(x)K(x). \tag{3}$$

$K$ 在超立方体的最小值是 $\alpha+\sum_{\beta_i<0}\beta_i\ge0$，它就是 $B$ 在左上坐标方向的 Schur 补，因此 $B\succeq0$。故 $eK$ 是这些至多二次布尔函数的平方和。

## 2. 谱序和进位参数

条件 (1) 蕴含 $c_j>A_j$ 对所有 $j\ge1$ 成立。因此，在两个 0--1 向量不同的最高位上，权重较大的位决定 $\sum c_ix_i$ 的大小；这就是普通二进制整数序。特别地，(1) 也保证谱点互不相同。

固定相邻序号 $r,r+1$，记其谱值为 $a<b$。设 $k$ 是 $r$ 的末尾 1 的个数，则两根的位型为

$$\begin{array}{c|ccc}
 &\text{高位 }j>k&\text{位 }k&\text{低位 }i<k\\
r&h_j&0&1\\
r+1&h_j&1&0 .
\end{array}$$

记

$$A=A_k,\quad P=\sum_{j>k}c_jh_j,\quad d:=b-a=c_k-A>0.$$

对任意输入位 $x$，写 $u=x_k$，$\tau=2u-1$，并定义低位反射变量

$$\rho_i:=ux_i+(1-u)(1-x_i)\qquad(i<k).\tag{4}$$

它们是二进值二次函数。再定义

$$w:=\sum_{i<k}c_i\rho_i,\qquad p:=\sum_{j>k}c_j(x_j-h_j).\tag{5}$$

注意 $0\le w\le A$。直接按 $u=0,1$ 检验有

$$X-\frac{a+b}{2}=p+\tau\left(w+\frac d2\right),\qquad X:=\sum_{i=0}^{n-1}c_ix_i.$$

因此相邻下边的函数为

$$q(X):=(X-a)(X-b)=s(s+d),\qquad s:=w+\tau p.\tag{6}$$

## 3. 每条下边的显式平方证书

对 $j>k$，按目标高位 $h_j$ 定义 $\sigma_j\in\{\pm1\}$ 和二进字面值

$$e_j=\begin{cases}x_j,&h_j=0,\\1-x_j,&h_j=1,\end{cases}
\qquad \sigma_j=\begin{cases}1,&h_j=0,\\-1,&h_j=1.\end{cases}$$

于是 $x_j-h_j=\sigma_je_j$。再令

$$p_{<j}:=\sum_{k<l<j}\sigma_lc_le_l.$$

展开 (6) 给出

$$q=w(w+d)+\sum_{j>k}e_jK_j,\tag{7}$$

其中

$$K_j:=c_j^2+2\sigma_jc_jp_{<j}+\sigma_jc_j\tau(2w+d).\tag{8}$$

### 3.1 每项确实具有所需次数

由 (4) 得 $\tau\rho_i=x_i+u-1$，故

$$\tau w=\sum_{i<k}c_i(x_i+u-1).$$

所以 (8) 中的 $K_j$ 虽然写法含 $p,w,\tau$，实际上等于原变量上的**仿射函数**；$e_jK_j$ 至多二次。所有 $\rho_i$ 也在至多二次多项式空间内。

### 3.2 $K_j$ 非负

令 $R_{k,j}=\sum_{k<l<j}c_l$。由 $|p_{<j}|\le R_{k,j}$、$0\le w\le A$ 和 $d=c_k-A$，

$$K_j\ge c_j\left(c_j-2R_{k,j}-2A-d\right)
=c_j\left(c_j-2R_{k,j}-A-c_k\right).\tag{9}$$

当 $j=k+1$ 时，$R_{k,j}=0$，而 $c_{k+1}>A+c_k$ 已由二进制序条件给出。当 $j\ge k+2$ 时，(1) 给出

$$\begin{aligned}
c_j
&\ge c_0+2\sum_{1\le l<j}c_l\\
&=\left(A+c_k+2R_{k,j}\right)+\sum_{1\le i\le k}c_i\\
&\ge A+c_k+2R_{k,j}.
\end{aligned}$$

故所有 $K_j\ge0$。

### 3.3 合成 Gram 矩阵

若 $k=0$，则 $w=0$。若 $k>0$，令 $\boldsymbol c=(c_i)_{i<k}$、$\boldsymbol\rho=(\rho_i)_{i<k}$。因为 $\rho_i^2=\rho_i$，

$$w(w+d)=\boldsymbol\rho^T\left(\boldsymbol c\boldsymbol c^T+d\operatorname{diag}(\boldsymbol c)\right)\boldsymbol\rho, \tag{10}$$

而括号中的矩阵显然 PSD。对 (7) 的每一项 $e_jK_j$ 使用第 1 节引理。故每条下边都是空间

$$V_n:=\operatorname{span}\{1,x_i,x_ix_j:0\le i<j<n\}$$

中函数的平方和，且这些函数都在整个超立方体上有明确定义。

## 4. 顶边证书和维数

上边函数为 $q_t(X)=X(A_n-X)$（这里 $A_n=\sum_{i<n}c_i$ 是最大谱值）。由 $X=\sum c_ix_i$，

$$q_t(X)=\sum_{i,j}c_ic_jx_i(1-x_j)
=\sum_{i\ne j}c_ic_j\,x_i(1-x_j). \tag{11}$$

最后一式中 $i=j$ 项恒为零。每个 $x_i(1-x_j)$（$i\ne j$）是至多二次的二进函数，所以自身平方等于自身；其正系数再给出平方和证书。$q_t$ 的两根恰为全零和全一位，均满足要求。

于是题设 (2) 所需的全部下边及首尾上边都在同一个 $V_n$ 中有有限平方和证书。由[M10 的等价关系](<10-moment-reductions.md>)

$$b(E_c)\le\dim V_n=1+n+\binom n2,
\qquad s(E_c)\le b(E_c).$$

所有等式都是有限点集上的精确恒等式；没有近似提升、固定辅助变量数、共同对角化或光滑参数化假设。

## 5. 补充验算（不是证明的一部分）

脚本 `verify-strongly-ordered.py` 按上述公式逐项组装 Gram 矩阵，对权重 $(1,2,6)$、$(1,2,6,18)$、$(2,5,16,50)$ 检验了 $n=3,4$ 的所有下边和顶边。返回值分别为：维数 $7,11,11$，最大等式残差均为 $0$；所有矩阵的数值最小特征根仅为约 $10^{-12}$ 的舍入负量。上文的代数证明独立覆盖了任意 $n$ 和任意满足 (1) 的实权重。

## 6. 与已有弱分离结果的区别

[M16](<16-shared-suffix-lift.md>)按分层图边数给出线性提升。对本文的完整子集和谱，保留全部不同串的分层图可以有指数多条边，因此不能由该文直接推出本文的 $O(n^2)$。本文的实质改进是让所有边共用同一个二次布尔函数空间。它不覆盖不满足 (1) 的一般 1-局部权重，也不解决全局 $R_n$。
