# M72｜二维局域谱的高绝对次数与归一化相对次数：一个精确的多二次族

## 结论和适用范围

本文给出一族整数系数的一局域（故也是 5-local）Hermitian 输入，完整证明以下四件事。令 $n\ge2$，$D=2^n$。

1. $A_n$ 有 $D$ 个不同本征值；每一个本征值在 $\mathbb Q$ 上的次数都是 $D$，特征多项式不可约，分裂域 $L/\mathbb Q$ 是次数 $D$ 的多二次扩张。
2. $K(A_n)=\operatorname{conv}\{(\lambda,\lambda^2):\lambda\in\sigma(A_n)\}$ 有系数在 $L$ 中的精确 LMI 提升 $(2n,n-2)$。
3. 谱隙比域 $K_0$（定义见第 3 节）满足
   $$K_0=L^{\nu}=\{x\in L:\nu(x)=x\},\qquad [K_0:\mathbb Q]=D/2,$$
   其中 $\nu$ 同时翻转所有基本平方根的符号；而且 $L=K_0(c_0)$，$c_0^2\in\mathbb Q$。每个谱根在 $K_0$ 上恰为二次。通过一次二次 Galois 下降，$K(A_n)$ 实际上有**系数在 $K_0$ 中**的精确 LMI 提升
   $$\boxed{(s,m)\le(4n,n-2)}.$$
4. 对任意阶、任意辅助变量数的任意代数 PSD 松弛矩阵分解，其因子条目所生成的域 $F$ 必含 $K_0$，故
   $$\boxed{[F:\mathbb Q]\ge D/2,\qquad [F(\lambda):F]\le2\quad(\lambda\in\sigma(A_n)).}$$

这里第 4 点的 $F$ 是 **PSD 分解因子的条目域**，不是任意原 LMI 铅笔的条目域。特别地，它不否认 M3 的有理 Hankel 提升。第 3 点的小铅笔则是归一化意义下的一个明确代表：其全部条目落在 $K_0$ 中，故条目实际生成的系数域次数至多 $D/2$；在 $K_0$ 上，全部谱根的相对次数均为 $2$。

所以，这个二维局域族确实具有可达到的最大绝对端点次数 $D$ 和线性阶提升，但其高绝对次数几乎完全表现为系数域次数；相对次数没有 M66 一维链中的增长。若要求一个同时给出全部 PSD 因子的代表，可直接采用第 4 节下降前的 $L$-系数 $(2n,n-2)$ 构造：以 $L$ 为包含域，总次数为 $D$、逐根相对次数为 $1$；这里可用的是对角 LP 表示，顶点原像和边对偶均可选为 $L$ 系数线性方程的基本解，不要求从任意一般铅笔自动继承域。下降后的 $(4n,n-2)$ 陈述是关于小铅笔系数的另一代表，不断言它附带 $K_0$ 条目的全部松弛因子。分裂 Galois 群仅为 $(C_2)^n$，并非 M63 的 $S_D$，故此结果不反驳、也不替代 M66 所需的 $S_D$ 归一化桥。它不给出 $R_n,B_n$ 的新全局界。

## 1. 整数一局域输入

我们需要下述标准数论事实：存在任意大的素数 $p\equiv1\pmod4$；每个这样的素数都可写成 $p=t^2+u^2$（$t,u\in\mathbb Z$）。

事实上，给定 $B$，令 $P$ 为 $2$ 及所有不超过 $B$ 且模 $4$ 余 $1$ 的素数之积。取 $N=(2P)^2+1$，取其任一素因子 $p$。由 $(2P)^2\equiv-1\pmod p$ 得 $p\equiv1\pmod4$，而 $N\equiv1$ 模 $P$ 的每个素因子，故 $p>B$。再由 Wilson 定理，存在 $a$ 使 $p\mid a^2+1$。在 Gauss 整数环 $\mathbb Z[i]$ 中，$p$ 整除 $(a+i)(a-i)$ 却不整除任一因子，所以 $p$ 不是不可约元；取非平凡因子即得 $\pi\bar\pi=p$，从而给出两整数平方和。

递推地选上述素数 $p_i=t_i^2+u_i^2$，并要求
$$p_0=5,\qquad c_i:=\sqrt{p_i}>1+\sum_{j<i}c_j\quad(i\ge1). \tag{1}$$
第 $i$ 步只需让所选素数大于 $\bigl(1+\sum_{j<i}c_j\bigr)^2$，故递归可以进行。特别地
$$c_i>S_i:=\sum_{j<i}c_j. \tag{2}$$

在 $n$ 个量子位上定义
$$A_n=\sum_{i=0}^{n-1}(t_iZ_i+u_iX_i),$$
其中 $Z_i,X_i$ 只作用于第 $i$ 位。它的全部条目均为整数。第 $i$ 个单比特块的特征值是 $\pm\sqrt{t_i^2+u_i^2}=\pm c_i$，因此
$$\sigma(A_n)=E_n:=\left\{\lambda_\varepsilon:=\sum_{i=0}^{n-1}\varepsilon_i c_i:\varepsilon\in\{\pm1\}^n\right\}. \tag{3}$$

**谱有 $D$ 个不同点，且没有零点。** 若 $\lambda_\varepsilon=\lambda_\eta$，取 $\varepsilon_k\ne\eta_k$ 的最大下标 $k$，则
$$2c_k=\left|\sum_{i<k}(\varepsilon_i-\eta_i)c_i\right|\le2S_k,$$
与 (2) 矛盾。故所有符号和不同。若某个 $\lambda_\varepsilon=0$，由于每个系数 $\varepsilon_i$ 都非零，把最大下标 $n-1$ 的项移到一边便得 $c_{n-1}\le S_{n-1}$，也与 (2) 矛盾。下文只用 (2)，不用更强的间距条件。

## 2. 绝对次数和分裂域

令
$$L=\mathbb Q(c_0,\ldots,c_{n-1}).$$
不同素数 $p_i$ 在有理数乘法群模平方的像独立。为完整起见，若 $c_k$ 已在之前的域中，由于 $c_k^2\in\mathbb Q$，之前各独立变号自同构只能把它变成 $\pm c_k$；在多二次单项式基下，这迫使 $c_k$ 只有一个平方类分量，即 $c_k=q\sqrt{\prod_{i\in S}p_i}$，$q\in\mathbb Q$。平方后与不同素数的唯一分解矛盾。因而各次添加均使域次数加倍。

所以 $[L:\mathbb Q]=D$，并且
$$G:=\operatorname{Gal}(L/\mathbb Q)\simeq(C_2)^n$$
中的元素恰为独立变号 $c_i\mapsto\eta_i c_i$。由第 1 节，这些 $D$ 个自同构把任一固定 $\lambda_\varepsilon$ 送到 $D$ 个不同实数。因此
$$\boxed{[\mathbb Q(\lambda_\varepsilon):\mathbb Q]=D,\qquad \mathbb Q(\lambda_\varepsilon)=L} \tag{4}$$
对每个符号向量均成立。特别地，
$$\chi_{A_n}(Z)=\prod_{\varepsilon\in\{\pm1\}^n}(Z-\lambda_\varepsilon)$$
在 $\mathbb Q[Z]$ 上不可约，$L$ 是其分裂域。这里不可约性只是说其一个根有 $D$ 个共轭；其 Galois 群仍很小，不能当作 $S_D$。

## 3. 隙比域的精确计算

按实数顺序写 $E_n=\{a_1<\cdots<a_D\}$，$g_j=a_{j+1}-a_j>0$。定义
$$K_0=\mathbb Q\left(g_1^2,\ \frac{g_j}{g_{j+1}}\ (1\le j\le D-2)\right).$$
由 (3)，$E_n=-E_n$，所以 $a_D=-a_1$。令 $\nu\in G$ 为所有 $c_i$ 同时反号的自同构。它把每个 $g_j$ 变为 $-g_j$，故固定 $K_0$ 的全部生成元。

反之，设 $\sigma\in G$ 固定 $K_0$。因为 $\sigma(g_1)^2=g_1^2$，存在唯一的 $\xi\in\{\pm1\}$ 使 $\sigma(g_1)=\xi g_1$。依次固定 $g_j/g_{j+1}$ 给出
$$\sigma(g_j)=\xi g_j\qquad(1\le j<D).$$
对任意 $i$，将 $a_i-a_1=\sum_{j<i}g_j$ 作用 $\sigma$，得
$$\sigma(a_i)-\sigma(a_1)=\xi(a_i-a_1).$$
再对 $a_D=-a_1$ 使用此式，得到 $\sigma(a_1)=\xi a_1$，从而
$$\sigma(a_i)=\xi a_i\qquad(1\le i\le D).$$

令 $H=\lambda_{(+,\ldots,+)}=\sum_i c_i$ 为唯一最大值。超增长条件 (2) 表明：任何一个符号被翻成 $-1$ 后，具有不同符号的最大下标决定总和严格变小，所以其他符号和都严格小于 $H$；同理全反号给唯一最小值。若 $\xi=1$，等式 $\sigma(H)=H$ 迫使 $\sigma$ 不翻转任何 $c_i$，即 $\sigma=1$；若 $\xi=-1$，等式 $\sigma(H)=-H$ 迫使 $\sigma=\nu$。因此
$$\operatorname{Gal}(L/K_0)=\{1,\nu\},\qquad [K_0:\mathbb Q]=D/2.$$

还可把这个域写得很具体：
$$\boxed{K_0=\mathbb Q(c_0c_1,c_0c_2,\ldots,c_0c_{n-1})=L^\nu.} \tag{5}$$
事实上，若一个独立变号自同构固定所有 $c_0c_i$，则各符号必须全部相同，故固定这些元素的子群正是 $\{1,\nu\}$；由 Galois 对应即得 (5)。由于 $\nu(c_0)=-c_0$ 且 $c_0^2=p_0\in\mathbb Q$，
$$L=K_0(c_0),\qquad [L:K_0]=2. \tag{6}$$

每个 $\lambda\in E_n$ 非零而 $\nu(\lambda)=-\lambda$，故 $\lambda\notin K_0$。结合 (6) 得
$$\boxed{[K_0(\lambda):K_0]=2\quad(\lambda\in E_n).} \tag{7}$$

## 4. 小提升及二次 Galois 下降

正权 $c_i$ 满足 M7 §1 的弱分离条件 $c_i>S_i$。其逐步反射构造适用于 $0/1$ 子集和
$$X=\left\{\sum_i c_ix_i:x_i\in\{0,1\}\right\},$$
并给出精确对角提升 $(2n,n-2)$。所用构造只有实系数的线性运算，因此其条目可以取在 $L$ 内。

为使论证自足，这里重述该构造的归纳核心。设已有前一子集和矩锥的齐次点 $(w,x',y')$，新总量为 $A=S_i+c_i$。由于旧子集和关于 $S_i$ 对称且 $c_i>S_i$，新凸包恰是旧凸包与其关于抛物线参数 $t\mapsto A-t$ 的反射之凸组合。这两个齐次点为
$$(w,x',y'),\qquad (w,Aw-x',A^2w-2Ax'+y').$$
令组合参数为 $\lambda$，并置 $d=\lambda(Aw-2x')$，则凸组合恰写为
$$0\le d\le Aw-2x',\qquad x=x'+d,\qquad y=y'+Ad.$$
从 $(w,x,y)=(w,0,0)$ 开始逐步代入即得 M7 的 $2n$ 个标量不等式；用两个输出等式消去前两个辅助量后，辅助数为 $n-2$。反射公式给出反向包含，而归纳地取同一组合参数给正向包含。

谱 (3) 与非负子集和只差仿射变换
$$\sum_i\varepsilon_i c_i=2\sum_i c_ix_i-\sum_i c_i.$$
抛物线的前两矩随之作可逆线性变换，所以 $K(A_n)$ 仍有 $L$ 系数的精确 $(2n,n-2)$ 提升。将它写成
$$M(x,y,z)=M_0(x,y,z)+c_0M_1(x,y,z)\succeq0,$$
其中 $M_0,M_1$ 的所有条目均为 $K_0[x,y,z]$ 的元素，$z$ 为 $n-2$ 个辅助变量。

定义一个实对称块铅笔
$$\mathcal M(x,y,z)=
\begin{pmatrix}
M_0(x,y,z)&p_0M_1(x,y,z)\\
p_0M_1(x,y,z)&p_0M_0(x,y,z)
\end{pmatrix}. \tag{8}$$
它的条目均在 $K_0[x,y,z]$ 中，阶数为原提升的二倍，辅助变量完全不变。取
$$\mathcal P=\begin{pmatrix}I&c_0I\\I&-c_0I\end{pmatrix},\qquad \det\mathcal P\ne0.$$
直接矩阵乘法给
$$\mathcal P^T\begin{pmatrix}M&0\\0&M^\nu\end{pmatrix}\mathcal P=2\mathcal M,$$
其中 $M^\nu=M_0-c_0M_1$。因此
$$\mathcal M\succeq0\quad\Longleftrightarrow\quad M\succeq0\ \text{且}\ M^\nu\succeq0. \tag{9}$$

原提升的投影是 $K(A_n)$。为严格处理任意实输出，把“原提升的可行投影等于由有限条边不等式给出的多边形”写成带 $L$ 中常数的一阶公式；PSD 用全部主子式表达。公式先在 $\mathbb R_{\rm alg}$ 中成立，施加域自同构 $\nu$ 后仍成立，再由 $\mathbb R_{\rm alg}\preceq\mathbb R$ 传回实数。因此，$M^\nu$ 的投影就是共轭多边形 $\nu(K(A_n))$，这里没有把 $\nu$ 天真地作用到任意实输出上。另一方面，$\nu$ 把每个顶点 $(\lambda,\lambda^2)$ 送到 $(-\lambda,\lambda^2)$，而 $E_n$ 中心对称，所以共轭后的多边形仍是 $K(A_n)$。由 (9)，(8) 的投影是两个相同投影的交集，即 $K(A_n)$。所以得到了 $K_0$ 系数的精确 $(4n,n-2)$ 提升。

这就是第 3 点所称的归一化代表。此时 $[K_0:\mathbb Q]=D/2$，而由 (7)，每个 $\lambda_i$ 均满足 $[K_0(\lambda_i):K_0]=2$。

## 5. 任意代数 PSD 因子的强制域

最后验证第 4 点，并特别区分它与原铅笔系数域。设 $a_1<\cdots<a_D$ 仍如第 3 节，$q_j(z)=(z-a_j)(z-a_{j+1})$（$j<D$），$q_D(z)=(z-a_1)(a_D-z)$。任意阶的谱矩多边形松弛分解写成
$$q_j(a_i)=\operatorname{Tr}(U_iW_j),\qquad U_i,W_j\succeq0.$$
令 $F$ 为所有矩阵 $U_i,W_j$ 的条目所生成的代数域。

对 $1\le j\le D-2$，有
$$q_{j+1}(a_j)=g_j(g_j+g_{j+1}),\qquad q_j(a_{j+2})=(g_j+g_{j+1})g_{j+1}.$$
两数均为正，且都由 $F$ 中条目的迹内积得到，故其比值 $g_j/g_{j+1}\in F$。再由
$$q_2(a_1)=g_1(g_1+g_2)=g_1^2\left(1+\frac{g_2}{g_1}\right),$$
得 $g_1^2\in F$。所以 $K_0\subseteq F$。由第 3 节，
$$[F:\mathbb Q]\ge[K_0:\mathbb Q]=D/2,$$
且 $[F(\lambda):F]\le2$ 对所有谱根成立。

这一论证不限制任意实（尤其超越）系数因子的阶，也不声称一个代数 PSD 分解可以从另一支铅笔继承完全相同的因子条目域。它只对同一个 PSD 分解的条目域生效。

## 6. 对接口 2 的准确意义和未跨越步骤

M66 的一维链是“有理 LMI 系数 + 很大的端点绝对次数”。上述例子说明，二维局域抛物线谱确实可以兼有最大绝对次数 $D$ 和线性阶精确提升；但若按因子域归一化，M57 的隙比约束把全部高相对次数压缩到 $2$，并强制总因子域次数至少 $D/2$。归一化小铅笔也可把包含域取为 $K_0$：该域次数为 $D/2$、逐根相对次数为 $2$。

因此，在这一族上不能把一维高次端点装置原样解释成“小提升迫使谱根在系数域上有高次数”的二维反例。其首个不成立步骤正是：从 $[\mathbb Q(\lambda):\mathbb Q]=D$ 推出 $[F(\lambda):F]$ 大。事实恰好相反，$[F(\lambda):F]\le2$。

这只是一族多二次、超增长、中心对称谱。它没有处理一般 1-local 权、非交换 5-local 输入或 $S_D$ 谱，也没有证明所有二维局域输入均排斥高相对次数。对 M66 的 $S_D$ 路线，仍需在同一小尺寸代数代表上控制总域与逐根次数；本文不提供那座桥，因而主问题结论完全保持开放。
