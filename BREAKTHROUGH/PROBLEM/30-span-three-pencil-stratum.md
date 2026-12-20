# M30｜循环支撑的三阶解及列张成三维分层上的参数下界

## 结论

设 $S(a)$ 是单个 Hermitian 谱的二阶谱矩多边形全边松弛矩阵，$a_1<\cdots<a_t$、$t\ge3$。本文先证明循环支撑脱离实际数值后始终有三阶 PSD 分解，再证明一个限于**列因子张成三维**且一个矩阵铅笔非退化的参数下界：

$$\operatorname{trdeg}_{\mathbb Q}\mathbb Q(a_1,\ldots,a_t)
\le3\binom{s+1}{2}+O(s). \tag{1}$$

在具有 $\tau$ 个代数独立谱参数的局域族中，这个分层给 $s=\Omega(\tau^{1/2})$；[M19](<19-local-spectral-dimension.md>)的 5-局域族 $\tau=\Theta(n^5)$ 因而在此分层给 $s=\Omega(n^{5/2})$。但列空间更大时本文不成立，不能将此指数套到全局 $R_n$。

## 1. 循环支撑本身至多要求三阶

任取不同实数 $\lambda_1,\ldots,\lambda_t$，令
$$m_j=(1,\lambda_j,\lambda_j^2),\qquad \ell_j=m_j\times m_{j-1},$$
按循环指标理解。则
$$\ell_j\cdot m_k=\det(m_j,m_{j-1},m_k)
=(\lambda_j-\lambda_{j-1})(\lambda_k-\lambda_j)(\lambda_k-\lambda_{j-1}),$$
恰在 $k=j,j-1$ 为零。于是
$$U_i=\ell_i\ell_i^T\succeq0,\qquad W_j=m_jm_j^T\succeq0,$$
使 $\langle U_i,W_j\rangle=(\ell_i\cdot m_j)^2$ 具有循环零模式，而全部非入射配对严格正。因此**仅使用支撑或零模式**的三阶障碍不能推广为随 $t$ 增长的下界；实际值 $(a_i-a_j)(a_i-a_{j+1})$ 必须进入。

## 2. 列张成三维层的代数递推

设 $S(a)_{ij}=\operatorname{Tr}(U_iW_j)$，$U_i,W_j\succeq0$ 为 $s$ 阶实对称矩阵。记 $W=\operatorname{span}\{W_1,\ldots,W_t\}$，并假设 $\dim W=3$。$S$ 的列张成正是 $E$ 上二次以下多项式的三维空间，所以取唯一 $H_0,H_1,H_2\in W$ 使
$$\langle U_i,H_0\rangle=1,\qquad
\langle U_i,H_1\rangle=a_i,\qquad
\langle U_i,H_2\rangle=a_i^2. \tag{2}$$

对下边 $j<t$，由列函数唯一直接得到
$$W_j=N(a_j,a_{j+1}),\qquad
N(x,y)=H_2-(x+y)H_1+xyH_0. \tag{3}$$
顶点边 $W_t$ 同理，但下面的递推不需要它。

### 2.1 核正交性迫使秩至多为 $s-2$

因为 $W_j,U_j,U_{j+1}\succeq0$ 且 $\langle U_j,W_j\rangle=\langle U_{j+1},W_j\rangle=0$，有 $W_jU_j=W_jU_{j+1}=0$。$U_j$ 与 $U_{j+1}$ 不能成比例：若 $U_j=\lambda U_{j+1}$，(2) 的常数等式给 $\lambda=1$，随后一次等式给 $a_j=a_{j+1}$，矛盾。故它们的像空间之和至少二维，得
$$\operatorname{rank}W_j\le s-2. \tag{4}$$
每个 $(s-1)$ 阶子式都在 $(a_j,a_{j+1})$ 消失。

### 2.2 至多 $O(s)$ 个代数独立段

令 $K=\mathbb Q(H_0,H_1,H_2\text{ 的全部条目})$，故 $\operatorname{trdeg}_{\mathbb Q}K\le3\binom{s+1}{2}$。$N(x,y)$ 的条目仅含 $1,x,y,xy$，所以其每个 $(s-1)$ 阶子式 $M(x,y)$ 对 $x,y$ 的次数分别至多 $s-1$。

**额外假设（非退化分层）：至少有一个这种子式不恒为零。** 固定这样一个 $M$，写成 $M(x,y)=\sum_{k=0}^{s-1}c_k(x)y^k$。使所有 $c_k(x)$ 同时为零的 $x$ 至多 $s-1$ 个。对其余每个好的 $a_j$，$M(a_j,Y)$ 是 $K(a_j)[Y]$ 上的非零多项式，而 $M(a_j,a_{j+1})=0$ 表明 $a_{j+1}$ 代数于 $K(a_j)$。

按坏指标把 $a_1,\ldots,a_t$ 划成至多 $s$ 段。每段只要固定首元素，后续元素便逐次代数于前面元素产生的域。故
$$\operatorname{trdeg}_{\mathbb Q}\mathbb Q(a_1,\ldots,a_t)
\le\operatorname{trdeg}_{\mathbb Q}K+s
\le3\binom{s+1}{2}+O(s),$$
即 (1)。若全部 $a_i$ 代数独立，则 $t=O(s^2)$。更一般地，任意某个 5-局域谱族的 $\tau$ 个独立参数都在此限制下给 $\tau=O(s^2)$，配合 [M19](<19-local-spectral-dimension.md>)的 $\tau=\Theta(n^5)$ 即得开头陈述。

## 3. 精确剩余缺口：不定核修正

取消 $\dim W=3$ 后，写 $U=\operatorname{span}\{U_i\}$、$w=\dim W$、$u=\dim U$。迹配对在 $U\times W$ 上秩为三，且 $K:=W\cap U^\perp$ 的维数为 $w-3$，故
$$u+w\le\binom{s+1}{2}+3.$$
仍可取 $H_0,H_1,H_2\in W$ 满足 (2)，但只能写成
$$W_j=N(a_j,a_{j+1})+K_j,\qquad K_j\in K.$$
此时端点等式只意味着两个迹配对为零；一般而言 $K_j$ 不定，不能由 $U_i$ 上的消失推断 $K_jU_i=0$，也不能再推出 $N(a_j,a_{j+1})$ 的秩至多为 $s-2$。因此上述子式递推只覆盖 $\dim W=3$ 或专门控制过核修正的分层。

要把这一步推进到全局，必须额外证明核修正消去引理，或者证明所有候选小阶提升都有较低的 $w$ 并有替代代数约束。不能通过默认“最优提升列空间为三维”来填补。当前没有全局次指数提升、指数下界或 $R_n$ 上界改进。
