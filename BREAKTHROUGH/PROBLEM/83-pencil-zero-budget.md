# M83｜暴露边二元 Hermitian 行列式的完整零点预算及接口限制

## 结论与范围

本文考察任意满维 $t$ 边形 $(t\ge3)$ 的任意实对称 PSD 松弛因子分解
$$
\ell_j(v_i)=\langle U_i,W_j\rangle,\qquad
U_i,W_j\in\mathbb S_+^s .
$$
不使用特殊代表、极值性、Slater 条件或固定因子秩。对第 $j$ 条边，写其两个端点为 $a=j,b=j+1$，并令
$$
R_j=\operatorname{range}U_a+\operatorname{range}U_b,\qquad d_j=\dim R_j .
$$
定义 $R_j$ 上的齐次矩阵铅笔 $P_j(\alpha,\beta)=\alpha U_a+\beta U_b$，更准确地说先把两项压缩到 $R_j$，再取
$$
H_j(\alpha,\beta)=\det(P_j|_{R_j}(\alpha,\beta)).
$$

**定理（边上的完整零点预算）。** 记 $r_a=\operatorname{rk}U_a,r_b=\operatorname{rk}U_b$。则有：

1. $H_j$ 不恒为零，且在 $\alpha>0,\beta>0$ 的开边上没有任何零点；事实上 $P_j|_{R_j}$ 在那里正定。
2. 若
   $$\lambda_{j,1},\ldots,\lambda_{j,d_j}\in[0,1]$$
   是 $(U_a+U_b)^{-1/2}U_a(U_a+U_b)^{-1/2}$ 在 $R_j$ 上的特征值（这里的逆平方根指 $R_j$ 上的正逆），则至多差一个正常数，
   $$\boxed{H_j(\alpha,\beta)=c_j\prod_{k=1}^{d_j}
   \bigl(\lambda_{j,k}\alpha+(1-\lambda_{j,k})\beta\bigr),\qquad c_j>0.}\tag{1}$$
3. 端点 $\beta=0$ 与 $\alpha=0$ 的零点重数恰分别为
   $$d_j-r_a,\qquad d_j-r_b,$$
   分别等于零特征值和一特征值的个数。其余所有根写成 $\alpha/\beta\in(-\infty,0)$，其个数（计重数）恰为
   $$\boxed{g_j:=r_a+r_b-d_j
   =\dim(\operatorname{range}U_a\cap\operatorname{range}U_b).}\tag{2}$$
   这些根均是非零的有限负 ratio；采用齐次坐标时，式 (1) 已包含全部情形，不存在信息遗漏。

**接口结论。** 因而最初设想的“每个顶点在暴露边内部贡献额外实零点”的步骤恒为空。端点重数和剩余根数只恢复 $r_a,r_b,d_j,g_j$，并不随 $t$ 增加。不同边的 $R_j$ 也没有由任意 PSD 因子分解天然指定的认同映射。若没有额外构造共同压缩空间和转移映射，就不能把这些局部行列式拼成一个以不同谱顶点为根的全局矩阵多项式。以下是完整证明；这个限制只针对该具体接口，不声称排除其他代数几何论证。

## 1. PSD 铅笔的显式对角化

由 PSD 矩阵像空间求和公式，
$$
\operatorname{range}(U_a+U_b)=R_j,
$$
所以 $S_j:=U_a+U_b$ 在 $R_j$ 上正定。对任意 $\alpha,\beta>0$ 及 $x\in R_j\setminus\{0\}$，
$$
 x^*(\alpha U_a+\beta U_b)x
 \ge \min(\alpha,\beta)x^*S_jx>0.
$$
这立即证明开边上 $P_j|_{R_j}$ 正定，因而 $H_j$ 不在那里消失，也当然不恒为零。

令 $T_j=S_j^{-1/2}$（限制在 $R_j$ 上），并定义
$$
X_j=T_jU_aT_j. 
$$
则
$$
0\preceq X_j\preceq I_{d_j},\qquad T_jU_bT_j=I_{d_j}-X_j.
$$
合同保持行列式方程的零点，只产生常数因子 $\det S_j$。取正交基使 $X_j$ 对角化，特征值记为 $\lambda_{j,k}\in[0,1]$，即得
$$
\begin{aligned}
H_j(\alpha,\beta)
&=\det S_j\;\det(\alpha X_j+\beta(I-X_j))\\
&=\det S_j\prod_{k=1}^{d_j}
 \bigl(\lambda_{j,k}\alpha+(1-\lambda_{j,k})\beta\bigr).
\end{aligned}
$$
这证明 (1)。注意这里只把 $X_j$ 对角化；没有错误地声称任意给定的 $U_a,U_b$ 可在原基下同时对角化。

## 2. 端点重数和交空间维数

合同给出
$$
\ker X_j\simeq \ker(U_a|_{R_j}),\qquad
\ker(I-X_j)\simeq\ker(U_b|_{R_j}).
$$
所以零特征值和一特征值的个数恰为 $d_j-r_a$ 与 $d_j-r_b$。式 (1) 中，$\lambda_{j,k}=0$ 的因子贡献 $\beta$，$\lambda_{j,k}=1$ 的因子贡献 $\alpha$，故所述端点重数**恰好**如此，而不只是至少如此。

若 $0<\lambda_{j,k}<1$，相应因子在两端均不消失，且只在
$$
\frac{\alpha}{\beta}=-\frac{1-\lambda_{j,k}}{\lambda_{j,k}}<0
$$
处消失；在 $\alpha,\beta>0$ 区域严格为正。剩余齐次线性因子的总次数为
$$
d_j-(d_j-r_a)-(d_j-r_b)=r_a+r_b-d_j=g_j.
$$
最后，由像空间维数公式，
$$
d_j=r_a+r_b-\dim(\operatorname{range}U_a\cap\operatorname{range}U_b),
$$
得到 (2)。特别地，$g_j=0$ 当且仅当两端点像空间直和；这时行列式除两个端点外没有任何根。至此定理全部证毕。

## 3. 首个失效的全局量词

上述恒等式对每条边分别成立。设相邻两条边共享顶点因子 $U_i$。一般地
$$
R_{i-1}=\operatorname{range}U_{i-1}+\operatorname{range}U_i,
\qquad
R_i=\operatorname{range}U_i+\operatorname{range}U_{i+1}
$$
维数可以不同；即使维数相同，因子分解也只给出 $U_i$ 分别在这两个空间中的压缩，并未给出 $R_{i-1}\simeq R_i$ 的线性同构。更没有指定的全局参数 $z$ 使不同的负根 $\alpha/\beta$ 对应不同谱顶点。

因此，妄图断言存在阶数由 $s$ 控制的单一 Hermitian 矩阵多项式 $M(z)$，且 "$v_i$ 是谱顶点 $\Rightarrow z=a_i$ 是其额外实根"，需要额外证明存在以下数据：

1. 一个共同有限维压缩空间 $T$；
2. 每条边到 $T$ 的转移映射，保持相应二元行列式根；
3. 一个全局仿射/有理参数 $z$，把已经固定的顶点横坐标 $a_i$ 与这些根相容地排序。

任意实 PSD 因子分解本身不提供这三项。本文的定理说明连第一步之前的局部“开边根”证据也为零。所谓首个不可补量词，就是上述**共同空间、转移映射和全局参数同时存在**这一存在量词，而不是端点重数计算。

## 4. 与已知秩收费及主问题的界限

[M76](<76-rank-s-factor-budget.md>) 已独立证明并核查一般秩预算 $c_j\ge1$；本文不重复声称该结果。式 (1)--(2) 是另一种局部矩阵多项式表述，表明这个方向上额外的“内部零点”并不存在，不能再作为独立于秩收费的新收费来源。

这里没有给出固定 $s$ 下的顶点数改进，也没有给出 $R_n$、$B_n$ 的新渐近上下界。更没有证明任意其他秩剖面或高秩代数几何方法不可能成功。结论严格限于：边上二元行列式没有内部根，其全部根由式 (1) 决定；若要取得顶点下界，必须引入上述三项目前缺失的全局数据或改用非局部代数结构。
