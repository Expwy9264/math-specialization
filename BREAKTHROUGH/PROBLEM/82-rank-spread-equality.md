# M82｜严格联合像空间不等式、秩振幅与总秩预算等号分类

## 结论

令 $P$ 为任意满维 $t$ 边形，$t\ge3$，顶点按边界循环编号。第 $j$ 条边的支撑仿射函数 $\ell_j$ 在 $P$ 上非负，在且仅在 $v_j,v_{j+1}$ 两个顶点为零。考虑完全任意的真实因子
$$
\ell_j(v_i)=\langle U_i,W_j\rangle,
\qquad U_i,W_j\in\mathbb S_+^s, \qquad 1\le i,j\le t. \tag{1}
$$
不要求因子极值、Slater、不可冗余或来自固定函数空间。记
$$
r_i=\operatorname{rk}U_i,\quad \rho_j=\operatorname{rk}W_j,\quad
R_j=\operatorname{range}U_j+\operatorname{range}U_{j+1},\quad d_j=\dim R_j,
$$
并沿用 [M76](<76-rank-s-factor-budget.md>) 的边费用
$$
c_j=s-\rho_j-\frac{r_j+r_{j+1}}2,
\qquad q_j=s-\rho_j-d_j\ge0. \tag{2}
$$

**定理 1（严格联合像空间不等式）。** 每条边均满足
$$
\boxed{d_j\ge \max(r_j,r_{j+1})+1.}\tag{3}
$$
亦即，两个端点因子中不存在某一个的像空间单独等于二者的联合像空间。

其直接推论为
$$
\boxed{c_j\ge1+\frac{|r_j-r_{j+1}|}{2}.}\tag{4}
$$
所以 M76 的 $c_j\ge1$ 不仅是半整数收费，还带着一项严格的端点秩差收费。

**定理 2（逐边等号分类）。** 对每条边，以下三条等价：

1. $c_j=1$；
2. $q_j=0$ 且 $d_j-r_j=d_j-r_{j+1}=1$；
3. 令 $k=d_j-1$（在这一逐边结论中 $k$ 可以随 $j$ 改变），则
   $$
   \boxed{r_j=r_{j+1}=k,\qquad d_j=k+1,\qquad \rho_j=s-k-1,}\tag{5}
   $$
   并且 $\operatorname{range}W_j=R_j^\perp$。

因此，若总秩预算整体饱和
$$
\sum_i r_i+\sum_j\rho_j=(s-1)t,
$$
则存在整数 $k\in\{1,\ldots,s-2\}$，使**所有**顶点因子秩均为 $k$，**所有**边因子秩均为 $s-k-1$，且每条边的联合像空间维数均为 $k+1$、边因子的像恰为其正交补。换言之，整体等号不可能由不同边上的不同秩剖面混合支付。

进一步，令 $\Delta_U=\max_i r_i-\min_i r_i$、$\Delta_W=\max_j\rho_j-\min_j\rho_j$。第 5 节还证明带振幅修正的总秩界
$$\boxed{\sum_i r_i+\sum_j\rho_j\le(s-1)t-\max(\Delta_U,\Delta_W).}\tag{A}$$

这些结论补充而不重复 M76 的总秩预算；此前文件明确未分类全部等号，也未给出上述秩差惩罚。该结论仍是秩剖面结构定理，不给出固定 $s$ 的顶点数界或 $R_n,B_n$ 新界。

## 1. 零配对和非入射正性

若 $A,B\succeq0$ 且 $\langle A,B\rangle=0$，则
$$
AB=BA=0.
$$
理由是 $\langle A,B\rangle=\|A^{1/2}B^{1/2}\|_F^2$。故 (1) 的入射零配对给出
$$
W_jU_j=W_jU_{j+1}=0,\qquad
U_iW_{i-1}=U_iW_i=0. \tag{6}
$$
由 (6) 的第一类关系，$\operatorname{range}W_j\subseteq R_j^\perp$，从而 $q_j\ge0$。另一方面，若顶点 $i$ 不是边 $f$ 的端点，$\ell_f(v_i)>0$，故
$$
\langle U_i,W_f\rangle>0. \tag{7}
$$

## 2. 证明严格联合像空间不等式

反设某条边 $j$ 有 $d_j=\max(r_j,r_{j+1})$。因为 $d_j\ge r_j,r_{j+1}$，至少一个端点的秩等于 $d_j$。交换端点后，设左端点 $a=j$ 满足 $r_a=d_j$。于是
$$
\operatorname{range}U_a=R_j,
\qquad \operatorname{range}U_b\subseteq\operatorname{range}U_a,
\quad b=j+1. \tag{8}
$$
取顶点 $a$ 的另一条入射边 $f=j-1$。由 $W_fU_a=0$ 得
$$
\operatorname{range}W_f\subseteq(\operatorname{range}U_a)^\perp=R_j^\perp.
$$
结合 (8)，$W_fU_b=0$。但 $f$ 的两个端点是 $v_{j-1},v_j$，而 $b=j+1$ 与这两个下标均不同（包括 $t=3$，因为三个下标仍互异），故 $b$ 非入射于 $f$，式 (7) 要求严格正值，矛盾。

所以 $d_j>\max(r_j,r_{j+1})$。三者均为整数，即得 (3)。

接着令 $M=\max(r_j,r_{j+1})$、$m=\min(r_j,r_{j+1})$。由 (2)、$q_j\ge0$ 及 (3)，
$$
c_j=q_j+d_j-\frac{M+m}{2}
 \ge (M+1)-\frac{M+m}{2}
 =1+\frac{M-m}{2},
$$
即 (4)。

## 3. 逐边等号分类

写欠秩整数
$$
h_{j,a}=d_j-r_j\ge1,\qquad h_{j,b}=d_j-r_{j+1}\ge1.
$$
则
$$
c_j=q_j+\frac{h_{j,a}+h_{j,b}}2
 =q_j+1+\frac{(h_{j,a}-1)+(h_{j,b}-1)}2. \tag{9}
$$
右端所有余项均非负。$c_j=1$ 当且仅当 $q_j=0,h_{j,a}=h_{j,b}=1$。这给出第 2 条。该式又给出
$$
r_j=d_j-1=r_{j+1}.
$$
取 $k=d_j-1$，并由 $q_j=0$ 得 $\rho_j=s-d_j=s-k-1$。由于 $\operatorname{range}W_j\subseteq R_j^\perp$ 且两侧维数均为 $s-k-1$，像空间相等。这是第 3 条。反向代入 (2) 立得 $c_j=1$。

## 4. 整体饱和分类

由 (4)，逐边基线 $c_j\ge1$ 已经给出 M76 的总秩预算。对 $j$ 求和并使用每个 $r_i$ 恰在两条边的平均值中合计出现一次：
$$
\sum_j(c_j-1)=st-\sum_i r_i-\sum_j\rho_j-t. \tag{10}
$$
整体总秩等于 $(s-1)t$ 当且仅当左端为零；每项 $c_j-1$ 又非负且带有秩差罚项，故每条边必须恰为 $c_j=1$。

对任意相邻边使用定理 2：在边 $j$ 上有 $r_j=r_{j+1}=k_j$，故 $r_{j+1}=k_j$；在边 $j+1$ 上又有 $r_{j+1}=r_{j+2}=k_{j+1}$，因此 $k_{j+1}=r_{j+1}=k_j$。循环连通，所有 $k_j$ 相同，记为 $k$。随后定理 2 给出全部 $d_j=k+1$ 和全部 $\rho_j=s-k-1$。非零因子秩至少为一，加上 $d_j\le s$ 即 $k\in\{1,\ldots,s-2\}$；实际上各因子的通常上界 $r_i,\rho_j\le s-2$ 也已包含在该范围内。

## 5. 秩振幅造成的定量总秩间隙

先只考虑顶点一侧，写 $\Delta_U=r_{\max}-r_{\min}$。对每条边应用 (4)，再令 $\xi_i=r_i-r_{\min}$：
$$
\sum_j(c_j-1)
 \ge\frac12\sum_j|r_j-r_{j+1}|
 =\frac12\sum_j|\xi_j-\xi_{j+1}|.
 \tag{11}
$$
循环实数列的总变差至少为其最大值的两倍。严格证明：取 $\xi_a=0$ 和 $\xi_b=\Delta_U$，沿从 $a$ 到 $b$ 的两条循环弧分别用三角不等式，两段总变差均至少 $\Delta_U$，相加得
$$
\sum_j|\xi_j-\xi_{j+1}|\ge2\Delta_U.
$$
结合 (10)，得到
$$
\sum_i r_i+\sum_j\rho_j\le(s-1)t-\Delta_U. \tag{12}
$$

要对边因子得到对偶式，可将原点平移到 $P$ 的内部并规范化支撑函数为
$$
\ell_j(x)=\kappa_j(1-c_j\cdot x),\qquad \kappa_j>0.
$$
将 $W_j$ 除以 $\kappa_j$ 不改变其秩，故不妨 $\kappa_j=1$。极多边形的点为 $c_j$，而与原始顶点 $v_i$ 对应的极边支撑函数是 $c\mapsto1-v_i\cdot c$。于是原始松弛矩阵转置恰为极多边形的松弛矩阵，原始 $W_j$ 成为极顶点因子、原始 $U_i$ 成为极边因子。极多边形仍为满维 $t$ 边形。应用 (12) 得
$$
\sum_i r_i+\sum_j\rho_j\le(s-1)t-\Delta_W.
$$
与 (12) 取较强者即式 (A)。等价地，M76 的加权缺陷不等式右边可由 $(s-3)t$ 加强为 $(s-3)t+\max(\Delta_U,\Delta_W)$。当任一侧的秩不全相同，这个整数至少为一，故总秩预算绝不可能取等。

## 6. 与二元行列式零点预算的衔接和限制

在同一 $R_j$ 上考虑 $\det(\alpha U_j+\beta U_{j+1})$。[M83](<83-pencil-zero-budget.md>) 证明其端点重数分别为 $d_j-r_j,d_j-r_{j+1}$。逐边等号恰好对应两个端点均为单重零点、正交补维数无额外亏量 $q_j=0$ 的情形；其余非端点根的总次数由交空间维数
$$
g_j=r_j+r_{j+1}-d_j=k-1
$$
控制。这里没有使用行列式重数替代上述正性证明，而是说明等号分类在矩阵铅笔语言中的具体含义。

定理 1 的严格不等式适用于所有 $t\ge3$，包括三角形。它不是只在 $t\ge4$ 才成立的相邻边论证，因为所取另一条入射边的非入射顶点在 $t=3$ 时也仍与两个端点不同。

等号族也并非只有一个小子类。对任意 $t$ 边形，取 $s=t$ 的直接对角 LP 因子
$$
U_i=\operatorname{diag}(\ell_1(v_i),\ldots,\ell_t(v_i)),
\qquad W_j=E_{jj}.
$$
在每个顶点恰有两个入射松弛为零，所以 $r_i=t-2$；每条边两个端点的共同零坐标恰为当前边这一个，所以非零坐标的并有 $t-1$ 个、$d_j=t-1$，且 $\rho_j=1$。这正是 $k=t-2=s-2$ 的整体饱和情形，适用于任意顶点数（阶数当然也随 $t$ 增大）。它同时核验了本文的所有等号参数，并说明不能由等号分类本身得到固定 $s$ 的顶点界。

没有找到固定阶数下的顶点数下界，尤其不能从 (4) 的秩差项推出所有边都发生秩变化：整体饱和恰恰允许（并要求）所有边端点同秩。故该分类不能被当作主问题已解决或全局渐近界改善。
