# M76｜任意矩阵阶的多边形 PSD 因子秩预算

## 结论

令 $P\subset\mathbb R^2$ 是任意满维紧 $t$ 边形，$t\ge3$，顶点循环编号为 $v_1,\ldots,v_t$，第 $j$ 条边连接 $v_j,v_{j+1}$（下标模 $t$）。把第 $j$ 边的仿射函数记为 $\ell_j$，并规定 $\ell_j\ge0$ 定义 $P$ 且 $\ell_j$ 不是零函数。于是
$$
\ell_j(v_i)=0\iff i\in\{j,j+1\},\qquad
\ell_j(v_i)>0\quad\text{对其余所有 }i .
$$
本文考虑**完全任意**的一组真实因子，不取特殊代表、不要求因子为极值点，也不要求来自 Slater 提升：
$$
U_i,W_j\in\mathbb S_+^s,\qquad
\langle U_i,W_j\rangle=\operatorname{tr}(U_iW_j)=\ell_j(v_i),
\qquad 1\le i,j\le t . \tag{1}
$$

记 $r_i=\operatorname{rk}U_i$、$\rho_j=\operatorname{rk}W_j$，并记 $R=\sum_i r_i+\sum_j\rho_j$。则有以下任意阶定理。

### 定理（秩预算与非最大秩收费）

对任意 $s\ge3$、任意满维 $t$ 边形及任意因子分解 (1)，

1. 每条边的秩费用满足
   $$
   c_j:=s-\rho_j-\frac{r_j+r_{j+1}}2\ge1. \tag{2}
   $$
2. 因而总秩有线性上界
   $$
   \boxed{R=\sum_{i=1}^t\operatorname{rk}U_i+
   \sum_{j=1}^t\operatorname{rk}W_j\le(s-1)t.} \tag{3}
   $$
3. 每个因子秩至多 $s-2$。秩剖面满足加权缺陷不等式
   $$
   \boxed{\sum_{i=1}^t(s-2-r_i)+
   \sum_{j=1}^t(s-2-\rho_j)\ge(s-3)t.} \tag{4}
   $$
   当 $s\ge4$ 时，还有非最大秩因子个数界
   $$
   \boxed{\#\{i:r_i\le s-3\}+\#\{j:\rho_j\le s-3\}\ge t.} \tag{5}
   $$

等价地，若 $n_q$ 是全部 $2t$ 个因子中秩为 $q$ 的个数，则第一式为
$$
\sum_{q=1}^{s-2}(s-2-q)n_q\ge(s-3)t;
$$
当 $s\ge4$ 时第二式为 $\sum_{q=1}^{s-3}n_q\ge t$。三阶时全部因子本来就都已达到其最大可能秩 $1$，故只有 (3) 和退化为 $0\ge0$ 的 (4)，不把空和 (5) 算作一个结论。

四阶时 $s-2=2$，故 (3)--(5) 恰好给出 M68 的 $R\le3t$ 和“至少 $t$ 个秩一因子”。五阶时得到
$$
R\le4t,\qquad 2n_1+n_2\ge2t,\qquad n_1+n_2\ge t. \tag{7}
$$
后两式并不是“至少有 $t$ 个秩一因子”；它们允许用秩二因子支付部分缺陷。第 4 节将说明四阶的秩一结论本身不能原样推广到任意高阶。

## 1. 两个基本事实

### 1.1 PSD 零配对就是像空间正交

若 $A,B\succeq0$ 且 $\operatorname{tr}(AB)=0$，则
$$
AB=BA=0,\qquad \operatorname{range}B\subseteq(\operatorname{range}A)^\perp .
$$
事实上 $\operatorname{tr}(AB)=\|A^{1/2}B^{1/2}\|_F^2$，故 $A^{1/2}B^{1/2}=0$，从而 $AB=0$；转置得 $BA=0$。

因此 (1) 的入射零配对给出
$$
W_jU_j=W_jU_{j+1}=0,\qquad
U_iW_{i-1}=U_iW_i=0. \tag{8}
$$
非入射配对则保持严格正值。这两个符号情形都要使用。

### 1.2 相邻因子不成比例及单边秩上限

所有 $U_i,W_j$ 均非零：任一顶点有非入射边，任一边也有非入射顶点，相应配对严格正。

两个相邻的 $U_j,U_{j+1}$ 不成比例。否则存在标量 $a$ 使 $U_j=aU_{j+1}$，从而所有 $k$ 都有 $\ell_k(v_j)=a\ell_k(v_{j+1})$。采用齐次向量 $\bar v=(1,v)$，全体 $\ell_k$ 的线性形式张成 $(\mathbb R^3)^*$（因为 $P$ 有界满维），故 $\bar v_j=a\bar v_{j+1}$。这与 $v_j,v_{j+1}$ 是两个不同顶点矛盾。

同理，$W_{i-1},W_i$ 不成比例。否则两个非比例边函数 $\ell_{i-1},\ell_i$ 在所有顶点上成固定比例；这些顶点的齐次向量张成 $\mathbb R^3$，迫使两个边函数本身成比例，矛盾。

两个不成比例的非零 PSD 矩阵，其像空间之和的维数至少为 $2$：若这个和是一维，则两个矩阵都是同一一维像空间上的外积矩阵，因而成比例。结合 (8)，对每个顶点及每条边分别得到
$$
r_i\le s-2,\qquad \rho_j\le s-2. \tag{9}
$$

## 2. 任意阶的低费用排除引理

固定一条边 $j$，简写其两端为 $a=j$、$b=j+1$。令
$$
R_j=\operatorname{range}U_a+\operatorname{range}U_b,
\qquad d_j=\dim R_j .
$$
由 $W_jU_a=W_jU_b=0$ 得 $\operatorname{range}W_j\subseteq R_j^\perp$，所以
$$
q_j:=s-\rho_j-d_j\ge0. \tag{10}
$$
又 $d_j\ge\max(r_a,r_b)$。把这些代入费用定义，得到非负的整数/半整数分解
$$
c_j=q_j+\frac{(d_j-r_a)+(d_j-r_b)}2. \tag{11}
$$

**引理（没有低费用边）。** $c_j<1$ 不可能发生。

**证明。** 假设 $c_j<1$。式 (10) 中 $q_j$ 是非负整数，式 (11) 中 $d_j-r_a,d_j-r_b$ 也是非负整数，因此只能有
$$
q_j=0,\qquad (d_j-r_a)+(d_j-r_b)\le1. \tag{12}
$$
所以至少一个端点的秩等于 $d_j$。不失一般性，设 $r_a=d_j$，即
$$
\operatorname{range}U_a=R_j,
\qquad \operatorname{range}U_b\subseteq\operatorname{range}U_a. \tag{13}
$$

现在取顶点 $a$ 的另一条入射边 $f$。若其另一个端点为 $c$，则 $b\ne c$，所以 $b$ 不是 $f$ 的端点。由入射零配对，$W_fU_a=0$；结合 (13) 及 PSD 零配对得 $W_fU_b=0$。于是
$$
\langle U_b,W_f\rangle=0.
$$
但 $b$ 非入射于 $f$，故 (1) 的左边应为 $\ell_f(v_b)>0$，矛盾。证毕。

因此所有边均满足 $c_j\ge1$，即 (2)。这里没有假设 $W_j$ 的像空间等于 $R_j^\perp$，也没有讨论低费用边的相邻组合；它们已由上述直接正性矛盾排除。

**总秩。** 对 $j$ 循环求和，利用每个 $r_i$ 在两条边的平均值中合计出现一次，得
$$
0\le\sum_j(c_j-1)=st-R-t,
$$
即 $R\le(s-1)t$。

**缺陷。** 由 (9)，$s-2-r_i,s-2-\rho_j$ 均非负，而
$$
\sum_i(s-2-r_i)+\sum_j(s-2-\rho_j)
=2(s-2)t-R\ge(s-3)t.
$$
每个因子的缺陷至多 $s-3$，因为每个秩至少为 $1$。以下取 $s\ge4$。若非最大秩因子一共只有 $m$ 个，则缺陷总和至多 $(s-3)m$，故 $m\ge t$。三阶单独由 (9) 得所有秩均为 $1$，不需要也不能给出非空的最大秩以下收费。这就完成定理。

## 3. 适用的界同时紧：任意阶的三角形构造

取三角形及其三个边函数 $\ell_1,\ell_2,\ell_3$ 的直接对角表示。定义
$$
U_i^{(0)}=\operatorname{diag}(\ell_1(v_i),\ell_2(v_i),\ell_3(v_i)),
\qquad W_j^{(0)}=E_{jj}. \tag{14}
$$
则 $\langle U_i^{(0)},W_j^{(0)}\rangle=\ell_j(v_i)$。在三角形顶点恰有一个边函数非零，故全部 $U_i^{(0)},W_j^{(0)}$ 秩一。

对任意 $s\ge3$，令 $p=s-3$，选取 $a_i>0$，定义 $s$ 阶因子
$$
\widetilde U_i=U_i^{(0)}\oplus a_iI_p,
\qquad \widetilde W_j=W_j^{(0)}\oplus0_p. \tag{15}
$$
$p=0$ 时省略空块。所有配对不变，而
$$
\operatorname{rk}\widetilde U_i=1+p=s-2,
\qquad \operatorname{rk}\widetilde W_j=1. \tag{16}
$$
于是总秩恰为 $(s-1)t$（此处 $t=3$），式 (4) 左边恰为 $(s-3)t$；当 $s\ge4$ 时，式 (5) 左边恰有 $t$ 个秩一的边因子。故 (3)、(4) 以及在 $s\ge4$ 时的 (5)，其普适常数均不能再提高。

同样的块补法会把任何已有三阶分解的多边形变成满足 (16) 的任意 $s\ge3$ 阶分解；三角形只是无需外部存在性定理的显式例子。

## 4. 高阶不能保留“四阶秩一收费”的原句

对任意 $s\ge6$，仍从 (14) 出发，令 $p=s-6$，定义
$$
\widehat U_i=U_i^{(0)}\oplus U_i^{(0)}\oplus a_iI_p,
\qquad
\widehat W_j=\tfrac12\bigl(W_j^{(0)}\oplus W_j^{(0)}\oplus0_p\bigr). \tag{17}
$$
这是 $s$ 阶因子，且
$$
\langle\widehat U_i,\widehat W_j\rangle
=\tfrac12\bigl(\ell_j(v_i)+\ell_j(v_i)\bigr)=\ell_j(v_i).
$$
但
$$
\operatorname{rk}\widehat U_i=2+p=s-4\ge2,
\qquad \operatorname{rk}\widehat W_j=2. \tag{18}
$$
所以全部 $2t$ 个因子均非秩一。特别地，“任意 $s$ 阶分解至少 $t$ 个秩一因子”在 $s\ge6$ 时为假。此例不反驳 (5)：它只说明那里的正确推广是非最大秩及加权缺陷，而非秩一。

对于 $s=5$，本文证明的是 (7)，并未声称 (7) 五阶秩一/秩二分布的分别系数都最优，也没有借用第 4 节构造去作此断言。

## 5. 与顶点数和全局问题的边界

这是关于**每一个真实 PSD 因子分解**的完整秩剖面定理，适用范围包括任意实系数、任意辅助变量所产生的因子及任意极值或非极值选择。其核心是入射零配对与相邻非入射严格正性的组合，不是普通矩阵秩或 support 单独计数。

同时必须保留以下限制：

* (3)--(5) 随 $t$ 齐次增长，本身不给出固定 $s$ 下的非平凡顶点数下界；已知存在任意高阶的冗余因子分解也表明不能把秩预算直接当成最小矩阵阶。
* 它们不是秩剖面的充分条件，也没有分类达到等号的全部因子。
* 因而这里没有改进 $R_n$ 或 $B_n$ 的渐近上下界，主问题仍然开放。
