# M40｜一般 PSD 因子的双侧消元、交集维数与参数界

## 1. 两个锥的精确表示

令 $P\subset\mathbb R^2$ 是至少三个顶点的多边形，$v_i$ 为顶点齐次向量，$\ell_j$ 为全部边的规范化支撑泛函，齐次锥与其对偶为 $C_P,C_P^*$。给松弛矩阵同阶 PSD 因子分解 $S_{ij}=\langle U_i,W_j\rangle$，记
$$\mathcal U=\operatorname{span}\{U_i\},\quad u=\dim\mathcal U,\qquad
\mathcal W=\operatorname{span}\{W_j\},\quad w=\dim\mathcal W,\qquad T_s=\binom{s+1}{2}.$$

**定理 A.** 存在唯一 $L:\mathcal U\to\mathbb R^3$ 与 $M:\mathcal W\to(\mathbb R^3)^*$ 使 $L(U_i)=v_i$、$M(W_j)=\ell_j$，并且
$$C_P=L(\mathcal U\cap\mathbb S_+^s),\qquad
C_P^*=M(\mathcal W\cap\mathbb S_+^s).$$

**证明.** 若 $\sum c_iU_i=0$，双线性性给 $\sum c_iS_{ij}=0$ 对所有 $j$ 成立，故 $\sum c_iv_i=0$，因为边的支撑泛函张满三维。于是 $L$ 良定义且唯一，$M$ 同理，$C_P\subset L(\mathcal U\cap\mathbb S_+^s)$ 及相应的对偶包含成立。

反过来，任意 PSD $Z\in\mathcal U$ 满足
$$\ell_j(L(Z))=\langle Z,W_j\rangle\ge0$$
对所有 $j$，故 $L(Z)\in(C_P^*)^*=C_P$。对 $Z\in\mathcal W$ 同样得 $M(Z)\in C_P^*$。此即两侧 等式。

这意味着 $w>3$ 时可整体换到另一边的截面/投影视锥，而不必逐个消去 $K_j\in\mathcal W\cap\mathcal U^\perp$。它没有说各个 $K_j$ 为零，也没有解决真实最小提升中另一侧复杂度。

## 2. 交集与和空间的维数

**定理 B.** 配对 $\mathcal U\times\mathcal W$ 的秩恰为三，且
$$u,w\ge3,\qquad\dim(\mathcal U\cap\mathcal W)\le3,\qquad u+w\le T_s+3. \tag{1}$$

**证明.** 用两空间写基，把 $U_i,W_j$ 分别以列满秩系数矩阵 $C,D$ 放入，$S=CGD^T$，因此 Gram 配对的秩为 $3$。若交集有 $m$ 个独立成员，Frobenius 内积在其上正定，故配对秩至少 $m$，故 $m\le3$。再对 $\mathcal U+\mathcal W$ 用维数公式，即得 (1)。证毕。

式 (1) 不把 $\mathcal W\cap\mathcal U^\perp$ 误降为零；它只约束交集本身，不定修正仍可很大。

## 3. 对偶参数计数及其与 M4/M19 的同一性

固定 $x$。数据 $(\mathcal V,A)$ 由 $x$ 维子空间 $\mathcal V\subset\mathbb S^s$ 和线性映射 $A:\mathcal V\to\mathbb R^3$ 组成。Grassmann 加 Hom 的参数维数为
$$d_s(x)=x(T_s-x)+3x=x(T_s+3-x).$$
局部有理基下，$Z=\sum_l c_lB_l(\mathcal V)\succeq0$ 是半代数条件，故像 $A(\mathcal V\cap\mathbb S_+^s)$ 以及它与闭凸锥 $C_P$ 或 $C_P^*$ 的等式都是半代数关系。顶点关系由实量词消元定义，投影后的顶点坐标所在域的超越次数至多 $d_s(x)$。不需要事先假设被投影的 PSD 截面封闭，因为目标闭锥等式已经由定理 A 给出。

令 $A=T_s+3$，$m=\min\{u,w\}$。式 (1) 给 $u+w\le A$，故当 $u\le w$ 时
$$d_s(w)-d_s(u)=(w-u)(A-u-w)\ge0,$$
$u>w$ 同理。因此
$$\min\{d_s(u),d_s(w)\}=d_s(m),\qquad3\le m\le A/2.$$
对这种说法负责的任何 PSD 松弛因子分解，顶点坐标生成域 $\mathbb K$ 都满足
$$\boxed{\operatorname{trdeg}_{\overline{\mathbb Q}}\mathbb K\le d_s(m)
=m(T_s+3-m)\le\lfloor (T_s+3)^2/4\rfloor.} \tag{2}$$

对抛物线谱 $E$，横坐标全部属于 $\mathbb K$，故把 $\mathbb K$ 换成谱域即可。写 $k=m-3$，可把界展开为
$$d_s(m)=3T_s+k(T_s-k).$$
因而 $m=O(s)$ 只给 $O(s^3)$，$m=O(s^{2-\varepsilon})$ 只给 $O(s^{4-\varepsilon})$；$m=\Theta(s^2)$ 仍未处理。

**与已有结论的关系。** 式 (2) 就是 [M4 (5)](<04-lift-bounds.md>)/[M19 (7)](<19-local-spectral-dimension.md>) 中保留辅助方向 $p$ 后 $h\le(p+3)(T_s-p)$ 的双侧最优形式；用 $m=p+3$ 作直接参数时，$(p+3)(T_s-p)=3T_s+k(T_s-k-3)$，常数和主项均无进步。新的是用 $\mathcal U\cap\mathcal W$ 和锥消元直接展示其结构，而不是声称超出 $n^{5/4}$。

## 4. 为什么不能只推行列式方程

取 $s=3$，$\mathcal U=\{\operatorname{diag}(p,r,z)\}$、$w=4$，再
$$\mathcal W=\left\{\begin{pmatrix}p&d&0\\sqrt pr&0&0\\0&0&z\end{pmatrix}\right\},$$
把右上角写成一般 $d\in\mathbb R$。对角参数 $p,r,z>0$ 时取 $d=\sqrt{pr}$，该矩阵奇异且 PSD。因而所有这类奇异 PSD 矩阵到 $\mathcal U$ 的投影含整个开正八分体，不存在非零多项式只在这些投影上恒为零。它不是实际谱多边形反例，只说明把 $w>3$ 的奇异条件朴素转为公共行列式方程丢失了一半以上的半代数信息。

这也印证：继续使用 [M30](<30-span-three-pencil-stratum.md>)的行列式递推必须另寻真正代替代数约束，或对整个截面/投影视锥应用定理 A；不能自动把 $w=4$ 化成 $w=3$。

## 5. 主问题中仍开放的步骤

若另外能证明 $\min\{u,w\}=O(s^{2-\varepsilon})$，才能把式 (2) 引入全局参数量压缩；目前在这一量词下没有改变 $R_n,B_n$。双侧都接近 $T_s/2$ 的平衡情形、真实候选提升的辅助张成维数及其与真实谱值的联系，仍是主问题的开放部分。
