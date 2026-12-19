# M5｜带 Schatten 权的平方分解

这是 [M6](<06-local-lower.md>) 中三体局部下界所需的矩阵引理。下文从二点矩阵运算直接证明，不用任何关于计算时间的假设。目标不是估计主平方根的 Fourier 次数，而是给一个**可改变列数**的平方分解。新增的列数不作为原始分解阶数；计数时须保留相应的二项式因子。

记 \(\mathbb S_+^s\) 为实对称半正定锥。对 \(X\succeq0\)，\(\operatorname{Tr}X^p\) 表示矩阵幂的迹，并非迹的幂。全文固定
\[
 1<p\le2,\qquad q=p/(p-1),\qquad 0<\rho\le1/2,
 \qquad b>1,\qquad (b^p-1)\rho\le p(p-1)(1-\rho)^p . \tag{1}
\]
例如可取 \(b^p=1+p(p-1)/(4\rho)\)。

## 1. 不要求交换的二点不等式

**引理 1.** 给定同阶 \(A+B,A-B\succeq0\)，置
\[
 U=\tfrac12\big((A+\rho B)^{1/2}+(A-\rho B)^{1/2}\big),\qquad
 V=\tfrac12\big((A+\rho B)^{1/2}-(A-\rho B)^{1/2}\big).
\]
则 \(U^2+V^2=A,\ UV+VU=\rho B\)，而且
\[
 \boxed{\quad\operatorname{Tr}(U^2+bV^2)^p
 \le\tfrac12\operatorname{Tr}\big((A+B)^p+(A-B)^p\big).\quad} \tag{2}
\]

**证明。** 前两个恒等式由 \((U\pm V)^2\) 相加、相减即得。\(\ker A\) 是 \(A+B\) 与 \(A-B\) 的公共核，故可限制在 \(A\) 的像空间并设 \(A\succ0\)；零空间情形平凡。令
\[
 X_t=A+tB,\quad H(t)=\operatorname{Tr}X_t^p,\quad
 \Delta=\tfrac12(H(1)+H(-1))-H(0).
\]
当 \(|t|<1\)，\(X_t\succeq(1-|t|)A\succ0\)。在 \(X_t\) 的正交特征基中写出 \(\lambda_i>0\) 和 \(B_{ij}\)，记 \(Y_t=\frac{d}{dt}X_t^{1/2}\)。微分平方恒等式给
\[
 (Y_t)_{ij}=\frac{B_{ij}}{\sqrt{\lambda_i}+\sqrt{\lambda_j}} .
\]
由 \(H'(t)=p\operatorname{Tr}(X_t^{p-1} B)\) 及矩阵函数的除差微分式，
\[
 H''(t)=p\sum_{i,j}
 \frac{\lambda_i^{p-1}-\lambda_j^{p-1}}{\lambda_i-\lambda_j}|B_{ij}|^2
 \ \ge\ p(p-1)\sum_{i,j}\max(\lambda_i,\lambda_j)^{p-2}|B_{ij}|^2 . \tag{3}
\]
同特征值处除差取导数。这里的微分式可直接从多项式看出：对 \(X^l\) 微分得到 \(\sum_{j=0}^{l-1} X^j B X^{l-1-j}\)，逐项即为除差乘 \(B_{ij}\)；对正定矩阵在谱附近把幂函数按正标量中心展开收敛幂级数即可逐项微分。不等式用 \(u^{p-2}\) 不增。

因此
\[
 \operatorname{Tr}X_t^{p-1}Y_t^2
 =\sum_{i,j}\frac{\lambda_i^{p-1}|B_{ij}|^2}{(\sqrt{\lambda_i}+\sqrt{\lambda_j})^2}
 \le\frac{H''(t)}{p(p-1)} .
\]
用到的算子序仅为 \(0\preceq R\preceq S\Rightarrow R^a\preceq S^a\)（\(0<a\le1\)）；当 \(a<1\) 可由 \(u^a=c_a\int_0^\infty u(u+v)^{-1}v^{a-1}\,dv\) 与逆序性得到，\(c_a>0\) 由 \(u=1\) 确定。于是 \(|t|\le\rho\) 时
\[
 \operatorname{Tr}A^{p-1}Y_t^2\le
 (1-\rho)^{1-p}\frac{H''(t)}{p(p-1)} .
\]
迹配对保持这一步的不等号，因为 \(Y_t^2\succeq0\)，不需要乘积对称。

现在 \(V=\tfrac12\int_{-\rho}^{\rho} Y_t\,dt\)。对 \(A^{(p-1)/2}Y_t\) 用 Frobenius 空间中的积分 Cauchy–Schwarz，得
\[
 \begin{aligned}
 \operatorname{Tr}A^{p-1}V^2
 &\le \frac\rho2\int_{-\rho}^{\rho}\operatorname{Tr}A^{p-1}Y_t^2\,dt\\
 &\le \frac{\rho}{p(p-1)(1-\rho)^p}\,\Delta . \tag{4}
 \end{aligned}
\]
末步因 \(2\Delta\ge(1-\rho)\int_{-\rho}^{\rho}H''(t)\,dt\)：对 \(\rho<u<1\) 在 \([-u,u]\) 对 \(H''\) 用三角权 \(u-|t|\) 积分，再令 \(u\uparrow1\)。这也处理了端点奇异性。

最后 \(V^2\preceq A\)，所以对 \(v\ge0\)，\(A+vV^2\preceq(1+v)A\)。再次只对指数 \(p-1\) 用算子序，得到
\[
 \begin{aligned}
 \operatorname{Tr}(U^2+bV^2)^p-\operatorname{Tr}A^p
 &=\int_0^{b-1} p\operatorname{Tr}[(A+vV^2)^{p-1}V^2]dv\\
 &\le (b^p-1)\operatorname{Tr}A^{p-1}V^2\le \Delta .
 \end{aligned}
\]
最后一步为 (4)、(1)。证毕。

## 2. 在每一步先加旧权，再作二点分解

对 \(x\in\{-1,1\}^n\)，记 \(\chi_\alpha(x)=\prod_{i\in\alpha}x_i\)，\(\alpha\subseteq[n]\)。概率未注明时均为均匀。定义噪声平均 \(T_\rho Q(x)=\mathbb E[Q(y)\mid x]\)，其中各 \(y_i\) 条件独立，\(\mathbb E[y_i\mid x]=\rho x_i\)。因此 \(T_\rho\chi_\alpha=\rho^{|\alpha|}\chi_\alpha\)。

**定理 2.** 对任意 \(Q:\{-1,1\}^n\to\mathbb S_+^s\)，存在实矩形矩阵函数 \(F(x)=\sum_\alpha\chi_\alpha(x)F_\alpha\)（每个块有 \(s\) 行，列数不限），满足
\[
 T_\rho Q(x)=F(x)F(x)^T . \tag{5}
\]
把 \(G_{\alpha\beta}=F_\alpha F_\beta^T\) 组成一个 \(2^n s\) 阶正半定矩阵 \(G\)，置 \(W=\operatorname{diag}_\alpha(b^{|\alpha|}I_s)\)。可使
\[
 \boxed{\quad\operatorname{Tr}(W^{1/2}GW^{1/2})^p\le\mathbb E_x\operatorname{Tr} Q(x)^p.\quad} \tag{6}
\]

**证明。** 顺次处理变量。处理完前 \(j\) 个变量时，为其每个尾串保留一个按 \(\alpha\subseteq[j]\) 编块的 PSD 矩阵 \(G_j\)。令
\[
 E_j(x)=[\,\chi_\alpha(x) I_s\,]_{\alpha\subseteq[j]},\qquad
 W_j=\operatorname{diag}_{\alpha\subseteq[j]}(b^{|\alpha|} I_s).
\]
归纳不变量是：\(E_jG_jE_j^T\) 等于只对前 \(j\) 个坐标作噪声平均的 \(Q\)，且 \(\operatorname{Tr}(W_j^{1/2}G_jW_j^{1/2})^p\) 不超过对这 \(j\) 位均匀平均的 \(\operatorname{Tr}Q^p\)。起点 \(G_0=Q\)，\(W_0=I_s\)。

固定第 \(j+1\) 位之后的尾串，把第 \(j+1\) 位为 \(\pm1\) 的两个 \(G_j\) 记为 \(G_\pm\)。令 \(A\pm B=W_j^{1/2}G_\pm W_j^{1/2}\)，对这一对**已经加权的矩阵**应用引理 1，得 \(U,V\)。按“不含新位、含新位”排序，置
\[
 J=\operatorname{diag}(W_j^{-1/2},W_j^{-1/2}),\quad
 G_{j+1}=J\begin{pmatrix}U\\V\end{pmatrix}\begin{pmatrix}U&V\end{pmatrix}J . \tag{7}
\]
这是 PSD。对 \(x_{j+1}=z=\pm1\)，用 \([I,zI]\) 作块压缩；由 \([I,zI]J=W_j^{-1/2}[I,zI]\) 及 \((U+zV)^2=A+\rho z B\)，(7) 给出
\[
 [I,zI]G_{j+1}[I,zI]^T=
 \frac{1+\rho z}{2}G_++\frac{1-\rho z}{2}G_- .
\]
再用 \(E_j\) 压缩，得到第一个不变量。另方面，\(W_{j+1}=\operatorname{diag}(W_j,bW_j)\)，所以加权矩阵等于 \(LL^T\)，其中 \(L=(U,\sqrt b\,V)^T\) 为两块竖排。\(LL^T\) 与 \(L^TL=U^2+bV^2\) 非零特征值相同。引理 1 说明新加权迹幂不超过两个旧加权迹幂的平均，得到第二个不变量。

取 \(j=n\)，对 \(G=G_n\) 作任意实 Gram 分解，按块行记为 \(F_\alpha\)，则 \(E_nGE_n^T=FF^T\)。二不变量即 (5)、(6)。证毕。

## 3. 把加权 Schatten 控制换成普通平方尾界

**推论 3.** 若 \(\operatorname{Tr}Q(x)\le s\) 对每个 \(x\) 成立，取 \(v=b^{-q}\)，则
\[
 \sum_\alpha\|F_\alpha\|_F^2\le s,\qquad
 \sum_{|\alpha|>u n}\|F_\alpha\|_F^2
 \le s^{1+1/q}\left(\frac{e v}{u}\right)^{u n/q}
 \quad(v<u<1). \tag{8}
\]

**证明。** 第一式是 (5) 取迹、均匀平均和 Parseval。第二式中令 \(P\) 为相应高次指标的块对角投影，\(M=W^{1/2}GW^{1/2}\)。由 Schatten Hölder，
\[
 \operatorname{Tr}PG=\operatorname{Tr}(PW^{-1}M)
 \le (\operatorname{Tr}M^p)^{1/p}
 \left(s\sum_{k>un}\binom nk b^{-qk}\right)^{1/q} .
\]
此处也可直接在 \(W\) 的坐标系对对角元用标量 Hölder，并用 \(\sum M_{ii}^p\le\operatorname{Tr}M^p\)。第一因子由 (6) 至多 \(s\)。令 \(a=u/v>1\)，和式（不含 \(s\)）至多 \(a^{-un}(1+av)^n\le(e v/u)^{un}\)。证毕。

**参数要点。** 令 \(p=1+1/R\)，\(b^p=1+p(p-1)/(4\rho)\)。此时
\[
 v=b^{-q}=\left(1+\frac{p(p-1)}{4\rho}\right)^{-R}=O_R(\rho^R).
\]
固定很大的 \(R\) 后再选足够小的常数 \(\rho\)，即可取 \(ev<u<\rho^a\)（预定 \(0<a<R\)）。这只是在选择 (8) 中的截断位置，不能忽略阶数因子。例如要使 (8) 右端本身指数趋零，一个充分条件是 \(\limsup_n n^{-1}\log s < u\log(u/(ev))/(q+1)\)。它不是对任意增长的 \(s\) 都成立的相对尾界。M6 通过在较小但仍为线性规模的坐标集上检验平方，补偿尾指数里 \(1/q\) 的损失。
