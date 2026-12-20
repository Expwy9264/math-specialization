# M44｜单调多项式插值到全局次指数 LMI 构造的决定性归约

## 结论状态

本文完整证明下面的归约：若能从一族固定的小 PSD 提升有序点集出发，用次数受控的严格单调多项式插值到目标谱的全部点，则目标全部抛物线边也有受控阶数的一般实对称 PSD 因子分解。没有选子谱、投影删点或近似。

核心公式是：若有序点集 $X$ 的全部边有阶 $d$ 的 PSD 因子分解，且 $F$ 在 $[\min X,\max X]$ 上严格单调、$\deg F=D+1$，则
$$s(F(X))\le d^3(2D+1)=d^3(2\deg F-1).$$
这里 $s$ 指单块实对称 PSD 阶数，而非各对角小块的最大尺寸。然后用已知的正多边形对数提升给出一个直接判据：**只要全部至多 5-局域谱相对正多边形抛物线模型所需的最小单调插值次数为 $2^{o(n)}$，就推出 $R_n\le2^{o(n)}$，并按题设的次指数等价推出 $B_n\le2^{o(n)}$。**

本文没有断言已经证明该插值次数界；第 7 节把它严格列为唯一未证剩余步骤，不冒充全局解。

## 1. 边与一般 PSD 因子分解

对任意 $E=\{a_1<\cdots<a_t\}$（多边形论证取 $t\ge3$；$t\le2$ 是常数尺寸的退化情形），取
$$q_j(x)=(x-a_j)(x-a_{j+1})\quad(1\le j<t),\qquad
q_t(x)=(x-a_1)(a_t-x).$$
假设有同阶 $d$ 的实对称 PSD 矩阵 $U_x,W_e$（$x\in E,e=1,\dots,t$）使
$$q_e(x)=\langle U_x,W_e\rangle_F=\operatorname{tr}(U_xW_e).$$
$W_t$ 对应凹上边，证明中始终与下边分开书写。本文的直接构造不限制 $U_x,W_e$ 的秩。

用到以下初等事实。

**事实 1（全对偶锥作用）。** 若仿射函数 $\ell(x)$ 在所有 $a_i$ 上非负，则有同阶 $d$ 的 PSD $Z_\ell$ 使
$$\ell(x)=\langle U_x,Z_\ell\rangle\qquad(x\in E).$$

证明：把 $P_E$ 齐次化。因为 $\ell$ 只含 $1,x$ 而不含 $x^2$，它在所有原始顶点上非负，也就在整个多边形上非负。有限多边形锥的对偶由全部边法向量生成，故经必要正缩放后有 $\ell=\sum_e\lambda_eq_e$，$\lambda_e\ge0$，在全部顶点成立。取 $Z_\ell=\sum_e\lambda_eW_e$ 即可。三项固定权重 $1,x-a_1,a_t-x$ 都适用；$q_t$ 必须计入生成元。

## 2. 一次非负因子：严格单调性给出固定权重

令 $F$ 在全区间递增或递减，取 $\varepsilon=1$（递增）或 $-1$（递减）。记 $\deg F=D+1$，其中 $D\ge0$。对任意 $c\in E$，定义连续延拓的差商
$$K_c(x)=\varepsilon\frac{F(x)-F(c)}{x-c}.$$
它在 $x=c$ 处等于 $\varepsilon F'(c)$。这是次数至多 $D$ 的多项式；严格单调保证
$$K_c(x)\ge0\qquad\text{在闭区间 }[\min E,\max E]\text{ 上全部成立}.$$
事实上，$x\ne c$ 的差商严格同号，而 $\varepsilon F'$ 在该区间也非负。

记 $L=\min E,R=\max E$，并令
$$\omega_0(x)=1,\qquad \omega_-(x)=x-L,\qquad \omega_+(x)=R-x,\qquad \omega_2(x)=(x-L)(R-x)=q_t(x).$$
Markov–Lukács 有界区间表示给出（这里使用的准确偶奇形式及次数是 [Després–Herda, arXiv:1812.02444v5, Proposition 4.1](https://arxiv.org/pdf/1812.02444v5) 对 $[0,1]$ 的陈述，经仿射搬到 $[L,R]$）：

- $D=2r$ 为偶数时，$K_c=A_c^2+\omega_2B_c^2$，其中 $\deg A_c\le r,\deg B_c\le r-1$；
- $D=2r+1$ 为奇数时，$K_c=\omega_-A_c^2+\omega_+B_c^2$，其中 $\deg A_c,\deg B_c\le r$。

这里允许 $A_c,B_c$ 的平方记号表示有限个相应次数多项式平方之和；下面的全部证明对单一或多个平方逐项相同。每个 $\omega_i$ 都有同阶 $d$ 的 PSD $Z_i$ 使 $\omega_i(x)=\langle U_x,Z_i\rangle$：$\omega_2=q_t$ 用原 $W_t$，其余三项用 Facts 1。

我们将统一写成有限展式
$$K_c(x)=\sum_{\alpha}\omega_{\alpha}(x)p_{c,\alpha}(x)^2.$$
同一个展开用于 $K_aK_b$ 时，一般项为
$$\omega_\alpha\omega_\beta(p_{a,\alpha}p_{b,\beta})^2.$$
在上述偶/奇情形分别有：(i) $\deg(p_{a,\alpha}p_{b,\beta})\le D$；(ii) $\omega_\alpha,\omega_\beta$ 总次数分别补回相应差额。因此，统一使用次数至多 $2D$ 的平方项是安全的。

## 3. 全部边的三因子分解

对任意相邻 $a=a_j,b=a_{j+1}$，在 $z=F(x)$ 处，有序点集 $F(E)$ 的相应下边满足
$$\begin{aligned}
Q_j(z)&=(F(x)-F(a))(F(x)-F(b))\\
&=(x-a)(x-b)K_a(x)K_b(x)=q_j(x)K_a(x)K_b(x).
\end{aligned}$$
若 $F$ 递减，$F(a),F(b)$ 的数值顺序反转，但两个有序因子仍是同一乘积，公式不变。上边在 $F(E)$ 上为
$$Q_t(z)=(F(x)-F(L))(F(R)-F(x))=q_t(x)K_L(x)K_R(x).$$
若 $F$ 递减，$F(R),F(L)$ 分别为新点集的最小、最大点，公式仍成立。两个 $\varepsilon$ 的符号在乘积中均为 $\varepsilon^2=1$。

对 $D\ge1$，定义固定矩向量
$$v(x)=(1,x,\dots,x^{2D})^T,\qquad M_x=v(x)v(x)^T\succeq0,$$
其阶为 $2D+1$。对任意次数至多 $D$ 的多项式 $p$，取其系数向量 $\widehat p\in\mathbb R^{2D+1}$，令 $Y_p=\widehat p\widehat p^T\succeq0$，则
$$\langle M_x,Y_p\rangle=p(x)^2.$$
$D=0$ 时 $F$ 线性，定理也可由平移缩放直接得到；公式中取 $v=(1)$，以下构造仍成立。

## 4. PSD 阶数定理及完整证明

**定理 1.** 按第 1–3 节全部假设，$F(E)$ 的全部边有阶至多 $d^3(2D+1)$ 的一般实对称 PSD 因子分解。

**证明。** 对每个 $x\in E$ 取
$$\widetilde U_{F(x)}=U_x\otimes U_x\otimes U_x\otimes M_x,$$
阶为 $d^3(2D+1)$。

下边 $Q_j$ 按 $K_aK_b$ 的 Lukács 展式取有限项之和。对由 $(\alpha,\beta)$ 决定的该项，令 $p=p_{a,\alpha}p_{b,\beta}$（次数至多 $D$），取
$$\widetilde W_{j;\alpha,\beta}
=W_j\otimes Z_\alpha\otimes Z_\beta\otimes Y_p,$$
其中 $Z_\alpha,Z_\beta$ 是第 2 节固定权重的同阶 $d$ PSD 证书。该项仍是同阶 PSD，且
$$\begin{aligned}
\langle\widetilde U_{F(x)},\widetilde W_{j;\alpha,\beta}\rangle
&=q_j(x)\,\omega_\alpha(x)\,\omega_\beta(x)\,p(x)^2.
\end{aligned}$$
取 $p_{a,\alpha},p_{b,\beta}$ 的全部有限项并令
$$\widetilde W_j=\sum_{\alpha,\beta}\widetilde W_{j;\alpha,\beta},$$
PSD 性保持，且迹内积给出 $Q_j(F(x))$。上边逐项完全相同，只把 $W_j,a,b$ 换为 $W_t,L,R$。

因此所有 $t-1$ 条下边及唯一上边全部精确覆盖，顶点 $x$ 也遍历原 $E$ 的全部点。没有使用 rank-one 假设、核空间裁剪、近似或子块交集代替单块。证毕。

若 $\deg F=D+1$，则上述一般构造的阶数写为 $d^3(2D+1)=d^3(2\deg F-1)$。当 $D$ 为奇数时，所有平方项的实际总次数至多 $2D-2$，故同一直接构造还可将矩向量缩短到 $2D-1$ 阶。特别地，二次 $F$（$D=1$）可直接改善为 $d^3$，不再保留已经退化的常数矩块。

## 5. 单调插值存在且最小次数有定义

**定义。** 对两个有相同点数 $t$ 的严格递增点列
$$\mathcal X=(X_1<\cdots<X_t),\qquad \mathcal A=(a_1<\cdots<a_t),$$
令 $\mathscr D(\mathcal X,\mathcal A)$ 为最小整数 $\delta\ge1$，使存在次数至多 $\delta$ 的多项式 $F$，在 $[X_1,X_t]$ 上严格单调且 $F(X_i)=a_i$（$i=1,\dots,t$）。

**命题 2（有限性证明）。** 上数总是有限的，严格递增插值的存在性不需要额外间隙条件。

**证明。** 令 $h_i=X_{i+1}-X_i$，$\Delta_i=(a_{i+1}-a_i)/h_i>0$。取端斜率 $e_1=\Delta_1/2,e_t=\Delta_{t-1}/2$，内部 $e_i=\min(\Delta_{i-1},\Delta_i)/2$。在第 $i$ 个区间用归一化 $u\in[0,1]$，置 $D_0=h_ie_i,D_1=h_ie_{i+1}$，并以二次 Bernstein 导数
$$B_i(u)=D_0(1-u)^2+2(3(a_{i+1}-a_i)-D_0-D_1)u(1-u)+D_1u^2$$
积分。其三点系数均为正，积分为 $a_{i+1}-a_i$，端导数连续，故得到全区间严格递增且导数有正下界的 $C^1$ 插值 $G$。

用 Weierstrass 定理以误差 $\eta>0$ 一致逼近 $G'$ 得多项式 $Z$。取 $P(x)=a_1+\int_{X_1}^xZ$。再用普通 Lagrange 多项式 $T$ 满足 $T(X_i)=a_i-P(X_i)$（次数至多 $t-1$）。记 $\rho=\min G'>0$。固定节点和 $G$ 后，$\|P(X_i)-G(X_i)\|\le\eta(X_t-X_1)$，因此节点误差插值多项式的导数也满足 $\|T'\|_\infty\le C_0\eta$，其中 $C_0$ 只依赖这些节点与区间长度。取 $\eta<\rho/4$ 且 $C_0\eta<\rho/4$，则 $F=P+T$ 满足所有节点值，并由 $Z>G'-\eta$ 得
$$F'=Z+T'>\rho-\rho/4-\rho/4=\rho/2>0.$$
因 $P+T$ 是多项式且节点值全部精确，最小次数存在。证毕。

注意该存在性证明不求最优次数，也不提供 $2^{o(n)}$ 的统一间隙界。

## 6. 对全局 $R_n,B_n$ 的直接归约

对 $t\ge3$，令 $\mathcal R_t$ 为正 $t$ 边形经保凸射影变换映到抛物线上的有序点列；$t\le2$ 用常数尺寸的直接仿射证书处理，不影响后面的渐近式。正 $t$ 边形有 $O(\log t)$ 个线性面的提升（Ben-Tal–Nemirovski，亦见 [Fiorini–Rothvoß–Tiwary, *Extended formulations for polygons*, 2012](https://link.springer.com/article/10.1007/s00454-012-9421-9)，其一般 $t$ 正多边形 $O(\log t)$ 结论）；线性多面体提升就是对角 PSD 因子，凸射影变换不改变所需因子阶数。故存在常数 $K$ 使 $s(\mathcal R_t)\le K\log(t+1)$。这里只把已知构造作为归约底座，不把它重新报告为新结果。

对任意有限目标点列 $\mathcal A=(a_1<\cdots<a_t)$，定义
$$\delta(\mathcal A)=\mathscr D(\mathcal R_t,\mathcal A).$$
由命题 2，此数有限。取最优插值 $F$。定理 1 给出
$$s(\mathcal A)\le C(\log(t+1))^3(2\delta(\mathcal A)-1),$$
其中 $C=K^3$ 与 $t,\mathcal A$ 无关。

由此得到严格的全局归约：对每个 $n$，令
$$\Delta_n=\max_A\delta(\sigma(A))\ \text{或取任意覆盖全体 A 的共同上界},$$
最大值遍历至多 $5$-局域 $n$ 量子位 Hermitian $A$（可为任意一般实系数）；谱点列按真实全序排列。因为 $|\sigma(A)|\le2^n$，若 $D_n$ 是适用于全部此类 $A$ 的插值次数共同上界，则
$$R_n\le Cn^3(2D_n-1)+O(1).$$
特别地，
$$D_n=2^{o(n)}\quad\Longrightarrow\quad R_n\le2^{o(n)}.$$
括号中的 $n^3$ 不改变次指数性，因为 $n^3=2^{O(\log n)}=2^{o(n)}$。按题目已给的 $R_n,B_n$ 次指数等价，同样的插值假设也推出 $B_n\le2^{o(n)}$。各 $A$ 分别有任意实系数，正与本构造对每个输入分别选插值/PSD 系数相容。

## 7. 未证剩余步骤与不得误读之处

唯一通往全局上界而尚未证明的问题是：

$$D_n=\max_{A\text{ 至多 5-局域, }n\text{ 量子位}}\mathscr D(\mathcal R_{|\sigma(A)|},\sigma(A))$$

是否为 $2^{o(n)}$（反映在规范内取逐项上界即可）。一般的 Lagrange 插值只给次数至多 $t-1$，不保证单调；一般的有限单调插值虽由命题 2 存在，但其最佳次数可能依赖非正规间距，本文没有从局域性推出小次数。也没有将常规插值多项式整体替换、近似多项式或只保持相邻序的函数冒充严格单调插值。

因此本文完成的是“$2^{o(n)}$ 单调插值次数 $\Rightarrow$ $2^{o(n)}$ 全局一般实对称 LMI 构造”的确定性代数归约及完整证明，而不是已经解决后的 $R_n,B_n$ 渐近式。对称平方是二次特例，开方变换不在本插值方向自动获得反向小上界；高次情形已全部通过 Lukács 权重和同一次数矩向量处理，不是在只讨论二次变换。
