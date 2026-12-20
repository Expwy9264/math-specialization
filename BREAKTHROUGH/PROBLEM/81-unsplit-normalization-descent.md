# M81｜未分裂输入域上的同代表归一化及根次数桥

## 0. 结论与边界

本文给出一个严格限量的新代表定理。设 $K_0\subset\mathbb R$ 为实域，$m\in K_0[T]$ 的次数为 $k\ge3$，且 $m$ 有 $k$ 个互异实根 $\lambda_1,\dots,\lambda_k$。令
$$P_m=\operatorname{conv}\{(\lambda_i,\lambda_i^2):1\le i\le k\}.$$
若 $P_m$ 有一支矩阵阶至多 $r$ 的任意实系数实对称 PSD 影子，则可以换成同阶、至多 $s_r+2$ 个变量且严格可行的代表，其全部铅笔和输出系数落在同一个代数扩域 $E=K_0(\alpha)$ 中，并满足
$$\log[E:K_0]=O\!\left(r^6\log(k+r)\right).$$
更重要的是，对**同一个** $E$，所有根还满足
$$\log_2[E(\lambda_i):E]=O(r^2)\qquad(1\le i\le k).$$
不假定 $m$ 在 $K_0$ 上不可约，也不要求谱根或各条边分别属于 $K_0$。

这与 M71 的区别是：不先把整个分裂域并入基域。总域次数不再带 $k!$，而是在对数中出现 $O(\log(k+r))$；同时逐根次数与总域次数属于同一代表。若 $m$ 不可约且其分裂域群为 $S_k$，还可推出一个明确的标量不等式
$$\log_2(k!)\le C r^6\log_2(k+r)+C_0k\min\{r^2,\log_2k\}.$$
其渐近含量只有 $r=\Omega(\sqrt{\log k})$，已被普通边数界覆盖，**不是主问题的新全局下界**。真正未跨过的量词是将 $\log d$（$d=\max_i[E(\lambda_i):E]$）降到 $o(\log k)$，见第 5 节。

以下 $s_r=r(r+1)/2$。不同位置出现的 $C,C_0,C_1$ 均为绝对常数。

## 1. 两个标准黑箱

使用与 M71 相同的两个定量实代数几何事实。

1. **BPR 量词消去。** 对系数在实域 $F$ 中、次数至多 $d$ 的多项式公式，逐块消去量词后，所得无量词公式仍在 $F$ 上，且输出多项式次数至多 $d^{\prod_jO(n_j)}$，其中 $n_j$ 是第 $j$ 个量词块的长度。自由变量个数和输入多项式个数不进入该次数界。
2. **BPR Sampling。** 若 $S\subset\mathbb R^t$ 非空，由 $F$-系数、次数至多 $\Delta$ 的多项式作任意布尔组合定义，则存在 $\xi\in S$ 及实代数于 $F$ 的 $\alpha$，使所有 $\xi_j\in F(\alpha)$，并且 $[F(\alpha):F]=O(\Delta)^t$。多项式个数不进入此界。

PSD 用全部主子式非负编码，PD 用 PSD 加行列式严格正编码。主子式的个数不影响上述次数界。

另用 M71 的几何归一化引理：任意阶至多 $r$ 的实对称仿射影子，可在不增阶的情况下变为至多 $s_r+2$ 个变量的 Slater 影子。其证明依次是联合压缩矩阵方向与输出方向、取最大秩范围 $U$，再限制到整个可行集的仿射包。这里只使用该几何引理，不使用其逐面 BPR 论证。

## 2. $P_m$ 在未分裂域 $K_0$ 上的公式

令 $R(x,y,a,b,p,q,t)$ 是下列无量词多项式条件的合取：
$$
\begin{aligned}
&m(a)=m(b)=m(p)=m(q)=0,\\
&a\le x\le b,\\
&m(t)=0\ \Longrightarrow\ a\le t\le b,\\
&p\le x\le q,\\
&m(t)=0\ \Longrightarrow\ (t\le p\ \lor\ t\ge q),\\
&y\le (a+b)x-ab,\\
&y\ge (p+q)x-pq.
\end{aligned}
$$
注意 $R$ 的系数均在 $K_0$ 中；$a,b,p,q$ 是变量，不是预先加入基域的根。

**引理 2.1。**
$$P_m=\{(x,y):\exists a,b,p,q\ \forall t\ R(x,y,a,b,p,q,t)\}.$$

**证明。** 取 $a,b$ 为最小、最大根。当 $(x,y)\in P_m$ 时，$a\le x\le b$。可取根 $p\le x\le q$ 使开区间 $(p,q)$ 中没有根（$x$ 为根时允许 $p=q=x$）。于是 $y$ 不超过首尾弦 $(a+b)x-ab$，并不低于相邻根弦 $(p+q)x-pq$，故 $R$ 成立。

反之，$R$ 中 $t$ 的条件说明 $a,b$ 确为全部根的最小、最大值，$p,q$ 是夹住 $x$ 的相邻根或同一个根。首尾弦给出整个 $P_m$ 的上边，相邻弦给出相应下边界；两弦之间的竖直线段含于 $P_m$，故 $(x,y)\in P_m$。证毕。

## 3. 同一未分裂域上的全局铅笔代表

把一个固定的归一化影子写为
$$L_\Theta(z)=M_0+\sum_{i=1}^Nz_iM_i,\qquad
\pi_\Theta(z)=c+Bz,$$
矩阵阶为 $\rho\le r$，并取公共维数上界 $N=s_r+2$。未知系数 $\Theta$ 的总数至多
$$t(r)=(N+1)(s_r+2)=O(r^4).$$
对每个 $\rho\le r$ 分别处理；零系数可补齐变量方向，但不把矩阵补零到更高阶。

记 $Q_\Theta(x,y,z)$ 为 $L_\Theta(z)\succeq0$ 且 $\pi_\Theta(z)=(x,y)$。考虑三组条件。

**(I) $P_m$ 含于影子。** 由引理 2.1，这等价于
$$
\forall x,y,a,b,p,q\ \exists z,t\
\bigl(R(x,y,a,b,p,q,t)\Longrightarrow Q_\Theta(x,y,z)\bigr).
$$
等价性直接检查两种情形：若左边原公式中的 $P_m$ 条件不成立，可对每个 $(a,b,p,q)$ 选使 $R$ 失败的 $t$；若 $P_m$ 条件成立，则对见证 $(a,b,p,q)$，所有 $t$ 均满足 $R$，所取的 $z$ 给出该点的可行原像。量词块长度是 $6$ 和 $N+1$。

**(II) 影子含于 $P_m$。** 这等价于
$$
\forall z\ \exists a,b,p,q\ \forall t\
\bigl(L_\Theta(z)\succeq0\Longrightarrow R(\pi_\Theta(z),a,b,p,q,t)\bigr).
$$
量词块长度是 $N,4,1$。

**(III) Slater 条件。** 这是 $\exists u\,L_\Theta(u)\succ0$，块长至多 $N$。

三个条件合取恰好刻画归一化精确影子。原提升经第 1 节的几何归一化给出一个实解，故参数集非空。矩阵元关于 $(\Theta,z)$ 至多二次，主子式至多 $2r$ 次；$R$ 还含次数 $k$ 的多项式 $m$。因此逐条应用 BPR 消元，可得每个 $\Theta$ 参数集的 $K_0$-系数无量词描述，其多项式次数至多
$$\Delta_0=\max\{k,2r,3\}^{O(N)}=\exp(O(r^2\log(k+r))).$$
逐条消元再取交，故不同量词块的 $N$ 没有相乘。

对所得的 $\Theta$ 参数集使用 Sampling。由于环境维数为 $t(r)=O(r^4)$，得到单生成扩域 $E=K_0(\alpha)$，全部归一化系数均在 $E$ 中，且
$$
[E:K_0]=O(\Delta_0)^{t(r)}
=\exp\!\bigl(O(r^6\log(k+r))\bigr).
$$
这证明第 0 节的第一项结论。此步骤没有把任何单独根、边或分裂域加入 $K_0$。

## 4. 同一个 $E$ 上所有根的相对次数

### 4.1 一个只含抛物线投影的直接消元界

固定上面选定的 $\Theta$，考虑
$$V=\{\lambda:\exists z,\ \pi_\Theta(z)=(\lambda,\lambda^2),\ L_\Theta(z)\succeq0\}.$$
抛物线与 $P_m$ 的交集恰为全部谱顶点，因为抛物线严格凸，而 $P_m$ 是其有限点集的凸包。故 $V=\{\lambda_1,\dots,\lambda_k\}$ 是有限集。这个定义不含 $m$。

对 $\exists z$ 消元后，得到 $E[\lambda]$ 中次数至多 $\Delta_1=(2r)^{O(N)}$ 的多项式符号公式。先删去恒零多项式（它们的真假符号在整个实轴上固定）；若没有剩余多项式，公式在所有实 $\lambda$ 上恒真或恒假，与 $V$ 为非空有限集矛盾。若某个 $\lambda_i$ 不使任何剩余非零多项式为零，则它们在 $\lambda_i$ 的一个开邻域内保持严格符号，整个邻域都会满足同一个布尔公式，与 $V$ 有限矛盾。故每个 $\lambda_i$ 都使某个非零输出多项式为零，从而
$$[E(\lambda_i):E]\le \Delta_1=\exp(O(r^2\log(2r))).$$
这已经是一个完整自足的同代表逐根界。下面用已有的四次紧化消元去掉对数中的 $\log r$。

### 4.2 支撑值消元给出的 $2^{O(r^2)}$ 界

对固定实影子和有理方向 $\nu\in\mathbb Q^2$，记
$$H_\nu=\max\{\nu\cdot\pi_\Theta(z):L_\Theta(z)\succeq0\}.$$
若最大值存在，则 M8 §3 的四次紧化消元给出 $H_\nu$ 的一个非零代数方程。为完整说明其量词，这里重述该计算。

加入 $r\times r$ 实矩阵 $Y$，把可行性写为 $L_\Theta(z)=YY^T$，再加入 $h=\nu\cdot\pi_\Theta(z)$。把这些仿射/二次残差平方求和，得到 $P(h,y;\Theta)\ge0$，其实零集恰为所需可行见证；$y=(z,Y)$ 的维数 $d_0=O(N+r^2)=O(r^2)$，而 $P$ 关于 $(h,y)$ 的次数至多 $4$。

取有理 $M$ 大于一个最优见证的 $h^6+\sum y_i^6$，并对 $\varepsilon>0$ 在
$$R_\varepsilon=P+\varepsilon\Bigl(h^6+\sum_iy_i^6-M\Bigr)\le0$$
上最大化 $h$。最大值 $H_{\nu,\varepsilon}\to H_\nu$。最优点满足 $R_\varepsilon=0$ 及 $\partial_{y_i}R_\varepsilon=0$，即
$$y_i^5=-\frac{\partial_{y_i}P}{6\varepsilon},\qquad
h^6=M-\Bigl(P-\tfrac16\sum_iy_i\partial_{y_i}P\Bigr)/\varepsilon.$$
反复用这些规则降次，在由
$$h^a\prod_iy_i^{b_i},\qquad 0\le a<6,\quad0\le b_i<5$$
张成的维度 $L=6\cdot5^{d_0}$ 的空间中构造乘以 $h$ 的矩阵。其首一特征多项式在每个 $H_{\nu,\varepsilon}$ 处为零。代入实际的 $\Theta\in E$，除以 $\varepsilon$ 的公共最低次幂，再令 $\varepsilon\downarrow0$，得到一个系数在 $E$ 中且非零的次数至多 $L$ 的多项式，在 $H_\nu$ 处为零。M8 §3 给出的正是这一消元和极限步骤。

因此
$$[E(H_\nu):E]\le L=5^{O(r^2)}.$$

现在固定谱顶点 $v_i=(\lambda_i,\lambda_i^2)$。其二维法锥有内点，故可在其中选取两个线性独立的有理方向 $\nu^{(1)},\nu^{(2)}$。两方向的支撑值分别记 $H_1,H_2$。因为 $v_i$ 由两个线性方程从 $(H_1,H_2)$ 唯一恢复，特别地 $\lambda_i$ 是 $(H_1,H_2)$ 的有理系数线性组合。由塔式次数，
$$[E(\lambda_i):E]\le[E(H_1,H_2):E]\le L^2=5^{O(r^2)}.$$
所以存在绝对常数 $C_0$，对所有 $i$ 同时有
$$\boxed{\ [E(\lambda_i):E]\le 2^{C_0r^2}\ }.$$
这里没有把 $2k$ 个支撑见证放进一个公共扩域；每次只取同一顶点的两个数，并对每个 $i$ 分别估计其相对 $E$ 的次数。

## 5. 全对称分裂群下的精确推论及其限度

现再设 $m$ 在 $K_0$ 上不可约，$L=K_0(\lambda_1,\dots,\lambda_k)$ 是其分裂域，且 $G=\operatorname{Gal}(L/K_0)\cong S_k$。取第 3 节的同一个 $E$，写 $U=[E:K_0]$，并令
$$H=\operatorname{Gal}(L/(E\cap L)).$$
自然无理度定理给出 $\operatorname{Gal}(EL/E)\cong H$。因此 $\lambda_i$ 在 $H$ 下的轨道大小恰为 $[E(\lambda_i):E]$。记
$$d=\min\{k,2^{C_0r^2}\},$$
则每条轨道大小 $d_i$ 至多 $d$。$H$ 忠实作用于全部根，故
$$|H|\le\prod_i(d_i!),
\qquad \log_2|H|\le k\log_2d.$$
另一方面 $[G:H]=[E\cap L:K_0]\le U$。于是
$$
\log_2(k!)=\log_2[G:H]+\log_2|H|
\le \log_2U+k\log_2d.
$$
代入第 3 节的 $U$ 界并用 $\log_2(k!)=k\log_2k-O(k)$，得到
$$\boxed{\ \log_2(k!)\le C r^6\log_2(k+r)+C_0k\min\{r^2,\log_2k\}\ }$$
（增大绝对常数以吸收线性 $O(k)$）。

若 $r^2\le\eta\log_2k$ 且 $\eta>0$ 足够小，则右端第二项至多少量的 $k\log_2k$；同时 $r^6\log_2(k+r)=O((\log k)^4)$，首项除以 $k$ 后趋于零。这与左端矛盾。故此不等式只推出
$$r=\Omega(\sqrt{\log k}).$$

当 $k=2^n$ 时，这就是 $r=\Omega(\sqrt n)$。它不超过已有的、对任意 $k$ 边形都成立的边数界 $\log_2k\le r(r+1)/2$，所以不宣称新的数值下界，更不据此宣称指数下界。

## 6. 对主问题的准确剩余缺口

M63/M66 所给的这类输入有 $k=2^n$。假设有一支 $r=2^{o(n)}$ 的提升。上述新代表把 M71 的总域分裂因子 $k!$ 去掉了，也把“总域上界”和“逐根次数上界”放在同一个 $E$ 上；但是第 4 节只给
$$\log_2d=O(r^2).$$
要通过 $S_k$ 轨道与右端约 $O(r^6\log(k+r))$ 的总域上界发生矛盾，需要类似
$$\log_2d\le(1-\varepsilon)n$$
的有效界。现有 $O(r^2)$ 上界在 $r$ 明显超过 $\sqrt n$ 后已经大于 $n$，群估计随即退化。事实上，第 5 节已经严格说明，它最多恢复 $\sqrt n$ 量级。

因此不能用本结果宣布主问题解决，也不能把失败归咎于尚未控制的分裂域：分裂域量词已经在第 3 节处理。现在首个仍缺失的结构性步骤是：

> 对同一个低阶归一化代表，找一个所有根共享的坐标或多项式，使其相对 $E$ 的次数 $d$ 满足 $\log d=o(\log k)$，或者证明这种共享低次数量在当前抛物线 LMI 接口下不存在。

任何仅为 $\exp(\operatorname{poly}(r))$ 的通用逐根消元界都不能覆盖整个 $r=2^{o(\log k)}$ 候选范围。再次计算分裂域次数、加入全部根、或只对一个任选根做 Sampling，均不解决这个量词问题。

## 依赖

- M71：几何 Slater/变量压缩，以及 BPR QE、Sampling 的次数陈述。
- M8 §3：四次紧化的支撑值代数次数消元；本文第 4.2 节重述了用于固定代表的计算。
- M4：仅用于最后说明所得的 $\sqrt{\log k}$ 已被普通边数界覆盖，不进入新代表定理的证明。
