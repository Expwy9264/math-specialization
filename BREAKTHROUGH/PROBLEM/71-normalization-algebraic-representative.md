# M71｜任意实系数多边形 PSD 提升的归一化代数代表

## 0. 结论摘要

本文证明一个适用于**所有**全二维实多边形、特别是所有具有至少三个不同谱值的
$K(A)=\operatorname{conv}\{(\lambda,\lambda^2):\lambda\in\sigma(A)\}$
的归一化定理。它不以所在多边形已经具有有理系数提升为前提，也不限制原提升的实系数、辅助变量个数或 PSD 因子结构。

设 $F\subset\mathbb R$ 是一个有序域，全二维多边形 $P$ 的顶点和面不等式系数均在 $F$ 中。若 $P$ 具有阶至多为 $r$ 的任意实系数对称 PSD 提升，则可以在不增大矩阵阶的情况下，等价地选取一个满足 Slater 条件的提升，使全部铅笔系数和输出仿射映射系数落在同一个单生成扩域
$$E=F(\alpha),\qquad [E:F]\le D(r):=\exp\!\bigl(Cr^6\log(2r)\bigr)$$
中。这里 $C$ 是绝对常数，且界**不依赖 $P$ 的顶点数/面数**。

逐个顶点可行见证、逐个面半正定对偶见证以及一个 Slater 点，还可分别在相对 $E$ 次数至多
$$\exp(Cr^2\log(2r))$$
的扩域中选取。若 $K\subset F$ 且 $[F:K]=\delta<\infty$，则全局铅笔的总域次数 $[E:K]$ 和每个系数的 $K$-共轭轨道大小均不超过 $\delta D(r)$。单个支撑见证的增加因子为 $\exp(Cr^2\log(2r))$。

这个结论只是一个限量归一化桥：它控制的是 $E/F$，并不消除 $F/K$ 本身。若把全部面的见证同时放入同一合成域，顶点数会重新进入次数界，本文不隐瞒也不规避这一事实。最后说明为何本定理本身还不能推出 $R_n$ 的次指数上、下界。

---

## 1. 记号和两个标准的定量实代数几何引理

对 $r\in\mathbb N$，记
$$s_r=\frac{r(r+1)}2=\dim\operatorname{Sym}_r.$$
本文把一般实对称 PSD 影子写成
$$P=\{\pi(z):z\in\mathbb R^N,\ L(z)\succeq0\},\tag{1.1}$$
其中
$$L(z)=M_0+\sum_{i=1}^Nz_iM_i,\qquad \pi(z)=c+Bz,$$
$M_i\in\operatorname{Sym}_r$，而 $c,B$ 是实系数。通常较窄的写法
$$P=\{x\in\mathbb R^2:\exists y,\ M_0+x_1M_1+x_2M_2+\sum_jy_jN_j\succeq0\}$$
是 (1.1) 的特例。多个 PSD 块可先拼成一个块对角矩阵，因此也包含在 (1.1) 中；此时 $r$ 是拼块后的总阶，而不是只用各块最大阶理解的尺寸。

若必须回到较窄形式、且不允许把线性等式作为辅助约束，可把 $x=\pi(z)$ 的两个等式分别写成
$$J(a):=\begin{pmatrix}1&a\\a&0\end{pmatrix}\succeq0,\qquad a=x_i-c_i-B_iz.$$
实矩阵 $J(a)\succeq0$ 当且仅当 $a=0$，因为其特征值为 $(1\pm\sqrt{1+4a^2})/2$。故至多再拼两个固定的 $2\times2$ 块（合计阶加 $4$）即可恢复较窄形式，系数域不变；若“阶”指最大 PSD 因子而非所有因子的总和，则不增大该量。即使按总和计，把 $r$ 换成 $r+4$ 也不改变后文 $\exp(O(r^6\log(2r)))$ 的形式。严格 Slater 的断言专指不带这些输出等式块的面约化仿射影子，因为任何可行等式都使 $J(0)$ 秩亏。这里这些块只实现输出坐标等式，不涉及任何以常数块人为改变代数域次数的做法。

下面引用两个有明确次数形式的算法定理。它们在本证明中只作为黑箱使用；列出完整假设，避免把模型论转移误当成次数估计。

**引理 1.1（单存在块量词消去，Basu–Pollack–Roy）。**
设 $\Phi(\theta,z)$ 是多项式的布尔组合，多项式系数均在 $F$ 中，其次数不超过 $d$，其中 $\theta$ 是自由变量，$z$ 有 $m$ 个变量。则 $\exists z\,\Phi(\theta,z)$ 等价于一个无量词公式，其全部多项式仍在 $F[\theta]$ 中，且次数不超过
$$d^{O(m)}.$$
重要的是，此次数界不依赖自由变量维数，也不依赖输入多项式个数。

这是 [BPR96] 的定量量词消去定理的单块情形；综述 [H17, pp. 972–973] 对多个量词块给出的输出次数精确写法为 $d^{\prod_iO(m_i)}$。

**引理 1.2（实一元表示选点，BPR Sampling）。**
设 $S\subset\mathbb R^N$ 非空，是若干 $F$ 系数多项式的任意半代数布尔组合，且这些多项式的总次数至多 $d$。则存在 $\xi=(\xi_1,\dots,\xi_N)\in S$、实数 $\alpha$、非零 $f\in F[T]$ 和 $g_0,g_1,\dots,g_N\in F[T]$，满足
$$f(\alpha)=0,\qquad g_0(\alpha)\ne0,\qquad
\xi_i=\frac{g_i(\alpha)}{g_0(\alpha)},$$
以及
$$\deg f=O(d)^N.$$
这里 $O(d)^N$ 指存在绝对常数 $C$，使 $\deg f\le(Cd)^N$；多项式个数不进入该次数界。特别地，所有 $\xi_i$ 均在同一个域 $F(\alpha)$ 中，且
$$[F(\alpha):F]=O(d)^N.$$

这是 [BPR06, Algorithm 13.2 (Sampling)] 的输出形式；[BR18, Theorem 5 的证明] 也逐项写明：算法产生实一元表示，其定义多项式次数为 $d'=O(d)^N$。即使 $f$ 可约也没有问题，取 $\alpha$ 在 $F$ 上的极小多项式即可。

---

## 2. 不增大矩阵阶的几何归一化

**引理 2.1（辅助方向压缩和最小面约化）。**
给定 (1.1) 的一个实系数提升，矩阵阶为 $r$。则存在 $\rho\le r$、$N'\le s_r+2$、实对称 $\rho\times\rho$ 仿射铅笔 $\widetilde L$ 和实仿射映射 $\widetilde\pi$，使得
$$P=\{\widetilde\pi(u):u\in\mathbb R^{N'},\ \widetilde L(u)\succeq0\},$$
并有某个 $u^*$ 使 $\widetilde L(u^*)\succ0$。

**证明。**
令 $V=\operatorname{span}\{M_1,\dots,M_N\}$，其维数为 $p\le s_r$，取基 $Q_1,\dots,Q_p$，写成
$$M_i=\sum_{\ell=1}^p b_{i\ell}Q_\ell.$$
也把输出写成 $\pi(z)=c+Cz$，并考虑联合线性映射
$$\Psi:z\longmapsto (u,v),\qquad u_\ell=\sum_i b_{i\ell}z_i,\quad v=Cz.$$
令 $Y=\operatorname{im}\Psi$。在 $Y$ 上定义
$$\widehat L(u,v)=M_0+\sum_\ell u_\ell Q_\ell,\qquad \widehat\pi(u,v)=c+v.$$
若 $z$ 原可行，则 $\Psi(z)$ 新可行且输出不变。反之，若 $(u,v)\in Y$ 使 $\widehat L(u,v)\succeq0$，由像的定义可取某个 $z$ 使 $\Psi(z)=(u,v)$；因为原铅笔只依赖 $u$，这个 $z$ 原可行，且输出也是 $c+v$。故两个影子完全相同。将 $Y$ 用其坐标重新参数化，变量维数为 $\dim Y\le p+2\le s_r+2$。这里保留 $v$ 是必要的：只在矩阵方向取右逆，可能丢失输出在矩阵核方向上的分量。

令
$$S=\{z:L(z)\succeq0\}.$$
取 $z^*\in S$ 使 $Z_0=L(z^*)$ 的秩在所有可行点中最大，记 $U=\operatorname{range}Z_0$，$\rho=\dim U$。对任意 $z\in S$，中点 $(z^*+z)/2$ 可行，故 $Z_0+L(z)=2L((z^*+z)/2)\succeq0$。若 $L(z)$ 的范围不含于 $U$，两个 PSD 矩阵之和的秩便严格大于 $\rho$，与最大性矛盾。因此 $\operatorname{range}L(z)\subset U$，即每个可行 $L(z)$ 都在 $U^\perp$ 上为零；特别地它保持 $U$，且 $Z_0|_U\succ0$。

下一步必须在**整个可行集仿射包**上压缩。取 $\operatorname{aff}S=z^*+W$，选取仿射参数化 $z=z^*+Tu$ ($u\in\mathbb R^{N'}$)。上述结论说明 $L(z^*)$ 以及所有差 $L(z)-L(z^*)$ ($z\in S$) 都支撑于 $U$。所以仿射包上的铅笔 $L(z^*+Tu)$ 的所有系数矩阵都支撑于 $U$。限制到 $U$ 后，对任意 $u\in\mathbb R^{N'}$，
$$L(z^*+Tu)\succeq0\quad\Longleftrightarrow\quad L(z^*+Tu)|_U\succeq0.$$
故压缩后的可行集与原仿射参数域中的可行集完全相同，输出 $\pi(z^*+Tu)$ 保持不变；在 $u=0$ 处限制矩阵正定。最后 $N'\le\dim(z^*+W)\le s_r+2$。
$\square$

**注意。**只取最大秩矩阵的左上块而不限制到 $\operatorname{aff}S$，通常会增加可行点。上述仿射包步骤是本归一化不可缺少的量词。

---

## 3. 用顶点与全部面证书刻画精确提升

设 $P$ 是全二维多边形，顶点为 $v_1,\dots,v_h$。其面内法向不等式写成
$$\ell_e(x)=a_e\cdot x+b_e\ge0\qquad(e=1,\dots,h),$$
并归一化为 $\min_{x\in P}\ell_e(x)=0$。所有这些数据均在 $F$ 中。

考虑归一化形式
$$L_\Theta(z)=M_0+\sum_{i=1}^Nz_iM_i,\qquad \pi_\Theta(z)=c+Bz,$$
阶为 $\rho\le r$，而未知实系数汇总为 $\Theta$。考虑以下三类条件。

1. **Slater：**存在 $z^*$ 使 $L_\Theta(z^*)\succ0$。
2. **顶点包含：**对每个 $j$，存在 $z^{(j)}$ 使
   $$\pi_\Theta(z^{(j)})=v_j,\qquad L_\Theta(z^{(j)})\succeq0.$$
3. **全部面对偶：**对每个 $e$，存在 $\Lambda_e\in\operatorname{Sym}_\rho$，$\Lambda_e\succeq0$，使作为 $z$ 的仿射函数恒有
   $$\ell_e(\pi_\Theta(z))=\langle\Lambda_e,L_\Theta(z)\rangle,\tag{3.1}$$
   其中 $\langle X,Y\rangle=\operatorname{tr}(XY)$。恒等式的比较只需要常数项和各 $z_i$ 的系数。

**引理 3.1。**若由原提升经引理 2.1 得到上述 $\Theta$，则三类条件都有实见证。反之，任意满足三类条件的 $\Theta$ 都给出 $P$ 的一个精确对称 PSD 影子，且满足 Slater 条件。

**证明。**
先证反向。记 $S_\Theta=\{z:L_\Theta(z)\succeq0\}$。顶点条件给出每个 $v_j\in\pi_\Theta(S_\Theta)$；由于谱形影子是凸集，$P=\operatorname{conv}\{v_j\}\subset\pi_\Theta(S_\Theta)$。反之，若 $z\in S_\Theta$，则 $\Lambda_eL_\Theta(z)$ 为两个 PSD 矩阵的乘积，迹非负，故 (3.1) 给出 $\ell_e(\pi_\Theta(z))\ge0$。全部面合在一起给出 $\pi_\Theta(z)\in P$。

再证由原精确提升必有面对偶。固定 $e$，考虑半定规划
$$\min_z\{\ell_e(\pi_\Theta(z)):L_\Theta(z)\succeq0\}.$$
其有限最优值为 $0$，且原问题有严格可行点。若写 $\ell_e(x)=a_e\cdot x+b_e$，$\pi_\Theta(z)=c+Bz$，则对偶变量 $\Lambda\succeq0$ 满足
$$\langle\Lambda,M_i\rangle=a_e\cdot B_i\quad(i=1,\dots,N),$$
对偶目标为
$$a_e\cdot c+b_e-\langle\Lambda,M_0\rangle.$$
严格原始可行和有限最优值给出 SDP 强对偶及对偶最优解；取 $\Lambda_e$ 为最优解，则对偶目标为 $0$，于是
$$\ell_e(\pi_\Theta(z))
 =\langle\Lambda_e,M_0\rangle+\sum_iz_i\langle\Lambda_e,M_i\rangle
 =\langle\Lambda_e,L_\Theta(z)\rangle.$$
强对偶也可直接由锥形式 Slater 分离定理证明，不需要原始可行集有界。顶点有条件由原精确投影直接成立。
$\square$

**PSD 的多项式编码。**实对称 $X\succeq0$ 当且仅当它的全部主子式均非负；$X\succ0$ 当且仅当 $X\succeq0$ 且 $\det X>0$。因此三类条件都是纯存在半代数公式。矩阵阶为 $\rho$ 时，主子式至多出现 $2^\rho-1$ 个，但个数不会影响引理 1.1、1.2 中的次数界。

---

## 4. 全局铅笔的公共域和逐系数次数

固定归一化后的变量维数上界 $N=s_r+2$。对每一个 $1\le\rho\le r$ **分别**建立 $\rho\times\rho$ 提升的参数集 $\mathcal T_\rho$；必要时常数项之外的仿射变量方向可用零系数补齐到 $N$。不把 $\rho$ 阶矩阵补零到 $r$ 阶，因为那样会失去所要求的正定 Slater 见证。任意情形下系数 $\Theta$ 的维数至多
$$t(r)=(N+1)(s_r+2)\le(s_r+3)(s_r+2)=O(r^4).\tag{4.1}$$
以下取 $\mathcal T=\bigcup_{\rho\le r}\mathcal T_\rho$（有限并），并在每个 $\mathcal T_\rho$ 内分别作同样的次数计算。

对 Slater、每个顶点和每个面分别使用引理 3.1 的纯存在编码：

- Slater 和顶点条件的存在块长至多 $N=s_r+2$；矩阵元关于 $(\Theta,z)$ 至多是二次的，主子式次数至多 $2r$。
- 面对偶条件的存在变量是 $\Lambda_e$，块长为 $s_\rho\le s_r$；PSD 主子式次数至多 $r$，而 (3.1) 的系数比较是二次方程。

所以所有多块存在公式的量词块长度均为 $O(r^2)$，最大多项式次数至多 $2r$。逐条应用引理 1.1，再取所有无量词公式的合取，得到原归一化精确提升参数集 $\mathcal T$ 的半代数描述：环境维数至多 $t(r)$，所有多项式系数在 $F$ 中，且次数不超过
$$\Delta(r)=(2r)^{O(r^2)}.\tag{4.2}$$
这里“逐条消元后再取交”的顺序不可颠倒：若先把 $2h+1$ 组存在变量全部收集成一个存在块，块长就会含 $h$，无法得到下面的 $h$-无关界。逐条消元之后，虽然产生很多输出多项式，其个数却不影响引理 1.2 的选点次数界。

原实系数提升经第 2、3 节保证 $\mathcal T\ne\varnothing$。对 $\mathcal T$ 应用引理 1.2，得到一个实根 $\alpha$ 和全部坐标均在 $E=F(\alpha)$ 中的 $\Theta\in\mathcal T$，并有
$$[E:F]
 =O(\Delta(r))^{t(r)}
 =\exp\!\bigl(O(r^6\log(2r))\bigr).
$$
这证明了下列定理。

**定理 4.1（归一化代数代表）。**
存在绝对常数 $C$，使第 0 节的多边形 $P$ 和阶至多 $r$ 的任意实系数对称 PSD 提升，都可替换为一个阶至多 $r$、变量维数至多 $s_r+2$ 的等价 Slater 提升，其全部铅笔及输出系数都在某个 $E=F(\alpha)$ 内，且
$$[E:F]\le D(r)=\exp(Cr^6\log(2r)).$$
每个系数 $c$ 的 $F$-极小多项式次数满足
$$\deg_F(c)\le[E:F]\le D(r).$$
若 $K\subset F$ 且 $[F:K]=\delta$，则
$$[E:K]\le\delta D(r),\qquad [K(c):K]\le\delta D(r).$$
故系数在固定 $K$ 的域自同构下的轨道大小也不超过 $\delta D(r)$。此说法对整个归一化表示的所有系数同时成立，因为这些系数都含于同一个 $E$。

**与原阶的精细关系。**以上计算也可把 $r$ 分为原阶和约化后阶 $\rho$ 分别追踪；统一写成 $r$ 只是较方便的上界。常数矩阵阶如 $r=1$ 可通过把 $\log(2r)$ 看作至少一个正常数来吸收。

---

## 5. 支撑见证：逐边控制与同时合成的区别

取定理 4.1 已选定的 $\Theta\in\mathcal T$，其系数在 $E$ 中。对任一指定顶点、指定面或 Slater 条件，见证公式现在是系数在 $E$ 中、不定元至多为 $N$ 或 $s_\rho$ 的半代数公式；多项式次数至多 $r$（$\Theta$ 已固定，不再把 $\Theta z$ 记作二次）。直接应用引理 1.2，无需再次量词消去，得到见证公共域 $E(\beta)$，满足
$$[E(\beta):E]\le D_1(r):=\exp(Cr^2\log(2r)).\tag{5.1}$$
增大绝对常数后，与 $[E:F]$ 相乘仍记成 $D(r)$ 的同阶形式。因此对**每一个单独的**顶点可行点、Slater 点或面对偶 $\Lambda_e$，其全部坐标可放在同一个扩域中，其相对 $F$ 的总次数及逐坐标 $F$-次数均至多
$$D(r)D_1(r)=\exp(O(r^6\log(2r))).$$
相对于 $K$ 再乘 $\delta=[F:K]$ 即可。

如果一定要所有 $h$ 个顶点、所有 $h$ 个面和一个 Slater 点的见证同时进入一个公共合成域，逐次加入 (5.1) 的 $\beta$ 只给出直接上界
$$D_{\mathrm{all}}\le D(r)\,D_1(r)^{2h+1}.\tag{5.2}$$
本文没有、也不声称有定理 4.1 那种完全去掉 $h$ 的“全部见证公共域”结论。**去掉 $h$ 的语句针对的是定义 LMI 的全局铅笔和输出系数，不是 $2h+1$ 组支撑见证的合成域。**这是后续使用次数桥时必须保持的量词区别。

---

## 6. 抛物线多边形 $K(A)$ 的接口

### 6.1 全部谱点和全部面

设不同谱值为 $\lambda_1<\cdots<\lambda_k$，并令 $v_j=(\lambda_j,\lambda_j^2)$。若 $k\ge3$，每个 $v_i$ 都是极点，因为仿射函数
$$q_i(x,y)=y-2\lambda_ix+\lambda_i^2$$
在任一 $v_j$ 上等于 $(\lambda_j-\lambda_i)^2\ge0$，且仅在 $i=j$ 时为零；所以 $q_i\ge0$ 在凸包上暴露且唯一暴露 $v_i$。

凸包的 $k$ 个面内法向不等式可以具体取为
$$g_i(x,y)=y-(\lambda_i+\lambda_{i+1})x+\lambda_i\lambda_{i+1}\ge0,
\qquad 1\le i<k,\tag{6.1}$$
以及闭合边
$$g_k(x,y)=(\lambda_1+\lambda_k)x-\lambda_1\lambda_k-y\ge0.\tag{6.2}$$
事实上
$$g_i(v_j)=(\lambda_j-\lambda_i)(\lambda_j-\lambda_{i+1})\ge0,$$
因为 $j$ 不在两个相邻下标 $i,i+1$ 之间；而
$$g_k(v_j)=-(\lambda_j-\lambda_1)(\lambda_j-\lambda_k)\ge0.$$
它们分别只在相应相邻顶点对上同时为零，故正是凸包的 $k$ 个面。特别地，定理 4.1 使用的是全谱有序相邻边 (6.1) 加闭合边 (6.2)，并非先在若干 Hamming 切片内取凸包再取切片凸包的并。

### 6.2 谱分裂域和总次数

设实域 $K_0$ 含 Hermitian 矩阵 $A$ 的输入系数（Hermitian 情形可取实、虚部生成的实域），$m_A(T)\in K_0[T]$ 是 $A$ 的极小多项式，$\deg m_A=k$。令
$$F=K_0(\lambda_1,\dots,\lambda_k),$$
这是 $m_A$ 的分裂域，故
$$\delta:=[F:K_0]\le k!.$$
定理 4.1 立即给出：若此 $K(A)$ 有一个阶至多 $r$ 的任意实系数提升，则存在同阶归一化提升，其全局系数域满足
$$[E:K_0]\le k!\,D(r),\qquad
\log[E:K_0]\le k\log k+O(r^6\log(2r)).\tag{6.3}$$
每一个全局系数的 $K_0$-次数或共轭轨道大小也有相同上界。逐一支撑见证再附加 $D_1(r)$ 因子。

当 $K_0=\mathbb Q$ 时这就是通常的总代数域次数；当 $A$ 含任意实系数时，(6.3) 保持为相对于输入实域的陈述，不额外假定输入代数。量子位维数只通过 $k\le2^n$ 出现；5-局域性在上述一般定理中尚未使用。

### 6.3 与对角单纯形提升的分工

任何 $k$ 顶点抛物线多边形都有如下的 $F$ 系数、阶 $k$ 的 Slater 提升。令 $w_i\ge0$，$w_k=1-\sum_{i<k}w_i$，取独立变量 $w_1,\dots,w_{k-1}$ 和
$$L=\operatorname{diag}(w_1,\dots,w_k),\qquad
\pi(w)=v_k+\sum_{i<k}w_i(v_i-v_k).$$
这就是单纯形到 $P$ 的仿射像，且在 $w_i=1/k$ 时有 $L\succ0$。因此，定理 4.1 在 $r\ge k$ 时不会给出新的尺寸结论；其非平凡内容是把**每一个任意实系数阶 $r$ 提升**（尤其在 $r<k$ 时）归一化到公共代数域，并给出不依赖 $k$ 的 $E/F$ 次数界。不要把阶 $k$ 的简单构造误称为本文的新上界。

---

## 7. 对主问题的严格限制

1. **去掉 $k$ 的只是 $E/F$。**谱分裂域因子 $\delta$（最坏可以直接用 $k!$）仍在 (6.3) 中。因此若假设 $r=2^{o(n)}$ 并把 $k=2^n$ 代入，(6.3) 的最坏 $k\log k$ 项仍达到 $O(n2^n)$。这并不给出主问题所需的矛盾。
2. **谱端点已经属于 $F$。**一般 LMI 端点可具有高的 $K_0$-代数次数，与本定理不冲突；在 $K(A)$ 中，端点 $(\lambda_i,\lambda_i^2)$ 在 $F$ 上次数为一。高谱单值群造成的 $F/K_0$ 次数不能直接经上述归一化变成 $r$ 的下界。
3. **共同的支撑见证域是另一量词。**只有逐边结论和 (5.2) 的合成上界。若要在一个固定小域中对所有边做 Gram/正项操作，必须另证选择性下降或共享极小多项式，不能引用定理 4.1 代替。
4. **仍需真正使用 5-局域或二阶矩结构。**第 2–5 节对所有一般多边形一样工作，没有给任何面数或矩阵阶下界。

所以，把本桥用于次数下界时，首个尚未补齐的步骤是：在约化后的提升中找到一个**不预先含于 $F$ 的、谱单值群又必须非平凡作用其上的共享坐标或临界多项式**，并证明其 $F$-次数下界超过 $D(r)$，或构造相应的下降障碍。仅计算 $[F:K_0]$ 或逐根 $\lambda_i$ 的次数，量词上不足以限制当前归一化提升的阶 $r$。

---

## 参考文献（所用精确形式）

- [BPR96] S. Basu, R. Pollack, M.-F. Roy, *On the combinatorial and algebraic complexity of quantifier elimination*, J. ACM 43 (1996), 1002–1045。输出多项式次数不依赖输入多项式个数；单块为 $d^{O(m)}$。
- [BPR06] S. Basu, R. Pollack, M.-F. Roy, *Algorithms in Real Algebraic Geometry*, 2nd ed., Springer, 2006，Algorithm 13.2 (Sampling)。
- [BR18] S. Basu, M.-F. Roy, *Quantitative Curve Selection Lemma*, arXiv:1803.00505。其 Theorem 5 的证明明确列出 Sampling 输出的实一元表示及次数 $d'=O(d)^k$。https://arxiv.org/abs/1803.00505
- [H17] §37.1（量词消去定理；§37.6 为算法综述），*Computational and Quantitative Real Algebraic Geometry*, Handbook of Discrete and Computational Geometry 修订稿，pp. 972–973，列出 BPR 量词消去的输出次数 $d^{\prod_iO(k_i)}$。http://www.csun.edu/~ctoth/Handbook/chap37.pdf

本证明没有调用数值计算；所有有限矩阵和多项式编码均按上述精确符号形式处理。
