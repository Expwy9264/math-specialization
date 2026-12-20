# M75｜M71 独立逐行审计与量词范围修正

## 审计结论

按原文 (1.1) 的精确定义——一个实对称仿射铅笔，$r$ 为该块的矩阵阶——**定理 4.1 及其第 5、6 节的限量结论通过审计**。我未发现数学缺口或反例。特别是：归一化保持同一投影、阶不增并产生严格可行点；顶点原像和逐面 SDP 对偶共同刻画精确提升；各存在条件分别 QE 后再取交，面数 $h$ 不进入块长、输出次数或 Sampling 环境维数；BPR 文献足以给出所述主扩域及单支撑扩域次数。

有两处文字范围应在整合时注明，但不推翻精确定理。

1. **引文节号小误。** H17 的 QE 输出次数在 pp. 972–973 的 §37.1 “Quantifier elimination problem”，不是文末所写的 §37.6；§37.6 是算法综述。页码和公式正确。
2. **多块约定的范围。** 若一开始把若干原有 PSD 约束拼成块对角矩阵，则 (1.1) 的 $r$ 是拼块后的**总阶**。不能把“任意 PSD 因子结构”读成：块数不受限时仍以各块最大阶代替总阶，却不改变后续界。第 35 行关于输出等式块的说法正确：看最大因子阶时新增块阶固定为 2，看总阶时加 4。主问题本身就是一个 LMI，定理 4.1 也以单个 (1.1) 为假设，故这里只是使用范围澄清。

以下逐段记录独立核对。

---

## 1. 两个实代数几何黑箱

### 1.1 单存在块 QE

H17 pp. 972–973 对自由变量 $x^{[0]}$ 和量词块 $x^{[i]}$（块长 $k_i$）给出的输出多项式总次数为

$$d^{\prod_{i>0}O(k_i)}.$$

输入多项式数 $s$ 和自由变量维数 $k_0$ 进入组合复杂度，却不进入这个次数指数。因此单块公式 $\exists z\,\Phi(\theta,z)$ 的输出可放在 $F[\theta]$ 中且次数为 $d^{O(m)}$，$m=\dim z$。运算和符号判定只使用系数域，故没有隐藏代数扩张。

应用时的关键是：每个 Slater、顶点、面条件各自只有一个存在块，并未先把 $h$ 组变量合并。

### 1.2 Sampling 的公共实一元表示

Basu–Roy, *Quantitative Curve Selection Lemma*, arXiv:1803.00505，Definition 1 允许由 $P>0,P<0,P=0$ 的**任意布尔组合**定义 $P$-半代数集；Definition 2 精确定义公共表示

$$x_i=\frac{g_i(\alpha)}{g_0(\alpha)},\qquad g_0(\alpha)\ne0.$$

其 Theorem 5 的证明明确写道：先调用 [BPR06, Algorithm 13.2 (Sampling)]，得到与每个半代数连通分量相交的点集，实一元表示次数为 $d'=O(d)^k$。所以这是所需的可计算公共一元表示；对非空 $S$，至少一个采样点落在 $S$ 内。多项式数 $s$ 影响数量和运算量，不影响 $d'$。

若输出 $f$ 可约，取被选实根 $\alpha$ 的极小多项式 $\mu_\alpha$，则 $\deg\mu_\alpha\leq\deg f$。所有坐标仍属于 $F(\alpha)$，故引理 1.2 的域次数结论成立，无需假定 $f$ 不可约。

---

## 2. 引理 2.1：方向压缩、最大秩、仿射包

### 2.1 联合方向压缩

由 $M_i=\sum_\ell b_{i\ell}Q_\ell$，取 $u_\ell=\sum_i b_{i\ell}z_i$、$v=Cz$、$Y=\operatorname{im}\Psi$。

- 原可行点映到 $Y$ 中，满足 $\widehat L\succeq0$ 且输出不变。
- 反之，$Y$ 中若 $\widehat L(u,v)\succeq0$，任选 $\Psi(z)=(u,v)$；原铅笔只依赖 $u$，所以 $z$ 原可行，且 $Cz=v$。

故两个影子逐点相等，而非只有相同矩阵方向。保留 $v=Cz$ 正确且必要，$\dim Y\leq s_r+2$。

### 2.2 最大秩支撑

在 $S=\{z:L(z)\succeq0\}$ 取最大秩点 $z^*$，令 $Z_0=L(z^*)$、$U=\operatorname{range}Z_0$。对任意 $z\in S$，中点可行，且对 PSD 矩阵

$$\operatorname{range}(Z_0+L(z))=\operatorname{range}Z_0+\operatorname{range}L(z)$$

（其核是两个核的交）。若 $\operatorname{range}L(z)\nsubseteq U$，中点可行秩严格超过最大秩，矛盾。故所有可行 $L(z)$ 的像均含于 $U$，且 $Z_0|_U\succ0$。这里不需要通用点或概率论证。

### 2.3 全仿射包限制

令 $\operatorname{aff}S=z^*+W$。$W$ 由可行差 $z-z^*$ 张成，而所有相应 $L(z)-L(z^*)$ 支撑于 $U$；常数矩阵 $L(z^*)$ 也支撑于 $U$。因此参数化 $z=z^*+Tu$ 后，**整个仿射包上的**常数项和方向矩阵都支撑于 $U$。补空间块为零，故对每个 $u$

$$L(z^*+Tu)\succeq0\iff L(z^*+Tu)|_U\succeq0.$$

因此不引入仿射包外的新可行点，输出保持原样，$u=0$ 给严格正定点。阶为 $\rho\leq r$，变量数不超过 $s_r+2$。原文没有漏掉“只取最大秩块会使影子变大”的问题。

---

## 3. 引理 3.1：精确提升的证书等价

### 3.1 从证书到提升

顶点证书给 $v_j\in\pi_\Theta(S_\Theta)$。谱形影子为凸集，故 $P=\operatorname{conv}\{v_j\}\subseteq\pi_\Theta(S_\Theta)$。

对任意 $z\in S_\Theta$ 和每个面，$\Lambda_e,L_\Theta(z)\succeq0$ 给 $\operatorname{tr}(\Lambda_eL_\Theta(z))\geq0$。由 (3.1)，所有面内法向不等式成立，故反包含也成立。全部面已足够，无需所有支撑方向。

### 3.2 从提升到面对偶：符号与强对偶

固定面 $e$，原始问题为

$$\min_z\{a_e\cdot(c+Bz)+b_e:L_\Theta(z)\succeq0\}.$$

精确提升和 $\min_P\ell_e=0$ 使最优值为 0；归一化给原始 Slater 点。取 Lagrangian 为“目标减去 $\operatorname{tr}(\Lambda L)$”，$\Lambda\succeq0$，则对偶约束和目标恰为

$$\langle\Lambda,M_i\rangle=a_e\cdot B_i,\qquad
\max\{a_e\cdot c+b_e-\langle\Lambda,M_0\rangle\}.$$

原始 Slater 加有限最优值确保零对偶间隙和**对偶最优解达到**，不要求原始可行集有界。最优对偶目标为 0 后，常数项和各 $z_i$ 系数一致，得到恒等式而非只在可行集上成立。面对偶存在性及符号均正确。

### 3.3 半代数编码及次数

全部主子式非负等价于实对称矩阵 PSD；PSD 加 $\det>0$ 等价于严格正定。未知矩阵元关于 $(\Theta,z)$ 至多二次，一个 $j\times j$ 主子式至多 $2j$ 次，故有上界 $2r$。面对偶中 $\Lambda_e$ 的主子式至多 $r$ 次，(3.1) 的系数比较关于 $(\Theta,\Lambda_e)$ 为二次。原子个数不进入两个黑箱的次数界。

---

## 4. 全局系数的完整量词与渐近计算

固定 $\rho$ 和变量数上界 $N=s_r+2$，以零系数方向补齐不改变提升或 Slater 条件。$\Theta$ 包括常数及方向矩阵上三角坐标、输出常数和线性部分，故环境维数可取

$$t(r)=(N+1)(s_r+2)=O(r^4).$$

不把 $\rho$ 阶矩阵补零为 $r$ 阶是必要的，因为补零后没有严格正定点；按每个 $\rho\leq r$ 分开再取有限并则没有该问题。

精确定义

$$\mathcal T_\rho=\{\Theta:\operatorname{Slat}_\rho(\Theta)
 \land\bigwedge_{j=1}^hV_{\rho,j}(\Theta)
 \land\bigwedge_{e=1}^hF_{\rho,e}(\Theta)\},$$

其中

$$\begin{aligned}
\operatorname{Slat}_\rho(\Theta)&=\exists z^*\,[L_\Theta(z^*)\succ0],\\
V_{\rho,j}(\Theta)&=\exists z^{(j)}\,[\pi_\Theta(z^{(j)})=v_j\land L_\Theta(z^{(j)})\succeq0],\\
F_{\rho,e}(\Theta)&=\exists\Lambda_e\succeq0\;\forall z\,
 [\ell_e(\pi_\Theta(z))-\langle\Lambda_e,L_\Theta(z)\rangle=0].
\end{aligned}$$

最后的 $\forall z$ 是仿射多项式恒等式，已由有限个系数比较式消去，不是额外量词块。分别 QE：Slater/顶点的块长至多 $N=O(r^2)$；面的块长 $s_\rho=O(r^2)$；输入次数至多 $2r$。每条输出次数至多 $\Delta=(2r)^{O(r^2)}$。

QE 以后才取 $2h+1$ 个条件的交，所以 $h$ 只增加多项式数，不增加 $\Delta$、自由变量维数或 Sampling 块长。取 $\mathcal T=\bigcup_{\rho\leq r}\mathcal T_\rho$ 也不改变这些界。第 2、3 节保证其非空。

对该参数集一次 Sampling，选出**同一个** $\Theta$，同时满足全部顶点、全部面及 Slater 条件，而非逐面换铅笔。次数为

$$\log[E:F]
 \leq t(r)(O(1)+\log\Delta)
 =O(r^4)O(r^2\log(2r))
 =O(r^6\log(2r)).$$

所有系数共用 $E=F(\alpha)$，故每个系数的 $F$-次数不超过 $[E:F]$。若 $K\subset F$ 且 $[F:K]=\delta<\infty$，塔公式给 $[E:K]\leq\delta D(r)$；每个 $c\in E$ 也有 $[K(c):K]\leq[E:K]$。特征零下的共轭轨道大小同样受控。

---

## 5. 单支撑与全体支撑不可混用

在 $\Theta$ 固定、系数属于 $E$ 后：

- 顶点或 Slater 见证变量至多 $N=O(r^2)$，PSD 编码至多 $r$ 次；
- 面对偶变量至多 $s_\rho=O(r^2)$，$\Lambda_e$ 的主子式至多 $r$ 次，系数比较已变为关于 $\Lambda_e$ 的线性式。

对任一指定见证直接 Sampling，无需再次 QE，得

$$[E(\beta):E]=O(r)^{O(r^2)}=\exp(O(r^2\log(2r))).$$

与主扩域相乘仍吸收在 $\exp(O(r^6\log(2r)))$ 中。

若逐一处理 $h$ 个顶点、$h$ 个面和一个 Slater 点，逐次塔扩张只给

$$[E_{\rm all}:F]\leq D(r)D_1(r)^{2h+1}.$$

每一步都在已经扩大了的基域上使用同一 Sampling 界，因此乘积合法。原文只称此为直接上界，没有声称 $h$ 可从“全部见证公共域”中删去，也没有声称所有 $\Lambda_e$ 与全局铅笔必在同一 $h$-无关域中。此量词通过。

---

## 6. $K(A)$ 接口与域因子

令 $\lambda_1<\cdots<\lambda_k$、$v_j=(\lambda_j,\lambda_j^2)$、$k\geq3$。

$q_i(x,y)=y-2\lambda_ix+\lambda_i^2$ 在 $v_j$ 上为 $(\lambda_j-\lambda_i)^2$，故每个谱点为极点。对 $i<k$，

$$g_i(v_j)=(\lambda_j-\lambda_i)(\lambda_j-\lambda_{i+1}),$$

恰在该边两个端点同时为零，并在其余顶点严格为正；闭合边满足

$$g_k(v_j)=-(\lambda_j-\lambda_1)(\lambda_j-\lambda_k)\geq0.$$

故全部 $k$ 个面恰好是全谱相邻下边加首尾上边，并非 Hamming 切片替代品。其系数均在 $F=K_0(\lambda_1,\ldots,\lambda_k)$ 中。

Hermitian 矩阵的谱极小多项式次数等于不同特征值数 $k$，其系数可取在输入实虚部生成的 $K_0$ 中。逐根添加显示 $[F:K_0]\leq k!$，所以

$$[E:K_0]\leq k!D(r),\qquad
 \log[E:K_0]\leq k\log k+O(r^6\log(2r)).$$

这里没有删去 $\delta$，也没有把已属于 $F$ 的顶点误当成相对 $F$ 的高次数。第 6.3 节对角单纯形构造也正确：$w_i=1/k$ 给全正因变量，阶为 $k$，系数在 $F$；它只是说明 $r\geq k$ 时归一化界不是新尺寸上界。

---

## 7. 对主问题的最终限制（审计认可）

M71 不提供 $R_n$ 或 $B_n$ 的新渐近界：

- 去掉面数的是归一化后的 $E/F$，而 $[F:K_0]$ 仍在；
- 已证明的是全局铅笔和输出系数共域，不是所有支撑见证共域；
- 没有产生必须被谱单值群非平凡作用且不属于 $F$ 的共享坐标；
- 第 2–5 节适用于一般全二维多边形，尚未使用 5-局域性。

因此将其升级为 $R_n=2^{\Omega(n)}$ 或反向尺寸上界都不合法，主问题仍开放。

## 文献核查链接

- Basu–Roy, *Quantitative Curve Selection Lemma*, arXiv:1803.00505，Definitions 1–2、Theorem 5 的证明：<https://arxiv.org/abs/1803.00505>。
- Basu–Mishra, *Computational and Quantitative Real Algebraic Geometry*, pp. 972–973 的 QE 输出次数：<http://www.csun.edu/~ctoth/Handbook/chap37.pdf>。

审计没有把其他成员的核查记录作为证明依据；上述几何、对偶、量词和域计算均重新逐步检查。
