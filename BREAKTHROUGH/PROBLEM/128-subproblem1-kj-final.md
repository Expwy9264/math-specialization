# 题 1 的统一闭合定理：任意 Hermitian 元组、退化仿射包与完整尺寸剖面

本文回答 MATH-PROBLEM §4(1)。维数始终记为 $D\ge1$，输出维数记为 $d=r+1$，输入是任意的 $A_0,\ldots,A_r\in\mathcal H_D$。所有 LMI 都是题面所允许的**一个实对称**仿射铅笔；复 Hermitian 阶数不冒充实阶数。尺寸 $(s,m)$ 按分量取偏序，因为最小阶和最少辅助变量不一定能同时达到。

## 1. 仿射包和内蕴坐标

写
\[
F(H)=(\operatorname{Tr}HA_j)_{j=0}^r,\qquad
 a=F(I/D),\qquad B_j=A_j-a_jI.
\]
则 $B_j$ 无迹，且
\[
 E:=F(\{H=H^*:\operatorname{Tr}H=0\}),\qquad
 q:=\dim E=\dim\operatorname{span}\{B_j\},\qquad c:=d-q .
\]
由于 $I/D$ 在迹一 Hermitian 仿射空间中是内点，$K_J$ 的仿射包正是 $a+E$，且 $a\in\operatorname{ri}K_J$。特别地，任意线性依赖、重复观测量和 $q=0$ 均已包括，无需对 $r$ 或 $D$ 作一般位置假设。

在 $E$ 上任意取可逆线性坐标，把 $K_J-a$ 写成 $K\subset\mathbb R^q$，于是 $0\in\operatorname{int}K$。可取无迹 Hermitian $C_1,\ldots,C_q$ 使
\[
 h_K(v)=\lambda_{\max}(C(v)),\qquad C(v):=\sum_{i=1}^qv_iC_i,
\]
从而有已知铅笔表示的极体
\[
 K^\circ=\{v\in\mathbb R^q:I_D-C(v)\succeq0\}. \tag{1}
\]
再取纯态像集 $X=\{z(xx^*):\|x\|=1\}\subset K$，其中 $z(H)$ 是上述内蕴坐标；则 $K=\operatorname{conv}X$。环境的 $c$ 个坐标只是线性等式，其精确代价将在第 4 节计算。

## 2. 谱体性的二阶矩充要条件

对 $k\ge1$，称
\[
 \mathcal S_k^{\mathbb R}:=\{Y\in\mathbb S_+^k:\operatorname{Tr}Y=1\}
\]
为 $k$ 阶实矩阵态空间。谱分解给出
\[
 \mathcal S_k^{\mathbb R}
 =\operatorname{conv}\{uu^T:u\in\mathbb R^k,\ \|u\|=1\}. \tag{2}
\]
这就是次数二的矩截断：$Y$ 是球面上概率分布的二阶矩矩阵；$\operatorname{rank}Y=1$ 恰是单原子的平坦情形。

### 定理 A（任意 $q\ge1$ 的直接谱体判据）

$K$ 有阶数至多 $k$ 的直接实 LMI，当且仅当存在 $Q_1,\ldots,Q_q\in\mathbb S^k$，使得线性映射
\[
 \Phi(Y)=(\operatorname{Tr}Q_1Y,\ldots,\operatorname{Tr}Q_qY)
\]
满足
\[
 \boxed{\qquad K^\circ=\Phi(\mathcal S_k^{\mathbb R}).\qquad} \tag{3}
\]
此时一个所求铅笔就是
\[
 \boxed{\qquad K=\{z:I_k-\textstyle\sum_{i=1}^qz_iQ_i\succeq0\}.\qquad} \tag{4}
\]
因此内蕴直接最小阶 $k_{\rm dir}$ 是使 (3) 可解的最小 $k$；若所有 $k$ 均不可解，则 $K$ 不是谱体。原环境中的直接最小阶为 $\sigma_c(k_{\rm dir})$（$\sigma_c$ 见 (9)），非谱体时记为 $+\infty$。

**证明。** 若 (4) 成立，令 $b(u)=(u^TQ_iu)_i$。双极定理和单位球面上的 Rayleigh 商给出
\[
 K^\circ=\operatorname{conv}b(S^{k-1})
       =\Phi(\mathcal S_k^{\mathbb R}),
\]
末一等号用 (2)。反之，若 (3) 成立，则对任意 $z$，条件 $z\in K=(K^\circ)^\circ$ 等价于
\[
 1-z\cdot\Phi(Y)\ge0\qquad(Y\in\mathcal S_k^{\mathbb R}).
\]
左边关于 $Y$ 仿射，故只需在 (2) 的极点 $Y=uu^T$ 上检查；这又等价于
\[
 u^T(I_k-\textstyle\sum_i z_iQ_i)u\ge0
 \qquad(\|u\|=1),
\]
即 (4)。阶数不足时可以补正的常数标量块，故“至多 $k$”没有区别。证毕。

### 固定 $k$ 的显式实代数形式

条件 (3) 不需要先枚举极面。它等价于下面两个半代数条件：
\[
\begin{aligned}
&Y\succeq0,\ \operatorname{Tr}Y=1
 \ \Longrightarrow\ I_D-C(\Phi(Y))\succeq0,\\
&I_D-C(v)\succeq0
 \ \Longrightarrow\ \exists Y\succeq0,\quad
 \operatorname{Tr}Y=1,\quad \Phi(Y)=v .
\end{aligned}\tag{5}
\]
第一行是 $\Phi(\mathcal S_k^{\mathbb R})\subseteq K^\circ$（对全部 $Y$），第二行是反向包含（对全部 $v$）。PSD 可展开为全部主子式非负，复数条目拆成实虚部，所以固定 $D,d,k$ 后，(5) 是 $Q_i$ 和输入条目上的有限一阶实闭域公式，可量词消元为有限多项式符号条件。找出 $Q_i$ 后，(4) 是显式 LMI，而不是只说某个集合仍是半代数集。

矩语言还给出与球面覆盖完全等价的实用形式：写 $b_i(u)=u^TQ_iu$，则 (3) 等价于
\[
 \|u\|^2I_D-C(b(u))\succeq0\quad(u\in\mathbb R^k),
\]
以及每个 $v\in\operatorname{ext}K^\circ$ 都有 $\|u\|=1$ 使 $b(u)=v$。前者说球面像在 $K^\circ$ 内，后者说凸包覆盖整个 $K^\circ$。秩一矩矩阵正好给出后者的平坦见证。

**终止性的准确含义。** 对每一个固定 $k$，(5) 都是有限判据；(3) 是无辅助表示的充要条件。$q=2$ 时下一节会消去对 $k$ 的搜索。对 $q\ge3$，本文不虚构一个尚未证明的统一截断阶；但“最小可行 $k$，不存在则为无穷”已经完整刻画谱体性和最小直接阶。允许辅助变量时则有自然阶数上界，最小化是终止的，见第 4–5 节。

## 3. 低仿射维的完整分类

### 3.1 $q=0$：环境点

$K_J=\{a\}$。若 $d>0$，其精确最小尺寸为
\[
 \boxed{\quad(s,m)=(\sigma_d(0),0),\qquad
 \sigma_d(0)=\min\{s:s(s+1)/2\ge d+1\}.\quad} \tag{6}
\]
构造和下界都是第 4 节环境等式定理的 $k=0$ 特例。特别地，一维环境中的一个点也须二阶，例如
\[
 \begin{pmatrix}x-a&0\\0&a-x\end{pmatrix}\succeq0 .
\]

### 3.2 $q=1$：线段

内蕴 $K$ 必为 $[\alpha,\beta]$，$\alpha<\beta$。直接铅笔
\[
 \operatorname{diag}(z-\alpha,\beta-z)\succeq0
\]
给出 $(2,0)$。一阶标量不等式即使带任意辅助变量，其投影也只能为空、全直线或射线，不能是有界非退化线段；故即使允许提升，内蕴最小阶也是 $2$。在原环境中的直接最小阶是 $\sigma_c(2)$，辅助数仍为 $0$，其中 $\sigma_c$ 由下文 (9) 定义。

### 3.3 $q=2$：无需搜索阶数

令 $p$ 为 $\partial K$ 的最小无重因子实多项式，即边界各余维一实 Zariski 闭包分量的方程之积，并以 $p(0)=1$ 归一。它可由 $K$ 的半代数定义经量词消元和因式分解取得。则 $K$ 是谱体，当且仅当
\[
 p(z)\ne0\quad(z\in\operatorname{int}K), \tag{7a}
\]
且
\[
 p(tw)\text{ 的全部复根均为实根}\qquad(w\in\mathbb R^2). \tag{7b}
\]
若成立，内蕴直接最小阶**恰为 $\deg p$**，原环境中的直接最小阶为 $\sigma_c(\deg p)$。

同法对任意 $q\ge1$ 定义边界的 $p$ 后，阶数至多 $k$ 的直接表示等价于存在 $Q_i\in\mathbb S^k$ 使
\[
 p\mid f,\qquad f:=\det(I_k-\textstyle\sum_i z_iQ_i),
 \qquad f(z)\ne0\ (z\in\operatorname{int}K). \tag{8}
\]
必要性：在内点作公共支撑压缩和合同后可设常数项为 $I_k$；$f$ 在内点非零，而 $p$ 在每个边界点都为零。充分性：从原点出发，$f$ 在内蕴内部没有零点，故整个 $K$ 位于正半定分量；若同一凸可行集还含外点，连接原点的线段在第一次到达 $\partial K$ 时就已奇异，不可能继续保持半正定到外点。故可行集恰为 $K$，并有 $k\ge\deg p$。

当 $q=2$，(7) 说明 $p$ 关于 $(1,0,0)$ 的齐次化是双曲多项式。[Helton–Vinnikov 定理（Hanselka 所述 Theorem 1）](https://arxiv.org/html/1411.1661v1#thmctr1) 给出 $\deg p$ 阶实对称定号线性行列式表示，代入齐次变量为 $1$ 即得 (8)。该定理不需要光滑性假设。反向由 (8) 立即得到 (7)。这覆盖了奇异边界、低次因子和行列式含额外因子等情形；不能擅自把 (8) 改成 $f=p$。

## 4. 允许辅助变量：完整可行尺寸集和 Pareto 最小对

### 4.1 环境等式的精确代价

对 $k\ge0$ 定义
\[
 T_k=k(k+1)/2,\qquad
 \sigma_c(k)=\begin{cases}
 k,&c=0,\\[2pt]
 \min\{s:T_s\ge T_k+c+1\},&c>0.
 \end{cases}\tag{9}
\]
内蕴零维点使用 $k=0$。则原环境中的 $K_J$ 有尺寸不超过 $(s,m)$，当且仅当存在 $k$ 使内蕴 $K$ 有尺寸不超过 $(k,m)$ 且 $\sigma_c(k)\le s$。

**构造。** 把内蕴 $k$ 阶块放在 $s$ 阶矩阵左上角，用剩余对称位置的 $c$ 个独立线性式放入环境坐标，并令右下块迹为零。半正定迫使右下块及其交叉块为零，从而强制所有额外坐标为零。可用位置数恰为 $T_s-T_k-1$。

**下界。** 取所有可行矩阵中秩最大者，设其公共支撑维数为 $k$。把对称矩阵空间商去该支撑上的对称矩阵空间。仿射消去辅助变量后得到内蕴表示。若 $c>0$，环境坐标在商空间中的线性部分必须单射，且不能满射：否则可从最大秩可行点沿相应方向微动，分别得到非零环境坐标或更大的秩。因此 $c\le T_s-T_k-1$。证毕。

### 4.2 逐阶最少辅助变量

设 $q>0$，取 $V=\operatorname{ext}K^\circ$（取 $\partial K^\circ$ 也可以），定义松弛函数
\[
 S(x,v)=1-v^Tx\qquad(x\in X,\ v\in V).
\]
对每个 $k$，考察所有实 PSD 分解
\[
 U_x,W_v\in\mathbb S_+^k,\qquad
 \operatorname{Tr}(U_xW_v)=S(x,v)
 \quad(x\in X,\ v\in V), \tag{10}
\]
并定义
\[
 b_K(k)=\min_{(10)}\left(
 \dim\operatorname{span}_{\mathbb R}\{U_x:x\in X\}-q-1\right),
\]
无分解时记 $b_K(k)=+\infty$。补零说明 $b_K(k+1)\le b_K(k)$。

**定理 B（完整尺寸剖面）。** 原环境中尺寸 $(s,m)$ 可行，当且仅当
\[
 \boxed{\qquad \exists k\ge1:\qquad
 \sigma_c(k)\le s,\qquad b_K(k)\le m.\qquad} \tag{11}
\]
而且 $0\le b_K(k)\le T_k-q-1$（当有限时）。因此若
\[
 k_*=\min\{k:b_K(k)<\infty\},\qquad
 \kappa(s)=\max\{k:\sigma_c(k)\le s\},
\]
并约定空集时 $\kappa(s)=-\infty$，则最小可能矩阵阶及每个给定阶的最少辅助数为
\[
 \boxed{\quad s_{\min}=\sigma_c(k_*),\qquad
 m_{\min}(s)=\begin{cases}
 b_K(\kappa(s)),&\kappa(s)\ge k_*,\\
 +\infty,&\text{否则}.
 \end{cases}\quad} \tag{12}
\]
全体 Pareto 最小对就是阶梯映射
\[
 k\longmapsto(\sigma_c(k),b_K(k))
\]
的未被分量偏序支配的点。由于 $b_K$ 是非负整数值不增函数，$\lim_{k\to\infty}b_K(k)$ 在有限步后达到，故全局最少辅助变量也存在；但最小全局辅助数和最小阶可以要求不同的 $k$，不能统称为唯一“最小对”。

**必要性。** 由 4.1 可先压缩到公共支撑、作线性消元，得到具有严格可行点的内蕴铅笔
\[
 L(z,y)=C+\sum_i z_iH_i+\sum_j y_jB_j .
\]
对每个 $x\in X$ 取一个可行 $U_x=L(x,y_x)$。对每个 $v\in V$，在 $K$ 上最大化 $v^Tz$ 的最优值为 $1$；严格可行和有限最优值允许使用 SDP 强对偶，得到 $W_v\succeq0$ 满足
\[
 \langle C,W_v\rangle=1,\quad
 \langle H_i,W_v\rangle=-v_i,\quad
 \langle B_j,W_v\rangle=0.
\]
于是 (10) 成立，且左因子张成维数至多 $1+q+m$。

**充分性。** 在 $\mathcal U=\operatorname{span}\{U_x\}$ 上定义 $P(U_x)=(1,x)$。若 $\sum_xa_xU_x=0$（有限和），与所有 $W_v$ 配对得 $\sum_xa_x(1-v^Tx)=0$；$V$ 仿射张成全空间，故 $\sum a_x=0$ 且 $\sum a_xx=0$。所以 $P$ 良定义；$X$ 的仿射张成性又给出满射。取线性右逆 $R$ 和 $\ker P$ 的基 $B_1,\ldots,B_b$，则
\[
 R(1,z)+\sum_{j=1}^by_jB_j\succeq0 \tag{13}
\]
就是所求表示：$X$ 中每个点有原像，故 $K$ 被包含；反之任何可行矩阵与 $W_v$ 配对都是非负数，恰给 $1-v^Tz\ge0$，故 $z\in K$。这里 $b=\dim\mathcal U-q-1$。结合 4.1 即得 (11)–(12)。证毕。

### 4.3 无限指标集的有限证书及紧性细节

对固定 $(k,m)$，条件 $b_K(k)\le m$ 等价于：$X\times V$ 的每个有限子集都有满足 (10) 且左跨度至多 $q+1+m$ 的分解。必要性显然。充分性证明中必须按以下顺序归一化，避免对可能无界的无限左因子集合直接取最大行列式。

对一个有限子分解，只取其中实际出现的有限个 $U_x$。先把两侧压缩到这些左因子的共同支撑，设维数 $\ell\le k$；$\ell=0$ 是平凡情形。在这有限个左因子的紧凸包上取行列式最大点 $G$。它们的平均在共同支撑上正定，故 $G\succ0$。作互逆合同
\[
 U_x'=G^{-1/2}U_xG^{-1/2},\qquad W_v'=G^{1/2}W_vG^{1/2}.
\]
对 $\log\det$ 在 $G$ 处作向任一左因子的单侧导数，得 $\operatorname{Tr}U_x'\le\ell\le k$。另一方面，$G$ 是这些左因子的凸组合，故若 $M=\max_{K\times K^\circ}S$，则
\[
 \operatorname{Tr}W_v'=\operatorname{Tr}GW_v\le M .
\]
合同不改变左跨度。于是每个有限子问题都可在一组固定紧集内求解。所有配对等式和“任意 $q+2+m$ 个左因子线性相关”的条件都是闭条件；乘积紧性和有限交性质给出全局分解。取 $m$ 为跨度亏格的最小整数值，也同时证明了 $b_K(k)$ 的最小值确实能取到。这才是无限纯态、无限极方向情形的完整紧性论证，而不是把有限采样误当成充分条件。

## 5. 总有显式提升，及有限实代数最小化

记 $m_0=D^2-1-q$。选取上述内蕴坐标的线性右逆 $R$ 及核基 $N$，使 $H(Rz+Ny)$ 参数化全部相关无迹 Hermitian 方向，则
\[
 I/D+H(Rz+Ny)\succeq0 \tag{14}
\]
就是 $K$ 的复 Hermitian 提升，辅助数 $m_0$。对复 Hermitian $H$ 定义实化
\[
 \mathcal R(H)=\begin{pmatrix}\Re H&-\Im H\\\Im H&\Re H\end{pmatrix},
\]
并删去同一第一行和第一列，记为 $\mathcal R_-(H)$。则
\[
 H\succeq0\iff\mathcal R_-(H)\succeq0 . \tag{15}
\]
必要性来自实化二次型；若 $H$ 有负特征向量 $u$，实二维空间 $\operatorname{span}_{\mathbb R}\{u,iu\}$ 与任一实余维一超平面有非零交，故删一行一列不能消去负方向。于是 (14) 给内蕴实表示
\[
 (k,m)=(2D-1,\ D^2-1-q). \tag{16}
\]
回环境后用 (9)。若要不按主元分支的统一公式，也可直接把全部 $d$ 个输出等式塞入环境位置，得
\[
 (s,m)=(\sigma_d(2D-1),\ D^2-1). \tag{17}
\]
选基、右逆和主元只用输入实虚部的有理运算；(17) 甚至允许完全重复或全标量输入。故 $k_*\le2D-1$，不存在“可能没有提升”的量词缺口。

最后，对任意固定 $(s,m)$，把铅笔各独立实条目作为存在变量，写出
\[
\begin{aligned}
\exists(L_i,M_j)\ \forall x:\quad&
\big[\exists H=H^*:H\succeq0,\ \operatorname{Tr}H=1,\ F(H)=x\big]\\
&\longleftrightarrow
\big[\exists y:L_0+\sum_ix_iL_i+\sum_jy_jM_j\succeq0\big].
\end{aligned}\tag{18}
\]
这是输入条目上的有限实闭域公式。固定 $s$ 时只需检查 $0\le m\le T_s$，因为辅助方向总可取一组基。按 $s$ 递增、同阶按 $m$ 递增，至多搜索到 (16)–(17) 的显式上界，首次真命题给出按阶优先的精确最小对。对任意指定阶，(18) 同样决定最少辅助数；完整权衡则由 (11)–(12) 给出，不能只枚举到首个可行对便宣称枚举了全部 Pareto 点。实闭域量词消元保留实系数；它不保证最优系数是输入条目的有理函数，而 (16)–(17) 是有理显式上界，这两个量词不能混淆。

## 6. 非谱体反例及其真正最小尺寸

取实对称矩阵
\[
 A_0=\operatorname{diag}(1,-1,2),\qquad
 A_1=\begin{pmatrix}0&1&0\\1&0&0\\0&0&0\end{pmatrix}.
\]
前二阶块的联合体是闭单位圆盘 $\overline{\mathbb D}$，直和第三坐标给外点 $p=(2,0)$，故
\[
 K_J=K=\operatorname{conv}(\overline{\mathbb D}\cup\{p\}).
\]
点 $u_\pm=(1/2,\pm\sqrt3/2)$ 是极点但不暴露：圆盘在这些点的唯一支撑法向仍是 $u_\pm$，而相应支撑超平面也同时包含 $p$，故支撑面是线段 $[u_\pm,p]$。

每个谱体的非空面都暴露。事实上，若 $L(z)\succeq0$ 定义谱体，在给定面的相对内点 $z_*$ 令 $N=\ker L(z_*)$，则泛函 $z\mapsto\operatorname{Tr}(P_NL(z))$ 的非负零集正是该面。因此上述 $K$ 对任意阶都没有直接 LMI。

它却有如下 $(3,1)$ 表示。令 $X=x-2t$，则
\[
 [t]\oplus
 \begin{pmatrix}1-t+X&y\\y&1-t-X\end{pmatrix}\succeq0
 \iff
 0\le t\le1,\quad X^2+y^2\le(1-t)^2. \tag{19}
\]
对 $t<1$，写 $(X,y)=(1-t)(a,b)$，便有 $(x,y)=t(2,0)+(1-t)(a,b)$，$(a,b)\in\overline{\mathbb D}$；$t=1$ 给 $p$。所以投影恰为 $K$。

它还是精确最小值：$m=0$ 已由非暴露极点排除；阶 $2$ 时 $T_2=3$，而满维二维紧体的常数项、两个输出方向及至少一个有效辅助方向需要至少 $4$ 个独立对称矩阵方向，故不可能；阶 $1$ 更不可能。于是该例的唯一 Pareto 最小对正是 $(3,1)$。这也说明“最小阶”和“无辅助”不能分别猜测后拼在一起。

## 7. 最终结论

对任意 $r,D$ 和任意 Hermitian 输入：

1. $K_J$ 不总是谱体；第 6 节已给出实有理条目反例及精确最小提升。
2. $q=0,1,2$ 分别由 (6)、线段公式和 (7) 完全分类；一般 $q$ 由二阶矩等式 (3)（或其有限形式 (5)、行列式形式 (8)）给出谱体充要条件及直接最小阶。
3. 允许辅助变量时，(16)–(17) 总给显式实提升；(11)–(12) 给出任意仿射余维下完整尺寸集、最小阶、逐阶最少辅助数和全部 Pareto 权衡；(18) 给固定尺寸的有限实代数判定及终止的按阶优先最小化。
4. 点、线段、重复坐标、低仿射维、复 Hermitian 的实化、辅助变量消去和任意实系数均已计入。因此 M1/M2 合起来确实构成题面 §4(1) 所允许的完整答案；需要避免的唯一过度声称是把 $q\ge3$ 的逐阶判据说成已有统一截断阶，或把实代数最优系数说成必然有理。

## 8. 可运行核验

同目录 `verify.py` 用 SymPy 精确检查：退化点的 $\sigma_d(0)$ 数值、区间和圆盘的定理 A 矩映射、反例铅笔的三个特征值及行列式恒等式、投影仿射恒等式和两条支撑线。运行

```bash
python3 verify.py
```

输出首行为 `All exact checks passed.`；完整输出保存在同目录 `verify-output.txt`。这些计算只核验恒等式，非暴露极点和一般维证明均在正文中独立完成。
