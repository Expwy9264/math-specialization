# M120｜保边配对的秩一展开：精确判据与任意秩抛物线反例

## 0. 结论与量词

令 $E=\{a_1<\cdots<a_t\}$，$P_E=\operatorname{conv}\{(a_i,a_i^2)\}$，边松弛为 $\ell_j$，$S_{ij}=\ell_j(v_i)$，$v_i=(a_i,a_i^2)$。固定任意一支实对称 PSD 因子分解
$$
S_{ij}=\langle U_i,W_j\rangle,\qquad U_i,W_j\in\mathbb S_+^s.
\tag{1}$$
不要求 Slater、极值性、有理系数或辅助变量数有统一界。沿用 M40，记
$$
\mathcal U=\operatorname{span}\{U_i\},\quad
\mathcal W=\operatorname{span}\{W_j\},\quad
M(W_j)=\ell_j,\quad \mathcal K=\ker M\subseteq\mathcal W.
$$
这里及下文正交均为 Frobenius 正交。

称 $U_i$ 有一个 **$\mathcal K$-兼容秩一展开**，若存在有限个 $z_{ik}$ 使
$$
U_i=\sum_k z_{ik}z_{ik}^T,
\qquad z_{ik}z_{ik}^T\in\mathcal K^\perp\quad(k\text{ 遍历有限指标}).
\tag{2}$$
这正是把秩一块加入左侧空间后，仍能用原来的全部边配对延拓投影的代数条件。

**定理 A（兼容展开的同阶顶点界）。** 对任意 $I\subseteq\{1,\ldots,t\}$，若每个 $U_i$（$i\in I$）都有 $\mathcal K$-兼容秩一展开，则
$$
\boxed{|I|\le N_s:=\mathcal B_{s-1}/2,}
\tag{3}$$
其中 $N_s$ 与 M115 完全相同，$\mathcal B_m$ 是 $\mathbb{CP}^m$ 中非奇异复四次超曲面的总 Betti 数。特别地，若全部顶点因子都可兼容展开，则 $t\le N_s$。秩一顶点自动满足 (2)，故 (3) 也包含 M115 的秩一子集结论。

**定理 B（任意秩、任意足够大阶的精确反例）。** 对每个整数 $r\ge2$、$t\ge r+3$、$p\ge0$，以及**每个**有序 $t$ 点实谱 $E$，下文给出 (1) 的显式因子分解，矩阵阶为
$$
s=r+t+p.
$$
其第二个顶点因子在 $p=0$ 时为 $U_2=I_r\oplus0_t$，并且：

1. $\mathcal K$ 中有 $r$ 个元素，它们在 $I_r$ 所支撑的 $r$ 维空间上分别给出二次型
   $$
   x_1^2-x_2^2,\ \ldots,\ x_{r-1}^2-x_r^2,\ 2x_1x_2.
   \tag{4}$$
2. 因而 $U_2$ **没有** $\mathcal K$-兼容秩一展开。$p=0$ 时更强：$\mathcal K^\perp$ 中不存在一个非零秩一 PSD 矩阵其像空间含于 $\operatorname{range}U_2$。
3. $p>0$ 时给每个 $U_i$ 加任意正数量块、给每个 $W_j$ 加零块，所有配对不变；兼容秩一块仍不能产生原来的 $I_r$ 块，故同一结论成立。

整数谱上的全部因子可取有理矩阵。该族不是固定小例：$r,t,p$ 均为任意整数参数，且对任意实谱均成立。

**范围。** 定理 B 只否定“在同一配对、同一阶内把一般高秩顶点朴素拆成秩一块”的普遍步骤；它不排斥改变右因子、升高阶数并另选投影的嵌入，也不排斥 M116 的低秩轨迹计费。这里没有证明 $t>N_s$，没有改变 $R_n$ 或 $B_n$。

## 1. 定理 A：投影、辅助支撑和 Betti 计费

### 1.1 为什么条件 (2) 恰好保留原配对

对 $i\in I$，取 (2) 的全部秩一块 $Z_{ik}=z_{ik}z_{ik}^T$，令
$$
\widehat{\mathcal U}=\operatorname{span}\{Z_{ik}:i\in I\}
\subseteq\mathcal K^\perp.
$$
因 $M(\mathcal W)$ 是全部仿射泛函的三维空间，可取三条边使其 $\ell_e$ 为基。对 $Z\in\widehat{\mathcal U}$，用
$$
\ell_e(\widehat L(Z))=\langle Z,W_e\rangle
$$
定义唯一的 $\widehat L(Z)\in\mathbb R^3$。若把 $W_e$ 换成 $\mathcal W$ 中任意元素，等式仍成立：$M$ 的同一线性关系两边之差属于 $\mathcal K$，而 $Z\perp\mathcal K$。所以 $\widehat L$ 是线性映射，并在原 $U_i$ 上与 M40 的 $L$ 一致。反之，若某个秩一块允许这样的保配对延拓，则对任意 $K=\sum_jc_jW_j\in\mathcal K$，必有
$$
\langle zz^T,K\rangle=\sum_jc_j\ell_j(\widehat L(zz^T))=0;
$$
故 (2) 不只是充分条件，也是同一配对下延拓的必要条件。

对任意 $Z\in\widehat{\mathcal U}\cap\mathbb S_+^s$，有 $\langle Z,W_j\rangle\ge0$ 对所有边成立，故
$$
\widehat L(Z)\in C_P:=\{\lambda(1,x,y):\lambda\ge0,\ (x,y)\in P_E\}.
\tag{5}$$
固定 $i\in I$。因为 $v_i$ 的齐次向量是 $C_P$ 的极射线，
$$
\sum_k\widehat L(Z_{ik})=\widehat L(U_i)=(1,v_i),
\qquad \widehat L(Z_{ik})\in C_P
$$
迫使每个 $\widehat L(Z_{ik})=\lambda_{ik}(1,v_i)$，$\lambda_{ik}\ge0$；至少一个 $\lambda_{ik}$ 严格为正。这一步骤必须使用 (5)，不能只用形式 Cholesky 分解。

### 1.2 公共正归一化

还需明确 M115 所需的分母。令 $V=\sum_j\operatorname{range}W_j$。边梯度正张成 $\mathbb R^2$，故存在 $\omega_j>0$ 使 $\sum_j\omega_j\nabla\ell_j=0$；于是 $\sum_j\omega_j\ell_j$ 为常数，在多边形内点求值知该常数为正。缩放后设
$$
\sum_j\omega_j\ell_j=1,\qquad H:=\sum_j\omega_jW_j\succeq0.
$$
由 PSD 和的像空间公式，$\operatorname{range}H=V$，所以 $H|_V\succ0$。又因 $M(H)=1$，对 $Z\in\widehat{\mathcal U}$，$\widehat L(Z)$ 的齐次第一坐标恰为 $\langle Z,H\rangle$。

把所有 $Z_{ik}$ 正交压缩到 $V$。右因子支撑于 $V$，故全部配对和 $\widehat L$ 不变；秩一块仍为秩一块或零。若其像非零，则其与 $H$ 的配对为正，压缩后必非零。把压缩后的空间嵌回原 $\mathbb S^s$，并把 $z\in V$ 的线性方程（平方后）加入定义方程，得到实二次轨迹
$$
X=\{[z]\in\mathbb{RP}^{s-1}:zz^T\in\widehat{\mathcal U}_V\}.
$$
输出有三个二次齐次坐标 $D_0,D_1,D_2$，其中 $D_0(z)=z^THz$ 在 $X$ 上严格为正，且
$$
\Phi([z])=(D_1/D_0,D_2/D_0)\in P_E.
$$
于是 $F=D_0D_2-D_1^2$ 在 $X$ 上非负。在 $Z=X\cap\{F=0\}$ 上，连续像 $\Phi$ 落入有限集 $P_E\cap\{(a,a^2):a\in\mathbb R\}=\{(a,a^2):a\in E\}$，故每个连通分量至多对应一个谱顶点。

对每个 $i\in I$，取上述 $\lambda_{ik}>0$ 的块，压缩并除以 $\lambda_{ik}$，便得到 $X$ 中一个秩一实点，且 $\Phi$ 恰为第 $i$ 个谱顶点。不同顶点因此属于不同的零集连通分量。M115 引理 B 直接给出
$$
|I|\le b_0(Z)\le\mathcal B_{s-1}/2=N_s.
$$
这证明 (3)，并完整给出了压缩、辅助支撑和投影的量词。

## 2. 定理 B 的显式构造

先取 $p=0$。用抛物线的标准边函数
$$
\ell_j(x,y)=y-(a_j+a_{j+1})x+a_ja_{j+1}\quad(1\le j<t),
$$
$$
\ell_t(x,y)=(a_1+a_t)x-a_1a_t-y.
$$
直接代入得
$$
\ell_j(v_i)=(a_i-a_j)(a_i-a_{j+1})\quad(j<t),
\qquad
\ell_t(v_i)=(a_i-a_1)(a_t-a_i),
\tag{6}$$
故 $S_{ij}\ge0$，且恰在入射处为零。因 $t\ge5$，第二顶点只与 $\ell_1,\ell_2$ 入射，所以
$$
S_{21}=S_{22}=0,\qquad S_{2j}>0\quad(3\le j\le t).
\tag{7}$$

### 2.1 边关系与正矩阵块

对 $k=3,\ldots,t-1$，唯一地写
$$
\ell_k=\alpha_k\ell_1+\beta_k\ell_2+\gamma_k\ell_t.
\tag{8}$$
三个泛函独立：$\ell_1,\ell_2$ 的交点为 $v_2$，而 $\ell_t(v_2)>0$，故 $\ell_t$ 不在前两者的张成中。将 (8) 在 $v_2$ 求值并用 (7)，得
$$
\gamma_k=\frac{S_{2k}}{S_{2t}}>0.
\tag{9}$$

在 $\mathbb S^r$ 中定义 $r$ 个矩阵
$$
G_i=E_{ii}-E_{i+1,i+1}\ (1\le i<r),
\qquad G_r=E_{12}+E_{21}.
\tag{10}$$
它们迹为零、谱范数均为 $1$。由于 $t-3\ge r$，可对 $k=3,\ldots,t-1$ 定义
$$
H_k=\begin{cases}
G_{k-2},&3\le k\le r+2,\\
0,&k>r+2.
\end{cases}
$$
令
$$
c=\frac{S_{2t}}r>0,\qquad C=cI_r,\qquad
0<\varepsilon<c\,\min_{3\le k\le r+2}\gamma_k.
\tag{11}$$
例如右端的一半即可；有理谱时该 $\varepsilon$ 可取有理数。定义
$$
B_1=B_2=0,\qquad B_t=C,
$$
$$
B_k=\gamma_kC-\varepsilon H_k\qquad(3\le k\le t-1).
\tag{12}$$
由 $\|H_k\|_2\le1$ 和 (11)，所有非零 $B_k$ 均为正定矩阵，故所有 $B_j\succeq0$。又因 $\operatorname{tr}H_k=0$，
$$
\operatorname{tr}B_j=S_{2j}\qquad(1\le j\le t).
\tag{13}$$
这里 $j=1,2,t$ 由直接代入核验，$3\le j<t$ 由 (9) 和 (12) 得到。

### 2.2 完整因子分解

令 $D_i=\operatorname{diag}(S_{i1},\ldots,S_{it})$，并定义 $r+t$ 阶矩阵
$$
U_2=I_r\oplus0_t,\qquad U_i=0_r\oplus D_i\quad(i\ne2),
$$
$$
W_j=B_j\oplus E_{jj}\qquad(1\le j\le t).
\tag{14}$$
所有矩阵均实对称 PSD。由 (13)，
$$
\langle U_2,W_j\rangle=\operatorname{tr}B_j=S_{2j};
$$
而 $i\ne2$ 时
$$
\langle U_i,W_j\rangle=\langle D_i,E_{jj}\rangle=S_{ij}.
$$
故 (14) 是 (1) 的真实因子分解，不是形式 Kronecker 展开。

### 2.3 核中的二次型与展开障碍

对每个 $k=3,\ldots,t-1$，关系 (8) 给出
$$
K_k:=\alpha_kW_1+\beta_kW_2+\gamma_kW_t-W_k\in\mathcal K.
\tag{15}$$
由于 $B_1=B_2=0$，$K_k$ 在第一个 $r$ 阶块上的限制为
$$
(K_k)_R=\gamma_kC-B_k=\varepsilon H_k.
\tag{16}$$
所以 $k=3,\ldots,r+2$ 恰给出 (4) 中的 $r$ 个二次型（非零常数 $\varepsilon$ 不影响零点）。

设 $U_2=\sum_a z_az_a^T$ 是任一有限秩一展开。因 $U_2-z_az_a^T\succeq0$，有
$$
\operatorname{range}(z_az_a^T)\subseteq\operatorname{range}U_2=R,
$$
故 $z_a=(x_a,0)$，$x_a\in\mathbb R^r$。若每个 $z_az_a^T\in\mathcal K^\perp$，则由 (15)–(16) 必须有
$$
0=\langle z_az_a^T,K_k\rangle
=\varepsilon x_a^TH_kx_a
$$
对全部 $k$ 成立。取 $k=3,\ldots,r+2$，依次得到
$$
x_{a,1}^2=\cdots=x_{a,r}^2,
\qquad x_{a,1}x_{a,2}=0.
$$
第二式使第一、第二坐标至少一个为零，第一组等式遂使全部坐标为零，即 $x_a=0$。这与 $\sum_az_az_a^T=U_2=I_r\oplus0$ 非零矛盾，证明定理 B 的 $p=0$ 部分。

对 $p>0$，任取 $d_i>0$，把 (14) 改为
$$
\widetilde U_i=U_i\oplus d_iI_p,
\qquad \widetilde W_j=W_j\oplus0_p.
$$
阶为 $r+t+p$，全部配对保持 (1)。此时 $\operatorname{range}\widetilde U_2=R\oplus\mathbb R^p$；其秩一展开项写成 $z_a=(x_a,0_t,y_a)$。核矩阵 (15) 只加零块，所以同一计算仍给 $x_a=0$。于是所有项的总和在原 $R$ 块上为零，不可能等于 $\widetilde U_2$ 的 $I_r$ 块。证毕。$\square$

## 3. 受控维数的非空洞阈值

设某种进一步构造把阶提高到 $\sigma$ 后再应用 M115。若 $\sigma\ge t$，结论 $t\le N_\sigma$ 本身没有信息。事实上，对任意 $\sigma\ge3$，取任一 $\sigma$ 点实谱的抛物线多边形及其松弛矩阵 $S$，转置对角因子分解
$$
\widetilde U_i=E_{ii},\qquad
\widetilde W_j=\operatorname{diag}(S_{1j},\ldots,S_{\sigma j})
$$
的阶为 $\sigma$，且全部 $\widetilde U_i$ 秩一；M115 因而给出 $N_\sigma\ge\sigma$。故 $\sigma\ge t$ 时
$$
t\le\sigma\le N_\sigma
$$
只是恒真式。任何希望借该机制取得新总顶点界的嵌入，必须至少达到 $N_\sigma<t$，特别地 $\sigma<t$；单纯把 Cholesky 项直和到总秩维数不满足这一要求。

## 4. 核验与主问题影响

随附 `verify-rank-one-obstruction.py` 对任意输入 $r,t,p$ 构造上述矩阵，并使用 SymPy 精确检查：

* 抛物线松弛值、全部边关系和 (8) 的系数；
* 所有 $B_k$ 的精确 Cholesky 分解及迹恒等式 (13)；
* 全部 $t^2$ 个配对恒等式 (1)，含正数量辅助块；
* 核关系的 $R$ 块恰为 $\varepsilon H_k$，以及 (4) 只有零实解。

已运行
```bash
python3 verify-rank-one-obstruction.py 4 2
```
覆盖 $2\le r\le4$、$r+3\le t\le r+5$、$p\in\{0,3\}$，全部通过，输出见 `verify-rank-one-obstruction-output.txt`。脚本只是核验显式构造；定理 A 的投影和定理 B 的一般代数证明不以数值计算代替。

本结果给出兼容展开的精确接口及其任意秩反例；它不提供新的无条件总顶点界，**不改变** $R_n$ 或 $B_n$。
