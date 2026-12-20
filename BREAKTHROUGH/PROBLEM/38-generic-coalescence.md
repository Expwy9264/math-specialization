# M38｜谱点碰撞下的 PSD/SOS 尺寸闭包与一般系数归约

## 1. 记号和量词

固定整数 $N\ge 2$（应用时 $N=2^n$），矩阵均为实对称 Hermitian（复 Hermitian 的谱也一样；Slack 分解仍为实对称 PSD）。若 $E=(a_1<\cdots<a_t)$，令
\[
Q_j^E(x)=(x-a_j)(x-a_{j+1})\quad(1\le j<t),\qquad
Q_t^E(x)=(x-a_1)(a_t-x).
\]
下边 $Q_j$ 是凸函数，上边 $Q_t$ 是凹函数；以下只使用它们在所有 $a_i$ 上的直接符号，不使用 Jensen。定义 $M(E)\in\mathbb R_+^{t\times t}$ 为
\[
M(E)_{ij}=Q_j^E(a_i).
\]
定义 $s(E)$ 为最小整数 $s$，使得存在 $U_i,W_j\in\operatorname{Sym}_s^+$（$1\le i,j\le t$）满足
\[
M(E)_{ij}=\langle U_i,W_j\rangle=\operatorname{tr}(U_iW_j).
\]
这与[M3](<03-spectral-moments.md>)的全边 PSD 松弛一致。$\sigma(A)$ 表示不同实特征值组成的有序点集，不计重数。

对共同函数空间维数 $b(E)$，[M10](<10-moment-reductions.md>)的等价关系给出
\[
s(E)\le b(E)\le T_{s(E)},\qquad T_s={s+1\choose 2}.
\]
本文对 $s$ 的证明无损；对 $b$ 只多一个题述已有的 $T_s$，故次指数增长率无损。

## 2. 有界规范化（自包含）

**引理 1.** 若一个非负 $r\times r$ 矩阵 $M$ 有阶 $k$ 的 PSD 分解，则可另取同阶分解 $M_{ij}=\langle \bar U_i,\bar W_j\rangle$，使
\[
\sum_{i=1}^r\bar U_i=I_{k'},\quad 0\le k'\le k,\qquad
0\preceq \bar U_i\preceq I_{k'},\qquad
\operatorname{tr}\bar W_j=\sum_{i=1}^rM_{ij}.
\]
这里把维数 $k'$ 的块补零到 $k$，结论仍在阶 $k$ 内。

**证明。** 取原分解 $\widehat U_i,\widehat W_j$，令 $S=\sum_i\widehat U_i$。若 $S$ 可逆，取
\[
\bar U_i=S^{-1/2}\widehat U_iS^{-1/2},\qquad
\bar W_j=S^{1/2}\widehat W_jS^{1/2}.
\]
循环迹给出 $\langle\bar U_i,\bar W_j\rangle=\langle\widehat U_i,\widehat W_j\rangle$，且 $\sum_i\bar U_i=I$。从而 $\bar U_i\preceq I$，并且
\[
\operatorname{tr}\bar W_j
=\operatorname{tr}\big((\sum_i\bar U_i)\bar W_j\big)
=\sum_iM_{ij}.
\]
若 $S$ 奇异，就在 $\operatorname{ran}S$ 上做同一变换，并用 Moore–Penrose 逆平方根。事实上 $Sx=0$ 蕴含 $0=x^TSx=\sum_i\|\widehat U_i^{1/2}x\|^2$，故所有 $\widehat U_i$ 都零化 $\ker S$；因此循环迹等式在支撑空间上仍成立，补零即得所求。$\blacksquare$

## 3. 碰撞闭包定理

**定理 2（任意谱点碰撞都不增加 $s$ 的阈值）。** 固定 $N,k$。设 $A_\nu,A$ 均为 $N\times N$ Hermitian，$A_\nu\to A$（任意矩阵范数均可），且对每个 $\nu$ 都有 $s(\sigma(A_\nu))\le k$。则
\[
s(\sigma(A))\le k.
\]
这里 $t_\nu=|\sigma(A_\nu)|$ 可以随 $\nu$ 变化，从 $1$ 到 $N$ 均可，既不要求单谱，也不要求各边的编号在极限中保持。

**证明.** 谱有界且不同谱点数至多 $N$。取子列后可假设 $t_\nu=r$ 固定，并写成
\[
\sigma(A_\nu)=E^\nu=(\lambda_1^\nu<\cdots<\lambda_r^\nu),
\qquad \lambda_i^\nu\to b_i\quad(1\le i\le r).
\]
再取子列对所有 $i$ 同时取得极限。令
\[
\sigma(A)=E=(a_1<\cdots<a_t),\qquad \{b_1,\dots,b_r\}=\{a_1,\dots,a_t\}.
\]
再取子列可固定指标组
\[
I_\alpha=\{i:b_i=a_\alpha\}\qquad(1\le\alpha\le t).
\]
因为极限值 $a_1<\cdots<a_t$ 严格分离，充分大的 $\nu$ 中 $I_1,\dots,I_t$ 是 $\{1,\dots,r\}$ 的连续区间；特别地，若 $j_\alpha=\max I_\alpha$（$\alpha<t$），则
\[
\lambda_{j_\alpha}^\nu\to a_\alpha,\qquad
\lambda_{j_\alpha+1}^\nu\to a_{\alpha+1}.
\]
再令 $j_t=r$，则 $Q_{j_\alpha}^{E^\nu}\to Q_\alpha^E$ 作为多项式系数收敛，包括 $j_t=r$ 的首尾凹上边。

对每个 $M(E^\nu)$ 用引理 1 规范化其阶 $k$ 分解，记为 $U_i^\nu,W_j^\nu$。定义粗行因子和所选细列因子
\[
\widetilde U_\alpha^\nu=\frac1{|I_\alpha|}\sum_{i\in I_\alpha}U_i^\nu,
\qquad
\widetilde W_\alpha^\nu=W_{j_\alpha}^\nu
\qquad(1\le\alpha\le t).
\]
则由双线性性，
\[
\langle\widetilde U_\alpha^\nu,\widetilde W_\beta^\nu\rangle
=\frac1{|I_\alpha|}\sum_{i\in I_\alpha}Q_{j_\beta}^{E^\nu}(\lambda_i^\nu)
\longrightarrow Q_\beta^E(a_\alpha)=M(E)_{\alpha\beta}.
\]
这里 $\alpha,\beta=1,\dots,t$，包括首尾边。这正是“粗行平均、细列保留”，不是删除谱点。

下面验证可再取有界子列。由 $A_\nu\to A$，存在有限 $C$ 使 $E^\nu\subset[-C,C]$。对任意下边（以及首尾上边），在每个 $\lambda_i^\nu$ 上均有
\[
0\le Q_j^{E^\nu}(\lambda_i^\nu)\le 4C^2.
\]
引理 1 因而给出
\[
0\preceq\widetilde U_\alpha^\nu\preceq I_k,
\qquad
0\le\operatorname{tr}\widetilde W_\alpha^\nu
\le\sum_{i=1}^r Q_{j_\alpha}^{E^\nu}(\lambda_i^\nu)
\le4NC^2.
\]
PSD 矩阵的 Frobenius 范数不超过其迹，故这有限多个粗行和所选列因子一致有界。取收敛子列 $\widetilde U_\alpha^\nu\to U_\alpha$、$\widetilde W_\alpha^\nu\to W_\alpha$。PSD 锥闭，且内积连续，得到
\[
M(E)_{\alpha\beta}=\langle U_\alpha,W_\beta\rangle,
\]
即 $s(E)\le k$。$\blacksquare$

**注 3.** 固定矩阵尺寸时的 PSD 秩下半连续性是已知结果；定理 2 额外处理了本问题必需的 $t_\nu$ 改变与谱点合并。证明中因子有界性至多依赖 $N,C,k$，与谱间隙和条件数无关。

**推论 3.1（无 border-rank 间隙）。** 在定理 2 的任意收敛序列上，更强的逐序列不等式为
\[
s(\sigma(A))\le\liminf_{\nu\to\infty}s(\sigma(A_\nu)).
\]
特别地
\[
s(\sigma(A))=\inf\{\liminf_{\nu\to\infty}s(\sigma(A_\nu)):A_\nu\to A\}.
\]
事实上，令 $k$ 为右端 $\liminf$（整数），取最终都有 $s\le k$ 的子列并用定理 2 即得第一条；常数列 $A_\nu=A$ 使下确界不超过 $s(\sigma(A))$，第一条又给出反向不等式。因此固定阶 $k$ 的近似构造如果沿一个实际 Hermitian 序列收敛，规范化有界后的极限就是精确阶 $k$ 证书；不存在必须额外支付的 border-rank 到 rank 的损失。

## 4. 5 局域系数的稠密一般化归约

令 $A(h)=\sum_Ph_PP$ 跑遍全部至多 5 局域的 Pauli 展开，$h\in\mathbb R^{d_n}$，$d_n=\sum_{j\le5}3^j{n\choose j}$（常数项是否单计不影响证明）。定义
\[
\mathcal D_n=\{h: h_1,\dots,h_{d_n}\text{ 在 }\mathbb Q\text{ 上代数独立，且 }
\operatorname{Disc}_x\det(xI-A(h))\ne0\}.
\]
所以 $h\in\mathcal D_n$ 时，$A(h)$ 恰有 $2^n$ 个不同特征值。

**引理 4.** $\mathcal D_n$ 在 $\mathbb R^{d_n}$ 中 Euclidean 稠密。

**证明。** 判别式是 $h$ 的有理系数多项式。它不是零多项式：只用一局域项，取 $A=\sum_{i=1}^n2^{i-1}Z_i$，其二进制子集和两两不同，故该矩阵有 $2^n$ 个不同特征值。因此判别式零点集闭且无处稠密，单谱点稠密。另一方面，每个非零有理系数多项式的零点集也是闭且无处稠密；对所有可数多个多项式取并，由 Baire 定理，坐标代数独立的 $h$ 仍稠密。两个稠密开条件（代数独立本身是稠密 $G_\delta$）的交仍稠密。$\blacksquare$

**推论 5（全局问题的精确一般化归约）。** 对每个固定 $n,k$，以下等价：
1. 对每个至多 5 局域 Hermitian $A(h)$，都有 $s(\sigma(A(h)))\le k$；
2. 对每个 $h\in\mathcal D_n$，都有 $s(\sigma(A(h)))\le k$；
3. 存在某个在 $\mathbb R^{d_n}$ 中稠密的集合 $\mathcal D$，使每个 $h\in\mathcal D$ 都满足 $s(\sigma(A(h)))\le k$。

从而
\[
R_n=\sup_{h\in\mathcal D_n}s(\sigma(A(h))).
\]

**证明。** (1)$\Rightarrow$(2)$\Rightarrow$(3) 显然。(3)$\Rightarrow$(1)：任一 $h_0$ 都由该稠密集合中的 $h_\nu\to h_0$ 逼近；逼近点统一有 $s\le k$，定理 2 给出 $s(\sigma(A(h_0)))\le k$。任意固定稠密集合的等价性与最后的上确界等式由同一逼近论证得到。$\blacksquare$

**推论 6（极大值必有一般系数见证，而且极大值集有开片）。** 若 $h_0$ 是 $R_n$ 的一个极大见证，即 $s(\sigma(A(h_0)))=R_n$，则存在 Euclidean 开球 $B\ni h_0$，使所有 $h\in B$ 都是 $R_n$ 的极大见证。特别地，存在 $h\in B\cap\mathcal D_n$ 达到 $R_n$。故构造下界硬实例时，可无损地假设：
- 全部 Pauli 系数在 $\mathbb Q$ 上代数独立；
- 判别式非零、所有 $2^n$ 个谱点严格分离；
- 谱排序在充分小开球上保持。

**证明。** 定理 2 说明 $\mathcal F_{R_n-1}=\{h:s(\sigma(A(h)))\le R_n-1\}$ 闭。其补集
\[
\{h:s(\sigma(A(h)))\ge R_n\}
\]
是开集并含 $h_0$；由 $R_n$ 的定义，其中处处只能等于 $R_n$。取包含于该开集的球，再与稠密的 $\mathcal D_n$ 相交即可。单谱处特征值判别式在开集上非零，排序在更小开球上固定。$\blacksquare$

## 5. $b,B_n$ 的次指数版本

**推论 7.** 固定 $n,k$。若某个稠密集 $\mathcal D$ 上所有 $h$ 都有 $b(\sigma(A(h)))\le k$，则全部至多 5 局域 $A$ 都满足
\[
b(\sigma(A))\le T_k.
\]
事实上 $b\le k\Rightarrow s\le k$，定理 2 给出极限处 $s\le k$，再用题述 $b\le T_s$。因此，若 $\mathcal D_n$ 上构造出 $b\le2^{o(n)}$，则全局有 $b\le2^{o(n)}$；指数隐藏在 $o(n)$ 中仅变为至多两倍。由题述 $R_n,B_n$ 的次指数等价，这同样把 $B_n\le2^{o(n)}$ 的统一构造归约到 $\mathcal D_n$ 上。

## 6. 一般系数处的代数化

**命题 8.** 固定 $h\in\mathcal D_n$，令 $E=\sigma(A(h))$。若 $s(E)\le k$，则 $M(E)$ 存在一个阶 $k$ 的 PSD 分解，其所有矩阵元素都属于 $\mathbb R$ 内 $\mathbb Q(h_1,\dots,h_{d_n})$ 的实闭代数闭包。

**证明。** 每个谱点是特征多项式的根，故谱点关于 $\mathbb Q(h)$ 代数；所有 $Q_j(a_i)$、因而 $M(E)$ 的元素也属于该实闭包 $\mathcal R_h$。PSD cone 可用全部主子式非负或有限个平方和条件作一阶定义。公式“存在阶 $k$ 的 $U_i,W_j$，其内积等于给定 $M_{ij}$ 且均 PSD”以 $M_{ij}\in\mathcal R_h$ 为参数。它在 $\mathbb R$ 中可满足，由实闭域的模型完全性也在 $\mathcal R_h$ 中可满足。$\blacksquare$

这把一般系数硬见证上的任意实提升，无损代数化为其 Pauli 系数域上的提升；并不把提升次数或 PSD 阶误降为多项式。

## 6.1 文献核对

Fawzi–Gouveia–Parrilo–Robinson–Thomas, *Positive Semidefinite Rank*, arXiv:1407.4095，定理 2.12 和引理 2.13/6.4 证明了固定行列尺寸下的下半连续性及同一种迹规范化。本文以上所有公式均自行写出并在奇异情形补了支撑空间论证；文献只用于交叉核对，不覆盖本文的可变谱点数、碰撞平均、稠密 $5$ 局域归约或极大值开片结论。主文链接：https://arxiv.org/html/1407.4095v1 。

## 7. 已证与未证

已完整证明：任意碰撞闭包及无 border-rank 间隙；稠密一般系数上的同阈值归约；一般系数极大见证的存在及开片；共同空间版本的至多 $T_k$ 损失；实闭域上的代数化。以上覆盖任意一般实对称 PSD 因子，不作 $w=3$、列空间小、对角、块少、秩一或参数次数限制。

尚未证明：$s\le2^{o(n)}$ 的一般构造，或某具体 5 局域族的指数下界。下一步可在 $\mathcal D_n$ 上寻找单一 Nash/半代数证书族，或利用“极大值集有开片”在保持 $R_n$ 的小开球内选取对谱映射微分秩最大的点；后者是否能把一般参数的超越度数下界提高到超过 $n^{5/4}$，仍是一个明确的未证步骤。
