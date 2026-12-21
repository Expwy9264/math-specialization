# M119｜对偶边秩与低秩顶点运行段：任意秩总顶点界再降一

## 0. 结论和量词

令 $E=\{a_1<\cdots<a_t\}\subset\mathbb R$，$t\ge3$，并令
$$P_E=\operatorname{conv}\{(a_i,a_i^2):1\le i\le t\}.$$
固定 $P_E$ 的任意一支 order-$s$ 实对称 PSD 松弛因子分解
$$\ell_e(v)=\langle U_v,W_e\rangle,\qquad U_v,W_e\in\mathbb S_+^s,$$
其中 $v$ 遍历全部 $t$ 个顶点，$e$ 遍历全部 $t$ 条边。允许任意实系数和任意有限辅助变量；不要求 Slater、极值因子、共同对角化、连续性或有理性。下文始终使用这一支固定分解中的真实因子及其真实秩。

沿用 M80、M115 的记号
$$C(s,k):=\prod_{j=s-k+1}^{s}\frac{3^j+1}{2}-1
\quad(1\le k\le s-2),\qquad C(s,0):=0,$$
以及 $N_q:=\mathcal B_{q-1}/2$，其中 $\mathcal B_{q-1}$ 是非奇异复四次超曲面 $Y_{q-1}\subset\mathbb{CP}^{q-1}$ 的总 Betti 数。等价地，对 $q\ge3$，
$$N_q=\frac{3^q+4q-4+3(-1)^q}{8}.$$
特别地 $N_3=4,N_4=12,N_5=32,N_9=2464$。再令
$$\kappa(s,r):=sr-\frac{r(r-1)}2=sr-\binom r2,$$
即秩至多 $r$ 的对称 PSD 矩阵的下梯形 Gram 参数维数。

**定理 A（运行段修正的总顶点界）。** 对每个整数
$$1\le r\le s-3,$$
都有
$$\boxed{t\le N_{\kappa(s,r)}+C(s,s-r-2)-1.}$$
因而
$$t\le\min_{1\le r\le s-3}\bigl(N_{\kappa(s,r)}+C(s,s-r-2)-1\bigr).$$
这里左侧是全部顶点数，包含任意秩的顶点因子；没有对高秩顶点作任何删除。

更精细的形式如下。令
$$L_r:=\{v:\operatorname{rk}U_v\le r\},\qquad \lambda:=|L_r|,$$
$$\mathcal E_r:=\{e:\operatorname{rk}W_e\le s-r-2\},\qquad \eta:=|\mathcal E_r|.$$
若 $H_r:=\{v:\operatorname{rk}U_v>r\}\ne\varnothing$，令 $c\ge1$ 为 $L_r$ 在顶点循环上的极大连续运行段数，则
$$\boxed{t\le\lambda+\eta-c\le N_{\kappa(s,r)}+C(s,s-r-2)-c.}$$
若 $H_r=\varnothing$，则直接有 $t=\lambda\le N_{\kappa(s,r)}$。

**推论 B（order 5）。** 任意 order-5 上述抛物线 PSD 因子分解均满足
$$\boxed{t\le2584.}$$
所以若 $t\ge2585$，则 $P_E$ 没有 order-5 实对称 PSD 提升，其最小实对称 LMI 阶至少为 $6$。这里不声称 $2584$ 可达或最优。

**推论 C（任意多边形）。** 若把 $P_E$ 换成任意满维 $t$ 边形，并把 $N_{\kappa(s,r)}$ 换成 Bhardwaj 的一般低秩顶点界 $C(s,r)$，同一证明给出
$$t\le C(s,r)+C(s,s-r-2)-1\qquad(1\le r\le s-3).$$
即 M80 的每个非端点阈值分支也严格减一。这个推论不用于证明定理 A 中的抛物线专用常数。

## 1. 两条已经证明的输入

### 1.1 原侧低秩顶点的下梯形 Betti 界

对 $1\le r\le s-2$，有
$$\lambda\le N_{\kappa(s,r)}.\tag{1}$$
这是 M116 矩形参数界 $N_{sr}$ 的加强；并行成员 m3 也提出了下梯形降维。以下给出完整、独立核对的推导。令 $\mathcal U=\operatorname{span}\{U_v\}$，M40 给线性映射 $L:\mathcal U\to\mathbb R^3$，满足 $L(U_v)$ 为相应顶点齐次向量，并把 $\mathcal U\cap\mathbb S_+^s$ 正好投到 $P_E$ 的齐次锥。先用右正交变换把参数空间降为固定线性空间。对任意 $Z\in\mathbb R^{s\times r}$，令其前 $r$ 行为 $A$。实 QR 分解给出 $A^T=QR$，其中 $Q$ 为 $r\times r$ 正交矩阵、$R$ 上三角。取 $\widetilde Z=ZQ$，则
$$\widetilde Z\widetilde Z^T=ZZ^T,$$
且 $\widetilde Z$ 的前 $r$ 行为 $AQ=R^T$，是下三角矩阵。因此所有秩至多 $r$ 的 $U=ZZ^T$ 都可由固定线性空间
$$\mathcal T_{s,r}:=\{Z\in\mathbb R^{s\times r}:Z_{ij}=0\ (1\le i<j\le r)\}$$
中的参数表示；该空间维数正是 $\kappa(s,r)$。

据此定义
$$X_r^{\mathrm{tr}}:=\{[Z]\in\mathbb P(\mathcal T_{s,r}):ZZ^T\in\mathcal U\}.$$
它由实二次型定义，环境为 $\mathbb{RP}^{\kappa(s,r)-1}$。将 $L(ZZ^T)$ 的三个齐次坐标记为 $D_0(Z),D_1(Z),D_2(Z)$。在公共有效支撑归一化后，$D_0>0$，且 $ZZ^T\succeq0$ 使归一化像属于 $P_E$。因此
$$F:=D_0D_2-D_1^2\ge0\quad\text{于 }X_r^{\mathrm{tr}}.$$
在 $F=0$ 上，像属于 $P_E\cap\{(x,x^2)\}$，即有限的谱顶点集，故每个连通分量只对应一个谱顶点。每个 $\operatorname{rk}U_v\le r$ 的顶点都可先写 $U_v=Z_vZ_v^T$，再右乘上述正交 $Q$，从而给出该零集中的一个下梯形原像。M115 引理 B 在环境维数 $\kappa(s,r)-1$ 上给出零分量数至多 $N_{\kappa(s,r)}$，于是得到 (1)。这里没有把秩一谱项逐一加入 $\mathcal U$，而是统一使用固定下梯形线性空间中的参数 $ZZ^T$。右乘 $Q$ 保持 $ZZ^T$，所以全部边配对和抛物线投影均逐点保持。

### 1.2 极体上的低秩边计数

M80 的入射秩互补为：若 $v$ 是 $e$ 的端点，则
$$\operatorname{rk}U_v+\operatorname{rk}W_e\le s-1.\tag{2}$$
另外，将原点移到多边形内部后，极体的一支同阶 PSD 因子分解只是把原松弛矩阵转置并作正行、正列缩放；原边因子成为极体的顶点因子且秩不变。因此 Bhardwaj 对任意多边形任意固定分解的低秩顶点计数给出
$$\eta\le C(s,s-r-2).\tag{3}$$
这里 $1\le s-r-2\le s-2$ 正好来自 $1\le r\le s-3$。

**量词说明。** (3) 使用的是极体上的一般多边形定理，不是抛物线定理；没有把 M110 或 M115 对偶化，也没有断言极体仍为抛物线多边形。

## 2. 运行段恒等式与定理 A 的证明

固定 $r$，简写 $L=L_r,H=H_r,\mathcal E=\mathcal E_r$，并置 $k=s-r-2$。顶点按边界循环编号为 $v_1,\ldots,v_t$，边 $e_j$ 连接 $v_j,v_{j+1}$，下标模 $t$。

若边 $e$ 的秩超过 $k$，而某个端点 $v$ 属于 $H$，则 $\operatorname{rk}U_v\ge r+1$，从而
$$\operatorname{rk}W_e+\operatorname{rk}U_v
>(s-r-2)+(r+1)=s-1,$$
与 (2) 矛盾。因此有下述关键包含：
$$\{e:\operatorname{rk}W_e>k\}\subseteq\{e:\text{两个端点都属于 }L\}.\tag{4}$$

先设 $H\ne\varnothing$。此时 $L$ 在循环上由 $c\ge1$ 个非空极大运行段组成。设其长度为 $\lambda_1,\ldots,\lambda_c$，则 $\sum_a\lambda_a=\lambda$。第 $a$ 段内部恰有 $\lambda_a-1$ 条两端都在 $L$ 的边，故
$$\#\{e:\text{两个端点都属于 }L\}
=\sum_{a=1}^c(\lambda_a-1)=\lambda-c.\tag{5}$$
由 (4)–(5)，秩超过 $k$ 的边至多 $\lambda-c$ 条。全部 $t$ 条边按秩至多 $k$ 或大于 $k$ 分割，得到
$$t\le\eta+(\lambda-c)=\lambda+\eta-c.$$
代入 (1) 和 (3)，并使用 $c\ge1$，得
$$t\le N_{\kappa(s,r)}+C(s,s-r-2)-c
\le N_{\kappa(s,r)}+C(s,s-r-2)-1.$$

若 $H=\varnothing$，全部顶点属于 $L$，所以 $t=\lambda\le N_{\kappa(s,r)}$。由于 $C(s,s-r-2)\ge1$，这一情形也不超过统一右端 $N_{\kappa(s,r)}+C(s,s-r-2)-1$。定理 A 得证。$\square$

### 等号所包含的额外信息

若 $H\ne\varnothing$ 且要达到统一右端，必须同时有
$$\lambda=N_{\kappa(s,r)},\qquad \eta=C(s,s-r-2),\qquad c=1,$$
并且每一段 $L$ 内部的边都必须达到秩大于 $k$。特别地，未作运行段修正时的上界 $N_{\kappa(s,r)}+C(s,s-r-2)$ 在 $C(s,s-r-2)\ge1$ 时绝不能取等：$H=\varnothing$ 时有 $t\le N_{\kappa(s,r)}$，而 $H\ne\varnothing$ 时有本文的减一界。

从纯组合接口看，减一也是自然的精确修正：当 $L,H$ 都非空时，$H$ 的每个运行段不仅贡献段内边，还产生两条与 $L$ 的边界边；原入射收费的“每个高秩顶点两次入射、每条边至多两个端点”没有扣除这些跨运行段边所造成的容量损失。本文的 (4)–(5) 正好把这一损失计入。

## 3. order-5 数值与比较

取 $s=5$。定理 A 允许 $r=1,2$，其参数维数和界为
$$\begin{array}{c|c|r|r|r}
r&\kappa(5,r)&N_{\kappa(5,r)}&C(5,3-r)&\text{本文界}\\ \hline
1&5&32&C(5,2)=5001&5032\\
2&9&2464&C(5,1)=121&2584.
\end{array}$$
故最小值为 $2584$。作为对照：
$$\begin{array}{c|c}
\text{来源}&\text{order-5 总顶点上界}\\ \hline
\text{M80}&121+5001=5122\\
\text{M116 矩形参数，}r=1&32+5001=5033\\
\text{下梯形参数但未作运行段修正，}r=2&2464+121=2585\\
\text{本文}&2464+121-1=2584\\
\text{M4}&2^{5(5+1)/2}=32768.
\end{array}$$
$r=s-2=3$ 时高秩顶点和相应低秩边均为空，下梯形参数给 $N_{12}=66436$，不影响最小值。

## 4. 适用范围及对 $R_n,B_n$ 的影响

1. 本文提供的是固定阶下、覆盖所有因子秩的总顶点不等式。它没有给出 $\log t=O(s)$，也没有改变渐近上仍更强的 M4 形式 $\log_2t\le s(s+1)/2$。
2. order-5 的新阈值是 $t\ge2585\Rightarrow s_{\min}\ge6$。小于五阶的分解可用零块补到五阶，配对与秩不变，所以同一阈值也统一适用于 order $\le5$。
3. 对单个 $n$ 量子位 Hamiltonian，$t\le2^n$。把该有限阶界转成最坏阶下界仍远弱于已有的 $n^{5/4}$、$n^{5/3}$ 型结果。因此 **$R_n$ 和 $B_n$ 的已知上下界均不改变**。
4. 本文不改进 M115 的共同 SOS 空间维数结论 $b(E)\le5\Rightarrow t\le32$，不声称 rank-one facet 具有抛物线 Betti 界，也不构造达到 $2584$ 的分解。

## 5. 可运行核验

随附 `verify-dual-run-charging.py` 进行两类精确检查：

* 用 M115 的 Chern 类公式独立计算 $N_q$，核对闭式以及 order-5 的全部阈值和比较值；
* 穷举长度 $3\le t\le11$ 的所有循环低秩顶点子集，核验运行段数及恒等式 (5)，从而核验计费步骤的全部组合分支；
* 用确定性数值 QR 例核验右正交变换确实保持 $ZZ^T$ 并产生固定下梯形（该数值项只是对代数证明的补充）。

运行
```bash
python3 verify-dual-run-charging.py > verify-dual-run-charging-output.txt
```
脚本只核验显式整数算术和有限循环恒等式；M40、M115 引理 B、Bhardwaj 低秩计数及入射秩互补由上述证明承担，不以脚本代替。

## 6. 独立 QL 证明与 order-6 补充

另两份独立报告分别用 QL/LQ 规范证明了同一下梯形轨迹：对任意 $Z\in\mathbb R^{s\times r}$，右乘实正交矩阵 $Q$ 可使 $ZQ$ 的前 $r$ 行下三角且 $ZQQ^TZ^T=ZZ^T$。这包括主子块奇异与列亏秩情形，因此固定参数空间维数确实是 $sr-r(r-1)/2$。其低秩顶点 Betti 界和 M80 的高秩入射计费均与第 1–3 节一致，不需要主子分支或稠密开集假设。

order 6 时取 $r=2$，维数 $11$，对应 $N_{11}=22148$ 和 $C(6,2)=44529$。未作运行段修正时为 $66677$，而第 2 节的 $c\ge1$ 修正给
$$t\le22148+44529-1=\boxed{66676}.$$
其余分支均更大。该数值补充属于 M119 的同一一般定理，不另设结果编号。独立脚本 `verify-ql-gauge-betti.py` 和 `verify-lq-gram.py` 已分别核对这些恒等式与阈值。
