# M117｜选择性 Choi–Veronese 秩一化、共同 SOS 维数及总顶点计费

## 0. 结论与量词

令 $E=\{a_1<\cdots<a_t\}\subset\mathbb R$，$t\ge3$，并令
$$P_E=\operatorname{conv}\{(a,a^2):a\in E\}.$$
固定任意一支实对称 PSD 松弛因子分解
$$\ell_e(v)=\langle U_v,W_e\rangle,\qquad U_v,W_e\in\mathbb S_+^s,$$
其中 $v$ 遍历 $P_E$ 的全部 $t$ 个顶点，$e$ 遍历全部 $t$ 条边，$\ell_e$ 是相应边的非负支撑函数。这里不要求该分解来自某个特殊代表，不要求 Slater、极值性、有理系数或共同对角化。若它来自一个带 $m$ 个实辅助变量的提升，$m$ 可以是任意有限数，下面的构造不依赖于 $m$。

记 $r_v=\operatorname{rk}U_v$、$\rho_e=\operatorname{rk}W_e$。沿用 M80/M115 的记号
$$C(s,k)=\prod_{j=s-k+1}^{s}\frac{3^j+1}{2}-1\quad(1\le k\le s-2),
\qquad C(s,0)=0,$$
$$N_s=\frac{\mathcal B_{s-1}}2\quad(s\ge3),$$
其中 $\mathcal B_m$ 是 $\mathbb{CP}^m$ 中非奇异复四次超曲面的总 Betti 数。本文先证明以下构造性结果。

**定理 A（选择性秩一化）。** 对每个整数 $1\le k\le s-2$，存在同一 $P_E$ 的 order-$sk$ 实对称 PSD 松弛因子分解
$$\ell_e(v)=\langle \widehat U_v^{(k)},\widehat W_e^{(k)}\rangle,$$
使
$$\operatorname{rk}\widehat U_v^{(k)}=1\quad(r_v\le k),\qquad
\operatorname{rk}\widehat U_v^{(k)}=r_v>k\quad(r_v>k),$$
而 $\widehat W_e^{(k)}=I_k\otimes W_e$。因此新分解中秩一顶点恰好是原分解中秩至多 $k$ 的顶点。

构造是显式的：低秩顶点用 Cholesky 因子的向量化，高秩顶点用 $e_1e_1^T\otimes U_v$。它不是把秩一块作形式直和；第 1 节对所有顶点、所有边逐内积验证松弛等式。

**推论 B（任意因子秩到共同 SOS 维数的桥）。** 令 $r=\max_v r_v$（M76 给 $1\le r\le s-2$），则
$$\boxed{b(E)\le sr,\qquad t\le N_{sr}.}$$
这里 $b(E)$ 是最小实函数空间维数，使每条边的松弛限制到 $E$ 都是该空间中有限个函数的平方和。特别是，任意 order-$s$ 分解都满足 $b(E)\le s\,\max_v r_v$；并未假设原顶点因子秩一。

**定理 C（包含全部秩档的总顶点界）。** 对每个固定分解，
$$\boxed{t\le \min_{0\le k\le s-2}
\left(\mathbf 1_{k\ge1}N_{sk}+C(s,s-k-2)\right).}$$
$k=0$ 的项定义为 $C(s,s-2)$。此外
$$N_s=\frac{3^s+4s-4+3(-1)^s}{8},$$
且 $N_s<C(s,1)$，而 $2\le k\le s-2$ 时 $C(s,k)<N_{sk}$。因而把定理 C 与 M80 合并后，所得总界恰为
$$\boxed{t\le \min\left\{M_{80}(s),\;N_s+C(s,s-3)\right\},}$$
其中 $M_{80}(s)=\min_{0\le k\le s-2}\{C(s,k)+C(s,s-k-2)\}$。换言之，Choi–Veronese 接口在 $k\ge2$ 时严格弱于已经可用的通用低秩计数，只有 $k=1$ 的抛物线 Betti 改进能进入总界。

直接代入得 order-5 的总顶点界
$$\boxed{t\le N_5+C(5,2)=32+5001=5033,}$$
而 M80 的相应界为 $5122$。这处理的是全部顶点，不是只数秩一子集。order-4 处公式给 $52$（用 M110 的秩一界 $10$ 可给 $50$），但 Bhardwaj 的任意多边形定理已有 $V(4)\le12$，故本文不声称 order-4 总界有新颖性。

这些结论不改变 $R_n,B_n$ 的渐近上下界，也不改进 M4 的 $\log_2t\le s(s+1)/2$ 的渐近常数。

## 1. 定理 A：全部边和全部秩档的精确构造

固定 $1\le k\le s-2$。把 $\mathbb R^k\otimes\mathbb R^s$ 与 $\mathbb R^{sk}$ 认同，采用列优先向量化：若 $V=[v_1\ \cdots\ v_k]\in\mathbb R^{s\times k}$，则
$$\operatorname{vec}(V)=(v_1^T,\ldots,v_k^T)^T.$$

对 $r_v\le k$ 的顶点，取 $V_v\in\mathbb R^{s\times k}$ 使
$$U_v=V_vV_v^T;$$
例如把通常的 Cholesky 因子补零列到 $k$ 列。定义
$$x_v=\operatorname{vec}(V_v),\qquad \widehat U_v^{(k)}=x_vx_v^T.$$
因 $U_v\ne0$，$x_v\ne0$，所以该因子恰为秩一。

对 $r_v>k$ 的顶点，定义
$$\widehat U_v^{(k)}=J\otimes U_v,\qquad J=e_1e_1^T\in\mathbb S_+^k.$$
其秩为 $r_v>k$。最后，对每条边统一取
$$\widehat W_e^{(k)}=I_k\otimes W_e.$$
这些矩阵均为实对称 PSD，阶数均为 $sk$。

低秩顶点的全部边内积满足
$$\begin{aligned}
\langle x_vx_v^T,I_k\otimes W_e\rangle
&=x_v^T(I_k\otimes W_e)x_v\\
&=\sum_{q=1}^k v_{v,q}^TW_ev_{v,q}\\
&=\operatorname{tr}(W_eV_vV_v^T)
=\langle U_v,W_e\rangle=\ell_e(v).
\end{aligned}$$
高秩顶点则因 $\operatorname{tr}J=1$ 而满足
$$\begin{aligned}
\langle J\otimes U_v,I_k\otimes W_e\rangle
&=\langle J,I_k\rangle\,\langle U_v,W_e\rangle\\
&=\operatorname{tr}J\,\langle U_v,W_e\rangle
=\ell_e(v).
\end{aligned}$$
所以对每个 $v$ 和每条 $e$，包括入射零配对及所有非入射严格正配对，新分解都精确复制原松弛矩阵。秩的结论由构造立即得到，定理 A 证毕。$\square$

### LMI、辅助变量和投影的准确转写

定理 A 本身是完全显式的 slack factorization 命题，不需要辅助变量。若一定要写成题面的一支 LMI，M2 的因子分解—提升等价给出：存在某个有限 $m'$ 和一支 order-$sk$ 实对称铅笔，其在平面 $(x,y)$ 上的投影**恰好**为 $P_E$。可取
$$0\le m'\le T_{sk}-3,\qquad T_{sk}=\binom{sk+1}{2};$$
事实上可取 $m'=\dim\operatorname{span}\{\widehat U_v^{(k)}\}-3$。这里没有声称新辅助变量是原辅助变量的显式函数，也没有声称 $m'\le m$；这些是存在性转写所不需要的额外结论。

## 2. 推论 B：秩一 Veronese 像与共同平方空间

取 $k=r:=\max_v r_v$。由 M76，$r\le s-2$，故定理 A 可用，且没有高秩分支。于是全部 $\widehat U_v=x_vx_v^T$ 都是秩一，所有边仍精确成立。

令 $S=sr$，并令 $f_1,\ldots,f_S$ 是 $E$ 上的坐标函数
$$f_\alpha(a_v)=(x_v)_\alpha\qquad(1\le\alpha\le S).$$
对每条边 $e$，作任意有限实 PSD 分解
$$\widehat W_e=\sum_{q=1}^{R_e}y_{e,q}y_{e,q}^T,\qquad R_e=\operatorname{rk}\widehat W_e\le S.$$
则
$$\ell_e(a_v)=\sum_{q=1}^{R_e}(x_v^Ty_{e,q})^2
=\sum_{q=1}^{R_e}g_{e,q}(a_v)^2,$$
其中
$$g_{e,q}=\sum_{\alpha=1}^S(y_{e,q})_\alpha f_\alpha.$$
因此所有边的全部平方都来自共同空间 $\operatorname{span}\{f_1,\ldots,f_S\}$，维数至多 $S$，即 $b(E)\le sr$。再对这支全部顶点秩一的 order-$sr$ 分解应用 M115，即得 $t\le N_{sr}$。$\square$

这一证明也明确回答了非负截面和连续有限像的量词：不是只对各秩一块分别作 Kronecker 展开，而是先得到同一 $P_E$ 的一支完整 order-$sr$ 因子分解，再使用 M115 的全轨迹非负四次型及其零集的连续有限像论证。

## 3. 定理 C：低秩 Betti 计数与高秩入射收费

固定 $1\le k\le s-2$，写
$$\mathcal L_k=\{v:r_v\le k\},\qquad \mathcal H_k=\{v:r_v>k\}.$$
对定理 A 的 order-$sk$ 分解应用 M115 的一般阶公式。新分解的秩一顶点恰为 $\mathcal L_k$，故
$$|\mathcal L_k|\le N_{sk}.\tag{1}$$

若 $v\in\mathcal H_k$，M80 所用的真实入射秩互补给每条入射边 $e$：
$$\rho_e+r_v\le s-1,$$
从而
$$\rho_e\le s-1-r_v\le s-k-2=:\ell.$$
所以 $\mathcal H_k$ 的两条入射边都属于 $\mathcal E_\ell=\{e:\rho_e\le\ell\}$。对高秩顶点—低秩边的端点入射关系计数，
$$2|\mathcal H_k|\le2|\mathcal E_\ell|,$$
即 $|\mathcal H_k|\le|\mathcal E_\ell|$。对极体应用 Bhardwaj/M80 的低秩因子计数得
$$|\mathcal E_\ell|\le C(s,\ell).$$
$\ell=0$ 时没有非零 PSD 因子可属于 $\mathcal E_0$，上述论证直接给 $\mathcal H_k=\varnothing$，与 $C(s,0)=0$ 一致。结合 (1) 得
$$t=|\mathcal L_k|+|\mathcal H_k|\le N_{sk}+C(s,s-k-2).\tag{2}$$

$k=0$ 时 $\mathcal L_0=\varnothing$，所有顶点都是高秩，入射计费直接恢复 $t\le C(s,s-2)$。$k=s-2$ 时由 M76 的 $r_v\le s-2$ 知所有顶点均在 $\mathcal L_k$，右端为 $N_{s(s-2)}$。对全部 $k$ 取最小即得定理 C 的第一式。$\square$

## 4. $N_s$ 闭式及接口支配比较

### 4.1 闭式

M115 给
$$\chi_m=4\sum_{j=0}^{m-1}(-4)^{m-1-j}\binom{m+1}{j}.$$
由 $(1-4)^{m+1}$ 的二项展开，末两项分别为 $-4(m+1)$ 和 $1$，所以
$$(-3)^{m+1}=16\sum_{j=0}^{m-1}(-4)^{m-1-j}\binom{m+1}{j}-4(m+1)+1.$$
因此
$$\chi_m=\frac{(-1)^{m+1}3^{m+1}+4m+3}{4}.$$
再用 $N_s=\mathcal B_{s-1}/2$ 以及 M115 的奇偶公式：

- $s$ 为偶数时 $N_s=\chi_{s-1}/2=(3^s+4s-1)/8$；
- $s$ 为奇数时 $N_s=(s-1)-\chi_{s-1}/2=(3^s+4s-7)/8$。

两式合并即
$$N_s=\frac{3^s+4s-4+3(-1)^s}{8}.\tag{3}$$

### 4.2 为什么只有 $k=1$ 能改进 M80

$k=1$ 时
$$C(s,1)=\frac{3^s-1}{2},$$
而 (3) 给
$$8(C(s,1)-N_s)=3\cdot3^s-4s-3(-1)^s>0\qquad(s\ge3).$$

下面设 $2\le k\le s-2$，并写
$$M=sk-\frac{k(k-1)}2.$$
因为 $k\ge2$，有 $M\le sk-1$。又 $j\ge s-k+1\ge3$，所以
$$\begin{aligned}
C(s,k)+1
&=2^{-k}3^M\prod_{j=s-k+1}^s(1+3^{-j})\\
&<2^{-k}3^M\exp\left(\sum_{j=3}^{\infty}3^{-j}\right)\\
&\le \frac14\,3^{sk-1}e^{1/18}
=\frac{e^{1/18}}{12}3^{sk}
<\frac18\,3^{sk}<N_{sk}.
\end{aligned}$$
最后一步使用 $e^{1/18}<3/2$ 以及 (3) 中 $4sk-4+3(-1)^{sk}>0$。故 $C(s,k)<N_{sk}$。

于是对每个 $k\ge2$，
$$N_{sk}+C(s,s-k-2)>C(s,k)+C(s,s-k-2),$$
右端已经是 M80 的一个阈值项。故把定理 C 与 M80 取最小后不弱于 M80，且只能经 $k=1$ 改进 M80，可写为所述两项最小值。这个比较是精确的接口限制：它不证明其他嵌入必然失败，但证明“order-$sk$ Choi 向量化 + 通用 $N_{sk}$”在 $k\ge2$ 不可能产生超出原秩计数的新总界。

### 4.3 小阶数值与主问题边界

由定义，
$$C(5,1)=121,\qquad C(5,2)=5001,\qquad C(5,3)=70027,$$
$$N_5=32.$$
M80 在 $s=5$ 的最优项为
$$C(5,1)+C(5,2)=5122.$$
本文 $k=1$ 项为
$$N_5+C(5,2)=5033,$$
所以任意 order-5 实对称 PSD 提升的抛物线多边形均有 $t\le5033$。这是所有秩档的总界；高秩顶点由第 3 节的入射低秩边集合控制。

在 $s=4$ 时，公式给 $N_4+C(4,1)=12+40=52$，M110 可把 $N_4$ 换成 $10$ 而得 $50$；但已有任意多边形 $V(4)\le12$ 更强。在 $s\ge6$ 时是否采用本文项均由与 $M_{80}(s)$ 取最小决定，不声称逐项改进。

对局部谱有 $t\le2^n$，这些固定小阶结论至多给有限阈值的加强；渐近上仍为 M4 的 $\log_2t=O(s^2)$ 更强。因此
$$c_0n^{5/4}\le R_n\le C2^{n/3},\qquad
c_1n^{5/3}\le B_n\le24\,2^{n/2}$$
保持原样。

## 5. 可运行核验

随附 `verify-choi-veronese.py` 使用 SymPy 精确检查：

1. $3\le s\le40$ 时，(3) 与 M115 的 Chern–Euler/Betti 定义一致；
2. $3\le s\le40$ 的全部允许 $k$，验证 $k=1$ 时 $N_s<C(s,1)$、$k\ge2$ 时 $C(s,k)<N_{sk}$，并核对定理 C 与 M80 合并后的两项最小公式；
3. 用符号矩阵验证低秩向量化和 $J\otimes U$ 两类内积恒等式；
4. 输出 order-5 的 $5033$ 与 M80 的 $5122$，并提示 order-4 已有更强的 $V(4)\le12$。

脚本只核验代数恒等式和算术，不替代 M80 的入射互补、极体计数或 M115 的 Smith/Betti 定理；这些外部量词已在上述证明中逐项标明。
