# 问题 M｜结论、证明入口及适用范围

对应 [问题定义 §3–4](<../../MATH-PROBLEM.md#L105-L146>)。下文一支实对称铅笔的阶数为 \(s\)，实辅助变量数为 \(m\)；直和按总阶数计。**直接**指 \(m=0\)，**提升**允许任意 \(m\)。除特别标明外，尺寸下界允许任意实系数，不计求系数的时间。令 \(d\) 为输出坐标数，按题面求和公式 \(d=r+1\)。

## 1. 先看最强的无条件结论

**不存在对全部 5-局部元组统一成立的次指数 LMI 尺寸上界。** 取 \(Z=\operatorname{diag}(1,-1)\) 和
\[
 A_{ijk}=Z_iZ_jZ_k\qquad(1\le i<j<k\le n).
\]
这些矩阵可交换、实对角、只作用在三个位上，联合体满维且只有 \(\binom n3\) 个输出坐标。其最小实提升阶数满足
\[
 2^{cn}<s_{\min}\le 2^n\qquad(n\ge n_0),
\]
其中 \(c>0,n_0\) 是绝对常数，**即使辅助变量不限**。上界可用 \((2^n,2^n-1-\binom n3)\) 的对角铅笔。一个保守的下界见证为 \(c=2^{-10000}, n_0=2^{10000}\)。常数很小，但与 \(n\) 无关，取 \(\varepsilon=c\) 已否定题面 §4.3 的全称命题。

### 短证明路线

1. [M6 §1](<06-local-lower.md#L12-L29>)：联合体是三次字符向量的凸包。若有 \(s\) 阶提升，则一整族非负仿射式的值矩阵都有一个共用列因子的 \(s\) 阶半正定分解。这一步使用严格可行化、SDP 对偶与最大行列式归一化。
2. [M6 §2](<06-local-lower.md#L31-L69>)：用三元集合的扩张和有限符号和构造 \(0\le f\le1\) 与带符号测试函数 \(D\)。它在低次平方上非负，却满足 \(\mathbb E[D\,T_\rho f]=-\rho^3/2\)。这是对任意充分大规模的存在性论证，不是抽样验证。
3. [M5 §1–3](<05-weighted-square.md#L12-L131>)：证明非交换的二点迹幂不等式，先加旧权，再逐位做矩阵平方根分解。对同一个列函数 \(Q\) 得到 \(T_\rho Q=FF^T\)，并控制其加权 Gram 矩阵的 Schatten 范数。\(F\) 的列数可以很大，估计保留了全部二项式重数。
4. [M6 §3–4](<06-local-lower.md#L71-L132>)：总次数高的项用 Schatten 尾界；其余项按随机坐标子集上的次数另行估计。若 \(s\le2^{cn}\)，两部分误差都不足以产生上面的固定负值，矛盾。这里用到的是线性指数，不是 \(2^{\Omega(n/\log^2n)}\) 或 \(2^{\Omega(\sqrt n)}\)。

## 2. 任意输入的精确结果

| 对象 | 结论 | 证明 |
|---|---|---|
| 联合体的几何 | 仿射包由无迹部分的秩确定。暴露面由最大特征子空间给出；在压缩上迭代得到所有面。纤维最大秩态支撑上的全部压缩均为标量，当且仅当该点为极点。 | [M1 §1–2](<01-joint-body.md#L5-L39>) |
| 谱体性 | 不总是谱体。单位圆盘和外点的凸包有非暴露极点；其最小对恰为 \((3,1)\)。给出任意维的二次像及行列式充要判据，平面有无需搜索阶数的判据。 | [M1 §3–5](<01-joint-body.md#L41-L114>) |
| 一般 LMI 尺寸 | 给出环境等式的精确代价、由实 PSD 分解左跨度确定的逐阶最小变量数，以及求最小阶和同阶最少变量的有限实代数判据。阶和变量数不必同时达到各自最小值。 | [M2 §1–3](<02-size-profile.md#L7-L81>) |
| 条目有理的通用提升 | 若仿射维数 \(q\)、余维 \(c=d-q\)，可用 \((\sigma_c(2D-1),D^2-1-q)\)。这里 \(\sigma_0(k)=k\)；余维正时取满足 \(s(s+1)/2\ge k(k+1)/2+c+1\) 的最小 \(s\)。另有不分支公式。 | [M2 §4](<02-size-profile.md#L83-L111>) |
| 二阶谱矩体 | \(t\ge3\) 个不同谱点给相邻割线和首尾割线；直接最小阶 \(t\)。特征多项式递推给无需求根的实 Hankel 提升，重根亦适用。全部 Pareto 对由有界矩形内的有限分解测试确定。 | [M3](<03-spectral-moments.md>) |
| 投影后边数 | 每个 \((s,m)\) 多边形提升都满足 \(t\le s(s-1)^m\) 和 \(\log_2 t\le s(s+1)/2\)；另有随有效辅助维数变化的二项式界和谱域超越次数界。 | [M4](<04-lift-bounds.md>) |
| 退化情形 | 单个观测量的区间最小对为 \((2,0)\)，包括单点。平面中点为 \((2,0)\)，非退化线段为 \((3,0)\)。按 \(A_0,A_1\) 的公式，\(r=1\) 不自动是区间。端点不一定能由输入域内的直接铅笔给出。 | [M3 §1–3](<03-spectral-moments.md#L5-L65>) |

最简的谱矩直接铅笔是以下各一次式的对角直和。若 \(a_1<\cdots<a_t\) 且 \(t\ge3\)，则
\[
 y-(a_i+a_{i+1})x+a_i a_{i+1}\ge0\ (i<t),\qquad
 (a_1+a_t)x-a_1a_t-y\ge0.
\]
这是有序谱公式，不等于声称它对矩阵条目有理。对 \(D\ge3\)，若只允许条目有理运算，[M3 (3)](<03-spectral-moments.md#L30-L43>) 给 \((D,D-3)\) 描述。

### 任意谱点的精确立方根阶提升

对上面的任意 \(t\) 个不同实数，不要求来自局部矩阵，[M15 定理 H](<15-cubic-root-lift.md#L1-L15>) 给出
\[
 (s,m)=\big(O(t^{1/3}),\ O(t^{2/3})\big),\qquad
 \text{更一般地 }\ (s,m)=\big(O(t^\alpha),\ O(t^{1-\alpha})\big)\quad(1/3\le\alpha\le1/2).
\]
这是实对称、无误差的表示，系数可在有序谱上分支作有理运算。证明的关键步骤：

1. [M13](<13-weighted-intervals.md>) 给出间距无关的加权分色；[M14](<14-dense-interval-selection.md>) 改为每次取走至少 \(1/102\) 的区间。两者用相同的段内和段外权重形式。
2. [M15 §1–3](<15-cubic-root-lift.md#L17-L73>) 给出非连续边子集的分组与非负分解，段外差额在整个参数矩形上非负，用三个非负乘积精确表示。
3. [M15 §4–5](<15-cubic-root-lift.md#L75-L141>) 把不同段的局部对角因子放在同一矩阵空间的互无偏基上，跨段配对只依赖两个迹。按 §2 的插值补差后进行实化、线性消元，得到单铅笔。

## 3. 仅限一个 5-局部矩阵的二阶谱矩体

这个类的输出固定为两个坐标。第 1 节的三体联合体反例并不属于这个类。下面逐项列出量词，避免把限制性结论当成一般不可能性。

| 允许的表示 | 已证明的结论 |
|---|---|
| 直接，或 \(m\le M\) 为常数 | 二进等距的 1-局部输入有 \(2^n\) 个顶点，直接最小阶 \(2^n\)，有界辅助数时至少 \(2^{n/(M+1)}\)。但同一输入有 \((2n,n-2)\) 对角提升。[M4 (4)](<04-lift-bounds.md#L59-L64>)、[M7 §1](<07-local-moments.md#L5-L28>) |
| 任意实系数对角提升 | 5-局部内最坏阶为 \(\Theta(2^{n/2})\)。下界由一族全置换谱的 2-局部矩阵达到；上界也适用于所有 Hermitian 输入。[M8 定理 C](<08-local-algebraic-rank.md#L5-L55>) |
| 对角块加有限非标量部分 | 若非标量块满足 \(\sum_j k_j^2\le n/100\)，上族仍须至少 \(2^{n/2}/8\) 阶。对一般块型还有逐顶点的秩条件及系数域约束。[M8 §3–6](<08-local-algebraic-rank.md#L57-L145>) |
| 一般实对称块，特殊谱 | 在 \(k+1\) 比特上有 2-局部族：直接阶 \(2^{k+1}\)，对角提升阶至少 \(\sqrt{(2^k-1)/(2k+1)}\)，但两个三阶非对角块就使有理提升达到 \((12k+6,6k-5)\)。因此禁止从对角下界反推一般提升下界。[M7 定理 B](<07-local-moments.md#L30-L103>) |
| 正则统一公式 | 若仿射输出的系数在零输入可微，且提升域固定或在零点满足有界、严格可行和连续性条件，则有指数障碍；分片公式有总尺寸障碍。[M9](<09-uniform-families.md>) |
| 不限制原像选取方式 | [M10](<10-moment-reductions.md>) 证明了与任意函数空间平方和维数的次指数等价，并把最坏输入归约到有理 Pauli 系数、无重根。稀疏单项式和低阶 Schur 补插值的障碍只适用于相应见证形式。 |

### 新的精确结论与方法界限

- **分组下界。** 允许每个顶点自由选一个可行原像。若它们能分成 \(g\) 组、每组在一套共同基下合同对角化，则 M8 的全置换输入要求 \(2^n\le4g(s+3)\min(s,m+3)\)。在 \(g\le s^c\)、固定 \(0\le c\le1\) 时，最坏最小阶恰为 \(\Theta(2^{n/(2+c)})\)，\(c=1\) 时与立方根阶匹配。不能把组数假设删去。[M18 定理 K](<18-basis-tradeoff.md#L5-L19>)
- **可压缩子族。** 当逐位取值的最小间距不低于后续各位总跨度时，若谱为 \(e\) 条边的分层图的路径值集，则存在 \((21e,21e-3)\) 以内的对角提升（至少三个谱点）。允许重复路径、删点和区间端点相接。[M16 定理 I](<16-shared-suffix-lift.md>) 对不交张量块之和，若满足同一弱分离条件，块内不同根数为 \(r_i\)，则可直接用矩阵条目有理构造 \((O(\sum r_i^2),O(\sum r_i^3))\) 的实铅笔。若最大块比特数为 \(o(n)\)，两项都是次指数。[M17 定理 J](<17-rational-spectral-coefficients.md#L52-L87>)
- **近似和精确不可混用。** [M11](<11-relative-slacks.md>) 给出保留全部零项的逐项相对近似，PSD 秩上界只依赖误差，不依赖顶点数；这不是精确 LMI。若要求相邻两列共享非负端点表并精确相乘，则该表普通秩至少 \(t-2\)，且偶数 \(t\ge6\) 可取等号。[M12](<12-endpoint-rigidity.md>)

### 不加任何上述限制时的最坏值

令 \(R_n=\max_A\min s\)，\(B_n=\max_A\min\max\{s,m\}\)，其中 \(A\) 遍历单个 5-局部 Hermitian 矩阵，最小值逐输入另选任意实提升。[M19](<19-local-spectral-dimension.md#L95-L111>) 证明局部谱域的超越次数可以达到全部局部参数数目的 \(1-O(\log n/n)\) 倍。与 M15、M8 合起来，充分大 \(n\) 有绝对正常数 \(c_0,c_1,C\) 使
\[
 c_0 n^{5/4}\le R_n\le C\cdot2^{n/3},\qquad
 c_1 n^{5/3}\le B_n\le24\cdot2^{n/2}.
\]
[精确计数及有理单谱归约](<10-moment-reductions.md#L64-L83>)。由去冗余有 \(R_n\le B_n\le R_n(R_n+1)/2\)，二者的次指数性等价，但一个分量的上界不能直接替换另一个分量的上界。

**尚未判定：** \(\limsup_n(\log_2 R_n)/n\) 为零还是正数。M6 已经否定所有元组的全称命题，但单矩阵二维子类的这个问题仍需独立证明。M19 说明仅增加谱参数数目的计算精度不够；M18 说明任何次指数阶的候选都必须允许某些输入使用 \(2^{n-o(n)}\) 个不同基组。

## 4. M20–M130：新构造、严格归约与勘误

**总范围仍与 §3 一致：全局最坏值没有被新的指数阶结论改变。** $R_n,B_n$ 的次指数问题仍开放。下面的构造和归约不得被读成一般 5-局域上界，障碍也不得被读成一般提升下界。

### 4.1 新不变量与可压缩类

- [M20](<20-projective-regular-spectra.md>)、[M21](<21-projective-profile-invariance.md>)、[M23](<23-rotated-regular-chain.md>)、[M25](<25-projective-sos-profile.md>)：射影正则谱有对数阶提升。有界实射影变换保持完整 $(s,m)$ 剖面和公共平方维数 $\beta$；旋转后的三阶块链给出 $(3r-3,2r-3)$，另一个共同三角证书给 $b,s\le2r-1$、单块 $m\le2r^2-r-3$。不能把两种构造的优点合并为 $(2r-1,2r-3)$。
- [M24](<24-common-rank-two-certificates.md>)：任意 $t\ge4$ 点谱有公共 $(t-1)$ 维加权超平面，每条边至多在其中用两个平方，故 $b,s\le t-1$。**不推出辅助数为 $t-4$**：外积 PSD 因子可有更大张成维数。
- [M96](<96-lagrange-common-kernel.md>)：交替导数插值多项式严格正，配合拉格朗日矩核把 M24 改进为公共 $\lfloor(t+3)/2\rfloor$ 维空间，每条边仍至多两个平方，故 $b,s\le\lfloor(t+3)/2\rfloor$。该维数只在同一交替插值/矩恒等式认证接口内最优；渐近不优于 M15，辅助数仍由外积张成决定。
- [M100](<100-common-square-tradeoff.md>)：令 $\beta_k(E)$ 为每边至多 $k$ 个平方的共同空间最小维数，则 $\beta_k(E)\le C(t/\sqrt k+t^{2/3})$，$k\ge2$ 时可再与 M96 取最小。连续块外用左右各三个平方精确补值，块内 PSD 转换保留 $s\operatorname{rk}W\le s^2$ 项数。射影正则族排除逐谱 $\beta_k\ge ct/k^\gamma$；优化 LMI 阶仍弱于 M15，主界不变。
- [M102](<102-secant-polygon-lift.md>)：任意 $K\subset\mathbb R$ 上首一、可分、全实根且 $t\ge5$ 的 $f$ 都有 $K$-有理 order-$(t-1)$、$t-3$ 辅助的抛物线提升，与 $\Gal(f/K)$ 无关。Lagrange距离引理给严格闭多边形余量，中心幂向量使全部因子等变，系数由幂和下降。故一般 $S_t$ 不排除 $r<t$；仅比 M3 有理上界少一阶，主区间不变。
- [M104](<104-half-order-rational-lift.md>)：同一全量词下改进为 $K$-有理、Slater 的 order-$(\lfloor t/2\rfloor+2)$、至多 $t-3$ 辅助提升。奇偶 $r=t-2$ 分别以基态正插值或小正最高次系数保持正性，再用未加权矩核的 $K$-多项式基和幂和下降；仍满足公共列空间与闭平面 Gram 条件。$t\ge7$ 优于 M102，不称最小，主区间不变。
- [M114](<114-covariant-mobius-lifts.md>)：任意整数倍频的 Chebyshev 切线余项写成两个三角平方，按素因子迭代，覆盖所有至少三点的有限实 Möbius 轨道。正则轨道 order-$\beta_{\mathrm c}(N)$，一般非正则二面体轨道 order-$\beta_{\mathrm d}(n)$，均有公共协变 Fourier 空间、全部边 SOS、精确投影、辅助 $\le\min\{t-3,b(b+1)/2-3\}$ 和 Slater。恢复 M25，正则 $3^r$ 阶 $4r-1$、一般 $D_{3^r}$ 阶 $4r+1$；不证短局域实现或最优阶。
- [M27](<27-strongly-ordered-subset-sums.md>)：强二进权 1-局域子集和共用 $1+n+\binom n2$ 维二次布尔空间，故 $b,s=O(n^2)$。它不扩至一般 1-局域权。
- [M28](<28-mobius-arithmetic-orbits.md>)：等差谱的全部有限 Möbius 像有 $O(n)$ 提升；区间无极点时 $s,b$ 均与原谱相同。交比证据表明该轨道与射影正则轨道不重合。
- [M31](<31-symmetric-spectral-classes.md>)：全局置换对称输入至多 $\lfloor(n+2)^2/4\rfloor$ 个不同谱点，对应 $s=O(n^{2/3})$、平衡 $O(n)$，不可能是因子式的最坏候选；$SU(2)$ 与增长的乘积对称仍有指数重数，不能同样压缩。
- [M34](<34-controlled-sqrt-spectra.md>)：受控二局域根谱 $\{\pm\sqrt{h^2+(c\cdot s)^2}\}$ 的精确结构及其非 1-局域性。代数独立参数使正根 $\mathbb Q$-线性独立，故 $m\ge3$ 时不能等同任何 1-局域子集和谱；这不是其提升尺寸界。
- [M36 §2–3](<36-inverse-spectrum-and-lipschitz.md>)：半代数参数非实现界及抛物线插删点 Lipschitz 界仍保留：**但其 §1 的块实现与相关上界已撤回，见 M39，不得继续引用。**
- [M38](<38-generic-coalescence.md>)：碰撞闭包保持固定阶 PSD 尺寸。可把统一上界归约到稠密一般系数集，且极大硬实例有单谱、代数独立、排序稳定的开片；实闭域代数化不降低 PSD 阶。
- [M42](<42-banded-root-transfer.md>)：任意 $h>0$ 与有限正根集的分带归约。各带若有 $(k_g,m_g)$ 齐次提升，则全根锥有
  $$S\le6G+6\sum_gk_g,\qquad M\le10G-3+6\sum_gm_g.$$
  单带等差输入准确恢复 M7 的 $(12n+6,6n-5)$。现在真正未决的是未开根 magnitude 带锥的统一尺寸。
- [M43](<43-root-folding-bound.md>)：左/右半折叠有 $s(R)-1\le s(E)\le2s(R)+2$，但代数独立正根没有反射对称性，不能把反射折叠无限迭代。
- [M45](<45-spectral-veronese.md>)：谱平方的张量归约，对称时 $s(A^2)\le s(A)^2$，含零亦适用；一般 Hermitian 对称化后 $s(C^2)\le(2s(C)+2)^2$。反向开方或奇坐标控制仍未证明，不据此推出全局新渐近式。
- [M60](<60-commuting-additive-spectra.md>)：两两交换的至多 5-局域项给 $\sigma(A)\subseteq\sigma(B_1)+\cdots+\sigma(B_M)$。令加和集大小为 $T$，M15 直接给 $s,m=O(T^{1/3}),O(T^{2/3})$ 或平衡 $O(T^{1/2})$；整数盒也可计数。这只覆盖小加和集交换子族，不能由逼近推广。
- [M61](<61-controlled-single-band-lifts.md>)：特定超增长受控二局域根谱的 magnitude 是全套超增长子集和的仿射像，且满足 $R\le r_1+r_2$ 的合法单根带条件。经 M7 与 M52 得 $(S,M)\le(12m,6m-11)$；非等差例 $(1,2,6,26)$ 仍为线性阶。仅覆盖该单带子族。
- [M74](<74-hamming-cubic-certificate.md>)：M64 指定四层边的最小普通布尔平方因子次数恰为 $3$。低八位 256 点具有 79 阶有理正定 Gram，任意高位经 $f(C+H)=f(C)+2CH+H(H-53)$ 及正系数二次恒等式延拓；$\dim V_3=O(n^3)$。仅指定边与层，未完成全谱共同证书。

### 4.2 已证的方法边界与限制性分层

| 结果 | 精确范围，不扩大解释 |
|---|---|
| [M22](<22-geometric-shift-obstruction.md>) | 双曲倍增的基平方根有无限双向平移跨度，排除无限平稳平方证书；不是任意函数空间或 LMI 下界。 |
| [M26](<26-rank-three-information-cap.md>) | 任意正行列缩放归一化的谱松弛分布都有 $2^I\le3$，封顶互信息下界；**不是** $s(E)\le3$。 |
| [M29](<29-parabolic-rank-one-curves.md>) | 整实秩一曲线的谱顶点数至多 $2\delta$，四阶 $\dim L\le8$ 的秩一轨迹至多 8 点；未排除秩二、dim 9/10 或一般四阶。 |
| [M30](<30-span-three-pencil-stratum.md>) | 仅 $\dim W=3$ 且铅笔非退化时，谱超越次数至多 $3T_s+O(s)$；在该分层内有 $s=\Omega(\tau^{1/2})$，未处理一般 $w>3$ 的不定核修正。 |
| [M33](<33-near-arithmetic-degree-obstruction.md>) | 任意小泛型扰动排除 $o(n)$ 次布尔 SOS，不约束一般函数空间或任意 LMI。 |
| [M35](<35-pauli-moment-gap.md>) | 完整非交换 Pauli 矩扩张存在，使权重 $o(n)$ 截断严格不精确；不把分离推广成任意 PSD 松弛分解的障碍。 |
| [M37](<37-controlled-root-parity.md>) | 未增广混合根空间为偶函数，非中央下边严格分离；常数符号增强也失败，但其他 $V$、一般 PSD 的判决仍未解决。 |
| [M40](<40-two-sided-kernel-elimination.md>) | $\dim(U\cap W)\le3$，$u+w\le T_s+3$，且 $\operatorname{trdeg}\le d_s(\min\{u,w\})$；这与 M4/M19 原参数界一致，**没有新的全局改进**。 |
| [M47](<47-three-point-interpolation-classification.md>) | 三节点单调插值由 $\lambda_r$ 精确刻画并可写为实 SDP；Remez 与显式混合幂插值给单侧退化的 $\Theta_u(\log(1/b))$ 次数。另有任意点列的逐间隙证书；均只限插值问题。 |
| [M48](<48-square-root-separation.md>) | 一局域 $H=\sum_{k=1}^5Z_k$ 给 $s(\sigma H)=4>3=s(\sigma(H^2))$；四量子位含零例同为五边形对三角形。只排除无损开方及统一常数 $c<4/3$，未排除较大或多项式开销。 |
| [M49](<49-quantitative-interpolation-separation.md>) | 固定正切正多边形节点及整数一局域 $C_n$ 满足 $\delta>N^2/8$，而 M27 给 $s=O(n^2)$。这是插值次数与小提升的分离，不是 $R_n,B_n$ 下界。 |
| [M50](<50-rational-monotone-reduction.md>) | 无极点严格单调有理插值 $F=f/g$ 有逐输入精确阶界 $s(F(X))\le d^3(2r-1)$，$r=\max\{\deg f,\deg g\}$；三点平台可用一次 Möbius 绕过 M46，但一般低双次数未由该定理提供。 |
| [M51](<51-rational-curvature-obstruction.md>) | 对同一正切底座和强二进一局域谱，中央二阶差商交替迫使 $r\ge N/18+2/3$，而 M27 仍有 $s=O(n^2)$。因此 M50 的统一 $2^{o(n)}$ 有理次数也不存在；不是一般 LMI 下界。 |
| [M52](<52-band-model-classification.md>) | 固定两三矩/$3\times3$ Hankel 模型精确 iff $R\le K\le r_1+r_2$；$K>r_1+r_2$ 有完整伪矩构造，带数增益至多二倍。只分类该模型；真实 magnitude 子锥尺寸仍开放。 |
| [M53](<53-rational-four-point-obstruction.md>) | 固定双次数有理函数对异号分段常值有正逼近误差；三量子位二局域四点谱随内外比趋 $1$ 而迫使双次数无界。即使固定 $n=3$ 也无统一有理次数，仍非 LMI 下界。 |
| [M54](<54-povm-rank-caps.md>) | 行缩放后的 POVM 证书满足 $B_4'\le\operatorname{rank}P$ 与 $B_3'\le(\operatorname{rank}P)^2$；谱松弛秩至多 $3$，故分别封顶 $3,9$，不能产生增长下界。 |
| [M55](<55-saturated-balanced-skeleton.md>) | 仅在 $u+w=T_s+3$ 饱和时，交空间恰三维、联合张成满空间且有正交三部分骨架；代表可以不定，不能无补充地推出乘积零、秩降或新尺寸界。 |
| [M56](<56-near-balanced-octagon.md>) | 一个显式射影正则八谱有四阶分解 $(u,w,\dim I)=(5,7,2)$，顶点秩二、边秩一。它是近平衡实例，不反驳饱和骨架，也不分类一般阶四提升。 |
| [M57](<57-gap-ratio-field.md>) | 任意因子条目所生成的域包含全部谱隙比和 $g_1^2$；通用 $S_D$ 分裂域由此给代数因子域 $D!$ 障碍。任意实系数提升及矩阵阶不受此限制，不能推出全局下界。 |
| [M58](<58-local-galois-monodromy.md>) | **旧证明已撤回**：最短路径分母不必同号，且非线性 Schur 补判别式未单独证明实际谱单值。原草稿的“传递子群含换位即 $S_D$”也不可单独使用；请改读 M63 的双阱/围道证明，M57 的条件域结论不依赖旧证明。 |
| [M63](<63-local-monodromy-corrected.md>) | **实对称**至多 5-局域 Pauli 族的通用谱单值群仍为 $S_D$：双阱使所有首阶路径项同号，围道谱投影给真实二维谱簇及局部对换。全部对换直接生成 $S_D$；只有代数系数轨道界，仍无 PSD 尺寸下界。 |
| [M59](<59-support-rank-cap.md>) | 行空间投影给任意同支撑 $T$ 的实 PSD 阶至多普通秩；简约循环 facet–vertex 支撑的最优 support-only 下界恰为 $3$。这只封顶支撑类证书，**不是**原谱提升上界。 |
| [M62](<62-robust-lmi-complexity.md>) | 整数二局域 Ising 的 $\min-x$ 支撑编码 MAX-CUT；若统一给出总比特长 $T$ 的精确 SDP 与定量内外球，则 $\operatorname{poly}(T)$ 可精确求值。任意实、长比特、无鲁棒球的 $R_n$ 不在其量词内。 |
| [M64](<64-hamming-quadratic-obstruction.md>) | 对全部 $n\ge8$，真实同层全谱相邻边在 $X_4(n)$ 上不能写成至多二次函数的平方和；70点精确对偶、秩28及LDL全正仅否定二次证书空间。 |
| [M65](<65-hamming-affine-obstruction.md>) | 二进扰动下 $X_2(n)$ 的一个全局相邻谱隙没有仿射平方证书；六点精确负赋值与核分解覆盖全部 $n\ge4$。不排除二次、更高次或一般 PSD 提升。 |
| [M66](<66-degree-bridge.md>) | 有理全实 $S_D$ 输入确实存在；另有阶 $2r+1$ 的有理 LMI 端点次数 $2^r$，故一般 LMI 次数界必指数。总域次数可被常数块任意改变，局部共享根次数桥仍开放。 |
| [M67](<67-factor-field-rigidity.md>) | 若全部隙比生成分裂域 $L$，完整 PSD 因子域必含 $L$ 与全部谱根，故相对次数为 $1$、Galois 轨道退化为平凡。原始铅笔域不等于因子域；这否定同一因子域的根轨道尺寸桥，不否定其他方法。 |
| [M68](<68-rank-four-factor-budget.md>) | 任意满维 $t$ 边形的任意四阶实对称 PSD 因子有 $\sum\operatorname{rk}U_i+\sum\operatorname{rk}W_j\le3t$，即至少 $t$ 个秩一因子。收费拼接使用真实相邻零积且界紧；饱和缺陷另有正交补分解，仍不推出全局最小阶界。 |
| [M76](<76-rank-s-factor-budget.md>) | 推广到任意阶：同一因子量词下 $R\le(s-1)t$，加权秩缺陷 $\ge(s-3)t$，且 $s\ge4$ 时至少 $t$ 个因子秩 $\le s-3$。三角垫块全部取等，$s\ge6$ 可无秩一因子；说明高阶只能按非最大秩/缺陷收费。 |
| [M82](<82-rank-spread-equality.md>) | 严格联合像不等式 $d_j\ge\max(r_j,r_{j+1})+1$ 给 $c_j\ge1+|r_j-r_{j+1}|/2$；完整分类 $c_j=1$ 与整体饱和等号族，并以循环总变差及极转置得 $R\le(s-1)t-\max(\Delta_U,\Delta_W)$。任意 $t$ 边形直接对角 LP 可饱和；仍无固定阶顶点界。 |
| [M83](<83-pencil-zero-budget.md>) | 任意真实两端 PSD 因子在其联合像上合同对角化：二元行列式为 $\det S\prod_k(\lambda_k\alpha+(1-\lambda_k)\beta)$，开正象限无零点，端点重数 $d-r$，其余负 ratio 根数恰为像交维数。该接口没有内部顶点根或天然跨边拼接，只封这一收费方式。 |
| [M77](<77-cross-layer-cubic-obstruction.md>) | 均匀权下 $(|x|-2)(|x|-3)$ 是全谱相邻下边，但整个布尔立方体上不能写成三次函数平方和；42阶对偶矩阵与 $G(Q)=-1/4$ 精确成立。这只否定统一 $P_3$ 拼接空间，层增强或任意 PSD 不受限。M85 另说明该单边存在次线性次数、次指数维的证书。 |
| [M85](<85-hamming-layer-chebyshev-obstruction.md>) | 两段常权一局部谱中，真实全谱相邻下边经 $y\mapsto(1-y,y)$ 精确归约到 $(|y|-k)(|y|-k-1)$。LPdWY/KPW 给 $c\sqrt{k(m-k)}\le d_m(k)\le\min\{m,C\sqrt{m(k+1)}\log m\}$；中层为 $\Theta(m)$。故次线性次数的层多项式空间失败，完整或逐层自适应的层多项式空间均需指数维；任意高次低维实函数空间不受限，主界不变。M33 所引精确次数定理 2.5 已复核正确。 |
| [M78](<78-query-interface-no-go.md>) | 对角至多 5-局域 $A$ 的谱函数 $f$ 至多 5 次，任一仿射谱矩拉回至多 10 次，故 $\sup$ 近似次数一致至多 10，不能对这些边松弛函数应用近似次数/有界误差查询下界。阈值化与非对角 oracle 未解决。 |
| [M79](<79-multiband-psd-separation.md>) | 真实二局域完整输入有完整 magnitude/根锥的线性阶提升，但某个合法真根带及其未开根子锥的**任意**实对称 PSD 提升阶至少 $2^{q/4-o(q)}$，任意辅助数。AKW 的一族子带 Hausdorff 分离阻碍“完整小则全带小”的黑盒路线；难子谱未被短局域实现，故非 $R_n,B_n$ 下界。 |
| [M86](<86-local-akw-cap.md>) | 任意分离 5-局域谱族有容量 $\le(C\sqrt{H_n}/\Delta)^{H_n}$，故纯 AKW 下界至多 $O(n^{5/4})$。计算基有界块情形，块迹的低次张成迫使全谱基数（及任一 $\mathbb Q$-独立子集）至多 $B\sum_{j\le5}\binom mj$；一般非块对角实现不排除。M79 难子带的单多边形短局域实现仍开放。 |
| [M87](<87-m15-interface-fixed-point.md>) | M15 的三值矩形补差要求跨块配对落入 $\operatorname{span}\{1,a+b,ab\}$，满秩时迫使跨块 Gram 秩至多 3。显式低相干、满秩实 PSD 反例否定仅靠相干控制替代互无偏基；非负局部宽度加逐块补差的接口最优指数仍为 $1/3$。另给局部 $(\alpha,\gamma)$ 条件相图，绝非一般 PSD 的 $\Omega(t^{1/3})$ 下界。 |
| [M88](<88-multiband-complexity.md>) | 任意 AP 段可由 $O(\log L)$ 个弱超增长权的完全子集和表示，故 $O(\log L)$ 阶；M79 的子带用连续区间数 $r(I)$ 得 $k(U_I)\le(2q+1)r(I)$、$s(F_I)\le12(q+1)r(I)$，困难带因而须 $2^{q/4-o(q)}$ 次交替。全弱超增长受控根谱的多带拼接给 $S\le\min\{2^m,6m^2-6m+24\}$、$M\le3m^2-11m+23$，仅特殊子族，不改主界。 |
| [M80](<80-high-rank-threshold-splitting.md>) | 任意 $N$ 边形的任意固定 order-$s$ 实对称 PSD 松弛分解满足 $N\le\min_k\{C(s,k)+C(s,s-k-2)\}$。低秩顶点/边分别用原文及极体计数，高秩顶点用入射秩互补计费；平衡得 $\log_2(N+1)\le(3/8)(\log_23)s^2+O(s)$。仅改进 Bhardwaj 同类计数的常数，渐近仍弱于 M4 的 $\log_2N\le s(s+1)/2$，更弱于现有 $R_n$ 多项式下界。 |
| [M84](<84-literature-quantifier-audit.md>) | 候选文献逐量词审计：FSP 对数提升限正则三角循环多边形且构造等变；BFMP 反射递归限连续整数等差谱；KSZ/FRT 的下界是 LP 而非 PSD，Scheiderer 只给定性存在性。交比、删点和短局域完整谱实现缺口均有明确说明；未找到关闭主问题的候选，但不把检索结果当作不存在证明。 |
| [M69](<69-projective-field-and-condition.md>) | 有理 Möbius 变换保持可采用的总系数域 $E/F$；新增二量子位 $B_t=A(I-tA)^{-1}$ 例，$\kappa\to\infty$ 而 PSD 阶恒定，排除纯条件数下界。M21 的阶不变性本身不重复计新。 |
| [M70](<70-selective-cones-and-hadamard.md>) | 输出线性可选的抛物线子锥仅为全面、零面及至多两点；两点截面可由原 LMI 加一阶取得，≥3点真子锥不可选。另有满秩 $N_k$ 而 $N_k\circ N_k$ 有二阶 PSD 分解，封死一般 Hadamard 反向尺寸函数，均非全局界。 |
| [M71](<71-normalization-algebraic-representative.md>) | 任意全维实多边形若有序 $r$ 实 PSD 提升，可有同阶 Slater 代表，其全局系数共域 $E=F(\alpha)$ 且 $[E:F]=\exp(O(r^6\log r))$，与面数无关。单支撑额外扩域为 $\exp(O(r^2\log r))$；全体合成仍含面数，无渐近结论。 |
| [M75](<75-m71-independent-audit.md>) | M71 已通过独立逐行审计；Slater强对偶、逐边QE与一次Sampling量词均自洽。文献节号修正为 §37.1，拼块阶按总阶；全部见证仍含面数，不能推出全局界。 |
| [M81](<81-unsplit-normalization-descent.md>) | 有 $k$ 个互异实根的 $m\in K_0[T]$ 若抛物线多边形有 order-$r$ 提升，可不预加分裂域而取同阶 Slater 代表，$\log[E:K_0]=O(r^6\log(k+r))$，且同一 $E$ 上所有根满足 $\log_2[E(\lambda_i):E]=O(r^2)$。$S_k$ 时给明确群次数不等式，但渐近仍只 $r=\Omega(\sqrt{\log k})$，未改变全局区间。 |
| [M89](<89-support-degree-compression.md>) | 紧球面临界值多项式加迹归一化给支撑值次数界；原、对偶最优秩共同得 $[E(\lambda_i):E]\le2^{r+2}C(r+1,\lfloor r/2\rfloor+1)$，即 $\log_2[E(\lambda_i):E]\le(3/8)(\log_23)r^2+O(r)$。单有理方向只需二次恢复，取代 M81 的双方向平方常数；仍不改变主问题范围。 |
| [M90](<90-rational-parabola-lower.md>) | 在 $[t^2]$ 的全部 $t$ 元整数谱中，某个 $I_*$（实际除至多 $N^{3/4}$ 个外全部）有 $s(P_I),b(P_I)\ge(t/170)^{1/4}$。弦分离 $\Delta\ge1/(3t^2)$、半径 $2t^4$ 与 AKW 即证，整数对角项直接实现；一般网格得 $c_a t^{1/4}$。不涉及短局域或超越次数，主界不变。 |
| [M91](<91-lie-algebra-interface-no-go.md>) | 仅要求全部单点 $X_k,Z_k$ 非零就生成满 $M_{2^n}$，但同一支撑可取 $A_*=2^{-1/2}\sum(X_k+Z_k)$，其谱仅 $\{-n,-n+2,\ldots,n\}$，M15 给 $O(n^{1/3})$ 阶提升。故结合代数维数与 Lie 代数维数均不能单独充当 LMI 尺寸下界，只封该接口。 |
| [M92](<92-semisimple-dual-no-go.md>) | $(t-1)$ 维概率单纯形的内在实对称 LMI 阶恰为 $t$，完整正形状态及其 $L$ 层精确覆盖满足 $t\le\sum(s_\ell+2)$。四进制一局域输入的完整循环正形需 $2^n$ 阶，而其二维谱矩体仅 $O(n^2)$。这只否定“先提升完整正形对偶”与最小多项式次数下界接口，不改主界。 |
| [M93](<93-cross-norm-no-go.md>) | 任意范数球或其仿射像均中心对称，故 $t\ge3$ 抛物线多边形不能这样直接表示；范数支撑铅笔与有限谱连通像也被排除。单点 SVD 不产生共同证书，而一节对称化给 $s(P)\le s(\widehat P)\le2s(P)+2$ 及 $2m+2d$ 辅助界，仍等价于原 LMI 问题。 |
| [M94](<94-representation-orbit-no-go.md>) | 同阶同辅助的 Hankel 表示仅缩放一个辅助变量，即可使 $S_D$ 表示轨道为任意指定 $[S_D:H]$。全部对换非平凡时轨道可仅 2；忠实、传递、每对换无不动点时也仅 $2D$。实解析代表与复单值仍不消缩放退化，故局部谱单值本身不能产生 LMI 尺寸下界。 |
| [M95](<95-e-limit-and-relative-face.md>) | 内部最大行列式中心的 E-lim 原/对偶极限仍在 M4 闭包上，边界 copositive 证书像恰为普通内法锥；重复计数不自动改进 M4。六阶矩形例给 $u(d)\to3/5$ 与相对最大秩面中心 $u=1/2$，且 $64u(1-5u/3)^2=3d^3$ 排除后者属于该闭包。只限定该接口，主界不变。 |
| [M97](<97-rational-moment-fiber-no-go.md>) | 输入域有理、代数分层的矩/Loewner 节点塔，其每层纤维恰为谱 Galois 群不变块系统；传递本原时只能保持离散或一次全坍缩。通用短局域 $S_D$ 因此没有该意义下的部分减半塔；切比雪夫迭代族则精确实现二比一塔。半代数分支、逐输入扩域和任意 LMI 均不在反证内。 |
| [M98](<98-rank-one-facet-envelope.md>) | 设 $T_k(s)$ 为 order-$s$、所有 facet PSD 因子秩至多 $k$ 的抛物线多边形最大边数。FRT 折叠经对角化与有界射影转移给 $T_1(s)\ge2^{\lfloor s/2\rfloor}$，顶点因子可高秩，故线性包络为假；极体与 M80 给 $T_k(s)\le C(s,k)$，从而固定 $k$ 时 $\log_2T_k(s)=\Theta_k(s)$。底数未优化，主界不变。 |
| [M99](<99-projective-polar-recursion.md>) | 固定三角形/M96叶、M20凸包拼接、逐点双极恢复和有界射影/极规范化构成的全部有限递归，根阶恰以 $\mu(t)=\lfloor(t+3)/2\rfloor$ 最小；核心 $u$ 点逐点恢复给 $s=t-\lfloor u/2\rfloor+1$ 及辅助闭式。另有坐标代数独立谱，其任意四点不含于射影正则谱。仅封该固定递归类与通用稠密正则核心，非任意PSD下界。 |
| [M101](<101-quartic-rational-lift.md>) | 四点抛物线多边形的 $K$-有理 order-3 提升迫使 $\Gal(f/K)$ 保持四边循环；秩一因子与零支持证明辅助方向秩二，故判别式恰为四边乘积。$S_4$ 把边送成对角线，故无有理 $r<4$，M3 Hankel 给 $r=4$。仅精确解决 $D=4$ 有理问题，不改变 $D>4$ 或主区间。 |
| [M103](<103-closed-polygon-m96-embedding.md>) | M96 的 order-$\lfloor(t+3)/2\rfloor$ 构造经 $h_i=|f'(a_i)|$、$C_i=\eta_i b(a_i)^T$ 归一后满足 M102 全部闭多边形条件：$U_i=h_iC_iC_i^T$、$C^T\mathbf1=0$、$M_e\mathbf1=0$ 且 $\diag M_e=q_e/h$。故无附加条件的实 rank-one 顶点/平面闭 facet 框架不强制 $r\ge t-1$；不含 $K$-有理或等变结论，主界不变。 |
| [M105](<105-confluent-moment-obstruction.md>) | 在开放正插值、代表无关且只由普通/汇合 Lagrange 首项恒等式认证的模型中，任意有限平方数与形式重数仍使 $\dim V\ge\lfloor t/2\rfloor+2$，M104 取等；实代数基点恢复 M96 下界。核心是值型汇合关系恰满足 $J\mid A$ 及开放插值次数界。仅限该认证接口，不是任意函数空间或 LMI 下界。 |
| [M106](<106-atomic-moment-rigidity.md>) | 若 power-sum 参数化保留全部顶点的非负原子原像，则方差迫使每个顶点证书为 Lagrange 基 $\ell_a$，故公共函数空间满维、辅助核恰为 $\mathcal N$ 且 $m=t-3$；反向亦可实现所有非负原子表示。逐点 Carathéodory 或增加边平方数不降维。带符号或非原子原像、任意 LMI 不在内。 |
| [M107](<107-unweighted-moment-kernel-optimality.md>) | 固定未加权矩核中，任意正权与有限平方数均满足 $L+D\le r-2$ 和 $\dim V\ge D+3$；实最优为 $\lfloor(t+3)/2\rfloor$，$K$-有理偶数阶是否再低一维由 $h(\lambda_i)=c|f'(\lambda_i)|$ 精确决定，$S_t$ 排除该比例权。分裂 $K$ 谱可取低一阶，另附全实 $S_6$ 例及独立邻边次数证明。仅限该矩核，不改主界。 |
| [M108](<108-orthogonal-moment-dual.md>) | 任意实关系若对所有边及整个 $\deg R\le D$ 的 $R/p_e'$ 特征空间统一成立，则恰为 $\deg U\le r-2-D$ 的多项式评价。故 $\dim V\ge D+3$，等号关系空间只能是首段幂矩换基；正交、Newton或稀疏基无额外普遍关系。仅限统一全特征接口，不约束个别因子的偶然恒等式或任意LMI。 |
| [M109](<109-algebraic-norm-obstruction.md>) | 若一条下边在 $W_{d,m}=\{\sum_{k<\delta}A_k(x)y^k:\deg A_k\le d\}$ 中有任意有限平方和证书，则 $t\le\delta(\max(2d,2)+2(\delta-1)\mu)$。残差在开间隙严格正，域范数非零却在全部谱点为零，乘法矩阵控制次数。纯根式给 $t\le2(\rho+1)N^2$；只限制代数环境复杂度，非任意V或LMI下界。 |
| [M110](<110-order4-rank-one-ten-points.md>) | 任意 order-4 实对称 PSD 松弛因子分解中，rank-one 顶点因子至多覆盖10个抛物线谱顶点；故 $b(E)\le4\Rightarrow t\le10$，即 $t\ge11\Rightarrow b(E)\ge5$。$w\le8$ 用 M29，$w=10$ 用非负四次型的光滑扰动与 Kharlamov，$w=9$ 用 $(2,4)$ 曲线亏格9及退化分支。不证可达、不对偶 facet、不推断一般 order-4 或主界。 |
| [M111](<111-resolvent-pole-barrier.md>) | 对首一 $\Delta$、$\deg\Delta=K$ 且谱点非零，单边若为 $\{P/\Delta:\deg P\le K\}$ 中有限SOS，则 $t\le2K+2$；全部下边共用该空间时加强为 $t\le2K$。偶边界由次首项排除，奇边界由端点导数与 Lagrange 首项排除。简单极点 Cauchy 空间须 $s\ge\lceil t/2\rceil$；仅限共同有理 rank-one 曲线，非任意V或LMI下界。 |
| [M112](<112-mobius-positive-root.md>) | 偶数 $t$ 且反序 Möbius 对合保持谱时，正 Hadamard 平方根满足 $RLC=D_1LD_2$、$\det R\det C=-1$，故奇异且普通秩至多 $t-1$。普通秩分解给顶点/边双秩一 PSD 因子、至多 $t-3$ 辅助及 Slater；任意四点谱均有该对合，阶恰为3。仅特殊对称谱，非任意符号或一般渐近结论。 |
| [M113](<113-mobius-finite-group-signs.md>) | 任意有限实 Möbius 作用均嵌入圆序 $D_t$；旋转及奇数 $t$ 反射给 $\chi=+1$，偶数 $t$ 反射给 $\chi=-1$，故任意反向对称均迫使正 Hadamard 根奇异并给双秩一、至多 $t-3$ 辅助的 Slater 提升。全部被迫零稳定子式均为偶数阶，故不能强推 corank≥2；六点固定点倒数次例不属于 M112，rank=5。 |
| [M115](<115-order5-rank-one-thirty-two.md>) | 任意 order-5 实对称 PSD 松弛因子分解中，rank-one 顶点因子至多覆盖32个抛物线谱顶点，故 $b(E)\le5\Rightarrow t\le32$、$t\ge33\Rightarrow b(E)\ge6$。二次底轨迹上非负四次型经统一光滑化后，实零分量不超过光滑复四次超曲面总 Betti 数的一半；一般阶给 $N_s=\mathcal B_{s-1}/2$，其中 $N_3=4,N_4=12,N_5=32$，M110的10更强。不对偶facet，主界不变。 |
| [M116](<116-rank-profile-betti.md>) | 固定任意 order-$s$ 抛物线 PSD 分解，矩形 $ZZ^T$ 参数化给 $\#\{v:\rk U_v\le r\}\le N_{sr}$；高秩顶点再由真实入射边与极体计数，得 $t\le N_{sr}+C(s,s-r-2)$，覆盖全部秩档。order-5 取 $r=1$ 得 $t\le5033$，比 M80 的5122少89，其他阈值7507、1793620。不证可达或渐近改进，主界不变。 |
| [M117](<117-choi-veronese-rank-one.md>) | 对低秩顶点用 $\vec V\vec V^T$、高秩用 $e_1e_1^T\otimes U$、边统一 $I_k\otimes W$，得到 order-$sk$ 分解且全部内积不变，新秩一顶点恰为原秩≤$k$者。得 $b(E)\le s\max_v r_v$ 与 $t\le N_{s\max r_v}$，并证明 $N_s=(3^s+4s-4+3(-1)^s)/8$、$k\ge2$ 时 $C(s,k)<N_{sk}$，故总界为 $\min\{M_{80}(s),N_s+C(s,s-3)\}$；order-5 为5033。 |
| [M118](<118-face-sum-veronese.md>) | 非退化整 Veronese 嵌入中，极射线 face-sum 迫使不同顶点因子的值域交为零；若接口存在，M115 只恢复 $t\le N_S$。在非退化整体饱和类中，接口存在当且仅当共同顶点秩 $k=1$；$k\ge2$ 时相邻值域交维 $k-1$ 使其不可能。直接对角分解给任意 $t\ge4$ 的 $K=0,k=t-2$ 反例，交换两侧给 $k=1$ 紧例；不排除有限精选展开或换分解。 |
| [M119](<119-dual-run-charging.md>) | 若边秩超过 $s-r-2$，其两端顶点因子秩均至多 $r$，故高秩边只落在低秩顶点运行段内。右正交 QR 给固定下梯形参数维数 $\kappa=sr-r(r-1)/2$，M115 得低秩顶点 $\lambda\le N_\kappa$；运行段数 $c$ 给 $t\le\lambda+\eta-c$。极体计数后 $t\le N_\kappa+C(s,s-r-2)-1$，order-5 最优为2584、order-6 最优为66676，一般多边形非端点阈值也减一。不证可达或主界改进。 |
| [M120](<120-rank-one-compatible-expansion.md>) | $\ker M$ 兼容的秩一展开恰好保留原边配对，兼容顶点数至多 $N_s$。对任意 $r\ge2,t\ge r+3,p\ge0$ 及任意 $t$ 点实谱，构造 order-$(r+t+p)$ 真实 PSD 分解，其 $I_r$ 顶点的核含 $r$ 个无共同非零实迷向向量的二次型，故无兼容秩一展开。只否定同配对同阶朴素拆分，不排除换阶换投影或 M116/M117。 |
| [M121](<121-dimension-optimal-psd-cover.md>) | 秩恰 $r$ 的 PSD 层为光滑半代数流形，维数 $M(s,r)=sr-r(r-1)/2$，故任意半代数二次覆盖必有环境维数至少 $M$。固定主行的下三角 Gram 空间达到等号，并可取完全正投影及伴随保边配对。另有 $N_{M(s,r)}<C(s,r)$ 当 $r=1,2,3$，$r\ge4$ 严格反转；仅普适嵌入维数最优，不改主界。 |
| [M122](<122-pauli-symplectic-compression.md>) | 令 $V$ 为 Pauli 支撑的 $\mathbb F_2$ 张成，辛秩 $2g$、根维 $r_0$、$c=g+r_0$。根字符与 Pauli 对表示给 $2^{r_0}$ 个 $2^g$ 阶块，故不同谱点至多 $2^c$，并对所有 $g,c$ 参数尖锐。$K$-局域且覆盖 $m$ 位时 $\lceil m/(2K-1)\rceil\le c\le m$，两端对每个 $m$ 均可达。M15 给 $s=O(2^{c/3})$、辅助 $O(2^{2c/3})$ 及平衡 $O(2^{c/2})$；$c=o(n)$ 得次指数，连通非交换 5-局域链有 $n=8k+1,c=k$。一般满支撑可有 $c=n$，故不改 $R_n,B_n$ 主界。 |
| [M123](<123-polynomial-moment-transfer.md>) | 若 $U\subset[0,\infty)$ 且 $P$ 的非最高次系数非负、$p_d>0$，则每个 $C(U)$ 的 order-$K$、$M$ 辅助提升给 $C(P(U))$ 的 order-$(2d-1)K$、至多 $(2d-1)M+2d-2$ 辅助提升，保持对角和系数域。严格超增长 $B$ 的 $P(B)$ 至多 $d$-局域且有 $2^n$ 个谱点；$d=5$ 得 $(18n,9n-10)$。M44/M50 已给一般单调 $K^3(2d-1)$ 传递，新增是非负商结构下的线性 $K$ 加强与对角保持，不改主界。 |
| [M124](<124-subproblem4-final-classification.md>) | **题面§4(4)的最终分类。** 一轴区间及点任意实系数唯一 Pareto 最小 $(2,0)$，一阶即使有辅助也不行；任意环境线段/点公式由 M2 含辅助消元给出。条目域直接 LMI 当且仅当端点和与积属于该域，Hankel 给 $(t,t-2)$ 或 $(D,D-2)$ 提升。平移 Taylor 系数 $b_j=\chi_A^{(j)}/j!$ 的符号精确刻画 $(-\infty,a]$ 与 $[b,\infty)$；通用 5-局域不可约 $S_D$ 族的两端点次数恰为 $D$，排除开片及有限半代数分片有理公式。此代数次数不是任意实 LMI 阶下界。 |
| [M125](<125-subproblem2-km2-final.md>) | **题面§4(2)的最终分类。** 令 $g=\chi_A/\gcd(\chi_A,\chi_A')$、$t=\deg g$。$t\ge3$ 时直接最小阶为 $t$，条目有理 Slater Hankel 提升为 $(t,t-3)$；$t=2,1$ 最优 $(3,0),(2,0)$。任意实 $(s,m)$ 提升 iff 有限 PSD 松弛分解且左跨秩 $\le m+3$；以存在量有序根及初等对称方程写入后成为无需预求根的条目参数有限实代数判据。扫描 $3\le s\le t,0\le m\le t-3$ 给完整 Pareto 与所有最小化，M4 给任意辅助下界。 |
| [M126](<126-subproblem3-local-tuple-lower.md>) | **题面§4(3)全元组命题的最终否定。** 三次字符 $A_T=\prod_{i\in T}Z_i$ 为实对角、两两交换 3-局域，其 $K_n$ 满足 $2^{cn}<s_*(K_n)\le2^n$，可取 $c=2^{-10000},n_0=2^{10000}$；下界允许任意辅助与实系数。自包含证明含共同列因子归一化、Schatten 平方分解、Fourier 尾界与带符号低次测试。$\min(s+m)$、$\min\max(s,m)$ 也为 $2^{\Theta(n)}$，有理对角上界 $(2^n,2^n-1-\binom n3)$。不向单矩阵二维谱矩传递。 |
| [M127](<127-resultant-sturm-moment-membership.md>) | **题 2 的单结式—Sturm 条目隶属公式。** $R_x(H)=\operatorname{Res}_p^{D,D}(f(x-p),p^Df(x+H/p))$ 非零，正根恰为严格跨 $x$ 谱弦高度 $(x-u)(v-x)$。垂直截面按正根及 $f(x)=0$ 完整分类，平方自由 Sturm 变号给有限无量词符号判据，含闭端点、重根、点与形式次数下降。无需特征根、排序或辅助变量；补充 M125 的尺寸分类。 |
| [M128](<128-subproblem1-kj-final.md>) | **题面§4(1)的最终分类。** 内蕴 $K$ 有 order-$\le k$ 直接实 LMI iff $K^\circ=\Phi(\{Y\succeq0,\operatorname{tr}Y=1\})$，$\Phi(Y)=(\operatorname{tr}Q_iY)$，铅笔 $I_k-\sum z_iQ_i$；固定 $k$ 为有限实代数判据，$q=0,1,2$ 另给点、线段及双曲分类。含辅助时 M2 给完整尺寸/Pareto、$2D-1$ 阶显式上界和终止 QE。圆盘加外点非谱体，唯一 Pareto $(3,1)$。不虚构 $q\ge3$ 统一截断阶或最优有理见证。 |
| [M129](<129-subproblem1-planar-boundary.md>) | **题 1 的平面边界与 Pareto 终止补充。** $b_K$ 至多严格下降 $B$ 次，Pareto 对至多 $B+1\le T_{2D-1}-q$，终端零 iff 谱体。平面边界式须由对偶切线多项式乘全部实仿射奇异支撑点极线，方覆盖平直段；得 $p\mid h$ 及 $\deg p\le3e(e-1)/2\le3D(D-1)/2$，再给无搜阶双曲判据。$D=8$ 交叉多胞体直接阶 $16>15$，区分直接与提升搜阶。 |
| [M72](<72-local-parabolic-degree.md>) | 整数一局域多二次谱有 $D$ 个带符号和、绝对次数 $D$、分裂域 $(C_2)^n$；隙比域却是全局反号不动域，次数仅 $D/2$ 且根相对次数恰 $2$。二次下降给 $(4n,n-2)$ 系数提升，不能从绝对高次数推提升下界。 |
| [M73](<73-layer-certificate-and-w2-obstruction.md>) | 单边 Hamming 层的相邻下边可由超单纯形 LP 对偶统一进入 $W_1$，$\dim W_1\le(n+1)^2$；增强 $W_2$ 却有精确整数对偶失败，并延拓到真正全谱相邻近等差谱。只否定固定增强空间。 |

特别地：[M32](<32-polar-rank-profile.md>) 的极提升只给逐提升存在性 $(s,T_s-m-3)$，不给最小辅助数互补或必然平衡。三角形与其极体同为 $(3,0)$，已经排除了先前的错误最小剖面对合。

### 4.3 两个直接归约与 M44 的适用边界

1. **折半问题。** [M41](<41-half-spectrum-reduction.md>) 把中心对称 1-局域与受控根谱归约为正根的相邻下边列：$c\le b(E)\le c+3+\mathbf1_{0\notin E}$，且 $u\le s(E)\le T_u+3+\mathbf1_{0\notin E}$。它适用于任意 PSD 因子，不是 lower-only 的上界证明。
2. **Magnitude 带锥。** M42 把根式消掉后留下真正的未开根子锥：需要证明所有 $U_{m,g}$ 的相关 $k_{m,g},m_{m,g}$ 为次指数，才能得到 M34 的一般次指数提升；目前尚未建立。M52 只改进并分类固定矩模型，且证明其带数增益至多二倍，没有解决真实基锥尺寸。
3. **M44 的逐输入插值仍有效，但统一次数路线已被否定。** [M44](<44-monotone-interpolation-reduction.md>) 给出逐输入公式
   $$s(A)=O\!\left((\log t)^3(2\delta(\mathcal R_t,A)-1)\right).$$
   [M46](<46-uniform-interpolation-obstruction.md>) 的显式一局域全单谱族证明：固定任意基点列时，目标趋于两个平台便迫使最小严格单调插值次数无界。因此全部实系数一局域输入上不存在任何只依赖 $n$ 的有限共同 $D_n$，不只是 $D_n$ 不能取作 $2^{o(n)}$。这不推出 $s$、$R_n$ 或 $B_n$ 的下界，也不影响逐输入传递或 M45 的平方归约。M50 的有理推广保留逐输入传递，但 M51 又证明同类整数一局域输入的最小有理双次数至少 $2^n/18+O(1)$，所以也不能填满全局归约。

M45 的平方方向虽给出归约和下界条件，但反向仍需处理 $\sqrt{Q_j(z)}$ 或奇坐标；不能把张量乘积错误解释为开方。

### 4.4 明确的勘误与无效路线

**M36 定理 A 及 $R_{5\lceil t/32\rceil}$ 关系停用。** [M39](<39-diagonal-spectrum-correction.md>) 证明：任意次数至多 $d$ 的布尔多项式，其完整 $\mathbb Q$-线性无关像集至多 $2^d$ 点。因此任意 33 个代数无关实数不可能成为任意位数对角 5-局域 Hermitian 的完整谱。旧构造把张量块算符之和的 Minkowski 和误作并集，是错误的；禁用其 $n_{\min}$ 上界。非对角压缩实现并未因此被判不可能，但尚未证明。

另已排除：普通支撑或互信息下界、对角/小非标量块、少量共同合同对角化基组、光滑统一参数化、固定低次布尔或 Pauli 矩截断，以及仅靠反射折叠反复减半。每项只约束相应见证形式。

## 5. 证明中引用的数学文献

- [Helton–Vinnikov 定理，Hanselka 定理 1](https://arxiv.org/html/1411.1661v1#thmctr1)：只用于内在二维谱体判据的充分性。
- [Bhardwaj，arXiv:2610.04498，Theorem 1.1、§6.1 与 §7](https://arxiv.org/html/2610.04498v1)：低秩顶点计数、秩一轨迹分类和正则八边形构造；M29 使用抛物线双零点作进一步限制，M56 另行计算因子张成与交空间。
- [Gouveia–Robinson–Thomas，§2–3，Example 3.2、Theorem 3.4](https://arxiv.org/html/1305.4600v2#S3)：多边形分解及参数计数对照，M3、M4 写出所用推导；M48 使用三、五、六边形的精确 PSD 秩。
- [Kothari–Lin，§1.2、§3](https://arxiv.org/html/2612.02300v2#S1.SS2)：坐标子集上的正性检验方法；M5、M6 独立给出本题用到的估计。
- [Kwan–Sauermann–Zhao 定理 1.3](https://arxiv.org/html/2006.08836#S1.Thmthm3)：只用于圆内接多边形的 \(24\sqrt t\) 对角提升上界。
- [Kovrijkine，arXiv:math/0012186v1，第 5 页](https://arxiv.org/pdf/math/0012186)：单位区间 Remez 常数形式；M47 仿射缩放后用于插值导数的逐间隙证书。
- [Averkov–Kaibel–Weltge，Theorem 1](https://arxiv.org/pdf/1605.08538) 与 [Fawzi–Safey El Din，Theorem 1](https://arxiv.org/pdf/1705.06996)：M57 所核网格和极体代数次数界；分别只恢复 $n^{5/4}$ 与 $\sqrt n$ 量级，不提供指数下界。
- [Lee–Theis，arXiv:1203.3961v4](https://arxiv.org/pdf/1203.3961v4)，Theorem 1.1、Lemmas 4.1–4.4：一般支撑到普通秩的界和投影构造；M59 的循环剖面是本文在其基础上的独立自包含推导。
- [de Klerk–Vallentin，arXiv:1507.03549v2，Theorem 1.1](https://arxiv.org/html/1507.03549v2#S1.Thmdefin1)：M62 所用 GLS 鲁棒 SDP 弱优化条件与可行有理近似；不是仅凭有理性或小阶即可得到的算法。
- [Basu–Pollack–Roy，BPR 定量量词消去与 Sampling](https://arxiv.org/abs/1803.00505)：M71 使用的 $F$ 系数保留及实一元表示 $O(d)^N$ 次数；[Quantitative Curve Selection Lemma](https://arxiv.org/pdf/1803.00505) 的 Sampling 输出形式已核。合成多项式顶点/面见证会另引入面数。
- [Lee–Wei–de Wolf，Definitions 18、20、23、25，Theorems 19、24](https://arxiv.org/html/1407.4308v1)：M54 所用 $B_3,B_4$ 及行缩放版本的原始定义；封顶证明由本文给出，不将证书的上界误作 PSD 秩上界。

### 4.5 四个题面子问题的最终统一答案

[M130](130-four-subquestions-final.md) 将 M124–M129 的结果按题面 §4–§6 的量词统一：$K_J$ 的谱体性反例与完整尺寸分类、$K_M^{(2)}$ 的显式描述和完整有限尺寸判据、所有 5-局域元组不存在一致次指数 LMI，以及区间/点的精确尺寸和端点条目公式。四问题账本 `research/problem-m-four` 的总目标已经通过 gate：**PROVED #26. The argument was checked by: model.** 这并不表示相关的单矩阵 $R_n/B_n$ 次指数问题已解决。
