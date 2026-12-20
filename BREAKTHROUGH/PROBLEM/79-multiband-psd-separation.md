# M79｜小完整 magnitude/根锥中可以有任意辅助变量也很难的真根带

## 0. 结论和准确的否定对象

本文给出一个真实二局域 Hamiltonian 序列。它的完整 magnitude 三矩锥和完整对称根谱三矩锥都有线性阶实对称 LMI 提升，但它有一个满足 M42/M52 全部带宽条件的真根子带；这个子带及其未开根 magnitude 基锥的**任意**实对称 PSD/LMI 提升都需要指数阶。辅助变量的个数完全不受限制。

所以，不能希望通过“完整锥很小”这一项假设，再用只作用于辅助表示的黑盒选择机制，得到所有合法根带的多项式尺寸提升。这个结论比 M70 强在前者只排除了原输出的线性截面，而这里排除的是小尺寸的任意实对称提升。

它不给出 $R_n$ 或 $B_n$ 的下界：困难子谱没有声称具有短的局域 Hamiltonian 实现，而完整输入本身恰恰有小提升。它也不否定可以针对特定结构精选容易根带的路线。

### 记号

对有限非空实数集 $X$，写
\[
P_X=\operatorname{conv}\{(x,x^2):x\in X\},\qquad
C(X)=\operatorname{cone}\{(1,x,x^2):x\in X\}.
\]
令 $s(X)$ 为 $P_X$ 允许任意有限实辅助变量的最小实对称 LMI 矩阵阶，$k(X)$ 为 $C(X)$ 同样允许任意有限实辅助变量的最小齐次实对称 LMI 矩阵阶。齐次模型取总质量为 $1$ 即知 $s(X)\le k(X)$。

本文的对数以 $2$ 为底。

## 1. 所用的外部实 PSD 定理

以下只用一个已经发表的关于**一般实对称提升**的定理，而不是普通秩、支撑或参数计数下界。

**AKW 装箱定理（Averkov–Kaibel–Weltge，arXiv:1605.08538，Theorem 1）。** 设 $\mathcal P$ 是 $\mathbb R^d$ 中有限多个维数至少为一的多胞形组成的族，$|\mathcal P|\ge2$。若每个 $P\in\mathcal P$ 含于 $\rho\mathbb B^d$，任意两个不同的 $P,P'\in\mathcal P$ 的欧氏 Hausdorff 距离至少为 $\Delta>0$，则
\[
\max_{P\in\mathcal P}\operatorname{sxc}(P)
\ge \left[
\frac{\log|\mathcal P|}
{8d\bigl(1+\log(2\rho/\Delta)+\log\log|\mathcal P|\bigr)}
\right]^{1/4}.
\]
这里 $\operatorname{sxc}$ 正是允许任意实系数和任意辅助变量的实对称 LMI 最小矩阵阶。单支 LMI 对应原定理的 $\ell=1$。该文 Corollary 9 的证明也已经对抛物线点 $(t,t^2)$ 的子集族使用同一定理；下文需要多算一步平方根扰动，不能直接把根集当成整数集。

使用本仓库结果的仅有三处：M7 的等差谱提升、M42 的合法单根带拼接、M43 的中心对称折半夹逼。它们的尺寸公式会在代入处重述。

## 2. 完整集合及其真实局域实现

取充分大的整数 $q$，令
\[
s:=2^q,\qquad h^2:=\frac1{48s},\qquad h>0,
\]
及
\[
E_0:=\{0,1,\ldots,s-1\},\qquad
U:=\{2s+1+2j:0\le j<s\}.
\]
所以 $U\subset[2s+1,4s-1]$，共有 $s$ 个点。

**完整 magnitude 锥很小。** M7 给 $P_{E_0}$ 尺寸 $(2q,q-2)$ 的仿射提升。谱坐标的仿射变换 $t\mapsto2t+2s+1$ 在三矩坐标上诱导可逆线性变换
\[
(m_0,m_1,m_2)\longmapsto
 (m_0,\ 2m_1+(2s+1)m_0,\ 4m_2+4(2s+1)m_1+(2s+1)^2m_0),
\]
故 $s(U)\le2q$，辅助数仍至多 $q-2$。把 pencil 齐次化并另加总质量这一个非标量对角块，得到
\[
\boxed{k(U)\le2q+1,}\tag{1}
\]
齐次辅助数至多 $q-2$。

**它来自一个真实的 $q+2$ 比特二局域输入。** 在 $q+2$ 个量子位上定义
\[
\boxed{
H=hZ_0+\sum_{j=0}^{q-1}2^jX_0Z_{j+1}
                 +3sX_0Z_{q+1}.
}\tag{2}
\]
M34 的块分解适用。最高系数 $3s$ 严格大于其余系数之和 $s-1$，故可先整体翻号使最高位取正。其余带符号和恰为
\[
\sum_{j=0}^{q-1}2^j\varepsilon_j=2E_0-(s-1).
\]
于是不同 magnitude 恰为
\[
3s+2E_0-(s-1)=2s+1+2E_0=U.
\]
记
\[
r(u):=\sqrt{h^2+u^2},\qquad
R:=r(U),\qquad F:=R\cup(-R).
\]
不计重数时 $\sigma(H)=F$。

再看任一非空 $U_I\subseteq U$。单点集的合法条件是平凡的。否则令 $a=\min U_I$、$b=\max U_I$，于是 $2s+1\le a<b\le4s-1$，且
\[
\frac{r(b)^2}{r(a)^2}
=\frac{h^2+b^2}{h^2+a^2}<\frac{b^2}{a^2}<4,
\]
最后一个严格估计由 $b/a<2$ 给出。因此
\[
\boxed{\max r(U_I)<2\min r(U_I).}\tag{3}
\]
这比 M52 的改进条件 $\max r(U_I)\le r_1+r_2$ 更强，故**每一个**非空子集都是 M42/M52 意义下的合法单根带。

对完整集合，M42 的单带公式为：若 $C(U)$ 有齐次尺寸 $(k,m)$，则 $C(F)$ 有尺寸至多 $(6+6k,7+6m)$。代入 (1) 得完整对称根锥的矩阵阶至多 $12q+12$、辅助数至多 $6q-5$；在质量为 $1$ 处截断不改变矩阵阶，所以
\[
\boxed{s(F)\le12q+12.}\tag{4}
\]
因此 (2) 的完整 $K(H)=P_F$ 的确只有 $O(q)$ 阶，并不是把困难藏进完整输入。

## 3. 根化后整族真子多边形仍有大的 Hausdorff 分离

下面取指标族
\[
\mathcal I:=\{I\subseteq\{0,\ldots,s-1\}:3\le|I|\le s-1\},
\]
并写
\[
U_I:=\{2s+1+2j:j\in I\},\qquad R_I:=r(U_I),\qquad F_I:=R_I\cup(-R_I).
\]
要求 $|I|\ge3$ 是为了稍后直接使用 M43 的折半公式；要求 $I$ 非全集是为了所得根带是真子带。

### 3.1 仿射扰动前的分离

写 $p_u:=(u,u^2)$。设 $I,J\in\mathcal I$ 不同，取 $j\in I\setminus J$ 并令 $u=2s+1+2j$。考虑直线
\[
\ell(x,y):=2ux-y-u^2+4=0.
\]
这是过 $p_{u-2}$ 与 $p_{u+2}$ 的弦线。直接代入得
\[
\ell(p_u)=4,\qquad \ell(p_v)=4-(v-u)^2.
\]
对任意 $v\in U_J$，因 $u\notin U_J$ 且格距为 $2$，有 $\ell(p_v)\le0$。故 $p_u$ 与 $P_{U_J}$ 被此直线严格分开，且
\[
\operatorname{dist}(P_{U_I},P_{U_J})
\ge \frac4{\sqrt{4u^2+1}}
\ge \frac4{\sqrt{64s^2+1}}
\ge \frac1{3s}.\tag{5}
\]
这里 Hausdorff 距离的两个方向不必再分别检查，因为 $I\setminus J$ 与 $J\setminus I$ 至少一个非空。

### 3.2 平方根只是很小的顶点位移

对 $u\in U$，有
\[
0<r(u)-u=\frac{h^2}{r(u)+u}\le\frac{h^2}{2u}\le\frac{h^2}{4s}.
\]
又 $r(u)^2=u^2+h^2$，故
\[
\|(r(u),r(u)^2)-p_u\|
\le (r(u)-u)+h^2
\le h^2\Bigl(1+\frac1{4s}\Bigr)
\le2h^2=:\delta.\tag{6}
\]
若 $X,Y\subset U$ 且所有对应顶点移动至多 $\delta$，对任一凸组合都有
\[
\left\|\sum_i\alpha_i(r(u_i),r(u_i)^2)-\sum_i\alpha_ip_{u_i}\right\|\le\delta,
\]
因而 $\operatorname{dist}(P_{r(X)},P_Y)\le\delta$，反向同理。结合 (5)、(6) 及 $2\delta=4h^2=1/(12s)$，得
\[
\boxed{\operatorname{dist}(P_{R_I},P_{R_J})\ge
\frac1{3s}-\frac1{12s}=\frac1{4s}}
\qquad(I\ne J).\tag{7}
\]
这些多边形互不相同，因为所有点都在严格凸抛物线上，都是各自有限凸包的极点。

每个 $P_{R_I}$ 也含于一个共同的球。由 $h\le1$、$u<4s$ 得 $r(u)\le u+h<4s+1$ 及 $r(u)^2<16s^2+1$，从而
\[
\|(r(u),r(u)^2)\|\le r(u)+r(u)^2
<16s^2+4s+2\le25s^2.
\]
所以可统一取
\[
\rho=25s^2,\qquad \Delta=1/(4s),\qquad 2\rho/\Delta=200s^3.\tag{8}
\]

## 4. 选出一个具有指数阶的一般 PSD 提升的真根带

族 $\mathcal P_h:=\{P_{R_I}:I\in\mathcal I\}$ 的基数为
\[
N:=|\mathcal I|=2^s-s-\binom s2-2.
\]
当 $s\ge6$ 时有 $N\ge2^{s-1}$，故 $\log N\ge s-1$；同时 $N\le2^s$ 给 $\log\log N\le\log s$。把 (7)、(8) 代入 §1 的 AKW 定理（这里 $d=2$），存在 $I_*\in\mathcal I$ 使
\[
\boxed{
s(R_{I_*})\ge \beta_s:=
\left[\frac{s-1}
{16\bigl(1+\log(200s^3)+\log s\bigr)}\right]^{1/4}.
}\tag{9}
\]
特别地
\[
\beta_s^4=\Theta\!\left(\frac{s}{\log s}\right),\qquad
\log\beta_s=\frac q4-\frac14\log q+O(1),
\]
因而也有 $\beta_s=2^{q/4-o(q)}$。\tag{10}
由于 $|I_*|\ge3$，M43 的中心对称折半公式适用：
\[
s(R_{I_*})-1\le s(F_{I_*}).
\]
因此
\[
\boxed{s(F_{I_*})\ge\beta_s-1.}\tag{11}
\]
这处理的是真正带奇阶矩坐标的对称根多边形，而不仅是平方后的偶坐标。

最后把难度传回未开根基锥。由 (3)，M42 对 $U_{I_*}$ 的任意齐次尺寸 $(k_{I_*},m_{I_*})$ 给
\[
s(F_{I_*})\le6+6k_{I_*}.
\]
取 $k_{I_*}=k(U_{I_*})$ 并结合 (11)，得到
\[
\boxed{k(U_{I_*})\ge\frac{\beta_s-7}{6}.}\tag{12}
\]
式 (11)、(12) 都对任意辅助变量数成立，因为它们分别是 $s$ 和 $k$ 的最小矩阵阶。

## 5. 最终分离、失败接口及范围

把 $s=2^q$ 及实际输入位数 $n=q+2$ 代回。对充分大的 $q$，由 (1)、(4) 的完整尺寸与 (10)--(12) 的子带下界可得：

- 完整 magnitude 锥阶为 $O(q)$，完整输入 (2) 的谱矩多边形阶也为 $O(q)$；
- 存在一个非空真子集 $U_{I_*}\subsetneq U$，其根带满足最强的旧合法条件 $\max r<2\min r$，但
  \[
  s(F_{I_*})\ge2^{q/4-o(q)}=2^{n/4-o(n)},\qquad
  k(U_{I_*})\ge2^{q/4-o(q)}.
  \]
  这里两个式子都是下界；(11) 中的减 $1$ 与 (12) 中的减 $7$ 均被 $o(q)$ 项吸收。

因此不存在仅依赖完整提升的 $(k,m)$、并对所有合法子带统一成立的多项式矩阵阶界。所谓“非线性辅助选择”也不能绕过这一结论：无论选择机制怎样操作辅助变量，只要其输出真是 $C(F_{I_*})$，(11) 就已经给出它的矩阵阶下界。

**首个仍然开放的接口**不是“该子带能否任意小”（本文已否定），而是：对实际次指数证明所需、具有额外局域/递归结构的那些 $U_{m,g}$，能否事先保证避开 AKW 困难子族，或在不穷举全部任意子带的情况下证明 $\sum_g k(U_{m,g})$ 与带数为次指数。本文没有回答这个问题。

再次强调：$F_{I_*}$ 未被实现为短局域 Hamiltonian 的完整谱，故 (11) 不是 $R_n$ 下界；完整 $H$ 的小提升与所有已有全局上下界完全相容。

## 文献

G. Averkov, V. Kaibel, S. Weltge, *Maximum semidefinite and linear extension complexity of families of polytopes*, Math. Program. 167 (2018), 381–394；公开稿 [arXiv:1605.08538](https://arxiv.org/abs/1605.08538)，Theorem 1，及其中抛物线子族用法的 Corollary 9 证明。
