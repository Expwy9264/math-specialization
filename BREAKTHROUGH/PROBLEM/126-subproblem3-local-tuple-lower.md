# 5-局域元组的一致次指数压缩：最终定理与完整证明

## 1. 统一陈述

对整数 $n\ge3$，令 $d_n=\binom n3$，$Z=\operatorname{diag}(1,-1)$，并对每个三元子集 $T\subset[n]$ 定义

$$A_T^{(n)}=\prod_{i\in T}Z_i.$$

这是一组 $d_n$ 个两两交换的实对角 $3$-局域 Hermitian 矩阵，因而也是 $5$-局域矩阵。记

$$K_n=K_J((A_T^{(n)})_{|T|=3}),\qquad z(x)_T=\chi_T(x)=\prod_{i\in T}x_i\quad(x\in\{\pm1\}^n).$$

对角性给出 $K_n=\operatorname{conv}\{z(x):x\in\{\pm1\}^n\}$。

对一个非空紧凸集 $K$，在所有题面允许的实对称仿射 PSD 影子表示中定义

$$s_*(K)=\min\{s:\exists m,\ K\text{ 有一个 }(s,m)\text{ 表示}\},$$

$$t_*(K)=\min\{s+m:K\text{ 有一个 }(s,m)\text{ 表示}\},\qquad
b_*(K)=\min\{\max(s,m):K\text{ 有一个 }(s,m)\text{ 表示}\}.$$

**总定理。** 存在绝对常数 $c>0,n_0$，使得对所有 $n\ge n_0$，

$$\boxed{2^{cn}<s_*(K_n)\le2^n.}$$

辅助变量数 $m$ 在下界中完全不受限制，铅笔系数也可为任意实数。保守地可以取

$$c=2^{-10000},\qquad n_0=2^{10000}.$$

此外

$$2^{cn}<b_*(K_n)\le2^n,\qquad 2^{cn}<t_*(K_n)<2^{n+1},$$

所以 $s_*(K_n),b_*(K_n),t_*(K_n)$ 全都为 $2^{\Theta(n)}$。

**题面 §4(3) 的最终答案。** 不存在一个 $N(n)=2^{o(n)}$，使每个 $n$ 比特上的每个至多 $5$-局域 Hermitian 元组都有阶数至多 $N(n)$ 的 LMI 描述，即使辅助变量数不受限制。因此也不存在以 $s+m$ 或 $\max(s,m)$ 计尺寸的统一 $2^{o(n)}$ 上界。事实上，上述反例还同时满足：输出坐标数 $d_n=O(n^3)$、无重复坐标、矩阵实对角且两两交换、每个矩阵只含三个 Pauli 因子。

若改为取全部至多 $5$-局域 Pauli 坐标，结论仍成立：向三次字符坐标作线性投影不增加 $(s,m)$。

## 2. 仿射维数与显式上界

均匀分布的像为 $0$。若一个仿射关系 $\sum_Tc_Tz_T=c_0$ 在所有 $z(x)$ 上成立，先取均匀平均得 $c_0=0$，再取平方平均得 $\sum_Tc_T^2=0$，故 $K_n$ 仿射满维。而且若 $0$ 在边界上，取其支撑泛函；所有顶点都在其非正一侧且至少一个严格为负，与 $0$ 是所有顶点的正权凸组合矛盾。所以 $0$ 是内点。

为证上界，用 $z_T$ 表示输出坐标，并对每个非空且次数不为 $3$ 的 $U\subset[n]$ 引入辅助变量 $y_U$。令

$$p_x=2^{-n}\Bigl(1+\sum_{|T|=3}z_T\chi_T(x)+
\sum_{\varnothing\ne U,\ |U|\ne3}y_U\chi_U(x)\Bigr).$$

对角铅笔 $\operatorname{diag}(p_x)_{x\in\{\pm1\}^n}\succeq0$ 恰好表示这些数是一个概率分布的 Fourier 系数；字符反演说明其三次坐标全体恰为 $K_n$。其阶为 $2^n$，辅助变量数为 $2^n-1-d_n$，全部系数有理。于是

$$s_*\le2^n,\qquad b_*\le2^n,\qquad t_*\le2^n+(2^n-1-d_n)<2^{n+1}.$$

反方向的 $b_*\ge s_*$、$t_*\ge s_*$ 是显然的。下面只需证明阶数下界。

## 3. 有限非负矩阵的归一化 PSD 分解

设 $K_n$ 有一个 $(s,m)$ 表示。对任意有限族仿射式 $\ell_S$，若 $0\le\ell_S(z(x))\le1$ 对所有 $x$ 成立，则矩阵 $M(S,x)=\ell_S(z(x))$ 可写成

$$M(S,x)=\operatorname{Tr}(P_SQ_x),\qquad P_S,Q_x\succeq0,$$

$$\|P_S\|_{\rm op}\le1,\qquad \operatorname{Tr}Q_x\le s. \tag{N}$$

这里所有行共用同一族 $Q_x$，且没有关于 $m$ 的任何假设。证明见下文引理 N：先严格可行化并用 SDP 强对偶，再在列因子的凸包中取最大行列式点。这里的“共用”是后面能对全部子集 $S$ 一次性作平方分解的关键。

## 4. 三次字符的带符号低次正性测试

固定 $0<\rho\le1/2$，置

$$a=\lceil16\rho^{-6}\rceil,\quad C=100,\quad
\theta=(8Ca)^{-4},\quad \delta=\theta/8. \tag{1}$$

对充分大的 $l$，令 $h=\lfloor\delta l\rfloor\ge2$，$L=al$。存在三元集 $T_j\subset[l]$ 和符号 $\epsilon_j=\pm1$（$1\le j\le L$），使

$$g(y)=L^{-1}\sum_{j=1}^L\epsilon_j\chi_{T_j}(y),\qquad
|g(y)|\le\rho^3/2\quad(y\in\{\pm1\}^l), \tag{2}$$

且每个非空 $J\subset[L]$、$|J|\le8h$ 都满足

$$|\partial J|>|J|/2,\qquad \partial J=\triangle_{j\in J}T_j. \tag{3}$$

**存在性。** 独立均匀选取三元集。对 $1\le j\le8h$，令 $w=\lfloor7j/4\rfloor$。由 (1) 有 $14\delta<1$，故 $w<l$。某 $j$ 个集合的并至多含 $w$ 点的概率不超过

$$\binom{al}{j}\binom lw(w/l)^{3j}
\le\bigl[Ca(j/l)^{1/4}\bigr]^j\le8^{-j}.$$

第一步是并集含于某个 $w$ 点集，第二步只用 $\binom Nk\le(eN/k)^k$；常数可取 $100$，因为替换 $w\le7j/4$ 后出现的常数不超过 $e^{11/4}(7/4)^{5/4}<100$。又因 $j\le8h\le\theta l$，有 $Ca(j/l)^{1/4}\le1/8$。对 $j$ 求和，失败概率至多 $1/7$。固定一个无此失败的集族。若 $j$ 个集合的并大小为 $u$，则 $u>7j/4$；总出现次数为 $3j$，故奇数次出现的位置至少有 $2u-3j>j/2$ 个，即得 (3)。

再独立取符号。Hoeffding 不等式给

$$\Pr(|g(y)|>\rho^3/2)\le2\exp(-L\rho^6/8).$$

由 $a\ge16\rho^{-6}$，对 $2^l$ 个点求并集界，$l$ 充分大时失败概率小于 $6/7$。因而同一个集族存在一种符号选择同时满足 (2)–(3)。

对 $|U|\le2h$，若存在 $|J|\le4h$ 使 $\partial J=U$，定义 $d_U=\prod_{j\in J}\epsilon_j$；否则令 $d_U=0$。两个见证的对称差至多 $8h$ 项且边界为空，由 (3) 必为空，故 $d_U$ 良定义。空见证给 $d_\varnothing=1$，单见证给 $d_{T_j}=\epsilon_j$。定义

$$D(y)=\sum_{|U|\le2h}d_U\chi_U(y),\qquad f(y)=\rho^3/2-g(y).$$

则 $0\le f\le\rho^3\le1$，并且

$$\mathbb E D=1,\qquad \mathbb E Dg=1,\qquad
\mathbb E[D\,T_\rho f]=-\rho^3/2, \tag{4}$$

其中 $T_\rho\chi_U=\rho^{|U|}\chi_U$。前两式是字符正交，第三式由前两式及 $T_\rho g=\rho^3g$ 得到。

还需两条性质：

$$\mathbb E[D H^2]\ge0\qquad(\deg H\le h), \tag{5}$$

$$\|D\|_\infty\le(e/\delta)^{2h}. \tag{6}$$

为证 (5)，在 $|U|,|V|\le h$ 的指标上写 $U\sim V$ 当且仅当 $d_{U\triangle V}\ne0$。自反、对称显然。若 $U\sim V\sim W$，两个见证的对称差 $K$ 至多 $8h$ 项，且 $|\partial K|=|U\triangle W|\le2h$；(3) 迫使 $|K|<4h$，所以 $U\sim W$，且相应符号相乘。故二次型的矩阵 $(d_{U\triangle V})$ 按等价类分块，每块是一个符号向量的外积，从而 PSD。这就是 (5)。最后，

$$\|D\|_\infty\le\sum_{j\le2h}\binom lj\le(el/(2h))^{2h}\le(e/\delta)^{2h},$$

其中用了 $2h\le l$ 及 $h\ge\delta l/2$。

## 5. 任意大小提升的能量估计

取 $l\le n$。对每个 $l$ 元子集 $S\subset[n]$，以递增顺序读取 $x_S$，并令

$$M(S,x)=f(x_S).$$

它是 $K_n$ 上满足 (N) 的仿射式，因为 $g(x_S)$ 只含三次字符。对共同的 $Q_x$ 应用下文引理 W，得到与 $S$ 无关的实矩形矩阵函数

$$F(x)=\sum_{\alpha\subset[n]}\chi_\alpha(x)F_\alpha,\qquad T_\rho Q_x=F(x)F(x)^T.$$

选择其中的参数 $v,u,\beta$，先假设 $ev<u<1$。则

$$\|P_S^{1/2}F(x)\|_F^2
=\operatorname{Tr}(P_ST_\rho Q_x)=(T_\rho f)(x_S), \tag{7}$$

$$\sum_\alpha\|F_\alpha\|_F^2\le s,\qquad
\sum_{|\alpha|>un}\|F_\alpha\|_F^2\le s^2e^{-\beta n},
\quad \beta=\frac uq\log\frac u{ev}>0. \tag{8}$$

第一式使用 $P_S$ 不随 $x$ 改变，以及噪声算子与取子串相容。

按 $F=F_{S,\rm lo}+F_{S,\rm hi}$ 分解，其中高部恰含 $|\alpha\cap S|>h$ 的项。让 $S$ 均匀、$x$ 独立均匀。若 $|\alpha|\le un$，无放回取样的并集界给

$$\Pr_S(|\alpha\cap S|>h)
\le\binom lh(|\alpha|/n)^h\le(2eu/\delta)^h.$$

对 $|\alpha|>un$ 只用概率至多 $1$。Parseval 与 (8) 因而给

$$\mathcal E:=\mathbb E_{S,x}\|F_{S,\rm hi}(x)\|_F^2
\le s(2eu/\delta)^h+s^2e^{-\beta n}. \tag{9}$$

注意先把总次数高的项分离，才使第一个指数是 $h$ 而不是 $h/q$。

固定 $S$ 和外部坐标后，$P_S^{1/2}F_{S,\rm lo}$ 的每个条目都是 $x_S$ 的至多 $h$ 次实多项式。由 (5)，

$$\mathbb E_{S,x}D(x_S)\|P_S^{1/2}F_{S,\rm lo}(x)\|_F^2\ge0.$$

而由 (7)、(4)，用完整 $F$ 时同一期望为 $-\rho^3/2$。写 $Y=P_S^{1/2}F$、$J=P_S^{1/2}F_{S,\rm hi}$，则

$$\|Y-J\|_F^2-\|Y\|_F^2=-2\langle Y,J\rangle+\|J\|_F^2.$$

又有 $\mathbb E\|Y\|_F^2\le1$、$\mathbb E\|J\|_F^2\le\mathcal E$。由于 $D$ 可以变号，必须保留全部绝对值项；Cauchy–Schwarz 给

$$\boxed{\rho^3/2\le(e/\delta)^{2h}(2\sqrt{\mathcal E}+\mathcal E).} \tag{10}$$

## 6. 固定常数并结束证明

取

$$R=1000,\quad p=1+1/R,\quad q=R+1,\quad
b^p=1+\frac{p(p-1)}{4\rho},\quad v=b^{-q}.$$

令 $u=\delta^{12}$、$B_0=\log(e/\delta)$。当 $\rho\downarrow0$ 时，

$$\delta=\Theta(\rho^{24}),\qquad u=\Theta(\rho^{288}),\qquad v=O(\rho^{1000}).$$

故可固定一个绝对常数 $\rho$，使

$$ev<u<1,\qquad 2eu/\delta=2e\delta^{11}\le e^{-8B_0}.$$

同时 $(1-\rho)^p\ge1/4$，所以引理 W 的参数条件成立。再取

$$\lambda=\min\{1/2,\ \beta/(16\delta B_0)\}>0,\qquad
l=\lfloor\lambda n\rfloor,\qquad h=\lfloor\delta l\rfloor.$$

对充分大的 $n$，

$$\delta\lambda n/2\le h\le\delta\lambda n,\qquad \beta n\ge16hB_0.$$

若

$$s\le\exp(\delta\lambda B_0n/4),$$

则 $s\le e^{hB_0/2}$，而 (9) 给

$$\mathcal E\le e^{-15hB_0/2}+e^{-15hB_0}\le2e^{-7hB_0}.$$

因此 (10) 右端至多

$$2\sqrt2\,e^{-3hB_0/2}+2e^{-5hB_0}\longrightarrow0,$$

与固定的正数 $\rho^3/2$ 矛盾。故 $s>\exp(\delta\lambda B_0n/4)$，即 $s>2^{cn}$，其中 $c=\delta\lambda B_0/(4\log2)$。这证明存在性形式的总定理。

显式常数可作如下保守核对。取 $\rho=2^{-32}$，则 $a=2^{196}$，并且

$$2^{-827}<\delta<2^{-823},\qquad 1<B_0<2^{10},\qquad u>2^{-9924},\qquad v<2^{-20000}.$$

这些界直接给出 $ev<u$、$2e\delta^{11}\le e^{-8B_0}$ 及 $\beta>6u$。取 $\lambda=2^{-9160}$，则

$$16\delta B_0\lambda<2^{-9969}<\beta.$$

当 $n\ge2^{10000}$ 时有 $h\ge\delta\lambda n/2\ge4096$，且 (10) 的最终上界小于 $5e^{-6144}<2^{-97}=\rho^3/2$。最后

$$\delta\lambda B_0/(4\log2)>2^{-9989},$$

所以可统一改取 $c=2^{-10000}$、$n_0=2^{10000}$。`verify_m6.py` 逐项重算这些标量不等式；证明本身不依赖数值计算。

## 7. 量词审计与适用范围

1. **任意辅助变量。** 从原表示到 (N) 的全过程没有限制或增加 $m$；下界不是直接谱体、固定辅助数或固定函数空间的结果。
2. **任意实系数。** 严格可行化、强对偶、最大行列式归一化及引理 W 都在实对称矩阵上进行；没有对系数的域、比特长或可计算性的要求。
3. **完整联合体而非特殊接口。** 不等式族 $\ell_S$ 是得到任意给定铅笔之后由该铅笔的对偶产生的共同分解，并非预先规定见证形式。因此它排除的是题面允许的全部实对称仿射 PSD 影子。
4. **尺寸定义。** 因为 $b_*,t_*\ge s_*$，无论用 $s$、$s+m$ 还是 $\max(s,m)$ 计尺寸，下界都成立。若某个统一上界 $N(n)=2^{o(n)}$ 存在，取 $\varepsilon=c$，则最终 $N(n)<2^{cn}$，矛盾。
5. **非退化与显式上界。** 反例本身仿射满维，所以低仿射维消元不影响结论；上界铅笔是实对角有理公式。有限个 $n<n_0$ 不影响次指数命题。
6. **不多得的结论。** 这是题面 §4(3) 的元组问题的完整否定答案。$K_n$ 的二维线性投影可以很小，故此定理不给出单个 $5$-局域 $A$ 的 $K_M^{(2)}(A)$ 的指数下界，也不改变该问题的 $R_n,B_n$ 区间。
# 总定理所用的两条技术引理（自包含证明）

本文沿用 [final-theorem.md](final-theorem.md) 的记号。所有矩阵均为实矩阵，$\langle X,Y\rangle=\operatorname{Tr}(XY)$。

## 引理 N：共同列因子及迹归一化

设 $K=\operatorname{conv}\{z(x):x\in X\}\subset\mathbb R^d$ 满维，$X$ 有限，$0\in\operatorname{int}K$，且每个坐标 $z_i$ 在各 $z(x)$ 上取值于 $[-1,1]$，并至少有一个坐标满足 $\max z_i=\min(-z_i)$ 的支撑值均为 $1$。若 $K$ 有一个实对称 $(s,m)$ LMI 描述，则对任意有限族仿射式 $\ell_r=a_r-c_r^Tz$，只要 $0\le\ell_r(z(x))\le1$ 对所有 $x$ 成立，就有

$$\ell_r(z(x))=\operatorname{Tr}(P_rQ_x),\qquad P_r,Q_x\succeq0,$$

$$\|P_r\|_{\rm op}\le1,\qquad \operatorname{Tr}Q_x\le s.$$

所有 $P_r,Q_x$ 可取为 $s$ 阶，且列因子 $Q_x$ 不依赖 $r$。

**证明。** 从给定铅笔的全部可行矩阵中取一个最大秩矩阵 $Q_0$。若另一个可行矩阵有不在 $\operatorname{ran}Q_0$ 中的像，则 $Q_0+Q$ 仍可行且秩更大，矛盾。因此把所有可行矩阵压缩到 $\operatorname{ran}Q_0$ 不改变投影，并使 $Q_0$ 正定。设其投影为 $z_0\in K$。若 $z_0\ne0$，因 $0$ 是内点，可取充分小的 $\eta>0$ 使 $-\eta z_0\in K$。把 $Q_0$ 与 $-\eta z_0$ 的任一原像作适当严格凸组合，得到投影为 $0$ 的正定可行矩阵。平移辅助变量并作合同后，所得严格可行铅笔可写成

$$L(z,w)=I+\sum_i z_iH_i+\sum_jw_jB_j\succeq0,$$

投影仍为 $K$。

对每个 $x$，取一个提升矩阵 $Q_x^0=L(z(x),w_x)$。固定 $c$，在提升上最大化 $c^Tz$。最优值 $h_K(c)$ 有限，且原问题严格可行，故 SDP 强对偶给出 $R_c\succeq0$ 使

$$\langle R_c,L(z,w)\rangle=h_K(c)-c^Tz$$

对所有 $z,w$ 成立。取一个支撑值满足 $h_K(e)=h_K(-e)=1$ 的坐标方向 $e$，并令 $R_*=(R_e+R_{-e})/2$，则 $\langle R_*,L(z,w)\rangle=1$。对 $\ell_r=a_r-c_r^Tz$，非负性给 $a_r\ge h_K(c_r)$，所以

$$P_r^0=R_{c_r}+(a_r-h_K(c_r))R_*\succeq0,$$

并且 $\langle P_r^0,Q_x^0\rangle=\ell_r(z(x))$。

令 $V=\sum_x\operatorname{ran}Q_x^0$，并在 $V$ 上的有限凸包 $\operatorname{conv}\{Q_x^0\}$ 中取行列式最大的 $G$。所有 $Q_x^0$ 的平均在 $V$ 上正定，故 $G\succ0$。对任意 $Q_x^0$，$\log\det$ 在 $G$ 的单侧导数非正：

$$\operatorname{Tr}(G^{-1}Q_x^0)\le\dim V.$$

定义

$$Q_x=G^{-1/2}Q_x^0G^{-1/2},\qquad P_r=G^{1/2}P_r^0G^{1/2}.$$

则 $\operatorname{Tr}Q_x\le\dim V\le s$。另一方面，把 $G$ 写成 $Q_x^0$ 的凸组合，得到

$$\operatorname{Tr}P_r=\langle G,P_r^0\rangle$$

是数 $\ell_r(z(x))\in[0,1]$ 的凸组合，故 $0\le\operatorname{Tr}P_r\le1$，从而 $\|P_r\|_{\rm op}\le1$。补零至 $s$ 阶即完成证明。$\square$

## 引理 W：带 Schatten 权的平方分解和 Fourier 尾界

固定

$$1<p\le2,\qquad q=p/(p-1),\qquad0<\rho\le1/2,$$

以及 $b>1$ 满足

$$(b^p-1)\rho\le p(p-1)(1-\rho)^p. \tag{W1}$$

特别地，$b^p=1+p(p-1)/(4\rho)$ 合法。

对任意 $Q:\{\pm1\}^n\to\mathbb S_+^s$，存在实矩形矩阵函数

$$F(x)=\sum_{\alpha\subset[n]}\chi_\alpha(x)F_\alpha$$

（每个 $F_\alpha$ 有 $s$ 行，列数可以很大），使

$$T_\rho Q(x)=F(x)F(x)^T. \tag{W2}$$

若 $\operatorname{Tr}Q(x)\le s$ 对所有 $x$ 成立，置 $v=b^{-q}$，则

$$\sum_\alpha\|F_\alpha\|_F^2\le s, \tag{W3}$$

且对 $v<u<1$，

$$\sum_{|\alpha|>un}\|F_\alpha\|_F^2
\le s^{1+1/q}(ev/u)^{un/q}. \tag{W4}$$

特别地，当 $s\ge1$ 时右端至多 $s^2e^{-\beta n}$，其中 $\beta=(u/q)\log(u/(ev))$。

### W.1 二点矩阵不等式

先证明：若 $A+B,A-B\succeq0$，令

$$U=\frac{(A+\rho B)^{1/2}+(A-\rho B)^{1/2}}2,\qquad
V=\frac{(A+\rho B)^{1/2}-(A-\rho B)^{1/2}}2,$$

则

$$U^2+V^2=A,\qquad UV+VU=\rho B,$$

$$\operatorname{Tr}(U^2+bV^2)^p
\le\frac12\operatorname{Tr}((A+B)^p+(A-B)^p). \tag{W5}$$

恒等式直接展开可得。零空间情形平凡；在 $A$ 的像空间上可设 $A\succ0$。令 $X_t=A+tB$、$H(t)=\operatorname{Tr}X_t^p$、$\Delta=(H(1)+H(-1))/2-H(0)$。当 $|t|<1$ 时 $X_t\succ0$。在 $X_t$ 的特征基中，若 $Y_t=dX_t^{1/2}/dt$，则

$$(Y_t)_{ij}=\frac{B_{ij}}{\sqrt{\lambda_i}+\sqrt{\lambda_j}},$$

$$H''(t)=p\sum_{i,j}\frac{\lambda_i^{p-1}-\lambda_j^{p-1}}{\lambda_i-\lambda_j}|B_{ij}|^2
\ge p(p-1)\sum_{i,j}\max(\lambda_i,\lambda_j)^{p-2}|B_{ij}|^2.$$

末步用 $(1-r^{p-1})/(1-r)\ge p-1$（$0\le r\le1$）。于是

$$\operatorname{Tr}X_t^{p-1}Y_t^2\le H''(t)/(p(p-1)).$$

又因 $X_t\succeq(1-\rho)A$（$|t|\le\rho$），算子单调性给

$$\operatorname{Tr}A^{p-1}Y_t^2
\le(1-\rho)^{1-p}H''(t)/(p(p-1)).$$

由 $V=\frac12\int_{-\rho}^{\rho}Y_t\,dt$ 和 Frobenius 空间的积分 Cauchy–Schwarz，

$$\operatorname{Tr}A^{p-1}V^2
\le\frac\rho2\int_{-\rho}^{\rho}\operatorname{Tr}A^{p-1}Y_t^2dt
\le\frac{\rho\,\Delta}{p(p-1)(1-\rho)^p}. \tag{W6}$$

最后一个不等式用了

$$2\Delta=\int_{-1}^1(1-|t|)H''(t)dt
\ge(1-\rho)\int_{-\rho}^{\rho}H''(t)dt,$$

端点由连续性处理。

此外 $V^2\preceq A$，所以 $A+vV^2\preceq(1+v)A$。对 $v\ge0$ 再次使用算子单调性，

$$\begin{aligned}
\operatorname{Tr}(U^2+bV^2)^p-\operatorname{Tr}A^p
&=\int_0^{b-1}p\operatorname{Tr}((A+vV^2)^{p-1}V^2)dv\\
&\le(b^p-1)\operatorname{Tr}A^{p-1}V^2\le\Delta,
\end{aligned}$$

其中末步是 (W6) 和 (W1)。这就是 (W5)。

### W.2 逐坐标分解

处理完前 $j$ 个变量后，为每个尾串保留一个按 $\alpha\subset[j]$ 编块的 PSD 矩阵 $G_j$。置

$$E_j(x)=[\chi_\alpha(x)I_s]_{\alpha\subset[j]},\qquad
W_j=\operatorname{diag}_\alpha(b^{|\alpha|}I_s).$$

归纳不变量为：$E_jG_jE_j^T$ 等于只对前 $j$ 位作噪声平均的 $Q$，且

$$\operatorname{Tr}(W_j^{1/2}G_jW_j^{1/2})^p$$

不超过对前 $j$ 位均匀平均的 $\operatorname{Tr}Q^p$。起点 $G_0=Q$。

固定尾串，把新一位为 $\pm1$ 的两个矩阵记为 $G_\pm$，并对 $A\pm B=W_j^{1/2}G_\pm W_j^{1/2}$ 应用 (W5)。令

$$J=\operatorname{diag}(W_j^{-1/2},W_j^{-1/2}),\qquad
G_{j+1}=J\begin{pmatrix}U\\V\end{pmatrix}
\begin{pmatrix}U&V\end{pmatrix}J.$$

由 $(U+zV)^2=A+\rho zB$，压缩 $[I,zI]$ 得

$$[I,zI]G_{j+1}[I,zI]^T
=\frac{1+\rho z}{2}G_++\frac{1-\rho z}{2}G_-,$$

所以第一个不变量保持。另一方面，$W_{j+1}=\operatorname{diag}(W_j,bW_j)$，新的加权矩阵与 $U^2+bV^2$ 有相同非零谱；(W5) 因而保持第二个不变量。

取 $j=n$，再对 $G=G_n$ 作实 Gram 分解，便得到 (W2)。同时，若 $G_{\alpha\beta}=F_\alpha F_\beta^T$，$W=\operatorname{diag}_\alpha(b^{|\alpha|}I_s)$，则

$$\operatorname{Tr}(W^{1/2}GW^{1/2})^p
\le\mathbb E_x\operatorname{Tr}Q(x)^p. \tag{W7}$$

### W.3 从 Schatten 权到普通能量

(W2) 取迹并均匀平均，Parseval 立即给 (W3)。令 $P$ 为 $|\alpha|>un$ 的块对角投影，$M=W^{1/2}GW^{1/2}$。由 Schatten Hölder（也可对对角元直接用标量 Hölder），

$$\operatorname{Tr}PG=\operatorname{Tr}(PW^{-1}M)
\le(\operatorname{Tr}M^p)^{1/p}
\Bigl(s\sum_{k>un}\binom nk b^{-qk}\Bigr)^{1/q}.$$

PSD 矩阵的 $\operatorname{Tr}Q^p\le(\operatorname{Tr}Q)^p\le s^p$，故由 (W7) 第一因子至多 $s$。令 $a=u/v>1$，则

$$\sum_{k>un}\binom nk v^k
\le a^{-un}(1+av)^n=(v/u)^{un}(1+u)^n
\le(ev/u)^{un}.$$

代回即得 (W4)。最后 $1+1/q\le2$ 给出 $s\ge1$ 时的简化形式。$\square$
