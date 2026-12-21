# M107｜未加权多项式矩核的精确最优性与偶数阶 Galois 障碍

## 0. 结论与严格模型

令 $K\subseteq\mathbb R$ 为域，$t\ge5$，并令
\[
f(X)=\prod_{i=1}^t(X-\lambda_i)\in K[X],\qquad
\lambda_1<\cdots<\lambda_t
\]
首一、可分且全部根为实数。记 $E=\{\lambda_1,\ldots,\lambda_t\}$，$r=t-2$。边松弛多项式为
\[
q_j(X)=(X-\lambda_j)(X-\lambda_{j+1})\quad(j<t),\qquad
q_t(X)=(X-\lambda_1)(\lambda_t-X).
\]
对边 $e$，令 $Z_e$ 为其两个端点，$T_e=E\setminus Z_e$，$p_e(X)=\prod_{x\in T_e}(X-x)$。

本文研究下列**未加权多项式矩核证书**，不多也不少地采用 M104 的特征形式。给定正权 $h_i>0$ 和非负整数 $L$，公共函数空间是
\[
V_L=\left\{v:E\to\mathbb R:\sum_{i=1}^t\lambda_i^\ell v_i=0,
\quad 0\le\ell\le L\right\}.
\]
每条边有有限个实多项式 $R_{e,\nu}$，使得函数
\[
\psi_{e,\nu}(\lambda_i)=
\begin{cases}
R_{e,\nu}(\lambda_i)/p_e'(\lambda_i),&\lambda_i\in T_e,\\
0,&\lambda_i\in Z_e
\end{cases}
\]
都属于 $V_L$，并且在全部谱点满足
\[
q_e(\lambda_i)=h_i\sum_\nu\psi_{e,\nu}(\lambda_i)^2.
\tag{1}
\]
这里平方数 $|\{\nu\}|$ 任意且可随边变化。$K$-有理版本另外要求 $h_i=h(\lambda_i)$，其中 $h\in K[X]$；输出铅笔由 M104 的幂和公式给出。

把 $R_{e,\nu}$ 模 $p_e$ 约化不改变 $\psi_{e,\nu}$，故在下界证明中无损失地假定 $\deg R_{e,\nu}<r$。令 $D$ 为所有非零约化特征的最大次数。约化后的
\[
H_e:=\sum_\nu R_{e,\nu}^2
\]
仍是平方和，并由 (1) 满足
\[
H_e(x)=y_e(x):=\frac{q_e(x)p_e'(x)^2}{h(x)}
\qquad(x\in T_e),\qquad \deg H_e\le2D.
\tag{2}
\]
这里把 $h$ 也用于根上的正权函数；在 $K$-有理版本它就是上述 $K$-多项式。**下界不要求 $H_e$ 在 $\mathbb R$ 上严格正，也不要求矩关系只由某一个预设恒等式认证。**

置
\[
d=\left\lfloor\frac{r-1}{2}\right\rfloor
=\left\lfloor\frac{t-3}{2}\right\rfloor.
\]
定义偶数阶时使用的基线表示性质 $\rho_K(f)$：存在 $c>0$ 和 $h\in K[X]$，使
\[
h(\lambda_i)=c\,|f'(\lambda_i)|\qquad(1\le i\le t).
\tag{3}
\]
本文证明以下精确分类。

**定理 A（矩核内的最小阶）。** 在上述模型中，任何证书都有
\[
L+D\le r-2,\qquad \dim V_L\ge D+3.
\]
此外：

1. 若 $t$ 为奇数，则 $D\ge d$。
2. 若 $t$ 为偶数，则总有 $D\ge d$；等号 $D=d$ 当且仅当 (2) 的权是基线比例权 (3)，此时每条边的插值必为 $H_e=c^{-1}h_{T_e}$（$h_{T_e}$ 见第 2 节）。若权不在此比例族中，则 $D\ge d+1$。
3. 因而对 $K$-有理证书，精确最小公共维数为
\[
\boxed{
 s_{\mathrm{mk},K}(f)=
 \begin{cases}
 d+3,&t\text{ 为奇数，或 }\rho_K(f)\text{ 成立},\\[2pt]
 d+4,&t\text{ 为偶数且 }\rho_K(f)\text{ 不成立}.
 \end{cases}}
\tag{4}
\]
两个上界构造都严格可行，辅助变量至多 $t-3$。偶数阶两分支分别等于
\[
d+3=\frac t2+1=\left\lfloor\frac{t+3}{2}\right\rfloor,
\qquad
d+4=\frac t2+2=\left\lfloor\frac t2\right\rfloor+2.
\]
奇数阶 $d+3=\lfloor t/2\rfloor+2$。

**定理 B（两个端点类）。**

* 若 $f$ 在 $K$ 上完全分裂，则 $\rho_K(f)$ 成立。故得到 $K$-有理、Slater、至多 $t-3$ 辅助变量的 order-$ (d+3)$ 提升；偶数 $t$ 比 M104 少一阶。
* 若 $t$ 为偶数且 $\operatorname{Gal}(f/K)=S_t$，则 $\rho_K(f)$ 不成立。故在此精确矩核模型内，M104 的 order-$ (t/2+2)$ 是最优的，不能通过增加每边平方数或利用额外偶然正交关系省去一维。

对任意实权而不加 $K$-有理要求，基线权总可使用，故全模型最小维数恢复为 $d+3=\lfloor(t+3)/2\rfloor$。这与 M96 的数值一致，但这里的下界适用于任意正权和精确未加权矩成员资格，而非只适用于固定的交替导数权。

所有阶均为 $\Theta(t)$。本结果**不改善 M15 的 $O(t^{1/3})$，也不改变 $R_n,B_n$**；它不是任意实函数空间或一般 LMI 的下界。

## 1. 首个非零矩与维数预算

固定边并省略下标 $e$。设 $R$ 非零，$\delta=\deg R<r$，首项系数为 $a_\delta\ne0$。拉格朗日首项恒等式给出
\[
\sum_{x\in T}\frac{x^\ell R(x)}{p'(x)}=0
\quad(\ell+\delta\le r-2),
\tag{5}
\]
而当 $\ell_0=r-1-\delta$ 时，$X^{\ell_0}R$ 的次数恰为 $r-1$，所以
\[
\sum_{x\in T}\frac{x^{\ell_0}R(x)}{p'(x)}=a_\delta\ne0.
\tag{6}
\]
由于 $\psi\in V_L$，(6) 的矩不能出现在被要求消失的矩中，故
$L\le r-2-\delta$。对达到 $\delta=D$ 的特征使用此式，得到
$L+D\le r-2$。

前 $L+1$ 个幂的 Vandermonde 列独立，因此
\[
\dim V_L=t-(L+1)\ge D+3.
\]
特别地，额外偶然正交关系不能绕过这个预算：它们只会使 (6) 更早出现非零首项，而不会改变结论。

## 2. 交替导数插值基底

对有序节点 $x_1<\cdots<x_r$，写 $p=\prod_k(X-x_k)$，定义
\[
h_T(X)=\sum_{k=1}^r(-1)^{r-k}\prod_{l\ne k}(X-x_l).
\tag{7}
\]
M96/M104 的初等计算给出
\[
h_T(x_k)=|p'(x_k)|,\qquad
\deg h_T=2d,\qquad h_T(x)>0\quad(x\in\mathbb R),
\tag{8}
\]
且最高次系数为正。为使本文自包含，简述其证明：节点值直接由 (7) 得出。$X^{r-1}$ 的系数为 $\sum_k(-1)^{r-k}$；奇数 $r$ 时为 $1$，偶数 $r$ 时为零。偶数 $r$ 时，$X^{r-2}$ 的系数为
$(x_2-x_1)+(x_4-x_3)+\cdots+(x_r-x_{r-1})>0$，故次数为 $2d$。在非节点处
\[
\frac{h_T(x)}{p(x)}=\sum_{k=1}^r\frac{(-1)^{r-k}}{x-x_k};
\]
以 $x$ 所在区间为界分成左右两个交替和，分别配对相邻项，可知两边都与 $p(x)$ 同号，并且至少一边严格非零。因此 $h_T(x)>0$。

实一元正多项式可写成两个实多项式平方和，次数至多为其一半。故
\[
h_T=F^2+G^2,\qquad \deg F,\deg G\le d.
\tag{9}
\]
这在下面的可达性构造中使用。

## 3. 全部边的最高次约束化为一个交替系统

设 $2D\le r-2$。在 $r$ 个节点上，次数至多 $r-1$ 的插值多项式的 $X^{r-1}$ 系数为
\[
\sum_{x\in T_e}\frac{y_e(x)}{p_e'(x)}.
\]
由于 (2) 中 $H_e$ 的次数至多 $r-2$，此系数必须为零，即
\[
\sum_{x\in T_e}q_e(x)p_e'(x)z(x)=0,
\qquad z(\lambda_i)=z_i:=h_i^{-1}>0.
\tag{10}
\]
令
\[
z_{0,i}=|f'(\lambda_i)|^{-1},\qquad
u_i=\frac{z_i}{z_{0,i}}=z_i|f'(\lambda_i)|.
\]
在 $T_e$ 上有 $|f'|=q_e|p_e'|$，而按 $T_e$ 的递增顺序，
$\operatorname{sgn}p_e'(x_k)=(-1)^{r-k}$。所以 (10) 等价于
\[
C_e(u):=\sum_{k=1}^r(-1)^{r-k}u(x_k)=0
\qquad(1\le e\le t).
\tag{11}
\]

**交替系统引理。** 对 $t\ge4$，(11) 的实解满足：
\[
\begin{cases}
u=0,&t\text{ 为奇数},\\
u_1=u_2=\cdots=u_t,&t\text{ 为偶数}.
\end{cases}
\tag{12}
\]

**证明。** 令 $\varepsilon_i=(-1)^{t-i}$ 和 $S=\sum_{i=1}^t\varepsilon_i u_i$。对下边 $j<t$，删去相邻两项不改变其余各项的交替位置奇偶性，故
\[
0=C_j=S-\varepsilon_j(u_j-u_{j+1}).
\tag{13}
\]
比较 $j$ 和 $j+1$ 得 $u_j=u_{j+2}$。因此奇下标的值都为 $a$，偶下标的值都为 $b$。

若 $t=2m$，由 $j=1$ 的 (13) 得 $S=b-a$，而直接求和得 $S=m(b-a)$。因 $m\ge2$，有 $a=b$，即全部 $u_i$ 相等。此时首尾边条件自动成立。

若 $t=2m+1$，首尾边删去 $\lambda_1,\lambda_t$ 后，余项符号与原位置相反，故其条件为 $S=u_1+u_t=2a$。下边 $j=1$ 又给 $S=a-b$，所以 $b=-a$。另一方面
\[
S=(m+1)a-mb=(2m+1)a.
\]
与 $S=2a$ 比较得 $(t-2)a=0$，故 $a=b=0$。证毕。$\square$

## 4. 次数下界与基线刚性

### 4.1 奇数 $t$

此时 $r$ 为奇数，$2d=r-1$。若 $D<d$，则 $2D\le r-2$，第 3 节给出 $u=0$，与 $z_i>0$、$z_{0,i}>0$ 矛盾。因此 $D\ge d$。

### 4.2 偶数 $t$

此时 $r$ 为偶数，$2d=r-2$。若 $D<d$，仍有 $2D\le r-2$。第 3 节迫使 $u_i$ 全相等；记公共值为 $c^{-1}$，其中 $c>0$，则
\[
h_i=c|f'(\lambda_i)|\qquad(1\le i\le t).
\]
于是 (2) 变为
\[
H_e(x)=c^{-1}|p_e'(x)|=c^{-1}h_{T_e}(x)
\qquad(x\in T_e).
\]
两边之差次数至多 $r-1$ 却有 $r$ 个不同零点，故 $H_e=c^{-1}h_{T_e}$。但右边次数恰为 $2d$，与 $\deg H_e\le2D<2d$ 矛盾。因此总有 $D\ge d$。

若 $D=d$，则 $2D=r-2$，再次使用第 3 节即得基线比例权和 $H_e=c^{-1}h_{T_e}$。反之，基线比例权确实给出 $D=d$ 的构造，见第 5 节。若权不在该比例族中，等号不可能，故 $D\ge d+1$。

结合第 1 节，这证明定理 A 的全部必要性。

## 5. 可达性、完整铅笔、辅助变量与 Slater

### 5.1 基线比例权构造

设 (3) 成立。取 $D=d$、$L=r-2-d$。由 (3)，在 $T_e$ 上
\[
y_e(x)=\frac{q_e(x)p_e'(x)^2}{c|f'(x)|}
=c^{-1}|p_e'(x)|.
\]
取 $H_e=c^{-1}h_{T_e}$，它严格正且次数为 $2d$。由 (9) 写成两个次数至多 $d$ 的平方和。按模型定义 $\psi_{e,\nu}$，则 (1) 成立；而 (5) 给出 $0\le\ell\le L$ 的全部未加权矩关系。其公共维数恰为 $D+3=d+3$。

这覆盖所有下边和首尾上边。每边仅用两个平方。

### 5.2 非基线偶数阶与所有奇数阶：正插值扰动

这里补全 M104 上界所需的扰动论证。先以实多项式 $h_0$ 插值 $|f'(\lambda_i)|$。在此基线权上，对每边都有
$y_e(x)=|p_e'(x)|$，故 $H_e=h_{T_e}$ 是一个严格正插值。

* **奇数 $r$。** 此时 $2d=r-1$，在次数不超过 $r-1$ 的多项式中，$r$ 点插值唯一且系数连续依赖于目标值。基线 $h_{T_e}$ 的次数恰为 $r-1$，是偶数，最高次系数为正且无实根；所以全局严格正性在该固定次数空间中开。目标值足够接近基线时仍得到次数至多 $2d$ 的正插值。
* **偶数 $r$。** 取 $D=d+1$，故 $2D=r$。固定 $\sigma>0$，在仿射空间
  $\sigma X^r+\mathbb R_{<r}[X]$ 中作 $r$ 点插值。基线目标处的多项式可写为
  $h_{T_e}+\sigma Q_e$，其中 $Q_e$ 只依赖节点且为 $r$ 次首一多项式。取紧区间外 $Q_e>0$；在该紧区间上 $h_{T_e}$ 有正下界而 $Q_e$ 有界，故充分小的 $\sigma>0$ 使和处处严格正。固定这样的 $\sigma$ 后，所得多项式有正首项和精确偶次数 $r$，其严格正性又因目标值的小扰动而保持。

让 $h_0$ 的系数逐个被 $K$ 中元素逼近（$\mathbb Q\subseteq K$ 在 $\mathbb R$ 中稠密），有限条边的目标值和正性条件同时保持，便得到 $h\in K[X]$。奇数 $r$ 用 $D=d$，偶数 $r$ 用 $D=d+1=r/2$；按第 5.1 节同样的两平方和矩恒等式，公共维数分别为 $d+3$ 和 $d+4$。若偶数阶 $\rho_K(f)$ 不成立，这个 $K$-权当然不可能是被排除的基线比例权。因此 (4) 的上界全部达到。

### 5.3 幂和下降与精确投影

为避免只验证边而遗漏输出，写出所用完整铅笔。令 $\tau(g)=\sum_i g(\lambda_i)$。取
\[
\mathcal P_L=\{g\in K[X]_{<t}:\tau(X^\ell g)=0,\ 0\le\ell\le L\}.
\]
矩阵 $(\tau(X^{a+b}))_{0\le a,b\le L}$ 是实 Vandermonde 的 Gram 矩阵，故秩为 $L+1$。取 $K$-基 $g_1,\ldots,g_s$，并令 $B_{ia}=g_a(\lambda_i)$。根上求值把 $\mathcal P_L\otimes_K\mathbb R$ 同构地送到 $V_L$，因为次数小于 $t$ 的零值多项式只能为零，而两边维数相同。故 $B$ 满列秩且 $B^T\mathbf1=0$。

令 $b_i^T$ 为 $B$ 的第 $i$ 行，$U_i=h_i b_i b_i^T$。边证书给出实 PSD $W_e$（秩至多二），满足
\[
\operatorname{Tr}(U_iW_e)=q_e(\lambda_i).
\tag{14}
\]
再令 $G=(\tau(X^{a+b}))_{0\le a,b\le2}$，并定义
\[
\alpha(X;x,y)=(1,X,X^2)G^{-1}(1,x,y)^T.
\]
取 $t-3$ 个多项式 $\kappa_j$ 组成
$\{\kappa\in K[X]_{<t}:\tau(\kappa)=\tau(X\kappa)=\tau(X^2\kappa)=0\}$
的 $K$-基，写 $c=\alpha+\sum_j u_j\kappa_j$。最终
\[
\boxed{X_{ab}(x,y,u)=\tau(c\,h\,g_ag_b),\qquad1\le a,b\le s.}
\tag{15}
\]
所有系数属于 $K$。在分裂域中 $X=\sum_i c(\lambda_i)U_i$，所以 (14) 给每条边的反向不等式。反之，任意凸系数 $\beta_i\ge0$ 与 $\alpha$ 的矩差都属于 $\operatorname{span}\{\kappa_j\}$，故存在 $u$ 使 $c(\lambda_i)=\beta_i$，从而 $X=\sum_i\beta_iU_i\succeq0$。投影没有额外等式。

在质心取 $\beta_i=1/t$，得到
$X=t^{-1}B^T\operatorname{diag}(h_i)B\succ0$，故严格可行。辅助变量恰用上述 $t-3$ 个坐标，也可更少。这证明定理 A 的可达性和全部尺寸断言。

## 6. 分裂谱与全对称 Galois 群

### 6.1 分裂谱

若全部 $\lambda_i\in K$，则 $|f'(\lambda_i)|\in K$。以这些值作 Lagrange 插值，其 Vandermonde 系统和右端都在 $K$ 中，故得到 $h_0\in K[X]$，$h_0(\lambda_i)=|f'(\lambda_i)|$。所以 $\rho_K(f)$ 以 $c=1$ 成立，第 5 节给出 order-$ (d+3)$ 的完整 $K$-有理提升。偶数 $t$ 时它是 $t/2+1$，而 M104 是 $t/2+2$。

### 6.2 偶数 $t$、$S_t$ 排除基线比例权

反设 $h\in K[X]$ 和 $c>0$ 满足 (3)。写
$\varepsilon_i=(-1)^{t-i}$，则 $|f'(\lambda_i)|=\varepsilon_i f'(\lambda_i)$，故
\[
h(\lambda_i)=c\,\varepsilon_i f'(\lambda_i).
\tag{16}
\]
因为 $t$ 为偶数，$\varepsilon_1=-1$、$\varepsilon_2=+1$。全对称群中有自同构 $\sigma$ 交换 $\lambda_1,\lambda_2$ 并固定 $\lambda_3$（$t\ge4$）。在固定的 $\lambda_3$ 上使用 (16)，得 $\sigma(c)=c$。再把 $\sigma$ 应用于 $\lambda_1$ 上的 (16)，利用 $h,f',f\in K[X]$，得
\[
h(\lambda_2)=c\,\varepsilon_1 f'(\lambda_2).
\]
但原式在 $\lambda_2$ 上为 $h(\lambda_2)=c\,\varepsilon_2 f'(\lambda_2)$。由 $f'(\lambda_2)\ne0$ 得 $\varepsilon_1=\varepsilon_2$，矛盾。因此 $\rho_K(f)$ 不成立，定理 B 得证。$\square$

同一论证只需要群中存在“交换两个相反 $\varepsilon$ 的根并固定第三个根”的自同构，不必假定整个 $S_t$。

例如
\[
f_6(X)=X^6-28X^5+293X^4-1394X^3+2856X^2-1728X-30
\]
不可约、有六个不同实根且 $\operatorname{Gal}(f_6/\mathbb Q)=S_6$（第 8 节脚本精确核验）。所以此例在未加权矩核模型中的 $\mathbb Q$-有理最小阶恰为 $5$；第 6.1 节的六根分裂谱则恰为 $4$。

## 7. 量词边界与主问题影响

* 第 1 节已经允许精确矩成员资格和额外偶然正交关系；第 3–4 节允许任意正实权、任意有限平方数，并先模 $p_e$ 约化，因而不受人为次数截断影响。
* 仍未覆盖的是：不是 $R/p_e'$ 形的边特征、带根权的其他核、非公共幂零核，以及不具 (1) 形式的任意 PSD 因子。故不得把 (4) 写成一般 LMI 或任意函数空间下界。
* 分裂谱的一阶改进只是特殊谱的 $K$-有理阶改进；全对称偶数阶则证明 M104 在此接口中不可再省一维。两种情形都为线性阶，未触及 M15 的渐近优势。

## 8. 可运行核验

运行本目录的
```bash
python3 verify-unweighted-optimality.py > verify-unweighted-optimality-output.txt
```
脚本完成：

1. 对 $t=4,\ldots,9$ 的非等距有理谱，精确计算 (10) 的矩阵秩：奇数 $t$ 为 $t$，偶数 $t$ 为 $t-1$；偶数阶唯一零空间向量核验为基线射线。
2. 对全部测试边精确核验 (5)–(6)，包括首个非零矩等于首项系数。
3. 对六根分裂谱 $E=\{0,2,3,7,8,10\}$ 构造
   \[
   h(X)=8X^4-160X^3+1108X^2-3080X+3360,
   \]
   并得到 order-$4$、$3$ 辅助变量的完整 $\mathbb Q$-系数铅笔。逐边 SOS、矩、基和松弛误差均小于 $1.5\times10^{-8}$；12 个有理凸组合的辅助坐标和铅笔纤维逐条目精确相等。质心精确 LDL 的对角为
   \[
   1647280/9,\quad1278000,\quad12644352000/20591,\quad94832640000/25631,
   \]
   全为正。
4. 对第 6.2 节的 $f_6$ 精确核验不可约性、可分性、六个实根以及 $\operatorname{Gal}(f_6/\mathbb Q)=S_6$。

浮点只用于独立 SOS/逐边数值审计；交替系统、矩恒等式、Galois 群、输出系数、凸组合纤维和 Slater LDL 都是精确有理计算。有限计算不代替上述全称证明。

## 9. 独立邻边次数证明

另一份独立报告给出了不依赖交替系统完整分类的统一实下界证明。它同样先建立支持矩核同构，再直接比较相邻下边；此处保留其完整推导，作为第 1–4 节的交叉验证。

## 1. 支持上的矩核恰好是低次 Lagrange 分子

固定边 $e$，其两个零点组成 $Z_e$，$T_e=E\setminus Z_e$ 有 $r$ 个节点。写
$$
p_e(X)=\prod_{x\in T_e}(X-x).
$$
另记
$$
K_L(T_e)=\left\{v:T_e\to\mathbb R:\sum_{x\in T_e}x^\ell v(x)=0\ (0\le\ell\le L)\right\}.
$$

**引理 1.** 映射
$$
\Phi:\mathbb R_{\le D}[X]\longrightarrow K_L(T_e),\qquad
\Phi(R)(x)=\frac{R(x)}{p_e'(x)}
$$
是线性同构。这里 $D=r-2-L\ge0$。

**证明.** 对 $\deg R\le D$ 和 $0\le\ell\le L$，有 $\deg(X^\ell R)\le r-2$。Lagrange 插值的首项系数恒等式给
$$
\sum_{x\in T_e}\frac{x^\ell R(x)}{p_e'(x)}=0.
$$
故 $\Phi$ 的值域确在 $K_L(T_e)$ 中。它显然单射；两边维数均为 $D+1=r-L-1$，故为同构。$\square$

若 (1) 成立，则在 $Z_e$ 上 $q_e=0$，由 $h_i>0$ 得所有 $\psi_{e,\nu}$ 都在 $Z_e$ 上为零。把它们限制到 $T_e$ 后，引理 1 给出唯一的多项式 $R_{e,\nu}$，满足
$$
\deg R_{e,\nu}\le D,\qquad
\psi_{e,\nu}(x)=\frac{R_{e,\nu}(x)}{p_e'(x)}\quad(x\in T_e). \tag{2}
$$
定义
$$
H_e=\sum_{\nu=1}^kR_{e,\nu}^2,\qquad \deg H_e\le2D,\qquad H_e(X)\ge0\quad(X\in\mathbb R). \tag{3}
$$
注意一元非负多项式本来就至多需要两个平方，但下文下界根本不需要这一事实，直接对任意 $k$ 成立。

令 $F_i=|f'(\lambda_i)|>0$。在 $T_e$ 上有 $q_e>0$ 且
$$
F_x=q_e(x)|p_e'(x)|.
$$
结合 (1)–(3)，在 $T_e$ 上得到关键值关系
$$
H_e(x)=\frac{q_e(x)p_e'(x)^2}{h(x)}
      =\frac{F_x|p_e'(x)|}{h(x)}. \tag{4}
$$
这里把正数向量 $(h_i)$ 任意延拓成节点上的函数 $h$；不需要它是多项式。

## 2. 任意实权和任意 $k$ 的统一次数下界

**定理 2.** 任意 $(L,h,k)$-证书均有
$$
2D+1\ge t-3. \tag{5}
$$
因而 $D\ge\lceil(t-4)/2\rceil$（并与 $D\ge0$ 取最大），即
$$
s=D+3\ge\left\lfloor\frac{t+3}{2}\right\rfloor=s_0. \tag{6}
$$

**证明.** $t=3$ 时 (6) 就是 $s\ge3$；以下设 $t\ge4$。固定 $1\le j\le t-2$，比较相邻下边 $j$ 和 $j+1$。令
$$
S=E\setminus\{\lambda_j,\lambda_{j+1},\lambda_{j+2}\},\qquad
u(X)=\prod_{x\in S}(X-x).
$$
则
$$
p_j(X)=(X-\lambda_{j+2})u(X),\qquad
p_{j+1}(X)=(X-\lambda_j)u(X).
$$
记 $g_x=h(x)/F_x>0$。由 (4)，$g_xH_e(x)=|p_e'(x)|$。在每个 $x\in S$ 上，两式相除并消去 $g_x$，得到
$$
\frac{H_j(x)}{H_{j+1}(x)}
=\frac{|p_j'(x)|}{|p_{j+1}'(x)|}
=\frac{|x-\lambda_{j+2}|}{|x-\lambda_j|}
=\frac{x-\lambda_{j+2}}{x-\lambda_j}. \tag{7}
$$
最后一步使用 $S$ 中的点全部满足 $x<\lambda_j$ 或 $x>\lambda_{j+2}$，故两个线性因子同号。于是
$$
P(X)=(X-\lambda_j)H_j(X)-(X-\lambda_{j+2})H_{j+1}(X)
$$
在 $S$ 的 $t-3$ 个不同节点上全为零，而 $\deg P\le2D+1$。

若 $2D+1<t-3$，则 $P\equiv0$，即
$$
(X-\lambda_j)H_j(X)=(X-\lambda_{j+2})H_{j+1}(X).
$$
但对任意 $x\in(\lambda_j,\lambda_{j+2})$，左边非负、右边非正，且两个线性因子均非零。因此 $H_j(x)=H_{j+1}(x)=0$ 在整个开区间成立，迫使 $H_j=H_{j+1}=0$，与 (4) 在 $T_j$ 上的严格正值矛盾。故 $2D+1\ge t-3$。

最后直接按奇偶展开：
$$
\max\{0,\lceil(t-4)/2\rceil\}=\lfloor(t-3)/2\rfloor,
\qquad \lfloor(t-3)/2\rfloor+3=\lfloor(t+3)/2\rfloor.
$$
证毕。$\square$

## 3. 实系数上界：M96 在未加权形式下达到下界

对任意 $r\ge2$ 个有序节点 $T_e$，M96 的多项式
$$
h_{T_e}(X)=\sum_{x_i\in T_e}(-1)^{r-i}\prod_{y\in T_e\setminus\{x_i\}}(X-y)
$$
满足
$$
h_{T_e}(x)=|p_e'(x)|\quad(x\in T_e),\qquad h_{T_e}>0\ \text{在 }\mathbb R\text{ 上},
$$
$$
\deg h_{T_e}=2\left\lfloor\frac{r-1}{2}\right\rfloor
           =2\max\{0,\lceil(t-4)/2\rceil\}=2D_{\min}. \tag{8}
$$
取 $D=D_{\min}$、$L=r-2-D$，并取实权 $h_i=F_i$。因为 $h_{T_e}$ 是一元严格正多项式，可写 $h_{T_e}=F_e^2+G_e^2$，两因子次数至多 $D$。令
$$
\psi_{e,1}=\frac{F_e}{p_e'},\qquad \psi_{e,2}=\frac{G_e}{p_e'}
$$
在 $T_e$ 上成立，并在 $Z_e$ 上补零。引理 1 给 $\psi_{e,\nu}\in V_L$，而 (4) 变为 $H_e=h_{T_e}$，所以 (1) 对包括首尾边在内的全部边成立。平方数为二，故对所有 $k\ge2$ 可用。

结合定理 2，$s_{\mathbb R}^{(k)}=D_{\min}+3=s_0$。$t=3$ 用阶三的普通对角矩提升即可。定理 A 证毕。$\square$


## 10. 独立证明的核验脚本

`verify-k-square-optimality.py` 对 $t=4,\ldots,9$ 的逐边证书、全部未加权矩关系与 Slater 矩阵作独立检查，对偶数 $t\le12$ 精确求解最低阶权值系统，并核验 $S_4$ 实例。该脚本与 `verify-unweighted-optimality.py` 分别对应两条证明路线，输出均保存在本目录。
