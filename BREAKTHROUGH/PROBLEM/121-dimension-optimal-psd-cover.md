# M121｜任意秩 PSD 锥的二次 Veronese 覆盖：精确最小维数

## 0. 新结论

固定 $1\le r\le s$，记
\[
M(s,r):=sr-\frac{r(r-1)}2=\binom{s+1}2-\binom{s-r+1}2.
\]
考虑一个公共实对称秩一 Veronese 轨迹及线性投影
\[
Q_T:\mathbb R^D\to\mathbb S^s,\qquad Q_T(z)=T(zz^T),
\]
其中 $T:\mathbb S^D\to\mathbb S^s$ 为线性映射。要求每一个 $U\in\mathbb S_+^s$、$\operatorname{rk}U\le r$ 都至少有一个 $z$ 使 $Q_T(z)=U$。

**定理 A（精确最小环境维数）。** 在上述全量词下，必有 $D\ge M(s,r)$。反之，存在 $D=M(s,r)$ 的**完全正**线性映射 $T$，使 $Q_T$ 精确覆盖秩至多 $r$ 的 PSD 锥，且对所有 $z$ 都有 $Q_T(z)\succeq0$、$\operatorname{rk}Q_T(z)\le r$。因此最小维数恰为 $M(s,r)$。

下界不要求 $T$ 正、完全正或保持秩，也不要求 $Q_T$ 的其余像为 PSD；它甚至适用于任意从 $D$ 维半代数参数域出发的半代数覆盖。上界使用全局 QR/三角 Cholesky 坐标，而非逐点开集或有理分支。

这给出任意秩因子连接到 M115 时所能达到的最佳公共环境阶数，并排除了用非线性 Gram 选取继续降低该维数的可能。

## 1. 半代数维数下界

秩恰为 $r$ 的实对称 PSD 矩阵构成光滑半代数流形。在秩 $r$ 点 $U$ 处，令 $P$ 为到 $\ker U$ 的正交投影；其切空间由在 $\ker U$ 上压缩为零的对称扰动组成。因此
\[
\dim\{U:\operatorname{rk}U=r\}
=\binom{s+1}2-\binom{s-r+1}2=M(s,r). \tag{1}
\]
也可用满秩 $s\times r$ Gram 因子模 $O(r)$ 计算：$sr-r(r-1)/2$。

另一方面，$Q_T$ 是多项式映射，Tarski–Seidenberg 定理给出其像为半代数集，且 $\dim Q_T(\mathbb R^D)\le D$。题设要求该像包含整个秩 $r$ 层，故由 (1) 得
\[
\boxed{D\ge M(s,r).} \tag{2}
\]
证明没有使用像的紧致性、有限性或微分满秩假设。

## 2. 达到等号的全局三角 Gram 构造

预先固定 $r$ 个行下标 $I$。定义实线性空间
\[
\mathcal L_{s,r}=\{L\in\mathbb R^{s\times r}:L_I\text{ 为下三角矩阵}\}.
\]
被固定的严格上三角零项共有 $r(r-1)/2$ 个，故
\[
\dim\mathcal L_{s,r}=M(s,r).
\]
把其余独立条目按固定顺序记为 $z\in\mathbb R^{M(s,r)}$。

**覆盖性。** 任取 $U\succeq0$、$\operatorname{rk}U\le r$，先写 $U=YY^T$，其中 $Y\in\mathbb R^{s\times r}$，不足列补零。对其所选行块 $Y_I$ 的转置作实 QR 分解
\[
(Y_I)^T=Q_{\!0}R,\qquad Q_{\!0}^TQ_{\!0}=I,
\]
其中 $R$ 上三角；奇异时 QR 仍存在。令 $L=YQ_{\!0}$。则
\[
L_I=Y_IQ_{\!0}=R^T
\]
为下三角，且
\[
LL^T=YQ_{\!0}Q_{\!0}^TY^T=YY^T=U.
\]
所以 $L\in\mathcal L_{s,r}$，而 $Q(L):=LL^T$ 覆盖全部秩至多 $r$ 的 PSD 锥。这里 $Q_{\!0}$ 可随 $Y$ 非连续地选取，不影响 $L$ 的条目始终位于同一个固定线性空间。

**完全正投影。** 对第 $a$ 列，令 $\ell_a(z)\in\mathbb R^s$ 为 $L$ 的该列；它是 $z$ 的线性函数。选取 $M(s,r)\times s$ 矩阵 $K_a$ 使 $\ell_a(z)=K_a^Tz$，并定义
\[
T(X)=\sum_{a=1}^rK_a^TXK_a. \tag{3}
\]
这是完全正线性映射，并且
\[
T(zz^T)=\sum_a(K_a^Tz)(K_a^Tz)^T=LL^T.
\]
故 $Q_T$ 的所有像均为秩至多 $r$ 的 PSD 矩阵。对任意 $W\in\mathbb S_+^s$，其伴随
\[
T^*(W)=\sum_aK_aWK_a^T\succeq0,
\]
并满足精确配对
\[
\langle zz^T,T^*(W)\rangle=\langle LL^T,W\rangle. \tag{4}
\]
所以该构造不仅有环境维数，也保留了应用 PSD 因子时所需的全部边标量。

结合 (2) 和本节构造，定理 A 得证。$\square$

## 3. 对任意抛物线因子分解的含义

令 $P_E$ 为任意 $t\ge3$ 个点的抛物线谱矩多边形，固定任意 order-$s$ PSD 松弛因子分解
\[
\ell_e(v)=\langle U_v,W_e\rangle.
\]
令 $\mathcal U=\operatorname{span}\{U_v\}$。对每个 $\operatorname{rk}U_v\le r$，选第 2 节的 $L_v$ 和坐标 $z_v$，置 $\widetilde U_v=z_vz_v^T$。由 $T$ 的完全正性及 M40 的锥表示，$\widetilde U_v$ 的张成空间中的任意 PSD 元仍经 $L\circ T$ 投到 $P_E$ 的齐次锥。于是 M115 的非负四次型引理在 order $M(s,r)$ 上适用，得到
\[
\boxed{\#\{v:\operatorname{rk}U_v\le r\}\le N_{M(s,r)}.} \tag{5}
\]
这里不需要为高秩顶点制造虚假的秩一原像；高秩顶点另由 M80 的真实入射秩互补计费：
\[
\boxed{t\le N_{M(s,r)}+C(s,s-r-2),\qquad1\le r\le s-2.} \tag{6}
\]
更精细地，低秩一侧取 M80 与 (5) 的较小者即可。

定理 A 的新增信息是：**(5) 中的 $M(s,r)$ 已经是任何公共二次 PSD 覆盖所能达到的精确最小阶。** 要继续改进，只能利用特定因子剖面来增强 Betti 计数，不能再靠普适嵌入压缩环境维数。

本节没有构造新 LMI 铅笔，也不改变原辅助变量数；(4) 是因子层面的全部边配对，(5) 使用 M40/M115 的投影量词。

## 4. 与二项式界的完整比较

由 M115 的 Chern 类公式，
\[
N_q=\frac{3^q+4q-4+3(-1)^q}{8},\qquad N_q\sim3^q/8. \tag{7}
\]
又
\[
C(s,r)+1=\prod_{j=s-r+1}^s\frac{3^j+1}{2},\qquad1\le r\le s-2.
\]
对压缩阶 $q=M(s,r)$，有以下严格分类：
\[
\boxed{\begin{aligned}
N_{M(s,r)}&<C(s,r)&&(r=1,2,3),\\
C(s,r)&<N_{M(s,r)}&&(4\le r\le s-2).
\end{aligned}} \tag{8}
\]

证明如下。

* $r=1$：$M=s$，而 $C(s,1)=(3^s-1)/2$，由 (7) 立得。
* $r=2$：$q=2s-1$，且
  \[
  4(C(s,2)+1)=(3^{s-1}+1)(3^s+1)
  =3^q+4\cdot3^{s-1}+1.
  \]
  与 $8N_q=3^q+4q-4+3(-1)^q$ 直接比较即得。
* $r=3$：$q=3s-3$。令 $x=3^{s-2}\ge3$，则
  \[
  8(C(s,3)+1)=(x+1)(3x+1)(9x+1)
  =3^q+39x^2+13x+1.
  \]
  其余项显然超过 $4q-4+3(-1)^q+8$，故 $C(s,3)>N_q$。
* $r\ge4$：对 $j\ge3$ 有 $(3^j+1)/2\le(14/27)3^j$。因此
  \[
  C(s,r)+1\le(14/27)^r3^q
  \le(14/27)^4 3^q<3^q/8<N_q,
  \]
  因为 $8\cdot14^4=307328<531441=27^4$。

故 (6) 只在 $r=1,2,3$ 可能改进 M80；$r\ge4$ 时原二项式界已更强。平衡阈值 $r/s\to1/2$ 属于后者，所以渐近指数不变。

例如 order 5 时
\[
M(5,2)=9,\quad N_9=2464,\quad C(5,1)=121,
\]
$r=2$ 给总顶点界 $t\le2585$，优于秩一阈值的 $5033$；order 6 的 $r=2$ 给 $N_{11}+C(6,2)=22148+44529=66677$。这些数值是 (6) 的直接结果，核心新定理仍是维数最优性。

## 5. 对 $R_n,B_n$ 的影响

定理 A 是任意秩 PSD 锥的精确参数维数定理，(5)–(6) 是任意固定抛物线 PSD 分解的秩剖面界。它们不提供增长的短局部实现，也不改变平衡阈值的渐近指数。因此 $R_n$、$B_n$ 的现有上下界均不变。
