# 问题 M：联合数值域凸体与谱矩凸体的线性矩阵不等式描述

## 0. 范围

本文件给出一个纯数学问题，只使用有限维复向量空间、Hermitian 矩阵、谱、凸集和线性矩阵不等式（LMI）。目标是研究以下凸体的显式描述及其最小尺寸。

所有定义都在本文件中；不需要其他背景材料。

## 1. 基本对象

设 \(D\ge1\)。记

\[
\mathcal H_D=\{A\in\mathbb C^{D\times D}:A=A^*\},
\qquad
\mathcal S_D=\{\rho\in\mathcal H_D:\rho\succeq0,\ \operatorname{Tr}(\rho)=1\}.
\]

对任意 \(A_0,\dots,A_r\in\mathcal H_D\)，定义

\[
K_{\mathrm J}(A_0,\dots,A_r)
=
\left\{
\big(\operatorname{Tr}(\rho A_0),\dots,\operatorname{Tr}(\rho A_r)\big)
:\rho\in\mathcal S_D
\right\}.
\]

这是 \(\mathbb R^{r+1}\) 中的紧凸集。它也是纯态联合数值域的凸包：

\[
K_{\mathrm J}
=
\operatorname{conv}\left\{
\big(\langle x,A_0x\rangle,\dots,\langle x,A_rx\rangle\big)
:\|x\|=1
\right\}.
\]

对 \(A\in\mathcal H_D\)，记其谱为 \(\sigma(A)\)。

- 当 \(r=1\) 时，

\[
K_{\mathrm N}(A)
=
\{\langle x,Ax\rangle:\|x\|=1\}
=
[\lambda_{\min}(A),\lambda_{\max}(A)].
\]

- 对整数 \(k\ge2\)，定义谱支撑矩凸体

\[
K_{\mathrm M}^{(k)}(A)
=
\operatorname{conv}\left\{
(\lambda,\lambda^2,\dots,\lambda^k):\lambda\in\sigma(A)
\right\}.
\]

本文主要使用 \(k=2\)：

\[
K_{\mathrm M}^{(2)}(A)
=
\operatorname{conv}\{(\lambda,\lambda^2):\lambda\in\sigma(A)\},
\]

它在 \(\mathbb R^2\) 中是一个紧凸多边形。

这些集合的支撑函数分别为

\[
h_{K_{\mathrm J}}(v)
=
\lambda_{\max}\left(\sum_{j=0}^r v_j A_j\right),
\]

\[
h_{K_{\mathrm M}^{(k)}}(v)
=
\lambda_{\max}\left(\sum_{j=1}^k v_j A^j\right).
\]

其中 \(v\) 是相应维数的实向量。

## 2. 局部矩阵类

对 \(n\ge1\)，令

\[
\mathcal H_n=(\mathbb C^2)^{\otimes n}.
\]

一个 Hermitian 算子 \(A\in\mathcal H(\mathcal H_n)\) 称为 **5-局部**，如果它可以写成有限和

\[
A=\sum_S A_S,
\]

其中每个 \(S\) 至多包含 5 个张量因子，且 \(A_S\) 只在 \(S\) 对应的因子上非平凡作用。

## 3. LMI 描述的尺寸

设 \(K\subset\mathbb R^d\) 是非空闭凸集。称 \(K\) 有一个尺寸为 \((s,m)\) 的 **LMI 描述**，如果存在整数 \(s,m\ge0\) 以及对称矩阵

\[
L_0,L_1,\dots,L_d,M_1,\dots,M_m\in\mathbb R^{s\times s}
\]

使得

\[
K=
\left\{
x\in\mathbb R^d:
\exists y\in\mathbb R^m,\;
L_0+\sum_{i=1}^d x_i L_i+\sum_{j=1}^m y_j M_j\succeq0
\right\}.
\]

当 \(m=0\) 时，\(K\) 称为 **谱体（spectrahedron）**。尺寸用矩阵阶数 \(s\) 和辅助变量数 \(m\) 度量。若所有 \(L_i,M_j\) 由矩阵 \(A_0,\dots,A_r\) 的条目通过有理运算显式给出，则称描述是显式的。

所有 \(K_{\mathrm J}\) 都有一个显然的 LMI 描述：用 \(D\times D\) 的半正定矩阵 \(\rho\) 和线性等式 \(\operatorname{Tr}(\rho A_j)=x_j\)。对于 5-局部数据，\(D=2^n\)，所以这个自然描述的规模是指数级。

## 4. 问题 M

**主问题。** 研究 \(K_{\mathrm J}\) 和 \(K_{\mathrm M}^{(2)}\) 的最小 LMI 描述尺寸，并回答以下问题：

1. **\(K_{\mathrm J}\) 的谱体性。** 对任意 Hermitian \(A_0,\dots,A_r\)，\(K_{\mathrm J}(A_0,\dots,A_r)\) 是否总是谱体？若不是，刻画它成为谱体的充要条件；给出显式 LMI 或反例。进一步，若允许辅助变量，求最小的 \((s,m)\)。

2. **\(K_{\mathrm M}^{(2)}\) 的最小描述。** 对任意 Hermitian \(A\)，求
   \[
   K_{\mathrm M}^{(2)}(A)=\operatorname{conv}\{(\lambda,\lambda^2):\lambda\in\sigma(A)\}
   \]
   的最小 LMI 描述尺寸，或给出由特征多项式、谱数据、矩阵条目表示的显式描述与下界。

3. **局部情形的次指数压缩。** 对 5-局部矩阵族 \(A_0,\dots,A_r\) 在 \((\mathbb C^2)^{\otimes n}\) 上，令 \(D=2^n\)：
   - 是否存在对所有这样的元组一致成立、尺寸为 \(2^{o(n)}\) 的 LMI 描述？
   - 若存在，显式构造；若不存在，证明下界。

   这里的 \(2^{o(n)}\) 是尺寸条件：对每个 \(\varepsilon>0\)，当 \(n\) 足够大时尺寸小于 \(2^{\varepsilon n}\)。

4. **\(r=1\) 与 \(K_{\mathrm N}\)。** \(r=1\) 时 \(K_{\mathrm J}=K_{\mathrm N}\) 是区间 \([\lambda_{\min}(A),\lambda_{\max}(A)]\)。其凸几何描述是平凡的，但最小 LMI 尺寸与用局部数据表达端点的问题仍然可以是研究对象。

## 5. 可攻击的子问题

- 对 \(r=2,3\)，明确写出 \(K_{\mathrm J}\) 的边界、极点、面或谱体表示；比较 \(r=2\) 与 \(r\ge3\) 的差异。
- 对 \(K_{\mathrm M}^{(2)}\)，用特征多项式或谱的相邻元素给出边界不等式，并研究这些不等式的系数是否能用小尺寸 LMI 表示。
- 对 5-局部 \(A\)，研究 \(K_{\mathrm M}^{(2)}\) 是否可能比 \(2^n\) 个顶点更紧凑；研究 \(K_{\mathrm J}\) 的投影描述是否有比 \(D\times D\) 更小的 LMI。
- 区分“集合有 LMI 描述”“成员判定容易”“有显式分离泛函”三种性质，给出反例或等价条件。

## 6. 可接受的结果形式

- 一个显式的 LMI 或半代数描述，附尺寸界；
- 一个反例，证明某个集合不是谱体，或证明最小尺寸的严格下界；
- 一个完整的分类定理：何时可以、何时不可以得到小尺寸描述。

只需要纯数学证明。有限维数值实验不能替代证明。可以同时使用线性代数、谱理论、凸几何、实代数几何、半正定规划的对偶性和矩阵分析。
