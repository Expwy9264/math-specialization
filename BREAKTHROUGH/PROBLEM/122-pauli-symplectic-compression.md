# M122：Pauli 支撑的辛压缩、精确谱稀疏度与 $5$-局域阈值

## 0. 结论摘要

设 $A$ 是 $n$ 量子位 Hermitian 算符，其 Pauli 展开（按 $X,Y,Z$ 张量积的 Hermitian Pauli 串基）为
$$
A=c_0 I+\sum_{v\in S}c_vP_v,\qquad c_v\ne0,
$$
其中 $S\subset\mathbb F_2^{2n}\setminus\{0\}$ 是非单位 Pauli 串的支撑向量集。令
$$
V=\operatorname{span}_{\mathbb F_2}S\subseteq\mathbb F_2^{2n}
$$
并令 $\omega$ 为 $\mathbb F_2^{2n}$ 上的标准辛形式。记
$\operatorname{rank}(\omega|_V)=2g$，$R=V\cap V^\perp$，$r_0=\dim R$，以及
$$
c(V):=g+r_0=\dim V-g.
$$
等价地，$c(V)$ 是 $V$ 中极大全迷向（两两交换）子空间的维数。

**定理 A（精确谱稀疏度）。** 对任意 $n$ 和任意 $A$（不要求局部性），
$$
\boxed{\ |\sigma(A)|\ \le\ 2^{c(V)}\ \le 2^n\ } . \tag{A}
$$
而且对每个 $n$ 和每个 $0\le g\le c\le n$，存在一个（至多 $1$-局域，因此 $5$-局域）Hermitian $A$，使 $V$ 的辛秩为 $2g$、根空间维数为 $c-g$、$c(V)=c$ 且 $|\sigma(A)|=2^c$。故 (A) 对所有参数都尖锐。

**定理 B（$K$-局域有效量子位数阈值）。** 若 $A$ 至多 $K$-局部（$K\ge1$），并记 $m(A)$ 为其 Pauli 支撑中实际出现过的量子位数（即 $A$ 真正作用的比特数，不计恒等张量因子），则
$$
\boxed{\ \left\lceil\frac{m(A)}{2K-1}\right\rceil\ \le\ c(V)\ \le\ m(A)\ } . \tag{B}
$$
两个不等式都对**每个** $m=m(A)\in\{0,1,\ldots,n\}$ 可达到：上端由 $m$ 个互不重叠单点 $Z_i$ 达到；下端由下文 §3.3 的分块构造（$m=(2K-1)(k-1)+r$，$1\le r\le2K-1$）达到。特别地，对 $5$-局域输入，
$$
\boxed{\ \left\lceil\frac{m(A)}9\right\rceil\le c(V)\le m(A)\le n\ } . \tag{5-local}
$$
当 $m(A)=n$（支撑覆盖全部 $n$ 位）时，$c(V)$ 不能小于 $\lceil n/9\rceil$；这个阈值由互不相交的 $9$ 位块加上至多一个 $r\le9$ 位的余块达到。对一般 $K$，阈值由 $2K-1$ 位块加余块达到。

**定理 C（直接 LMI 提升界）。** 令 $P_A=\operatorname{conv}\{(\lambda,\lambda^2):\lambda\in\sigma(A)\}$。用 [M15 定理 H] 的任意实系数提升（对 $t=|\sigma(A)|$ 个不同实点）得：存在绝对常数 $C$，使对一切 $n,A$ 有
$$
\boxed{\
\bigl(s(P_A),m_{\rm aux}(P_A)\bigr)
\le \bigl(C\,2^{c(V)/3},\ C\,2^{2c(V)/3}\bigr)\
} \tag{C1}
$$
以及平衡选择
$$
\boxed{\
s(P_A),\ m_{\rm aux}(P_A)\ \le\ C'\,2^{c(V)/2}\
} . \tag{C2}
$$
这里 $s$ 是实对称 PSD 块阶数，$m_{\rm aux}$ 是辅助变量数。因而：

* 若 $c(V)=o(n)$（由 (B) 等价于 $m(A)=o(n)$），则 $P_A$ 有真正的次指数精确 LMI 提升；
* 若 $c(V)\le(1-\eta)n$，则阶数指数从 M19/M15 的 $n/3$ 严格降到 $(1-\eta)n/3$；
* 若 $A$ 是覆盖全部 $n$ 位的 $5$-局域输入，则 (B) 给出 $c(V)\ge\lceil n/9\rceil$。参数 $c(V)$ 本身仍可达到 $n$，所以对**全体**满支撑 $5$-局域类的统一上界仍是 $2^{n/3}$；但在参数允许的最小值 $c(V)=\lceil n/9\rceil$ 处，本方法给出的阶数指数是 $\lceil n/9\rceil/3$（在 $9\mid n$ 时为 $n/27$，平衡尺寸指数为 $\lceil n/9\rceil/2$，主项 $n/18$），且下面的 $9$ 位块加余块显式族达到该阈值。换言之，只用支撑辛参数 $c(V)$ 不可能在满支撑 $5$-局域类上再要求小于 $\lceil n/9\rceil$ 的压缩参数。

**不声称的内容。** 一般 $5$-局域输入的 Pauli 支撑可张成整个 $\mathbb F_2^{2n}$，此时 $g=n,r_0=0,c(V)=n$，定理退化为已有的 $t\le2^n$ 与 [M15] 的 $2^{n/3}$、$2^{n/2}$ 上界。因此本文**不改变** $R_n,B_n$ 的已知全局区间，也不解决 $\log R_n=o(n)$ 问题。它给出的是一个正面的精确分类：谱点稀疏度和精确 LMI 尺寸由 Pauli 支撑的辛几何参数 $c(V)$ 控制，并且该参数与真实活跃比特数只差因子 $2K-1=9$。

---

## 1. Pauli 支撑的辛空间

把单个非恒等 Hermitian Pauli 串（每个张量因子为 $I,X,Y,Z$ 中一个，至少一个非 $I$）对应到 $v=(x,z)\in\mathbb F_2^{2n}\setminus\{0\}$：

* $x_i=1$ 表示第 $i$ 位有 $X$ 型分量；
* $z_i=1$ 表示第 $i$ 位有 $Z$ 型分量；
* $X=(1,0)$，$Z=(0,1)$，$Y=(1,1)$。

记相应 Pauli 矩阵为 $P_v$。其支撑重量（局部性）为
$$
|v|:=\#\{i:(x_i,z_i)\ne(0,0)\}=\operatorname{wt}(v).
$$
按此编码，至多 $K$-局部即支撑中每个 $v$ 满足 $|v|\le K$。

两个 Pauli 串的交换子满足
$$
P_vP_w=(-1)^{\omega(v,w)}P_wP_v,\qquad
\omega(v,w):=x\cdot z'+z\cdot x'\pmod 2. \tag{1.1}
$$
$\omega$ 是 $\mathbb F_2^{2n}$ 上非退化的交错双线性形式。若 $\omega(v,w)=0$ 则 $P_v,P_w$ 交换；若 $\omega(v,w)=1$ 则反对易。$P_v^2=I$（Hermitian Pauli 串），且非恒等 Pauli 串的迹为零。

令 $S=\{v:c_v\ne0\}$，$V=\operatorname{span}_{\mathbb F_2}S$，$s=\dim V$。限制形式 $\omega|_V$ 的秩必为偶数，写成 $2g$。令
$$
R:=V\cap V^\perp,\qquad r_0:=\dim R=s-2g.
$$
于是
$$
c(V):=g+r_0=s-g=\dim V-g. \tag{1.2}
$$
$R$ 是 $\omega|_V$ 的根空间；在全迷向意义下，$V$ 的极大全迷向子空间恰由 $R$ 加上商空间 $V/R$（$2g$ 维辛空间）中的一个 $g$ 维 Lagrange 子空间组成，故维数为 $g+r_0=c(V)$。由于 $V\subseteq\mathbb F_2^{2n}$，而环境辛空间极大全迷向维数为 $n$，有 $c(V)\le n$。

---

## 2. 精确块分解与定理 A

我们证明一个比迹恒等式更精确的表示分解。

### 2.1 辛基

在 $(V,\omega|_V)$ 上取辛基
$$
u_1,v_1,\ldots,u_g,v_g,\ w_1,\ldots,w_{r_0}\in V, \tag{2.1}
$$
使
$$
\omega(u_i,v_i)=1,\qquad
\omega(u_i,w_j)=\omega(v_i,w_j)=\omega(w_j,w_{j'})=0,
$$
且不同对的 $\omega(u_i,v_j)$、$\omega(u_i,u_j)$、$\omega(v_i,v_j)$ 全为零（标准交错形式的 Gram–Schmidt 过程）。于是 $\{w_1,\ldots,w_{r_0}\}$ 是 $R$ 的一组基。

### 2.2 根空间同时对角化

因 $w_j\in R=V^\perp\cap V$，每个 $P_{w_j}$ 与 $P_{u_i},P_{v_i}$ 及所有 $P_{w_{j'}}$ 交换。每个 $P_{w_j}$ 是 Hermitian 对合（$P_{w_j}^2=I$），故可同时对角化。令字符 $\varepsilon:R\to\{\pm1\}$ 参数化联合本征空间
$$
W_\varepsilon=\{y:P_{w_j}y=\varepsilon(w_j)y\quad\forall j\}.
$$
由 $\omega|_{R\times R}=0$，各 $P_{w_j}$ 两两交换；每个 $P_{w_j}$ 是 Hermitian 对合，故任意子集乘积 $\prod_{j\in S}P_{w_j}$ 也是 Hermitian 对合，并且等于某个非恒等 Pauli 串 $P_{w_S}$ 的 $\pm1$ 倍（$S\ne\varnothing$）。对每个 $\varepsilon$ 有正交投影
$$
E_\varepsilon=2^{-r_0}\prod_{j=1}^{r_0}\bigl(I+\varepsilon(w_j)P_{w_j}\bigr).
$$
展开乘积并利用：当 $S\ne\varnothing$ 时 $w_S:=\sum_{j\in S}w_j\ne0$，故 $P_{w_S}$ 是非恒等 Pauli 串，$\operatorname{Tr}P_{w_S}=0$。于是
$$
\operatorname{Tr}E_\varepsilon
=2^{-r_0}\operatorname{Tr}I
=2^{n-r_0}. \tag{2.2}
$$
因此每个 $W_\varepsilon$ 的维数都恰为 $2^{n-r_0}$，且共有 $2^{r_0}$ 个字符。

### 2.3 每个块上的 $g$ 个 Pauli 对

因为 $P_{u_i},P_{v_i}$ 与所有 $P_{w_j}$ 交换，它们保持每个 $W_\varepsilon$。在 $W_\varepsilon$ 上，关系
$$
P_{u_i}^2=P_{v_i}^2=I,\qquad
P_{u_i}P_{v_i}=-P_{v_i}P_{u_i}
$$
成立，且不同 $i$ 的算子相互交换。它们生成一个同构于 $2^g$ 维标准 Pauli 矩阵代数的复结合代数
$$
\mathcal A_g\cong M_{2^g}(\mathbb C). \tag{2.3}
$$
有限维表示论给出 $W_\varepsilon$ 是 $\mathcal A_g$ 的若干份不可约 $2^g$ 维表示的直和。由 (2.2)，重数为
$$
m:=2^{n-r_0-g}=2^{n-c(V)}\in\mathbb Z_{\ge1}. \tag{2.4}
$$
因此存在作用在 $\mathbb C^{2^n}$ 上的酉矩阵 $U$，使
$$
U\,A\,U^*
=
\bigoplus_{\varepsilon:R\to\{\pm1\}}
\bigl(B_\varepsilon\otimes I_{m}\bigr),
\qquad B_\varepsilon\in M_{2^g}(\mathbb C), \tag{2.5}
$$
其中每个 $B_\varepsilon$ 是 $2^g\times2^g$ Hermitian 矩阵，$m=2^{n-c(V)}$。

### 2.4 谱点数

由 (2.5)，
$$
|\sigma(A)|
\le \sum_{\varepsilon}|\sigma(B_\varepsilon)|
\le 2^{r_0}\cdot 2^g
=2^{r_0+g}=2^{c(V)}. \tag{2.6}
$$
这证明了 (A)。同时 (2.5) 说明了更精确的结构：$A$ 必酉等价于 $2^{r_0}$ 个 $2^g\times2^g$ 块的直和，每块带同一重数 $2^{n-c(V)}$。故 $A$ 实际上只依赖于 $c(V)=g+r_0$ 个“有效量子位”：$g$ 个非交换的 Pauli 对和 $r_0$ 个同时可对角化的经典符号位。

### 2.5 对 $g,r_0$ 的全尖锐性

固定 $n$ 与 $0\le g\le c\le n$，令 $r_0=c-g$。在 $c$ 个活跃比特上取
$$
A=\sum_{i=1}^{g}\bigl(a_iX_i+b_iZ_i\bigr)
  +\sum_{j=1}^{r_0}c_j Z_{g+j}, \tag{2.7}
$$
其中 $a_i,b_i,c_j$ 是非零实数，且令 $r_i:=\sqrt{a_i^2+b_i^2}>0$。则其 Pauli 支撑张成
$$
V=\operatorname{span}_{\mathbb F_2}\{X_i,Z_i\ (1\le i\le g),\ Z_{g+j}\ (1\le j\le r_0\},
$$
故
$$
\dim V=2g+r_0,\quad \operatorname{rank}(\omega|_V)=2g,\quad r_0=\text{根空间维数},\quad c(V)=g+r_0=c.
$$
把每个 $a_iX_i+b_iZ_i$ 视为一个作用在第 $i$ 位的求和块；这些求和块及后面的 $c_jZ_{g+j}$ 作用在互不相同的比特上，故两两交换。每个求和块的谱为 $\{\pm r_i\}$，于是总谱为
$$
\sigma(A)=\Bigl\{\sum_{i=1}^{g}\varepsilon_i r_i+\sum_{j=1}^{r_0}\delta_j c_j:
\varepsilon_i,\delta_j\in\{\pm1\}\Bigr\}. \tag{2.8}
$$
选取正实数 $r_i,c_j$ 在 $\mathbb Q$ 上线性无关（例如取 $\mathbb Q$-基中的正元素），并令 $a_i=b_i=r_i/\sqrt2$。若两个符号向量给出相同和，则它们之差给出一个系数属于 $\{0,\pm2\}$ 的非平凡 $\mathbb Q$-线性关系，矛盾。故全部 $2^{g+r_0}=2^c$ 个值互异，$|\sigma(A)|=2^c$。这证明 (A) 的尖锐性。若要求系数有理，可取有理直角三角形的斜边长度并选取超递增倍数，例如 $(a_i,b_i)=\frac{r_i}{5}(3,4)$（$r_i\in\mathbb Q_{>0}$），同样得到 $2^c$ 个互异值。

---

## 3. 局部性阈值：定理 B

本节证明局部性对 $c(V)$ 的精确约束。

### 3.1 支撑并集

设 $A$ 至多 $K$-局部。记 $U\subseteq\{1,\ldots,n\}$ 为 Pauli 支撑 $S$ 中出现过非恒等因子的比特集合，$m=|U|=m(A)$。从 $S$ 中选取 $V$ 的一组 $\mathbb F_2$-基
$$
B=\{b_1,\ldots,b_s\}\subseteq S,\qquad s=\dim V.
$$
每个 $b_i$ 的重量 $|b_i|\le K$，且 $U$ 正是这 $s$ 个 $b_i$ 支撑的并集。确实，任意 $v\in S$ 都是 $b_i$ 的 $\mathbb F_2$-线性组合，其 Pauli 支撑包含于 $\bigcup_i\operatorname{supp}(b_i)$；反向因 $B\subseteq S$ 显然。

对每个比特 $q\in U$，记
$$
n_q:=\#\{i\in\{1,\ldots,s\}: b_i\text{ 在第 }q\text{ 位非恒等}\},\qquad
W:=\sum_{q\in U}n_q=\sum_{i=1}^s|b_i|\le Ks. \tag{3.1}
$$
设
$$
h:=\#\{q\in U:n_q\ge2\}. \tag{3.2}
$$
则 $W-m=\sum_{q:n_q\ge2}(n_q-1)\ge h$，即
$$
m\le W-h\le Ks-h. \tag{3.3}
$$

### 3.2 每次重叠的比特最多贡献辛秩 2

考虑 $s\times s$ 交错矩阵
$$
G=(G_{ij})_{1\le i,j\le s},\qquad G_{ij}=\omega(b_i,b_j)\in\mathbb F_2. \tag{3.4}
$$
由基的定义，$\operatorname{rank}_{\mathbb F_2}G=\operatorname{rank}(\omega|_V)=2g$。

对每个比特 $q$，记 $p_{i,q}\in\mathbb F_2^2$ 为 $b_i$ 在第 $q$ 位的局部 $X/Z$ 向量（恒等为 $0$）。局部辛形式为 $\omega_2((x,z),(x',z'))=xz'+zx'$。于是
$$
\omega(b_i,b_j)=\sum_{q\in U}\omega_2(p_{i,q},p_{j,q}).
$$
令 $G^{(q)}_{ij}:=\omega_2(p_{i,q},p_{j,q})$。若 $n_q\le1$，则 $G^{(q)}$ 至多一行/列非零，而交错矩阵的对角为零，故 $G^{(q)}=0$。若 $n_q\ge2$，把局部向量排成 $2\times s$ 矩阵 $P_q$，并令 $J=\begin{pmatrix}0&1\\1&0\end{pmatrix}$，则
$$
G^{(q)}=P_q^{T}J P_q,
$$
故 $\operatorname{rank}G^{(q)}\le\operatorname{rank}J=2$。于是
$$
2g=\operatorname{rank}G
=\operatorname{rank}\Bigl(\sum_{q\in U}G^{(q)}\Bigr)
\le\sum_{q:n_q\ge2}\operatorname{rank}G^{(q)}
\le2h. \tag{3.5}
$$
所以 $h\ge g$。代入 (3.3)：
$$
m\le Ks-g=K(2g+r_0)-g=(2K-1)g+Kr_0. \tag{3.6}
$$
因为 $K\ge1$ 时 $K\le2K-1$，且 $c(V)=g+r_0$，得
$$
m\le(2K-1)g+(2K-1)r_0=(2K-1)c(V),
$$
即
$$
c(V)\ge\frac{m}{2K-1}. \tag{3.7}
$$
反过来，$V$ 的支撑包含在 $m$ 个比特上，故 $V\subseteq\mathbb F_2^{2m}$，而 $\mathbb F_2^{2m}$ 中极大全迷向子空间维数为 $m$，所以 $c(V)\le m$。这证明了 (B)。

### 3.3 两个端点都尖锐

**上端点 $c(V)=m$。** 取 $A=\sum_{i=1}^m a_iZ_i$（$1$-局部），$a_i$ 超递增或 $\mathbb Q$-线性无关。支撑张成 $m$ 维全迷向空间，$g=0,r_0=m,c(V)=m$，且 $|\sigma(A)|=2^m$。

**下端 $c(V)=\lceil m/(2K-1)\rceil$（对每个 $m\ge1$ 可达到）。** 写
$$
k:=\left\lceil\frac{m}{2K-1}\right\rceil,\qquad
m=(2K-1)(k-1)+r,\quad 1\le r\le2K-1. \tag{3.8a}
$$
先用 $k-1$ 个互不相交的 $(2K-1)$-位满块。每个满块（比特标号 $1,\ldots,2K-1$）定义
$$
P=X_1X_2\cdots X_K,\qquad
Q=Z_1Z_{K+1}Z_{K+2}\cdots Z_{2K-1}. \tag{3.8b}
$$
$P,Q$ 重量均恰为 $K$，只共享第 $1$ 位；在该位上分别是 $X$ 与 $Z$，故反对易（$\omega=1$），且支撑并集为整个 $2K-1$ 位块。

余下的一个 $r$ 位块按如下方式取一对重量至多 $K$ 的反对易 Pauli 串。令 $w:=\min(K,r)$，取
$$
P_*=X_1X_2\cdots X_w,\qquad
Q_*=Z_1\prod_{s=w+1}^{r}Z_s \tag{3.8c}
$$
（当 $w=r$ 时空乘积为 $1$）。则
$$
|P_*|=w\le K,\qquad |Q_*|=r-w+1\le K
$$
（因为 $r\le2K-1$ 给 $r-K+1\le K$），且 $P_*,Q_*$ 只共享第 $1$ 位，故反对易；二者支撑并集为整个 $r$ 位块。特别地 $r=2K-1$ 时 $w=K$，(3.8c) 正好恢复 (3.8b)。

把所有 $k$ 个块上的 Pauli 对记为 $(P_j,Q_j)$，$1\le j\le k$，并令
$$
V=\operatorname{span}_{\mathbb F_2}\{P_j,Q_j:1\le j\le k\}.
$$
不同块的支撑互不相交，故辛形式是 $k$ 个二维双曲平面的正交直和：
$$
s=2k,\qquad g=k,\qquad r_0=0,\qquad c(V)=k=\left\lceil\frac{m}{2K-1}\right\rceil. \tag{3.9}
$$
取任意非零 $a_j,b_j$ 并置 $A=\sum_{j=1}^k(a_jP_j+b_jQ_j)$，则 $A$ 的每个 Pauli 项重量至多 $K$，故 $A$ 是 $K$-局部的，且其支撑并集恰覆盖这 $m$ 个比特。这证明了下端对**每个** $m\ge1$ 都可达；$m=0$ 时取标量 $A$ 即可。

当 $m=(2K-1)k$ 时 $r=2K-1$，只剩 $k$ 个满块，这就是 (3.8b) 的等号情形。特别地，对 $K=5$，每个满块为 $9$ 位，若 $n=9k$ 则得到覆盖全部 $n$ 位的 $5$-局域族，其 $c(V)=k=n/9=\lceil n/9\rceil$；若 $n$ 不被 $9$ 整除，则用 $k-1$ 个 $9$ 位满块加一个 $r\in\{1,\ldots,8\}$ 位余块，得到 $c(V)=\lceil n/9\rceil$。若进一步令各块上的 $a_j,b_j$ 使 $r_j=\sqrt{a_j^2+b_j^2}$ 为 $\mathbb Q$-线性无关正数（例如任取这样的 $r_j$ 并置 $a_j=b_j=r_j/\sqrt2$），则每个块算子 $B_j=a_jP_j+b_jQ_j$ 满足 $B_j^2=r_j^2I$，故 $\sigma(B_j)=\{\pm r_j\}$；不同块相互交换，于是
$$
|\sigma(A)|=2^k=2^{\lceil m/(2K-1)\rceil}. \tag{3.10}
$$
对 $K=5,m=n=9k$ 这就是 $|\sigma(A)|=2^k=2^{n/9}$。这同时证明：把定理 A 的谱稀疏度界 $2^{c(V)}$ 与定理 B 的局部阈值结合，在满支撑 $5$-局域类上整数参数 $c(V)$ 的最小可能值是 $\lceil n/9\rceil$（对应提升阶指数 $\lceil n/9\rceil/3$，在 $9\mid n$ 时为 $n/27$），且该值由上述显式族达到。

### 3.4 整除等号情形的刚性（$K\ge2$）

设 $K\ge2$ 且 $(2K-1)\mid m$。若 $c(V)=m/(2K-1)$（即下界取整等号），则上面的不等式链
$$
m\le Ks-g=(2K-1)g+Kr_0\le(2K-1)(g+r_0)=(2K-1)c(V)
$$
处处取等。于是：

1. 必须有 $r_0=0$（因为 $K<2K-1$），且 $s=2g$、$c(V)=g$；
2. 支撑基 $b_1,\ldots,b_{2g}$ 每个重量都恰为 $K$；
3. $h=g$，且每个重叠比特的 $n_q$ 都恰为 $2$（否则 $W-m>h$）。

因此 $2g$ 个基向量的“重叠关系”只有 $g$ 个坐标、每个坐标恰好连接两个基向量。又因辛 Gram 矩阵秩为 $2g$，每个基向量都必须参与至少一次重叠；一个 $2g$ 顶点、$g$ 条边的图若每个顶点度数至少 $1$，必为 $g$ 条互不相交的边。故 $V$ 正交分解为 $g$ 个二维双曲平面，每个平面支在两个互不相交的 $(2K-1)$ 位块上，每块内的两个重量 $K$ 的 Pauli 串恰共享一个比特。每个二维块的非零向量重量只能是 $K$（两个生成元）或 $2K-1$（乘积），两个不同块的非零向量之和重量至少 $2K>K$；因此原支撑 $S$ 中不可能出现跨块组合。于是 $A$ 必是 $g$ 个互不相交的 $(2K-1)$-局部块算子之和（块间交换）。

所以对 $K=5$ 且 $9\mid m$ 时，等号 $c(V)=m/9$ **只能**出现在互不相交的 $9$ 位块情形；若 $9\nmid m$，则整数性自动给 $c(V)\ge\lceil m/9\rceil>m/9$。因此任何支撑图连通的满支撑 $5$-局域输入都严格有 $c(V)>m/9$。上面的连通链 (4.1) 给出 $c=(n-1)/8$，与这一刚性一致。

---

## 4. 一个连通且非交换的满支撑 $5$-局域族

上面的 $9$ 位块族在块间是交换的。为说明本定理并非只是“互不相交张量块求和”，下面给出一个支撑图连通且相邻项反对易的显式 $5$-局域链。

对 $k\ge1$，取 $n=8k+1$ 个量子位，分为四类：
$$
c_1,\ldots,c_k;\quad d_1,\ldots,d_{k-1};\quad
\{E_j\}_{j=1}^k;\quad \{f_{j,r}\}_{1\le j\le k,\,1\le r\le4},
$$
其中 $E_j$ 是 $P_j$ 的私有比特集，大小取为
$$
|E_j|:=4-\mathbf 1_{j>1}-\mathbf 1_{j<k},
\qquad \sum_{j=1}^k|E_j|=2k+2.
$$
（$f_{j,r}$ 是 $Q_j$ 的私有比特。）总比特数为 $k+(k-1)+(2k+2)+4k=8k+1$。对每个 $j=1,\ldots,k$ 定义
$$
P_j=X_{c_j}\Bigl(\prod_{q\in E_j}X_q\Bigr)
 \begin{cases}X_{d_{j-1}},&j>1,\\1,&j=1,\end{cases}
 \begin{cases}Z_{d_j},&j<k,\\1,&j=k,\end{cases}
$$
以及
$$
Q_j=Z_{c_j}Z_{f_{j,1}}Z_{f_{j,2}}Z_{f_{j,3}}Z_{f_{j,4}}. \tag{4.1}
$$
则 $|P_j|=|Q_j|=5$，所以 $\{P_j,Q_j\}_{j=1}^k$ 全是 $5$-局部 Pauli 串；它们的支撑并集覆盖全部 $8k+1$ 位。并且：

* $\{P_j,Q_j\}=0$（在 $c_j$ 上为 $X$ 与 $Z$）；
* 对 $1\le j<k$，$P_j$ 与 $P_{j+1}$ 在共享位 $d_j$ 上分别为 $Z$ 与 $X$，故反对易；
* 其余不同块之间的 Pauli 串交换（支撑不交）。

令 $V=\operatorname{span}_{\mathbb F_2}\{P_j,Q_j\}$。在基 $P_1,Q_1,\ldots,P_k,Q_k$ 下，辛 Gram 矩阵的非零元恰为
$$
\omega(P_j,Q_j)=1,\qquad
\omega(P_j,P_{j+1})=1\quad(1\le j<k). \tag{4.2}
$$
若一个线性组合 $\sum_j(\alpha_jP_j+\beta_jQ_j)$ 属于根空间，则与 $Q_i$ 配对给 $\alpha_i=0$；再与 $P_i$ 配对给 $\beta_i=0$。故 $V\cap V^\perp=0$，辛形式非退化，于是
$$
s=2k,\qquad g=k,\qquad r_0=0,\qquad c(V)=k=\frac{n-1}{8}. \tag{4.3}
$$
取 $A=\sum_j(a_jP_j+b_jQ_j)$，它是一个支撑图连通的 $5$-局域 Hamilton 量，且相邻块之间反对易。由 (A) 和 (C)：
$$
|\sigma(A)|\le2^k=2^{(n-1)/8},\qquad
s(P_A)\le C\,2^{k/3}=C\,2^{(n-1)/24}. \tag{4.4}
$$
与全局上界 $C2^{n/3}$ 相比，指数从 $n/3$ 降到 $(n-1)/24$。该例不在 [M60] 的交换 $5$-局部加法谱类中，也不是互不相交张量块的和（支撑链连通），且不假设 [M16/M17] 的弱分离条件。

---

## 5. LMI 提升界：定理 C 的证明

对任意不同实数集 $E=\{\lambda_1<\cdots<\lambda_t\}$，[M15 定理 H] 给出：对每个 $\alpha\in[1/3,1/2]$，存在绝对常数 $C_\alpha$，使抛物线多边形 $P_E=\operatorname{conv}\{(\lambda_i,\lambda_i^2)\}$ 有精确实对称 Slater LMI 提升
$$
s(P_E)\le C_\alpha t^\alpha,\qquad
m_{\rm aux}(P_E)\le C_\alpha t^{1-\alpha}. \tag{5.1}
$$
由定理 A，$t=|\sigma(A)|\le2^{c(V)}$。取 $\alpha=1/3$ 得 (C1)：
$$
s(P_A)\le C t^{1/3}\le C2^{c(V)/3},\qquad
m_{\rm aux}(P_A)\le C t^{2/3}\le C2^{2c(V)/3}.
$$
取 $\alpha=1/2$ 得 (C2)：
$$
s(P_A),\,m_{\rm aux}(P_A)\le C_{1/2}t^{1/2}\le C_{1/2}2^{c(V)/2}.
$$
$t\le2$ 的退化情形由 [M3] 的常数阶公式处理，不影响渐近式。所有等式的量词是：对每个 $A$，按该 $A$ 的谱和 $c(V)$ 另选提升；这里不要求 §2.5 的 $A$ 具有有理系数，也不要求 $V$ 固定。

注意 (C1) 与 (C2) 是**上界**：$c(V)$ 越小，压缩越强。一般 $5$-局部 $A$ 的支撑可包含全部单点 $X_i,Z_i$，于是 $V=\mathbb F_2^{2n}$，$g=n,r_0=0,c(V)=n$，此时 (C) 正好恢复 [M15] 的 $O(2^{n/3})$ 与 $O(2^{n/2})$，没有全局改进。

---

## 6. 与已有结果的精确关系

1. **与 [M91]（结合/Lie 代数接口 no-go）的区别。** [M91] 说明满结合代数 $\mathcal A(A)=M_{2^n}(\mathbb C)$ 不能作为 LMI 尺寸的**下界**，因为同一满代数中可出现只有 $n+1$ 个谱点的特殊系数 $A_*$。本文证明的是相反方向的上界：由 Pauli 支撑所张成的子群代数，谱点数至多为 $2^{c(V)}$，且当 $V$ 非退化（$r_0=0,g=c$）时，块分解只给一个 $2^g\times2^g$ 矩阵块。对 $A_*=\sum_{k}(X_k+Z_k)$，$V=\mathbb F_2^{2n}$，$c(V)=n$，所以 (A) 只给 $|\sigma|\le2^n$（实际为 $n+1$，这是系数进一步退化的结果）；定理并未与 [M91] 矛盾，而是精确补足了其缺失的“给定具体支撑子空间”的上界侧。两者量词不同：M91 是下界不可能性，本文是上界压缩。

2. **与 [M60]/[M16]/[M17] 的区别。** 当 $g=0$（支撑 Pauli 两两交换）时，$c(V)=r_0=s$，由 (3.6) 得 $m\le Ks$，且 (C) 恢复 [M60] 型的 $O(2^{s/3})$ 界；这是本文定理在交换支撑时的特例，不冒充新结果。新内容是 $g>0$ 的非交换支撑：上述 $9$ 位块族中每个块算子 $B_j=a_jP_j+b_jQ_j$ 张成并作用于 $9$ 位，不是 $5$-局部，而原始 $5$-局部项 $P_j,Q_j$ 反对易，故 [M60] 的“至多 $5$-局部交换项分解”条件不成立。连通链族 (4.1) 的支撑图连通且相邻块反对易，既非交换直和，也非互不相交张量块，且未假设 [M16/M17] 的弱分离条件。本文对这类输入给出严格改进的指数界。

3. **与 [M19]/[M4] 参数计数下界的关系。** 本文不提供新的 $R_n$ 下界：对满支撑 $5$-局部类，$c(V)$ 可达到 $n$，因此不能从 (C) 推出低于 $2^{n/3}$ 的统一上界。反过来，[M19] 的 $n^{5/4}$ 下界也不受 (C) 影响；两者分别控制一般参数计数与支撑辛压缩这两个不同机制。

4. **对主问题区间的影响。** 仍有
$$
c_0n^{5/4}\le R_n\le C2^{n/3},\qquad
c_1n^{5/3}\le B_n\le24\cdot2^{n/2}.
$$
本文不判定 $\log R_n=o(n)$，也不声称 $R_n$ 或 $B_n$ 的新全局界。新增的是一类精确可判定的支撑类：当 $c(V)=o(n)$ 时得到次指数提升；当 $c(V)\le(1-\eta)n$ 时得到指数严格改进；并且对 $5$-局域满支撑类，$c(V)$ 的整数下阈值 $\lceil n/9\rceil$ 与对应的 $9$ 位块加余块族都是尖锐的。

---

## 7. 可运行核验

同目录的 `verify_symplectic_compression.py` 做如下有限核验（仅作辅助，不代替 §1–§5 的一般证明）：

1. 对 $0\le g,r_0$、$c=g+r_0\le4$ 的尖锐构造 (2.7) 构造实际 Pauli 矩阵，验证辛参数 $(s,g,r_0,c)=(2g+r_0,g,r_0,c)$ 和谱点数 $|\sigma(A)|=2^c$；
2. 对 $K=1,\ldots,5$、$m=1,\ldots,60$ 验证 §3.3 的全 $m$ 下端构造，核验 $K$-局部性、支撑并集恰为 $m$ 位、$s=2k,g=k,r_0=0,c=k=\lceil m/(2K-1)\rceil$；并显式核验 $K=5,m=10$ 给 $c=2=\lceil10/9\rceil$；
3. 对 $k=1,\ldots,30$ 的 $9$ 位满块族验证 $s=2k,g=k,r_0=0,c=k,n=9k$，且 $c=m/9$；并对 $k=1$ 的 $512\times512$ 矩阵核对谱点数 $2$；
4. 对 $k=1,\ldots,30$ 的连通链族 (4.1) 验证 $n=8k+1$、所有 Pauli 权重 $=5$、支撑覆盖全部比特、$s=2k,g=k,r_0=0,c=k$；对 $n=9$ 矩阵核对 $|\sigma|\le2$；
5. 在 $n\le6$ 的随机 Pauli 支撑上核验 $\lceil m(A)/(2K-1)\rceil\le c(V)\le m(A)$（等价于 $c(V)\le m(A)\le(2K-1)c(V)$）；
6. 在 $n\le4$ 的随机 Pauli 支撑上核验实际矩阵的 $|\sigma(A)|\le2^{c(V)}$。

运行命令与输出：
```bash
python3 verify_symplectic_compression.py
```
输出：
```
sharp subset-sum construction: PASS for all tested (g,r0), t=2^c
all-m lower endpoint: PASS for K=1..5, m=1..60; K=5,m=10 gives c=2=ceil(10/9)
disjoint 9-block family: PASS for k=1..30; c=k=n/9; matrix k=1 has t=2
connected noncommuting chain: PASS for k=1..30; n=8k+1, c=k, n=9 check t<=2
random locality inequality m <= (2K-1)c and c<=m: PASS
random matrix spectral bound t(A) <= 2^c: PASS
ALL CHECKS PASSED
```
