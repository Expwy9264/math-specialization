# M89｜同代表支撑值代数次数的显式压缩、单支撑恢复及量词边界

## 0. 结论摘要

记 \(s_r=r(r+1)/2=\dim\operatorname{Sym}_r(\mathbb R)\)。本文件给出以下有限制但可复核的结果。

1. **支撑值的显式代数次数界（两种）。** 设实域 \(F\) 上有一个阶为 \(s\) 的实对称线性矩阵不等式
   \[
   A(x)=A_0+\sum_{i=1}^{p}x_iA_i\succeq0,\qquad x\in\mathbb R^p,
   \]
   有严格可行点，且线性泛函 \(c\cdot x\) 有有限最大值 \(h\)。
   - 纯多齐次 Bézout 图卡法（不调用任何临界点计数文献）给出
     \[
     [F(h):F]\le 1+3^{\,s+\binom{s+1}{2}}. \tag{1}
     \]
   - 更锐的秩敏感临界值计数给出：若对一般目标方向最优原/对偶矩阵的秩分别为 \(\rho,\sigma\)（从而 \(\rho+\sigma\le s\)），则对相应顶点坐标 \(\lambda_i\) 有
     \[
     [F(\lambda_i):F]\le 2^{s+2}C(s+1,\min\{\rho,\sigma\}+1), \tag{1'}
     \]
     其中
     \[
     C(S,k):=\prod_{j=S-k+1}^{S}\frac{3^j+1}{2}-1. \tag{1''}
     \]
     因此对所有秩统一地
     \[
     [F(\lambda_i):F]\le 2^{s+2}C\!\left(s+1,\left\lfloor\frac s2\right\rfloor+1\right). \tag{1'''}
     \]
   （1）不依赖一般位置临界值理论；（1'）—（1'''）把 \(s^2\) 项常数从 \((\log_2 3)/2=0.79248\ldots\) 降到 \((3/8)\log_2 3=0.59436\ldots\)。二者都允许任意辅助变量、任意实系数，不预加谱根。

2. **一个支撑方向即可恢复谱根。** 对 \(P_m=\operatorname{conv}\{(\lambda_i,\lambda_i^2)\}\) 的任一顶点，可选一个第二坐标非零的有理暴露方向 \(\nu\)。若 \(H_\nu\) 是对应支撑值，则 \(\lambda_i\) 在 \(F(H_\nu)\) 上至多二次，因此
   \[
   [F(\lambda_i):F]\le 2[F(H_\nu):F]. \tag{2}
   \]
   这避免 M81 §4.2 用两个支撑方向作乘积而把指数再乘 \(2\)。

3. **代入 M81 的同域代表。** 若 \(m\in K_0[T]\) 有 \(k\) 个互异实根且 \(P_m\) 有阶至多 \(r\) 的任意实系数提升，则取 M81 的同一个域 \(E\) 后，对每个根都有
   \[
   [E(\lambda_i):E]\le 2^{r+2}C\!\left(r+1,\left\lfloor\frac r2\right\rfloor+1\right). \tag{3}
   \]
   从而
   \[
   \log_2[E(\lambda_i):E]
   \le \frac{3}{8}(\log_2 3)r^2+O(r)
   =0.594361\ldots\,r^2+O(r). \tag{3'}
   \]
   纯图卡法给出的较弱显式界为
   \[
   \log_2[E(\lambda_i):E]\le 1+\frac{r^2+3r}{2}\log_2 3
   =0.792481\ldots\,r^2+O(r). \tag{3''}
   \]
   这去掉了 M81 中未定常数的四倍罚函数 \(5^{O(r^2)}\) 与双支撑值乘积，并把 \(r^2\) 项常数压到与 M80 顶点计数相同的 \(0.59436\ldots\)。它仍只是 \(2^{\Theta(r^2)}\) 级界，**没有**把指数降到 \(o(r^2)\)，也没有改变 \(R_n,B_n\) 的全局区间。

4. **基域次数下界与量词陷阱。** 对 \(N=2^r\) 的射影正则谱，存在**有理系数** Slater 提升（阶 \(\le3r\)），其 \(k=N\) 个根中至少一个满足
   \[
   [\mathbb Q(\lambda):\mathbb Q]=k/4=2^{r-2}. \tag{4}
   \]
   因而任何只以 \(\mathbb Q\) 为基域的通用根次数界都不能省掉一个固定比例。但它**不能**反驳允许扩大 \(E\) 的改进：取 \(E\) 为 \(N\) 次单位根域的实子域，次数仅 \(k/4\)，已包含全部根，且远小于 M81 的域预算，于是相对次数变为 \(1\)。这说明真正的缺口必须同时控制 \(E\cap L\) 或使用 \(S_k\) 局域结构，不能仅靠基域反例。

5. **精确剩余缺口。** 对 M66 的不可约全实 \(S_k\) 输入（\(k=2^n\)），群论路线需要某个统一界
   \[
   \log_2[E(\lambda_i):E]\le(1-\varepsilon)\log_2 k=(1-\varepsilon)n \tag{5}
   \]
   才能与 M81 的 \([E:\mathbb Q]\) 预算矛盾。式 (3') 只在 \(r=O(\sqrt n)\) 时给出 (5)；对候选 \(r=2^{o(n)}\)，它仍远大于 \(n\)。即使把一般 SDP 代数次数常数改进到数值上观察到的约 \(0.35\)，只要仍为 \(c r^2\) 也跨不过 \(r\gg\sqrt n\) 的范围。

附带脚本 `verify_all.py` 用 Hiep/NRS 公式精确计算 \(n\le10\) 的 \(\delta(m,n,r)\) 最大值，核对图表的数值常数和文中两个恒等式；这些数值不作为下界证明。

---

## 1. 支撑值的代数次数引理

### 1.1 标准形式压缩

先把任意实对称 PSD 提升写成标准 SDP。取矩阵方向空间
\[
W=\operatorname{span}_{\mathbb R}\{M_i\}\subset\operatorname{Sym}_s(\mathbb R),\qquad p=\dim W\le s_s:=\binom{s+1}{2}.
\]
因可行集上的输出有界，输出映射在 \(W\) 的零方向上的分量必须为零，否则可沿零方向平移输出而不改变 PSD。故压缩后输出和支撑泛函都只依赖 \(p\) 个独立矩阵方向。取 \(W\) 的一组基 \(A_1,\dots,A_p\in\operatorname{Sym}_s(\mathbb R)\)，可写
\[
A(x)=A_0+\sum_{i=1}^{p}x_iA_i,\qquad h=\max_{x\in\mathbb R^p,\ A(x)\succeq0}c\cdot x . \tag{1.1}
\]
若 \(p>s_s\)，先作上述线性方向约化；若 \(p=s_s\) 则对偶可行矩阵唯一，值在 \(F\) 中，结论更强。以下 \(0\le p\le s_s\)。

### 1.2 一般位置的 Cholesky 图卡计数

先设数据在 \(F\) 的扩域上一般位置，因而 SDP 严格互补。设最优原矩阵 \(X^*=A(x^*)\) 的秩为 \(\rho\)，最优对偶矩阵为 \(Y^*\)，则
\[
\rho+\operatorname{rk}Y^*=s,\qquad
X^*\succeq0,\ Y^*\succeq0,\ X^*Y^*=0,
\]
且 Pataki 必要条件给出
\[
p\ge \binom{s-\rho+1}{2}=s_{s-\rho}. \tag{1.2}
\]
由恒等式
\[
d_\rho:=\rho s-\frac{\rho(\rho-1)}2
      =s_s-s_{s-\rho},\qquad
d_\rho+d_{s-\rho}=s_s+\rho(s-\rho), \tag{1.3}
\]
有
\[
c_0:=s_s-p\le d_\rho. \tag{1.4}
\]

固定一个大小为 \(\rho\) 的行指标集 \(I\)，假设 \(X^*\) 的主子式 \(\Delta_I(X^*)\ne0\)。在仿射图卡上，每个这样的秩 \(\rho\) 对称矩阵 \(X\) 可写为
\[
X=VV^T,\qquad V=\begin{pmatrix}L\\ B\end{pmatrix},
\tag{1.5}
\]
其中 \(L\in\mathbb C^{\rho\times\rho}\) 为可逆下三角矩阵，\(B\in\mathbb C^{(s-\rho)\times\rho}\) 任意；同一 \(X\) 对应至多 \(2^\rho\) 个符号选择。变量 \(V\) 的总数为
\[
\frac{\rho(\rho+1)}2+(s-\rho)\rho
=\rho s-\frac{\rho(\rho-1)}2=d_\rho. \tag{1.6}
\]

令 \(B_1,\dots,B_{c_0}\) 为 \(W^\perp\subset\operatorname{Sym}_s(F)\) 的一组 \(F\)-基，令
\[
D_\ell=\langle B_\ell,A_0\rangle\quad(\ell=1,\dots,c_0),
\]
并把目标写成 \(c\cdot x=\langle C,A(x)\rangle+\text{常数}\)（其中 \(C\in\operatorname{Sym}_s(F)\)；因 \(A_i\) 独立，这样的 \(C\) 存在）。矩阵 \(X=VV^T\) 属于仿射空间 \(A_0+W\) 当且仅当
\[
\langle B_\ell,VV^T\rangle=D_\ell,\qquad \ell=1,\dots,c_0. \tag{1.7}
\]
这是 \(c_0\) 个关于 \(V\) 的二次方程。

最优性条件：存在 \(\lambda=(\lambda_1,\dots,\lambda_{c_0})\in\mathbb C^{c_0}\)，令
\[
Y=C+\sum_{\ell=1}^{c_0}\lambda_\ell B_\ell,
\]
使 \(L_0|_{\{X\in A_0+W\}}\) 对 \(V\) 的梯度为零。具体地，对 \(B\) 的任意变分得 \(YV\) 的最后 \(s-\rho\) 行为零；对下三角 \(L\) 的 \((i,j)\)（\(i\ge j\)）变分得 \((YV)_{ij}=0\)。因此临界方程恰为
\[
(YV)_{ij}=0\quad(1\le i\le\rho,\ 1\le j\le\rho,\ i\ge j),
\qquad
(YV)_{ij}=0\quad(\rho<i\le s,\ 1\le j\le\rho), \tag{1.8}
\]
共
\[
\frac{\rho(\rho+1)}2+(s-\rho)\rho=d_\rho \tag{1.9}
\]
个方程；每个方程关于 \((V,\lambda)\) 是双次数 \((1,1)\)（线性于 \(V\)，仿射线性于 \(\lambda\)）。

系统 (1.7)–(1.8) 在变量分组
\[
V\in\mathbb C^{d_\rho},\qquad \lambda\in\mathbb C^{c_0}
\]
中是含 \(c_0+d_\rho\) 个方程的方形系统：\(c_0\) 个双次数 \((2,0)\)，\(d_\rho\) 个双次数 \((1,1)\)。由多齐次 Bézout 定理，其孤立解总数（计重数）不超过
\[
[X^{d_\rho}\lambda^{c_0}]\,(2X)^{c_0}(X+\lambda)^{d_\rho}
=2^{c_0}\binom{d_\rho}{c_0}, \tag{1.10}
\]
这里用到 \(c_0\le d_\rho\)。若系统有正维分支，Bézout 不等式仍控制其各不可约分支次数之和；下文取目标值 \(h=\langle C,VV^T\rangle+\text{常数}\) 的零点数时只需这些分支的像，次数不超过同一右端。

又有简单求和界
\[
2^{c_0}\binom{d_\rho}{c_0}
\le\sum_{j=0}^{d_\rho}\binom{d_\rho}{j}2^j
=3^{d_\rho}\le 3^{s_s}. \tag{1.11}
\]
对所有大小 \(\rho\) 的指标集 \(I\) 求和，并计入每个 \(X\) 至多 \(2^\rho\) 个 Cholesky 符号选择，得到一般位置下 \(h\) 的代数次数不超过
\[
\sum_{\rho=0}^{s}\binom{s}{\rho}2^\rho\,3^{s_s}
=3^s\,3^{s_s}. \tag{1.12}
\]
这里用了二项式恒等式 \(\sum_\rho\binom{s}{\rho}2^\rho=3^s\)。秩 \(0\) 的平凡点另加 \(1\)。于是
\[
[F(h):F]\le 1+3^{s+s_s}. \tag{1.13}
\]

### 1.3 去掉一般位置假设

设原数据任意（可以有非严格互补、秩越出 Pataki 区间或正维最优面）。在实有理函数域 \(F(\varepsilon)\) 中作充分小的一般扰动：
\[
A_0(\varepsilon)=A_0+\varepsilon \widetilde A_0,\qquad
A_i(\varepsilon)=A_i+\varepsilon \widetilde A_i,\qquad
c(\varepsilon)=c+\varepsilon d,
\]
其中 \(\widetilde A_\cdot,d\) 取一般位置有理（或 \(F\) 中）参数，且 \(d\) 取在原问题退化锥的对偶内部，保证小正 \(\varepsilon\) 时目标仍上有界。Slater 条件在充分小扰动下保持，因而最优值函数在 \(\varepsilon\downarrow0\) 时连续：
\[
h(\varepsilon)\longrightarrow h.
\]
对充分小的正 \(\varepsilon\)，扰动数据在 \(F(\varepsilon)\) 上一般位置，严格互补成立。由 §1.2，存在一个关于 \(F(\varepsilon)\)、在 \(T\) 中次数至多 \(1+3^{s+s_s}\) 的非零多项式 \(Q(\varepsilon,T)\) 使 \(Q(\varepsilon,h(\varepsilon))=0\)。清去 \(\varepsilon\) 分母并除以最高公共 \(\varepsilon\) 幂，可设 \(Q\in F[\varepsilon,T]\) 且 \(Q(0,T)\not\equiv0\)。令 \(\varepsilon\to0\)，由 \(h(\varepsilon)\to h\) 得
\[
Q(0,h)=0,\qquad \deg_T Q(0,T)\le 1+3^{s+s_s}.
\]
这正是 (1)。证毕。

> 说明：这一“一般扰动—取初始形式”步骤与 M81 的 BPR 消除相互独立；它只使用给定矩阵阶 \(s\) 和变量数 \(p\)，不使用顶点数或谱分裂域。

---

## 1A. 秩敏感临界值计数：把 \(r^2\) 项常数降到 \(0.59436\ldots\)

上一节的图卡 Bézout 没有利用最优矩阵的秩。下面先给出一个**不需要射影齐次化、且把紧性来源写清**的临界值次数引理，再用于紧化后的原/对偶 SDP。

### 1A.1 紧球面临界值多项式（Bhardwaj 证明的 P-无关形式）

对整数 \(S\ge 2\) 和 \(1\le k\le S\)，把变量 \(y\in\mathbb R^M\) 分成大小
\[
m_j:=S-j+1\qquad(1\le j\le k),\qquad M=\sum_{j=1}^k m_j=Sk-\frac{k(k-1)}2 \tag{1A.1}
\]
的块。记
\[
C(S,k):=\prod_{j=1}^{k}\frac{3^{m_j}+1}{2}-1
=\prod_{j=S-k+1}^{S}\frac{3^j+1}{2}-1. \tag{1A.2}
\]

**引理 1A.1（紧球面临界值多项式）.** 设 \(K\subseteq\mathbb R\) 是实域，\(K\subseteq\mathbb C\) 为其复化。设
\[
q:\mathbb C^M\to\mathbb C,\qquad \phi:\mathbb C^M\to\mathbb C
\]
分别为次数至多四和次数至多二的有多项式，系数在 \(K\) 中；并设它们各自在独立改变每个变量块的符号时不变。另要求 \(q\) 在实的单位球面上非负，以便后续取极限时使用 \(q(y)\ge0\)。假设
\[
T:=\{y\in\mathbb R^M:\|y\|_2^2=1,\ q(y)=0\}\ne\varnothing .
\]
则存在非零多项式
\[
R(c,z)\in K[c_1,\dots,c_d,z]\qquad(\text{任意嵌入维数 }d)
\]
满足
\[
\deg_z R(c,z)\le C(S,k), \tag{1A.3}
\]
并且对每个 \(c\in\mathbb R^d\)，
\[
\max_{y\in T}\ c\cdot\phi(y) \tag{1A.4}
\]
是 \(R(c,z)\) 的根。

这里**不需要**预先给定一个包含 \(\phi(T)\) 的多边形；只用到了 \(T\) 是球面的紧子集。

**证明.** 这是 Bhardwaj Lemma 3.1–3.2 中在“数顶点”之前的纯代数部分，逐行保留参数 \(c\)。文中把次数至多四的非负 \(q\) 在球面上写成齐次四次（替换 \(q_4+q_2+q_0\mapsto q_4+\rho q_2+\rho^2q_0\)，\(\rho=\|y\|^2\) 在球面上为1），把 \(\phi\) 写成齐次二次。取四次扰动 \(R_0=\sum_{j,\alpha}y_{j,\alpha}^4\) 和
\[
p_{\varepsilon,c}(y)=-q(y)+\varepsilon\rho(y)\,c\cdot\phi(y)+\varepsilon^2R_0(y).
\]
对一般的 \((\varepsilon,c)\)，球面 \(\rho=1\) 上的临界点方程 \(\nabla p_{\varepsilon,c}(y)=\lambda y\) 经齐次缩放等价于三次系统 \(\nabla p_{\varepsilon,c}(x)=x\)，且原点为单解，故 Bèzout 给至多 \(3^M-1\) 个非零解。独立块变号群 \(G=(\mathbb Z/2\mathbb Z)^k\) 保持临界值；对每个 \(g\in G\)，固定点对应只保留一组块的受限三次系统，其变量数为对应块大小之和，再用 Burnside 引理得到临界值轨道数至多
\[
\frac1{2^k}\sum_{J\subseteq\{1,\dots,k\}}\left(3^{\sum_{j\in J}m_j}-1\right)
=\prod_{j=1}^k\frac{3^{m_j}+1}{2}-1=C(S,k). \tag{1A.5}
\]
将临界值 \(z\) 加入为变量 \(\,4\varepsilon z\rho(x)-t^2=0\,\)（齐次坐标 \(x,t\)），取结式并清除分母，得到非零多项式 \(R(\varepsilon,c,z)\in K[\varepsilon,c,z]\)，其 \(z\)-次数在一般参数处 \(\le C(S,k)\)。令 \(y_{\varepsilon,c}\) 是 \(f_{\varepsilon,c}=c\cdot\phi-q/\varepsilon+\varepsilon R_0\) 在球面上的最大点，则有 \(R(\varepsilon,c,c\cdot\phi(y_{\varepsilon,c}))=0\)。由球面紧性和 \(q\ge0\)，当 \(\varepsilon\downarrow0\) 时 \(y_{\varepsilon,c}\) 的任意聚点属于 \(T\)，且
\[
c\cdot\phi(y_{\varepsilon,c})-\frac{q(y_{\varepsilon,c})}{\varepsilon}
+\varepsilon R_0(y_{\varepsilon,c})
\longrightarrow \max_{y\in T}c\cdot\phi(y).
\]
将 \(R\) 除以最大公共 \(\varepsilon\) 幂并令 \(\varepsilon\to0\)，得到非零多项式 \(\mathcal R(c,z)\in K[c,z]\)，其次数不超过 \(C(S,k)\)，并使 (1A.4) 的支撑最大值在每个 \(c\) 处都是其根。这正是所需结论。\(\square\)

> 关键点：这里没有 \(t=0\) 的无穷远方向需要比较，也没有“把 \(\phi(T)\) 装入哪个多边形”的量词；紧性直接来自单位球面 \(\|y\|=1\)。

### 1A.2 紧谱体上的迹归一化与有限扩张

**引理 1A.2.** 设 \(F\subseteq\mathbb R\) 是实域，且紧谱体
\[
\mathcal K=\{z\in\mathbb R^p:A_0+\sum_{i=1}^p z_iA_i\succeq0\}\qquad(A_0,A_i\in\operatorname{Sym}_S(F))
\]
非空且含有非零矩阵。对线性目标 \(c\cdot z\)（\(c\in F^d\)），记其最大值 \(h(c)\)，并设达到最大值的某个矩阵秩为 \(\rho\le k\)。则
\[
[F(c)(h(c)):F(c)]\le 2^S C(S,k). \tag{1A.6}
\]
更精确地，存在一个次数至多 \(2^S\) 的实扩张 \(F'\supset F\) 和一个 \(z\mapsto\widehat X(z)=P^{-1}(A_0+\sum z_iA_i)P^{-T}\)（\(P\in GL_S(F')\)）使每个可行矩阵满足 \(\operatorname{tr}\widehat X(z)=1\)；在 \(F'\) 上应用引理 1A.1 即得次数 \(C(S,k)\)，再乘扩张次数。（若唯一可行矩阵为零，则 \(\mathcal K\) 为单点，结论平凡。）

**证明.** 先证存在 \(H\in\operatorname{Sym}_S(F)\cap\mathrm{PD}\) 使
\[
\operatorname{tr}(HA_i)=0\qquad(1\le i\le p). \tag{1A.7}
\]
事实上，若这样的实正定矩阵不存在，由半正定锥的分离定理存在非零 \(v\in\mathbb R^p\) 使 \(\sum_i v_iA_i\succeq0\)；此时对任意可行 \(z\)，\(z+tv\) 对所有 \(t\ge0\) 均可行，违反 \(\mathcal K\) 的紧性。实解空间 \(\{H:\operatorname{tr}(HA_i)=0\}\) 由 \(F\)-系数线性方程定义；由于 \(F\) 含素数域 \(\mathbb Q\)，其 \(F\)-点在其中稠密，故可在开集 \(\mathrm{PD}\) 中取到 \(H\in\operatorname{Sym}_S(F)\)。归一化 \(\operatorname{tr}(HA_0)=1\)。于是对每个可行矩阵 \(X=A_0+\sum z_iA_i\) 都有
\[
\operatorname{tr}(H X)=1. \tag{1A.8}
\]
在有序域 \(F\) 上对正定二次型作 Gram–Schmidt 对角化，得 \(H=Q^T\operatorname{diag}(d_1,\dots,d_S)Q\)，其中 \(Q\in GL_S(F)\)、\(d_j>0\)。取
\[
F':=F(\sqrt{d_1},\dots,\sqrt{d_S}),\qquad [F':F]\le 2^S,
\]
并令 \(P=Q^{-1}\operatorname{diag}(d_1^{-1/2},\dots,d_S^{-1/2})\in GL_S(F')\)，则 \(P^THP=I_S\)。设
\[
\widehat X(z):=P^{-1}XP^{-T}.
\]
它半正定等价于 \(X\) 半正定，且
\[
\operatorname{tr}\widehat X(z)
=\operatorname{tr}(P^{-T}P^{-1}X)
=\operatorname{tr}(H X)=1. \tag{1A.9}
\]
在仿射空间 \(\widehat A_0+\sum z_i\widehat A_i\) 中固定一个满足 (1A.9) 的秩不超过 \(k\) 的半正定矩阵。由三角 Gram 分解，它可写为
\[
\widehat X=YY^T,\qquad Y\in\mathbb R^{S\times k},\qquad Y_{ij}=0\ (i<j), \tag{1A.10}
\]
各列长度依次为 \(S,S-1,\dots,S-k+1\)。令 \(y\) 为 \(Y\) 的自由坐标，块大小 \(m_j=S-j+1\)（\(j=1,\dots,k\)），总维数 \(M\)。

仿射成员条件 \(\widehat X\in\widehat A_0+\operatorname{span}_{F'}\{\widehat A_i\}\) 可写为若干二次方程 \(g_\alpha(y)=0\)（系数在 \(F'\)）。在 \(\|y\|^2=\operatorname{tr}\widehat X=1\) 上，这些方程等价于齐次方程
\[
\tilde g_\alpha(y):=g_\alpha^{\mathrm{hom}}(y)=0
\]
（把常数项乘以 \(\|y\|^2\)）。令
\[
q(y):=\sum_\alpha |\tilde g_\alpha(y)|^2,\qquad
T:=\{y:\|y\|^2=1,\ q(y)=0\}.
\]
则 \(q\) 为非负齐次四次，且在独立列变号下不变；\(T\ne\varnothing\)，因为最优矩阵有上述三角 Gram 因子。坐标 \(z\) 是 \(\widehat X=YY^T\) 的线性函数，因此 \(c\cdot z\) 在 \(T\) 上是 \(y\) 的齐次二次函数 \(\phi_c(y)\)。由引理 1A.1（在实域 \(F'\) 上），存在非零多项式 \(R(c,z)\in F'[c,z]\)，其 \(z\)-次数至多 \(C(S,k)\)，且 \(h(c)=\max_T\phi_c\) 是它的根。故
\[
[F'(c)(h(c)):F'(c)]\le C(S,k),
\]
从而
\[
[F(c)(h(c)):F(c)]
\le [F':F]\,C(S,k)
\le 2^S C(S,k). \tag{1A.11}
\]
证毕。\(\square\)

### 1A.3 原、对偶 SDP 的紧化与秩互补

回到阶为 \(s\le r\) 的支撑 SDP \(A(z)=A_0+\sum_{i=1}^p z_iA_i\succeq0\)。固定一个顶点 \(v_i=(\lambda_i,\lambda_i^2)\)，取一个固定的可行点 \(z_*\)（例如在暴露 \(v_i\) 的某个方向上的最优解），再取有理数 \(M>\operatorname{tr}A(z_*)\)。增广矩阵
\[
\widetilde A(z):=
\begin{pmatrix}
A(z)&0\\
0&M-\operatorname{tr}A(z)
\end{pmatrix}\in\operatorname{Sym}_{s+1}(\mathbb R) \tag{1A.12}
\]
满足：\(\widetilde A(z)\succeq0\) 当且仅当 \(A(z)\succeq0\) 且 \(\operatorname{tr}A(z)\le M\)。因为 \(A(z)\succeq0\) 且迹有界，特征值有界，\(A(z)\) 有界；又各 \(A_i\) 线性独立（已作方向压缩），故变量 \(z\) 有界。因此
\[
\widetilde{\mathcal K}=\{z:\widetilde A(z)\succeq0\}
\]
是非空紧谱体，阶为 \(S=s+1\)，且包含 \(z_*\)。在所有暴露 \(v_i\) 的方向 \(c\) 上，\(z_*\) 仍是相同目标的最优解，因为增广只缩小可行集而未删去 \(z_*\)。对一般暴露方向，设原最优原矩阵秩为 \(\rho\)；增广最优矩阵 \(\widetilde A(z_*)\) 的秩至多 \(\rho+1\)。引理 1A.2（取 \(k=\rho+1\)）给出
\[
[F(c)(h(c)):F(c)]\le 2^{s+1}C(s+1,\rho+1). \tag{1A.13}
\]
（若最后一块恰为零则秩至多 \(\rho\)，用 \(\rho+1\) 只会放宽，不影响结论。）

再处理对偶 SDP。对偶可行集为
\[
\mathcal Y_c=\{Y\in\operatorname{Sym}_s(\mathbb R):Y\succeq0,\ 
\langle A_i,Y\rangle=b_i(c)\quad 1\le i\le p\},
\]
其中 \(b_i(c)\) 是 \(c\) 的仿射线性函数（\(c\) 是输出对偶方向）。在暴露固定顶点 \(v_i\) 的法锥内取一般 \(c\)，设对偶最优矩阵 \(Y_*\) 的秩为 \(\sigma\)，对应最优值（按常用最小化约定可写为 \(-h(c)\)）。

先有 \(Y_*\ne0\)。若 \(Y_*=0\)，强对偶给 \(h(c)=0\)。但 \(c\) 在 \(v_i\) 的法锥内，对任意 \(j\ne i\) 均有
\[
c\cdot v_j>h(c)=0,
\]
而零对偶又要求这些支撑值不超过 \(h(c)=0\)，矛盾。故实际最优矩阵必非零。这里利用了谱顶点的严格暴露性质，而不是假设某个任意右逆具有正迹。

把仿射方程组写成 \(Y=Y_0(c)+\sum_{j=1}^{q}z_jC_j\)，取有理数 \(M'>\operatorname{tr}Y_*\)，再对上述变量 \(z\) 增广
\[
\widetilde Y(z)=
\begin{pmatrix}
Y(z)&0\\
0&M'-\operatorname{tr}Y(z)
\end{pmatrix}\succeq0.
\]
其可行集紧（\(\operatorname{tr}Y\le M'\)），阶为 \(S=s+1\)，目标值仍有相同支撑最优值，且实际的增广 \(Y_*\) 仍是非零最优解，秩至多 \(\sigma+1\)。

**这里不需要与 \(c\) 无关的右逆。** 对每一个 \(c\) 分别应用引理 1A.2 的归一化证明：增广方向矩阵形如 \(D_j=\operatorname{diag}(C_j,-\operatorname{tr}C_j)\)，紧性给出正定 \(H\) 使 \(\operatorname{tr}(HD_j)=0\)。因为可行集中有非零的增广 \(Y_*\)，共同的迹归一化常数严格为正，故可缩放到 1。重复 Gram–Schmidt 分解及三角 Gram 临界值计数，平方根扩张的次数仍至多 \(2^S\)。允许 \(H\) 随 \(c\) 改变不影响任何次数比较。由此得到
\[
[F(c)(h(c)):F(c)]\le 2^{s+1}C(s+1,\sigma+1). \tag{1A.14}
\]

另一方面，原、对偶最优矩阵满足互补松弛 \(X(c)Y(c)=0\)，故
\[
\rho+\sigma\le s. \tag{1A.15}
\]
因此 \(\rho,\sigma\) 至少一个不超过 \(\lfloor s/2\rfloor\)。取两者中较小的那一侧，由 (1A.13)–(1A.15) 与 \(C(S,k)\) 对 \(k\) 的单调性，
\[
[F(c)(h(c)):F(c)]
\le 2^{s+1}C\!\left(s+1,\left\lfloor\frac s2\right\rfloor+1\right). \tag{1A.16}
\]

最后，\(h(c)=c_1\lambda_i+c_2\lambda_i^2\)，故 \(\lambda_i\) 在 \(F(c)(h)\) 上满足二次方程 \(c_2T^2+c_1T-h=0\)，有
\[
[F(c)(\lambda_i):F(c)]
\le 2^{s+2}C\!\left(s+1,\left\lfloor\frac s2\right\rfloor+1\right). \tag{1A.17}
\]
因为 \(\lambda_i\) 代数于 \(F\) 而 \(c_1,c_2\) 是纯超越元，基变换不改变次数：
\[
[F(\lambda_i):F]=[F(c)(\lambda_i):F(c)]. \tag{1A.18}
\]

### 1A.4 指数常数

令 \(S=s+1\)，\(k=\lfloor s/2\rfloor+1\)。因 \(s\ge4\) 时 \(k\le S-2\)，且对 \(j\ge1\) 有 \((3^j+1)/2\le3^j\)，
\[
C(S,k)+1=\prod_{j=S-k+1}^{S}\frac{3^j+1}{2}
\le 3^{\,Sk-k(k-1)/2}. \tag{1A.19}
\]
直接展开
\[
Sk-\frac{k(k-1)}2
=\frac38s^2+O(s). \tag{1A.20}
\]
于是由 (1A.17)，
\[
\log_2[F(\lambda_i):F]
\le \frac38(\log_2 3)s^2+O(s)
=0.594360\ldots s^2+O(s). \tag{1A.21}
\]
代入 \(s\le r\) 即得 \(0.594360\ldots r^2+O(r)\)。证毕。

---

## 2. 单个支撑值恢复谱根

设 \(k\ge3\)，\(\lambda_1<\cdots<\lambda_k\) 是 \(m\) 的全部互异实根，\(v_i=(\lambda_i,\lambda_i^2)\) 是 \(P_m\) 的顶点。每个顶点 \(v_i\) 的法锥
\[
N_i=\{\nu\in\mathbb R^2:\nu\cdot v_i>\nu\cdot v_j\ \ \forall j\ne i\}
\]
是二维开锥。因此可在其中取有理向量 \(\nu=(\nu_1,\nu_2)\in\mathbb Q^2\) 且 \(\nu_2\ne0\)（避开一条过原点的直线即可）。令
\[
H_\nu=\max_{z:\,L(z)\succeq0}\bigl(\nu_1\pi_1(z)+\nu_2\pi_2(z)\bigr).
\]
由 \(\nu\in N_i\) 知该最大值唯一在 \(v_i\) 取到，故
\[
H_\nu=\nu_1\lambda_i+\nu_2\lambda_i^2\in E(\lambda_i).
\]
把支持 SDP 压缩成 (1.1) 的形式，矩阵阶仍不超过 \(r\)。调用 (1A.17)–(1A.18)（或较弱的图卡界 §1）即得
\[
[E(\lambda_i):E]\le d_r:=2^{r+2}C\!\left(r+1,\left\lfloor\frac r2\right\rfloor+1\right)
\le 2(1+3^{r+s_r}). \tag{2.1}
\]
取对数并用 (1A.21) 得
\[
\log_2[E(\lambda_i):E]
\le
\frac{3}{8}(\log_2 3)r^2+O(r)
=0.594360\ldots r^2+O(r). \tag{2.2}
\]
较弱但初等的图卡界给出
\[
\log_2[E(\lambda_i):E]\le 1+\frac{r^2+3r}{2}\log_2 3. \tag{2.3}
\]
注意这里只用一个支撑方向；M81 §4.2 用两个独立方向作线性恢复，得到 \(L^2\)，而二次恢复只需因子 \(2\)。

---

## 3. 对 M81 群论的推论及其准确局限

保持 M81 §5 的全部假设：\(m\in K_0[T]\) 不可约、有 \(k\) 个互异实根，分裂域 \(L\) 的群为 \(S_k\)，\(P_m\) 有阶至多 \(r\) 的任意实系数提升。取 M81 §3 的同一域 \(E\)，由 (3') 记
\[
d:=\max_i [E(\lambda_i):E]
\le 2^{r+2}C\!\left(r+1,\left\lfloor\frac r2\right\rfloor+1\right). \tag{3.1}
\]
M81 的群轨道估计直接给出
\[
\log_2(k!)\le C r^6\log_2(k+r)+k\log_2 d. \tag{3.2}
\]
代入 (1A.17)，
\[
\log_2(k!)\le C r^6\log_2(k+r)
+k\left[\frac{3}{8}(\log_2 3)r^2+O(r)\right]. \tag{3.3}
\]
右端第二项与左端 \(k\log_2k-O(k)\) 比较：要产生矛盾，需要
\[
\frac{3}{8}(\log_2 3)r^2+O(r)\le(1-\varepsilon)\log_2 k \tag{3.4}
\]
且 \(r^6\log_2(k+r)=o(k\log_2 k)\)。后者对 \(r=o(k^{1/6})\) 成立，前者仍只对
\[
r=O(\sqrt{\log_2 k}) \tag{3.5}
\]
成立。对主问题 \(k=2^n\)，这只是 \(r=O(\sqrt n)\)，已被现有 \(c_0n^{5/4}\le R_n\) 覆盖。因此 (3') 不改变全局区间。

---

## 4. 基域次数下界与允许扩域的量词差别

### 4.1 射影正则谱的有理提升

取 \(N=2^r\)，\(r\ge3\)，及 M20 的射影正则参数
\[
a_k=\cot\left(\frac\pi4+\frac{\pi k}{N}\right),\qquad 0\le k<N.
\]
对奇数 \(k\)，令 \(\theta_k=\pi/4+\pi k/N\)，\(\zeta=e^{2i\theta_k}\)。因为 \(N/4\) 为偶数，\(\zeta\) 是本原 \(N\) 次单位根。记 \(u=a_k=\cot\theta_k\)，则
\[
u=i\frac{\zeta+1}{\zeta-1},\qquad
\zeta=\frac{u+i}{u-i}. \tag{4.1}
\]
因 \(4\mid N\)，有 \(i\in\mathbb Q(\zeta_N)\)，故 \(u\in\mathbb Q(\zeta_N)\)；又 \(u\in\mathbb R\)，所以 \(u\in\mathbb Q(\zeta_N)^+\)，从而
\[
[\mathbb Q(u):\mathbb Q]\le[\mathbb Q(\zeta_N)^+:\mathbb Q]=\frac{\varphi(N)}2=\frac N4. \tag{4.2}
\]
反向，\(\mathbb Q(\zeta_N)\subset\mathbb Q(u,i)\) 且 \([\mathbb Q(u,i):\mathbb Q(u)]\le2\)，故
\[
[\mathbb Q(u):\mathbb Q]\ge\frac{[\mathbb Q(\zeta_N):\mathbb Q]}2
=\frac{N/2}{2}=\frac N4. \tag{4.3}
\]
因此 \([\mathbb Q(a_k):\mathbb Q]=N/4\)。

M20 §1–2 对正 \(N=2^r\) 边形 \(K_N\) 给出有理系数的精确 Slater 提升，阶为 \(3r-1\)（取全部中间点为零即可见严格可行）。再用 M20 §3 的有理射影变换把单位圆映到抛物线，并对抛物线参数取有理 Möbius 变换
\[
\tau(a)=\frac1{a-q},
\]
其中 \(q\in\mathbb Q\) 避开有限集 \(\{a_0,\dots,a_{N-1}\}\)（这样的 \(q\) 显然存在；\(a_k=\infty\) 时 \(\tau(\infty)=0\) 为有限点）。所得集合 \(E_N=\{\lambda_k=\tau(a_k)\}\) 满足 \(P_{E_N}\) 有有理系数 Slater 提升，阶不超过 \(3r\)，顶点数 \(N\)。对奇数 \(k\)，\(\tau\) 是有理可逆 Möbius 变换，故
\[
[\mathbb Q(\lambda_k):\mathbb Q]=[\mathbb Q(a_k):\mathbb Q]=N/4. \tag{4.4}
\]
这证明 (4)，其中 \(k=N\ge8\) 且提升阶 \(r_{\rm lift}\le3r\ll k\)，不是 \(r\ge k\) 的平凡化。

### 4.2 为什么它不反驳允许扩域的界

设 \(K^+=\mathbb Q(\zeta_N)^+\)。所有 \(a_k\) 都是实数且在 \(\mathbb Q(\zeta_N)\) 中，故都属于 \(K^+\)；所有 \(\lambda_k=\tau(a_k)\) 也属于 \(K^+\)。并且
\[
[K^+:\mathbb Q]=N/4,\qquad N/4\ll \exp\!\bigl(O(r^6\log(k+r))\bigr)
\]
（这里 \(k=N\)，\(r_{\rm lift}\le3r\)，故 M81 的域预算远大于 \(N/4\)）。取
\[
E=K^+
\]
即可使同一个有理提升满足
\[
[E(\lambda_i):E]=1\qquad\forall i,
\]
代价只是把基域从 \(\mathbb Q\) 扩到次数 \(N/4\) 的域，而这个次数在 M81 的允许范围内。

因此 (4) 的正确含义是：

- 若固定基域为 \(\mathbb Q\)，则逐根次数可以达到 \(k/4\)，任何如 \(d\le k^{1-\varepsilon}\) 的基域通用界都不成立；
- 但 M81 允许选择单生成扩域 \(E\)，此时该例可用 \(E=K^+\) 吸收全部根，相对次数变为 \(1\)；
- 所以一个有效的 \(o(\log k)\) 改进必须证明：在 M81 采样得到的那个 \(E\) 上，或在每个度数预算不超过 \(e^{o(k\log k)}\) 的 \(E\) 上，相对根次数都小；仅构造基域高次数例不够。

这正是“同一 \(E\)”量词的关键。

---

## 5. 精确剩余缺口与可核对数值

对 M66 的不可约全实 \(S_k\) 输入（\(k=2^n\)），若存在阶 \(r=2^{o(n)}\) 的提升，则 M81 给出同一 \(E\) 满足
\[
\log_2[E:\mathbb Q]=O(r^6\log k)=o(k\log k).
\]
令 \(H=\operatorname{Gal}(L/(E\cap L))\)，\(d=\max_i[E(\lambda_i):E]\)。则
\[
|H|\le\prod_{\text{orbits}}d_j!\le d^k,
\]
从而
\[
\log_2(k!)\le\log_2[E:\mathbb Q]+k\log_2 d. \tag{5.1}
\]
要矛盾，必须对候选的全部 \(r=2^{o(n)}\) 证明
\[
\log_2 d\le(1-\varepsilon)n \tag{5.2}
\]
（或等价地 \(d\le k^{1-\varepsilon}\)）。式 (3') 只给
\[
\log_2 d\le\frac{3(\log_2 3)}8r^2+O(r),
\]
在 \(r=2^{\sqrt n}\)、\(r=2^{n/100}\) 等候选上远大于 \(n\)；实际退化为平凡界 \(d\le k\)。

为了判断 \(O(r^2)\) 常数还能压到多少，脚本 `verify_all.py` 用 Hiep 的精确子集公式
\[
\delta(m,s,\rho)=(-1)^\ell\sum_{\substack{I\subset\{1,\dots,s\}\\|I|=\rho}}
\frac{A_{k,I^c}A_{\ell,I}}{T_I},\qquad
k=m-\binom{s-\rho+1}{2},\quad
\ell=\binom{s+1}{2}-m-\binom{\rho+1}{2},
\]
在 \(\lambda_i=i\) 处精确计算，得到：

\[
\begin{array}{c|r|r}
s&\max_{m,\rho}\delta(m,s,\rho)&\log_2\max\delta\\ \hline
6&5\,184&12.3399\\
7&99\,596&16.6038\\
8&4\,763\,094&22.1835\\
9&229\,154\,976&27.7717\\
10&27\,161\,730\,960&34.6609
\end{array}
\]

其 \(\log_2\delta/s^2\) 稳定在约 \(0.34\text{--}0.35\)，明显小于本文件可证的 \(0.59436\)（更明显小于初等图卡界的 \(0.79248\)）。但即使有朝一日把一般 SDP 支撑值界严格改进到 \(0.35s^2+O(s)\)，对 \(r=2^{o(n)}\) 仍只能得 \(0.35r^2\gg n\)，所以仍不能单独跨过 (5.2)。

需要的新结构只有两类：

1. **抛物线/局域共享结构界**：对同一提升的全体根给出 \(d\le k^{1-\varepsilon}\)，例如利用 \(S_k\) 作用下的单个共享低次多项式或全体顶点的共同消元；这不能从一般 SDP 矩阵阶的代数次数界推出。
2. **同 \(E\) 反例**：构造一个抛物线和阶 \(r\) 的实 PSD 提升，其分裂域次数大于任何允许的 \(E\) 预算，且每个允许的 \(E\) 上都有 \(\log[E(\lambda_i):E]=\Omega(\log k)\)，同时不靠 \(r\ge k\) 平凡化。当前射影正则例在允许扩域下失效，故尚未达到这一标准。

因此方向 A 尚未解决主问题；本文件把一个含混的 \(5^{O(r^2)}\) 界压成显式 \(3^{r+s_r}\)、去掉了双支撑值平方，并把“为什么这仍不够”以及“基域反例为何不能反证同 \(E\) 命题”逐项固定下来。
