# M86｜5-局域 AKW 容量封顶与有界块对角的块迹障碍

## 0. 本文件结论（严格限量）

记 \(s(A)=s(\sigma(A))\) 为抛物线多边形 \(P_{\sigma(A)}=\operatorname{conv}\{(\lambda,\lambda^2):\lambda\in\sigma(A)\}\) 允许任意有限实辅助变量的最小实对称 LMI 矩阵阶。令
\[
H_n:=\sum_{j=0}^{\min(5,n)}3^j\binom nj=\frac{243}{120}n^5+O(n^4)
\tag{1}
\]
为 \(n\) 量子位上至多 5-局域 Hermitian 空间的实维数（Pauli 串基）。

本文证明两个方法边界：

1. **AKW 打包在局域输入上的容量上界。** 对任意一族 \(n\) 量子位 5-局域 Hermitian 矩阵，只要它们的 \(P_{\sigma(A)}\) 两两 Hausdorff 距离至少为 \(\Delta>0\)，则该族规模受
   \[
   |\mathcal A|\le \left(\frac{C\sqrt{H_n}}{\Delta}\right)^{H_n}
   \tag{2}
   \]
   限制（平移、缩放后；\(C\) 绝对常数）。代入 AKW 装箱定理后，任何纯靠该打包族得到的阶数下界都不超过 \(O(H_n^{1/4})=O(n^{5/4})\)。因此即使允许任意实系数，把 M79 的 \(2^s\) 个网格子多边形当作黑盒塞进 5-局域族，也不可能产生指数阶 \(R_n\) 下界，至多回到 M19 已有多项式量级 \(n^{5/4}\)。

2. **对 M79 具体正根带的精确首个障碍。** M79 的困难性来自在 \(2^s\) 个网格子集上取存在性平均；但一个 \(n\) 量子位 5-局域 Hamiltonian 只有 \(H_n\) 个实参数。若取 M79 的池长 \(s=2^q\) 且位数 \(n=O(\log s)\)，在 M79 分离尺度 \(\Delta\asymp 1/s\)（归一化后 \(\asymp s^{-3}\)）下，局域系数空间最多分辨
   \[
   \exp\!\bigl(O(H_n\log s)\bigr)=\exp\!\bigl(O((\log s)^6)\bigr)
   \]
   个谱多边形，远小于 M79 需要的 \(2^{\Omega(s)}\)。首个不可控处不是 M79 的弦分离式 (5) 或根位移式 (6)，也不是完整根集的局域实现（M79 的 \(H\) 已是 2-局域），而是**困难子集 \(I_*\) 的选择熵**：局域参数不足以忠实地在所需分离尺度上表示 \(2^{\Omega(s)}\) 个候选子多边形。

另外给出一个可核对反例说明对角化路线确实不行：把 M79 的 \(h^2\) 改为充分小的超越数 \(\tau\) 后，任一 \(|I|\ge33\) 的正根集 \(R_I\) 在 \(\mathbb Q\) 上线性无关，由 M39 不可能成为任意位数对角 5-局域 Hermitian 的完整谱；但 M79 的非对角 2-局域 \(H\) 仍实现其对称完备集 \(\pm R_U\)。因此非对角性是必需的，而上面的覆盖上界说明非对角参数也仍不能把 AKW 族推到指数容量。

---

## 1. 平移、缩放不改变 LMI 阶

对 \(a\ne0,b\in\mathbb R\)，令 \(\lambda'=a\lambda+b\)。在抛物线坐标 \((x,y)=(\lambda,\lambda^2)\) 上这是可逆仿射变换
\[
T_{a,b}(x,y)=(ax+b,\ a^2y+2abx+b^2).
\tag{3}
\]
若 \(P\) 有 \((s,m)\) 表示，把投影坐标线性拉回（并吸收常数项）即得 \(T_{a,b}(P)\) 的同尺寸表示；逆变换同理。因此
\[
s(aA+bI)=s(A).
\tag{4}
\]
于是讨论最坏谱多边形时可先把 \(A\) 平移到无迹，再缩放到
\[
\sigma(A)\subset[-1,1],\qquad \|A\|_\infty\le1.
\tag{5}
\]
若 \(\sigma(A)\) 为单点，则阶数平凡（至多 2），以下只考虑至少两个不同谱点。

---

## 2. 局域系数空间的算子范数覆盖

写 Pauli 串 \(P\in\{I,X,Y,Z\}^{\otimes n}\)，其支撑权至多 5 者构成集合 \(\mathcal P_n^{\le5}\)，基数 \(H_n\) 如 (1)。展开
\[
A=\sum_{P\in\mathcal P_n^{\le5}} c_P P .
\tag{6}
\]
恒等项 \(c_I\) 就是平移参数；由第 1 节可设 \(c_I=0\)。Pauli 串满足 \(P^2=I\) 及 \(\operatorname{Tr}(PQ)=2^n\delta_{PQ}\)，故 Parseval 等式给出
\[
\sum_{P\ne I}c_P^2=\frac{1}{2^n}\operatorname{Tr}(A^2)
\le \|A\|_\infty^2\le1.
\tag{7}
\]
即所有归一化后的局域系数向量位于 \(\mathbb R^{H_n-1}\) 的单位欧氏球内。

设 \(c,c'\) 是同一球内两点，则
\[
\|A(c)-A(c')\|_\infty
=\Bigl\|\sum_{P\ne I}(c_P-c'_P)P\Bigr\|_\infty
\le\sum_{P\ne I}|c_P-c'_P|
\le\sqrt{H_n}\,\|c-c'\|_2 .
\tag{8}
\]
用半径 \(\eta\) 的 \(\ell_2\) 球覆盖单位球，只需
\[
N_{\rm box}\le\left(1+\frac2\eta\right)^{H_n-1}\le\left(\frac{C}{\eta}\right)^{H_n}.
\tag{9}
\]
同一小盒内两点满足 \(\|c-c'\|_2\le2\eta\)，由 (8) 有算子范数差至多 \(2\sqrt{H_n}\,\eta\)。

若 \(\|A-A'\|_\infty\le\varepsilon\)，Weyl 不等式给谱集 Hausdorff 距离 \(d_H(\sigma(A),\sigma(A'))\le\varepsilon\)。映射 \(\lambda\mapsto(\lambda,\lambda^2)\) 在 \([-1,1]\) 上 Lipschitz 常数 \(\sqrt5\)，取凸包是 \(1\)-Lipschitz 的（对 Hausdorff 距离），故
\[
d_H\bigl(P_{\sigma(A)},P_{\sigma(A')}\bigr)\le\sqrt5\,\varepsilon.
\tag{10}
\]
于是若取 \(\varepsilon=\Delta/\sqrt5\)，两个 \(P\)-Hausdorff 距离至少 \(\Delta\) 的局域矩阵必落在不同的覆盖盒中。结合 (8)--(9)，取 \(\eta=\Delta/(2\sqrt{5H_n})\) 得：

**引理 2.1（局域谱覆盖界）。** 对任意两两 \(P\)-Hausdorff 距离至少 \(\Delta>0\) 的 \(n\) 量子位 5-局域 Hermitian 族 \(\mathcal A\)（已按 (5) 归一化），
\[
|\mathcal A|\le
\left(\frac{C\sqrt{H_n}}{\Delta}\right)^{H_n}
\tag{11}
\]
其中 \(C>0\) 为绝对常数。

注意 (11) 右端中的 \(\sqrt{H_n}\) 只贡献对数项的 \(\tfrac12\log H_n\)，在下面的打包商中全部被吸收。

---

## 3. AKW 打包在局域输入上的上限

AKW 装箱定理（Averkov–Kaibel–Weltge，Theorem 1；M79 §1 引述）对 \(\mathbb R^2\) 中两两 Hausdorff 距离至少 \(\Delta\)、含于半径 \(\rho\) 球内的 \(N\ge2\) 个维数至少 1 的多边形族给出
\[
\max_{P\in\mathcal P}s(P)\ge
\left[
\frac{\log N}
{16\bigl(1+\log(2\rho/\Delta)+\log\log N\bigr)}
\right]^{1/4}.
\tag{12}
\]
对归一化局域谱，所有 \(P_{\sigma(A)}\) 含于
\[
\{(\lambda,\lambda^2):\lambda\in[-1,1]\}
\subset \overline B(0,\sqrt2),
\tag{13}
\]
故统一可取 \(\rho=\sqrt2\)。若 \(N\ge2\)，必有 \(\Delta\le2\rho=2\sqrt2\)。

把引理 2.1 的 \(N\) 上界代入 (12)。令
\[
L:=\log\!\left(\frac{C\sqrt{H_n}}{\Delta}\right).
\tag{14}
\]
由 \(N\le e^{H_nL}\) 得
\[
\log N\le H_nL.
\tag{15}
\]
又因 \(\Delta\le2\sqrt2\) 且 \(C\) 可取足够大，\(L\ge\tfrac12\log H_n-O(1)\)，从而
\[
\log\frac{2\rho}{\Delta}
=L-\log\frac{C\sqrt{H_n}}{2\rho}
\ge L-\tfrac12\log H_n-O(1)\ge cL,
\tag{16}
\]
并且 \(\log\log N\le\log(H_nL)=O(\log H_n+\log L)=O(L)\)。因此 (12) 的分母至少为 \(c'L\)。合起来，
\[
\left[
\frac{\log N}
{16\bigl(1+\log(2\rho/\Delta)+\log\log N\bigr)}
\right]^{1/4}
\le
\left[\frac{H_nL}{c'L}\right]^{1/4}
\le C_1H_n^{1/4}.
\tag{17}
\]
由 (1)，
\[
H_n^{1/4}=\left(\frac{243}{120}\right)^{1/4}n^{5/4}+O(n^{1/4}).
\tag{18}
\]

**定理 3.1（方法边界）。** 对任意固定的 \(n\) 和任意 \(\Delta>0\)，任意由 \(n\) 量子位 5-局域 Hamiltonian 构成且 \(P\)-Hausdorff 两两分离至少 \(\Delta\) 的族，套用 AKW 定理所能证明的阶数下界不超过 \(C_1H_n^{1/4}=O(n^{5/4})\)。特别地，**不存在**通过 5-局域输入实现一个 \(\exp(\Omega(H_n))\) 级分离族而得到指数阶 \(R_n\) 下界的 AKW 路线；AKW 的局域版本至多与 M19 的参数下界同阶。

注意这里说的是 AKW 计数下界被压到 \(O(n^{5/4})\)，不是断言每个局域谱的真实 \(s(A)\) 都小。后者是单多边形问题，AKW 不涉及。

---

## 4. 代回 M79：首个不可控量词

M79 令
\[
s=2^q,\qquad U=\{2s+1+2j:0\le j<s\},
\tag{19}
\]
并在 \(s\) 个池点上取所有 \(I\subseteq\{0,\dots,s-1\}\)（\(3\le|I|\le s-1\)）。其多边形族 \(\{P_{R_I}\}\) 在原始坐标中的 Hausdorff 距离至少 \(\Delta_{\rm raw}\ge1/(4s)\)，球半径 \(\rho_{\rm raw}\le25s^2\)，故裸比值
\[
\frac{2\rho_{\rm raw}}{\Delta_{\rm raw}}\asymp s^3.
\tag{20}
\]
这个分离公式本身没有失控；M79 的困难来自族数
\[
N=2^s-s-\binom s2-2\ge2^{s-1},
\tag{21}
\]
即对数族数 \(\log N\approx s=2^q\)。

若想把整个 M79 打包族（或其 \(\exp(\Omega(s))\) 大小的子族）实现为同一坐标尺度下的 \(n\) 量子位 5-局域谱族，则由 (11) 必有
\[
2^{\Omega(s)}\le
\left(\frac{C\sqrt{H_n}}{\Delta}\right)^{H_n}.
\tag{22}
\]
取 \(n=O(\log s)\)（这是要让 \(2^n\) 个谱点起到池大小 \(s\) 的作用时的自然位数），右端对数只有
\[
H_n\log\frac{C\sqrt{H_n}}{\Delta}
=O\bigl((\log s)^5(\log s+\log s)\bigr)=O((\log s)^6),
\tag{23}
\]
与左端 \(\Theta(s)\) 相差超指数级。反过来，若要满足 (22)，至少需要
\[
H_n\log s=\Omega(s).
\tag{24}
\]
因 \(H_n=\Theta(n^5)\)，这把池大小压到 \(s=O(n^5\log n)\)。代回 M79 下界
\[
\beta_s=\left[\frac{s-O(1)}
{16(1+\log(C s^3)+\log s)}\right]^{1/4}
\tag{25}
\]
只会得到 \(\beta_s=O((n^5\log n/\log n)^{1/4})=O(n^{5/4})\) 到 \(n^{5/4}(\log n)^{O(1)}\) 级，仍与 M19 同阶，不能指数化。

这就是方向 B 的第一处精确障碍：不是 M79 的 (5)--(8) 分离量失败，而是**局域参数的选择容量**。一个 \(n\) 位 5-局域 Hamiltonian 仅有 \(H_n\) 个实参数；在所需分离尺度上，它只能编码 \(e^{O(H_n\log s)}\) 个候选多边形，而 M79 的非构造平均需要从 \(e^{\Theta(s)}\) 个候选中选出一个困难子集。若 \(s\) 取成使两者容量匹配的 \(s\sim n^5\log n\)，M79 的 \(\beta_s\sim s^{1/4}\) 正好退化为 \(n^{5/4}\)，即 M19 多项式下界。要得到指数 \(R_n\)，必须找到在位数 \(O(\log s)\) 下仍有指数容量之外结构的特殊局域谱，或完全不用 AKW 打包而证明某个显式局域谱的单多边形下界；两者目前都不存在。

### 4.1 顺带强化：M79 中困难子带其实是绝大多数

把 AKW 定理反用即可得到一个有用的“几乎处处”版本。令 \(\mathcal B\) 是 M79 网格子多边形族中任意子族。由 (7)--(8)，所有成员的裸半径 \(\rho\asymp s^2\)、两两分离 \(\Delta\asymp1/s\)，故 \(L_0:=\log(2\rho/\Delta)=O(\log s)\)。若 \(\mathcal B\) 中每个 \(P_{R_I}\) 都有 \(s(P_{R_I})\le r\)，AKW 给出
\[
r\ge
\left[\frac{\log|\mathcal B|}
{16(1+L_0+\log\log|\mathcal B|)}\right]^{1/4},
\tag{25a}
\]
于是
\[
\log|\mathcal B|
\le 16r^4\bigl(1+L_0+\log\log|\mathcal B|\bigr).
\tag{25b}
\]
用初等不等式 \(\log x\le x/(2A)+\log(2A)\)（\(A=16r^4\)，且 \(r\le s\) 时 \(\log A=O(\log s)\)），得
\[
\log|\mathcal B|\le C_2r^4\log s
\tag{25c}
\]
（绝对常数 \(C_2\)）。因此对任意 \(\eta>0\)，取足够小的常数 \(c_\eta>0\)，集合
\[
\mathcal E_\eta:=\left\{I:\ 
s(P_{R_I})<c_\eta\,\frac{s^{1/4}}{(\log s)^{1/4}}
\right\}
\tag{25d}
\]
的基数至多
\[
|\mathcal E_\eta|\le 2^{\eta s}.
\tag{25e}
\]
也就是说 M79 的困难性不是“少数值”现象；除一个任意小指数比例外，几乎每个子集 \(I\) 都有 \(s(P_{R_I})=\Omega(s^{1/4}/(\log s)^{1/4})\)。

这仍不能自动给出局域输入：当 \(n=O(\log s)\) 时，局域谱族最多有 \(\exp(O((\log s)^6))\) 个成员，而 (25e) 的例外集仍有 \(\exp(\eta s)\) 个，远大于局域族；因此局域族完全可能全部落在例外集里。要让 (25e) 与局域族强制相交，需 \(e^{\Omega(H_n\log s)}>e^{C_2r^4\log s}\)，即 \(r^4< H_n/c\)，只能得到 \(r\lesssim H_n^{1/4}=n^{5/4}\)——再次正是 M19 的饱和尺度。这从另一个角度说明计数路线在指数目标上无法越过参数维屏障。

---

## 5. 可核对反例：M79 正根带不能由对角 5-局域实现

下面给出一个完全严格的局域实现障碍，说明“直接把 M79 的困难子集写成对角局域 Hamiltonian”确实不可能，且不是 Loewner 阶数公式的误差。

取充分大 \(s=2^q\)，取一个超越实数 \(\tau\) 满足
\[
0<\tau<\frac1{48s},\qquad h:=\sqrt{\tau},
\qquad r(u):=\sqrt{\tau+u^2}\quad(u\in U).
\tag{26}
\]
M79 的全部估计只用到 \(h^2\le1/(48s)\) 与 \(h\le1\)：根位移上界变成
\[
\|(r(u),r(u)^2)-(u,u^2)\|\le \tau\left(1+\frac1{4s}\right)\le2\tau=:\delta,
\qquad
2\delta=4\tau\le\frac1{12s},
\tag{27}
\]
故 §3 的弦分离仍给
\[
\operatorname{dist}(P_{R_I},P_{R_J})\ge\frac1{3s}-\frac1{12s}=\frac1{4s}.
\tag{28}
\]
把指标族限制为
\[
\mathcal I':=\{I\subseteq\{0,\dots,s-1\}:33\le|I|\le s-33\}.
\tag{29}
\]
删去的子集数至多 \(2\sum_{j=0}^{32}\binom sj=O(s^{32})\)，故大 \(s\) 时
\[
|\mathcal I'|=2^s-O(s^{32})\ge2^{s-1}.
\tag{30}
\]
AKW 仍然给出某个 \(I_*\in\mathcal I'\) 满足与 M79 (9) 同阶的下界
\[
s(R_{I_*})\ge \beta_s':=
\left[\frac{s-O(\log s)}
{16(1+\log(C s^3)+\log s)}\right]^{1/4},
\tag{31}
\]
且 \(|I_*|\ge33\)。

另一方面，集合
\[
\{r(u):u\in U\}
\tag{32}
\]
在 \(\mathbb Q\) 上线性无关。证明：在有理函数域 \(K=\mathbb Q(\tau)\) 中，\(X^2-(\tau+u^2)\) 不可约，且对互异 \(u\) 这些一次多项式 \(\tau+u^2\) 两两不同；任一非空有限子集的乘积在既约分解中某个因子指数为 1，故不是平方。因此平方类独立，添入这些平方根所得多二次扩张次数为 \(2^{|U|}\)，且这些平方根在 \(K\) 上线性无关（逐个变号自同构相减即可），从而在 \(\mathbb Q\) 上也线性无关。特别地，\(\{r(u):u\in I_*\}\) 有至少 33 个 \(\mathbb Q\)-线性无关元素。

现假设存在某个位数 \(m\) 的对角 5-局域 Hermitian 矩阵 \(D\) 以 \(R_{I_*}=\{r(u):u\in I_*\}\) 为完整谱。对角 5-局域等价于一个至多 5 次实多线性多项式
\[
f:\{0,1\}^m\to\mathbb R
\]
的完整像集等于 \(R_{I_*}\)。若 \(m<5\)，则像集至多 \(2^m<33\) 个点，已与 \(|I_*|\ge33\) 矛盾；若 \(m\ge5\)，用 M39 定理：次数至多 \(d=5\) 的多线性函数的完整像集若在 \(\mathbb Q\) 上线性无关，则像集大小至多 \(2^d\)。于是仍得
\[
|R_{I_*}|=|I_*|\le2^5=32,
\tag{33}
\]
与 \(|I_*|\ge33\) 矛盾。因此：

**命题 5.1。** 对任意位数 \(m\)，都不存在对角 5-局域 Hermitian 矩阵的完整谱等于上述 M79 困难正根带 \(R_{I_*}\)。

对照：M79 的 (2) 是非对角 2-局域矩阵，它实现的是对称完备集 \(\pm R_U\)，不是单个正根子带；其对对角路线的规避正来自非交换块 \(\begin{pmatrix}A&\tau^{1/2}\\ \tau^{1/2}&-A\end{pmatrix}\)。这也解释了为什么单纯用“参数数/线性张成”不能排除非对角实现，而必须使用第 2--4 节的算子范数覆盖容量。

### 5.1 推广到任意有界块对角分解

上面的对角反例可以加强到计算基下块大小至多 \(B\) 的任意 5-局域 Hermitian 矩阵。设 \(A\) 在计算基下分解为若干大小至多 \(B\) 的块，且 \(A\) 是 5-局域的。记对角值函数
\[
d(x):=\langle x|A|x\rangle,\qquad x\in\{0,1\}^m.
\tag{34}
\]
由于 5-局域 Hermitian 是对支持数至多 5 的 Pauli 串的实线性组合，\(d\) 的 Fourier（等价多线性）总次数至多 5，因而所有 \(d(x)\) 都落在至多
\[
N_{\rm mon}(m):=\sum_{j=0}^{5}\binom mj=O(m^5)
\tag{35}
\]
个系数/单项式取值的 \(\mathbb Q\)-线性包中。于是
\[
\dim_{\mathbb Q}\operatorname{span}_{\mathbb Q}\{d(x):x\in\{0,1\}^m\}\le N_{\rm mon}(m).
\tag{36}
\]
每个块 \(C\) 的迹等于 \(\sum_{x\in C}d(x)\)（这是精确的矩阵迹，不论块内非对角元是什么）；故所有块迹生成的 \(\mathbb Q\)-向量空间维数也至多 \(N_{\rm mon}(m)\)。

若 \(A\) 的完整谱等于前述 \(\mathbb Q\)-线性无关集 \(R_{I_*}\)，则每个块至多 \(B\) 条特征值都属于 \(R_{I_*}\)，且每个顶点 \(r\in R_{I_*}\) 至少被一个块的特征值多重集覆盖。把每个块迹看成 \(\mathbb Q^{|R_{I_*}|}\) 中支撑大小至多 \(B\) 的向量（按重数求和）。这些向量的支撑并覆盖全部 \(|R_{I_*}|\) 个坐标。取它们的一组基（仍可从中选取原向量，故每个基向量支撑大小至多 \(B\)）；基向量支撑的并仍必须覆盖全部坐标，因为任一原向量都是基向量的线性组合，若某坐标在所有基向量上全为零，则所有原向量在该坐标也为零。于是
\[
|I_*|\le B\cdot \dim_{\mathbb Q}\operatorname{span}_{\mathbb Q}\{\text{全部块迹}\}
\le B\,N_{\rm mon}(m).
\tag{37}
\]
上述证明也可直接对任意完整谱根集重复，不要求全部根预先 \(\mathbb Q\)-线性无关：独立化只是说明坐标唯一，支撑大小至多 \(B\) 和支撑并覆盖这两步不需要该独立性。因而全谱基数的同样上界蕴含其中任意 \(\mathbb Q\)-线性无关子集的基数上界。

对 \(B=2\) 即得 \(|I_*|\le2N_{\rm mon}(m)=O(m^5)\)。

**命题 5.2。** 任意位数 \(m\) 上、计算基下块大小至多 \(B\) 的 5-局域 Hermitian 矩阵，其完整谱中至多有 \(B N_{\rm mon}(m)=O(Bm^5)\) 个元素能组成 \(\mathbb Q\)-线性无关集；特别地，上述困难正根带 \(R_{I_*}\) 若由这类矩阵完整实现，必须满足
\[
m\ \text{与}\ B\ \text{共同满足}\quad |I_*|\le B\,N_{\rm mon}(m).
\tag{38}
\]
取 \(B=2\) 得 \(m=\Omega(|I_*|^{1/5})\)；若 \(|I_*|\asymp s=2^q\)，则 \(m=\Omega(2^{q/5})\)，代回 M79 下界 \(s(P_{R_{I_*}})\gtrsim |I_*|^{1/4}\) 只得到
\[
s(P_{R_{I_*}})=\Omega(m^{5/4}),
\tag{39}
\]
精确退化到 M19 的 \(5/4\) 标度。更一般地，即使允许块大小 \(B\)，要容纳 \(|I_*|\asymp2^q\) 于 \(m=O(q)\) 位中仍须
\[
B\gtrsim\frac{2^q}{q^5},
\tag{40}
\]
即块大小必须达到随位数指数增长的量级；任何 \(B=2^{o(m)}\) 的块对角分解都不够。

这解释了为什么“在 M34 型受控根 Hamiltonian 上加一个对角平移来取正根带”仍不能指数化：块迹 \(\sum_{x\in C}d(x)\) 的低次张成强制 \(m\ge\Omega(|I_*|^{1/5})\)（当 \(B=2\)）。只有真正跨指数大块耦合、不可同时块对角化的 5-局域非对角项，才可能避开 (37)；而第 2--4 节已证明，任何仍靠 AKW 打包的路线即使在一般非对角情形也逃不过 \(O(m^{5/4})\) 容量界。

---

## 6. 未解决量词与交接

本文没有证明 \(R_n\) 的指数下界，也没有否定某个非对角 5-局域谱恰为 \(R_{I_*}\)。严格剩下的缺口是：

> **单多边形局域实现缺口。** 需在位数 \(n=O(\log s)\) 下显式构造一个 5-局域 Hamiltonian，使其完整谱多边形等于（或可逆仿射等价于）M79 的某个困难子集 \(R_{I_*}\)，且该 \(I_*\) 必须被具体描述；或者给出不依赖 AKW 族计数的单多边形任意实 PSD 提升下界。仅重述 M79 的平均存在性、提高分离常数、或再增加任意辅助变量，都不能跨过第 3 节的 \(O(H_n^{1/4})\) 容量界。

因此方向 B 目前应报告为：**AKW 移植路线被局域参数容量严格封顶在 \(O(n^{5/4})\)；M79 困难正根带的非对角局域单谱实现仍开放，且对角实现被 M39 严格排除。**

---

## 7. 数值核对脚本

同目录 `verify_B_cap.py` 只核对 (1)、(18) 的维数增长以及 (23) 的量级差（$H_n=\Theta(n^5)$ 对 $s=2^q$），不替代证明。运行：

```bash
python3 verify_B_cap.py
```

脚本打印 $H_n$、$H_n^{1/4}$ 以及 $q=30,40,\ldots,100$ 时宽松上界
$\log_2\#\{\text{系数盒}\}\lesssim H_n(10q)/\ln2$ 与 $\log_2(2^s)=s$ 的对比；自 $q=40$ 起后者开始超过前者并按 $2^q/q^6$ 发散，验证 (23) 的渐近方向。
