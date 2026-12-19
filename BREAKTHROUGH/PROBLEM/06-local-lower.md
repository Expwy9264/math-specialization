# M6｜三体对角联合期望值体的真实指数提升下界

**定理 A.** 令 \(Z=\operatorname{diag}(1,-1)\)，对 \(T\in\binom{[n]}3\) 取
\[
 A_T=\prod_{i\in T} Z_i
 \quad(Z_i\text{ 在第 }i\text{ 位为 }Z\text{，其余位为单位阵}).
\]
存在绝对常数 \(c>0,n_0\)，使得 \(n\ge n_0\) 时，\(K_J((A_T)_T)\) 的每个实对称 \((s,m)\) LMI 描述都满足 \(s>2^{cn}\)，**不论辅助变量数 \(m\) 有多大**。矩阵实对角、3-局部、对角元仅 \(\pm1\)，输出只有 \(\binom n3\) 个坐标且仿射包为全空间。故对题面的所有 5-局部元组不存在统一的 \(2^{o(n)}\) 描述；不需要用超长元组重复坐标。

本文用立方体上低次平方的正性测试。选坐标子集来测试平方的思路参见 [Kothari–Lin，§1.2、§3](https://arxiv.org/html/2612.02300v2#S1.SS2) 所述的模式矩阵方法。该文所列 \(\exp(\Omega(n/\log^2 n))\) 本身不足以回答这里的次指数问题。下文的线性指数来自 [M5 的加权迹幂分解](<05-weighted-square.md>) 和下面的两段尾界。为明确常数依赖，连所需的低次正性测试也在此证明，不以文献的渐近式代替任何证明步骤。

## 1. 从局部凸体到一个有限非负矩阵

取 \(x\in\{-1,1\}^n\)，\(\chi_T(x)=\prod_{i\in T}x_i\)。对角性给
\[
 K_n=\operatorname{conv}\{z(x):x\in\{-1,1\}^n\},\qquad z(x)_T=\chi_T(x).
\]
常数与各三次字符在均匀测度下正交，故仿射包为全空间。若 \(K_n\) 有 \((s,m)\) 表示，则对任意一族在 \(K_n\) 上非负、且在各 \(z(x)\) 处不超过 1 的仿射式 \(l_S\)，矩阵 \(M(S,x)=l_S(z(x))\) 都有分解
\[
 M(S,x)=\operatorname{Tr}(P_S Q_x),\qquad
 P_S,Q_x\in\mathbb S_+^s,\quad
 \|P_S\|_{\rm op}\le1,\quad \operatorname{Tr}Q_x\le s . \tag{1}
\]

为证此点，设 \(n\ge3\)，先按 [M2，§1–2](<02-size-profile.md>) 压缩、消元，平移辅助量并合同，得常数块为 \(I\) 的严格可行铅笔 \(L(z,w)\)（原点由均匀分布给出且是内点）。对各 \(z(x)\) 一次性取提升矩阵 \(Q_x^0=L(z(x),w_x)\)。由 SDP 强对偶，任意向量 \(c\) 都有 \(R_c\succeq0\) 满足 \(\langle R_c,L(z,w)\rangle=h_{K_n}(c)-c^Tz\)。固定任一三元坐标的单位向量 \(e\)，则 \(h_{K_n}(e)=h_{K_n}(-e)=1\)，故 \(R_*=(R_e+R_{-e})/2\) 与铅笔的配对恒为 1。于是即使 \(l_S(z)=a_S-c_S^Tz\) 并不紧贴，也能取
\[
 P_S^0=R_{c_S}+(a_S-h_{K_n}(c_S))R_*\succeq0 .
\]
所有行共用同一族列因子。把两侧压缩到所有 \(Q_x^0\) 的像空间之和。在此空间上，列因子凸包中的最大行列式点 \(G\) 正定（平均值正定）。令 \(Q_x=G^{-1/2}Q_x^0G^{-1/2}\)、\(P_S=G^{1/2}P_S^0G^{1/2}\)。向每一列作 \(\log\det\) 单侧微分给 \(\operatorname{Tr}Q_x\) 至多为该空间维数，\(\operatorname{Tr}P_S\) 是矩阵元素的凸组合因而至多 1。补零至 \(s\) 阶即得 (1)。

## 2. 只用三次项的低次正性测试

先固定小常数 \(0<\rho\le1/2\)，稍后再给选取条件。设
\[
 a=\lceil16\rho^{-6}\rceil,\qquad C=100,\qquad
 \theta=(8Ca)^{-4},\quad \delta=\theta/8 . \tag{2}
\]
取足够大的整数 \(l\)，置 \(h=\lfloor\delta l\rfloor\ge2\)，\(L=al\)。存在一族三元子集 \(T_j\subset[l]\) 和符号 \(\epsilon_j=\pm1\)，\(1\le j\le L\)，使
\[
 g(y)=L^{-1}\sum_{j=1}^L \epsilon_j\chi_{T_j}(y),\qquad
 |g(y)|\le\rho^3/2\quad(\forall y\in\{-1,1\}^l), \tag{3}
\]
且对每个非空 \(J\subseteq[L]\)，\(|J|\le8h\)，
\[
 \left|\partial J\right|>|J|/2,\qquad \partial J=\mathop{\triangle}_{j\in J}T_j \quad\text{（对称差）}. \tag{4}
\]

**存在性证明。** 先独立均匀选三元子集。对 \(1\le j\le8h\)，令 \(w=\lfloor7j/4\rfloor\)。存在 \(j\) 个集合的并至多 \(w\) 的概率至多
\[
 {al\choose j}{l\choose w}(w/l)^{3j}
 \le\left[C a(j/l)^{1/4}\right]^j\le 8^{-j} .
\]
第一步因为单个均匀三元子集包含于指定 \(w\) 点内的概率为 \(\binom w3/\binom l3\le(w/l)^3\)。第二步用 \(\binom Nk\le(eN/k)^k\)，\((el/w)^w\) 随 \(w\le l\) 不减，将 \(w\) 放大至 \(7j/4\)，常数 \(e^{11/4}(7/4)^{5/4}<100\)。求和至多 \(1/7\)，所以可固定一族使所有这样的并大小 \(u>7j/4\)。总出现次数为 \(3j\)，奇数次出现的位置数至少 \(2u-3j>j/2\)，即 (4)。再独立选符号。对固定 \(y\)，符号和尾界为 \(\Pr(|g(y)|>\rho^3/2)\le2\exp(-L\rho^6/8)\)（指数矩用 \(\cosh t\le e^{t^2/2}\)）。对 \(2^l\) 个 \(y\) 求和小于 1，得 (3)。这是对所有充分大 \(l\) 的存在性证明，无需生成或检验任何随机样本。

对 \(U\subseteq[l]\)，\(|U|\le2h\)，若存在 \(J\) 使 \(|J|\le4h,\partial J=U\)，定义 \(d_U=\prod_{j\in J}\epsilon_j\)；否则令 \(d_U=0\)。这样的 \(J\) 若存在则唯一，因为两解的对称差大小至多 \(8h\)，而 (4) 排除非空且边界为空的情形。取
\[
 D(y)=\sum_{|U|\le2h} d_U\chi_U(y),\qquad f(y)=\rho^3/2-g(y).
\]
由 (3)，\(0\le f\le\rho^3\le1\)。此处 \(D\) 是带符号的测试函数，不是 Hilbert 空间维数。它具有以下性质：
\[
 \begin{gathered}
 \mathbb E D=1,\quad \mathbb E Dg=1,\quad
 \mathbb E[D\,T_\rho f]=-\rho^3/2,\\
 \mathbb E[D H^2]\ge0\quad(H\text{ 为实多项式},\ \deg H\le h),\qquad
 \|D\|_\infty\le(e/\delta)^{2h}. \tag{5}
 \end{gathered}
\]

前三式来自 \(d_\varnothing=1, d_{T_j}=\epsilon_j\) 和三次字符的噪声因子 \(\rho^3\)。为证第四式，在 \(|U|,|V|\le h\) 的子集上定义 \(U\sim V\) 当且仅当 \(d_{U\triangle V}\ne0\)。若 \(U\sim V\sim W\)，两见证的对称差有至多 \(8h\) 项，边界 \(U\triangle W\) 大小至多 \(2h\)，由 (4) 它实有至多 \(4h\) 项。因而关系传递，且 \(d_{U\triangle V}d_{V\triangle W}=d_{U\triangle W}\)。自反、对称显然。故矩阵 \((d_{U\triangle V})\) 按等价类分块，每块是符号向量的外积，正半定。这正是字符基下二次型 \(H\mapsto\mathbb E[D H^2]\) 的矩阵。最后 \(\sum_{j\le 2h}\binom lj\le(el/(2h))^{2h}\)，由二项式展开取参数 \(2h/l\) 即得；\(h\ge\delta l/2\) 给出范数界。

## 3. 对任意大小的提升应用平方分解

令 \(l\le n\)。每个 \(l\) 元子集 \(S\subseteq[n]\) 按递增次序读出 \(x_S\)。取
\[
 M(S,x)=f(x_S).
\]
令 \(\iota_S:[l]\to S\) 为递增双射，则行仿射式正是 \(l_S(z)=\rho^3/2-L^{-1}\sum_j\epsilon_j z_{\iota_S(T_j)}\)。假设有 \((s,m)\) 表示，取 (1) 的因子。对共用的 \(Q(x)=Q_x\) 应用 M5，一次性得到**不依赖于 \(S\)** 的矩形因子 \(F(x)=\sum\chi_\alpha(x)F_\alpha\)。记 \(v=b^{-q}\) 并先假设 \(ev<u<1\)（下节选定）。于是
\[
 \begin{aligned}
 \|P_S^{1/2}F(x)\|_F^2
 &=\operatorname{Tr}(P_S\,T_\rho Q(x))=(T_\rho f)(x_S),\\
 \sum_\alpha\|F_\alpha\|_F^2&\le s,\qquad
 \sum_{|\alpha|>un}\|F_\alpha\|_F^2\le s^2 e^{-\beta n},\qquad
 \beta=\frac{u}{q}\log\frac{u}{ev}>0 . \tag{6}
 \end{aligned}
\]
第一行因坐标噪声与取子串相容，且 \(P_S\) 不随 \(x\) 改变。

按在 \(S\) 中的次数分解 \(F=F_{S,\rm lo}+F_{S,\rm hi}\)：高部取 \(|\alpha\cap S|>h\) 的项。令 \(S\) 均匀，\(x\) 独立均匀。若 \(|\alpha|\le u n\)，则
\[
 \Pr_S(|\alpha\cap S|>h)\le {l\choose h}(|\alpha|/n)^h\le(2eu/\delta)^h.
\]
这是因为从 \(n\) 个位置无放回抽取 \(l\) 个时，任意指定的 \(h\) 次抽取均落在 \(\alpha\) 的概率不超过 \((|\alpha|/n)^h\)，且可在抽取后再排序。对较大的 \(\alpha\) 只用概率至多 1。由 Parseval 和 (6)，
\[
 \mathcal E:=\mathbb E_{S,x}\|F_{S,\rm hi}(x)\|_F^2
 \le s(2eu/\delta)^h+s^2e^{-\beta n}. \tag{7}
\]
关键是先把总次数大的块单独估计，再在其余块上对 \(S\) 平均；第一项的指数是 \(h\)，不是 \(h/q\)。

对每个 \(S\) 和固定的外部坐标，\(P_S^{1/2}F_{S,\rm lo}\) 的每个条目都是 \(x_S\) 的至多 \(h\) 次多项式。由 (5) 对各条目平方求和，
\[
 \mathbb E_{S,x}D(x_S)\,\|P_S^{1/2}F_{S,\rm lo}(x)\|_F^2\ge0.
\]
而同一式用完整 \(F\) 时代入 (6)、(5)，结果恰为 \(-\rho^3/2\)。写 \(Y=P_S^{1/2}F,\ J=P_S^{1/2}F_{S,\rm hi}\)，用 \(\|Y-J\|_F^2-\|Y\|_F^2=-2\langle Y,J\rangle+\|J\|_F^2\)。因 \(\mathbb E\|Y\|_F^2\le1\)，\(\mathbb E\|J\|_F^2\le\mathcal E\)，Cauchy–Schwarz 给必要不等式
\[
 \boxed{\qquad \rho^3/2\le(e/\delta)^{2h}\big(2\sqrt{\mathcal E}+\mathcal E\big).\qquad} \tag{8}
\]
这里保留了高部平方误差，未假设 \(D\) 处处非负。

## 4. 固定全部常数，得到线性指数

全部对数均为自然对数。先取
\[
 R=1000,\qquad p=1+1/R,\quad q=R+1,\quad
 b^p=1+p(p-1)/(4\rho),\quad v=b^{-q} .
\]
沿用 (2)，令 \(u=\delta^{12}\)，\(B_0=\log(e/\delta)\)。当 \(\rho\downarrow0\)，\(\delta=\Theta(\rho^{24})\)，\(u=\Theta(\rho^{288})\)，而 \(v=O(\rho^{1000})\)。故能且现在就**固定**一个与 \(n\) 无关的 \(0<\rho\le1/2\) 使
\[
 ev<u<1,\qquad 2eu/\delta=2e\delta^{11}\le e^{-8B_0}.
\]
这同时满足 M5 的参数约束，因为 \((1-\rho)^p\ge1/4\)。再固定 \(\beta\) 如 (6)，取
\[
 \lambda=\min\{1/2,\ \beta/(16\delta B_0)\}>0,\qquad
 l=\lfloor\lambda n\rfloor,\quad h=\lfloor\delta l\rfloor.
\]
对所有充分大 \(n\)，\(\delta\lambda n/2\le h\le\delta\lambda n\)，且 \(\beta n\ge16hB_0\)。若 \(s\le\exp(\delta\lambda B_0 n/4)\)，则 \(s\le e^{hB_0/2}\)，(7) 给
\[
 \mathcal E\le e^{-15hB_0/2}+e^{-15hB_0}\le2e^{-7hB_0}.
\]
因此 (8) 右端至多 \(2\sqrt2\,e^{-3hB_0/2}+2e^{-5hB_0}\to0\)，与左端为固定正数矛盾。故定理 A 成立，可取 \(c=\delta\lambda B_0/(4\log 2)\)。证毕。

**一组不用渐近记号选常数的核对。** 也可直接取 \(\rho=2^{-32}\)、\(a=2^{196}\)、\(\lambda=2^{-9160}\)（这里用这个更小的 \(\lambda\)，只须满足上述两项上界）。因 \(2^9<800<2^{10}\)，有 \(2^{-827}<\delta<2^{-823}\)、\(1<B_0<2^{10}\) 和 \(u>2^{-9924}\)，显然 \(2e\delta^{11}\le e^{-8B_0}\)。又 \(p(p-1)/(4\rho)>2^{20}\)，故 \(v<2^{-20000}\)、\(\beta>6u\)。而 \(16\delta B_0\lambda<2^{-9969}<\beta\)。对 \(n\ge 2^{10000}\)，\(\delta\lambda n>2^{13}\)，取整后 \(h\ge\delta\lambda n/2\ge4096\)，(8) 右端的最终上界至多 \(5e^{-6144}<2^{-97}=\rho^3/2\)。故可用保守的显式常数 \(c=2^{-10000},n_0=2^{10000}\)，因为 \(\delta\lambda B_0/(4\log 2)>2^{-9989}\)。这一数值仅为逐项不等式的解析检验，不表示常数已优化。

## 5. 结论适用到哪里

- 上述族不依赖 §2 的存在性选择；具体元组就是**全部三位字符**。§2 只为其选取若干有效的仿射不等式。全取所有至多 5-局部 Pauli 坐标的联合体亦有同样下界，因为删坐标是线性投影，不增加阶数。
- 上述三体矩阵彼此交换。令 \(p_x=2^{-n}(1+\sum_{|T|=3}z_T\chi_T(x)+\sum_{U\ne\varnothing,\,|U|\ne3} y_U\chi_U(x))\)，则 \(\operatorname{diag}(p_x)\succeq0\) 正好要求有相应三阶矩的概率分布（由字符正交与反演）。这给出 \((2^n,2^n-1-\binom n3)\) 的有理上界，故该族提升最小阶的增长为 \(2^{\Theta(n)}\)。对任意多项式长度的 5-局部元组，M2 也给 \(2^{O(n)}\) 的阶数和变量数上界。
- 这是对**所有元组统一上界**的否定，给出多项式长度、无冗余坐标的反例。不是对每个给定元组的下界，也不是对单个 \(K_M^{(2)}(A)\) 的下界。把 \(K_n\) 投影到二维有可能极大降阶；本证明没有作这种反向推断。
