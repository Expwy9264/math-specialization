# M12｜精确共享端点分解的秩刚性

接 [M11，式 (1)](<11-relative-slacks.md#L5-L17>)。设 \(a_1<\cdots<a_t\)，\(t\ge3\)，\(a_{t+1}=a_1\)，\(S_{ij}=|a_i-a_j|\,|a_i-a_{j+1}|\)。考虑用**同一张非负表** \(H\) 记录每个谱点对每个端点的响应，再把相邻两列逐项相乘。左右任意正缩放都允许：
\[
 S_{ij}=u_i v_j H_{ij}H_{i,j+1},\qquad H\in\mathbb R_+^{t\times t},\quad u_i,v_j>0,\quad H_{i,t+1}=H_{i1}. \tag{1}
\]
不要求 \(H\) 对称、来自距离、是谱点的低次函数或在输入域上定义。

## 1. 与间距无关的精确下界

**定理 G.** (1) 蕴含
\[
 \boxed{\operatorname{rank}H\ge t-2.} \tag{2}
\]
此界对每个偶数 \(t\ge6\) 都可以达到，甚至可令 \(u_i=v_j=1\) 且 \(H\) 对称。

**证明下界。** 每个非对角项 \(H_{ij}\) 都严格为正：端点 \(j\) 邻接的两条边至少有一条不含顶点 \(i\)，其左端松弛为正。因而 \(H_{ii}=0\)。令 \(c_1=1, c_{j+1}=v_j/c_j\ (j<t)\)，把 \(H_{ij}\) 换成 \(\sqrt{u_i} c_j H_{ij}\)。秩不变，此后仅对前 \(t-1\) 条边使用未缩放的乘积等式，不要求最后一条也消去缩放。

固定行 \(i\)，对 \(j\ne i\) 写 \(r_{ij}=H_{ij}/|a_i-a_j|\)。当 \(j,j+1\) 在 \(i\) 同侧时，\(r_{ij}r_{i,j+1}=1\)。所以在左、右两侧分别按列号奇偶交替。对 \(p\in\{0,1\}\) 存在正数 \(L_{ip},R_{ip}\) 使
\[
 H_{ij}=L_{ip}(a_i-a_j)_+ + R_{ip}(a_j-a_i)_+\qquad(j\equiv p\pmod2). \tag{3}
\]
若某侧没有相应列，任取正数补足该系数即可。

取左零空间中的向量 \(\lambda\)，即 \(\sum_i\lambda_iH_{ij}=0\) 对每个 \(j\) 成立。定义两条分段线性函数
\[
 F_p(z)=\sum_i\lambda_i\big[L_{ip}(a_i-z)_++R_{ip}(z-a_i)_+\big].
\]
写 \(p_j=j\bmod2\)，则 \(F_{p_j}(a_j)=0\)。令 \(g_j=F_{1-p_j}(a_j)\)，\(h_j=a_{j+1}-a_j>0\)（\(j<t\)），\(b_{ip}=L_{ip}+R_{ip}>0\)。对 \(2\le j\le t-1\)，在节点 \(a_j\) 计算两种函数的右斜率减左斜率：
\[
 \frac{g_{j+1}}{h_j}+\frac{g_{j-1}}{h_{j-1}}=b_{j,p_j}\lambda_j,
 \qquad
 -\left(\frac1{h_j}+\frac1{h_{j-1}}\right)g_j=b_{j,1-p_j}\lambda_j . \tag{4}
\]
由第二式知 \(g_j\) 决定 \(\lambda_j\)，由第一式再知 \(g_{j-1},g_j\) 决定 \(g_{j+1}\)。故 \(g_1=g_2=0\) 时所有 \(g_j\) 和全部内点的 \(\lambda_j\) 为零。此时原左零空间方程的第 1、\(t\) 列分别迫使 \(\lambda_t=0,\lambda_1=0\)。因此 \(\lambda\mapsto(g_1,g_2)\) 为线性单射，左零度至多 2。证毕。

**达到下界的构造。** 取 \(t\) 偶且至少 6，\(\theta_i=(i-(t+1)/2)\pi/t\)，\(a_i=\tan\theta_i\)。记循环矩阵 \(B_{ij}=\sin(\pi |i-j|/t)\)，则 \(|a_i-a_j|=B_{ij}/(\cos\theta_i\cos\theta_j)\)。给奇数差的距离乘 \(c>0\)，偶数差的距离乘 \(1/c\)，所得 \(H\) 仍满足 (1) 的未缩放等式，包括末边。把 \(H\) 左右各乘 \(\operatorname{diag}(\cos\theta_i)\)，得到循环矩阵
\[
 \alpha B+\beta\big((-1)^{i-j}B_{ij}\big)_{ij},\qquad
 \alpha=(c+c^{-1})/2,\quad\beta=(c^{-1}-c)/2.
\]
\(B\) 在频率 \(k\) 的特征值为
\[
 \mu_k=\tfrac12\left(\cot\frac{(2k+1)\pi}{2t}-\cot\frac{(2k-1)\pi}{2t}\right).
\]
这是把 \(\sin(\pi j/t)\cos(2\pi kj/t)\) 写成两正弦之和后用有限等比级数求和。对 \(1\le k\le t/2\)，\(\mu_k<0\)，绝对值严格递减：分母中两个正弦的积为 \(\sin^2(k\pi/t)-\sin^2(\pi/(2t))\)。调制 \((-1)^{i-j}\) 将频率平移 \(t/2\)。置 \(k_0=t/2-1\)，则 \(\mu_{k_0+t/2}=\mu_1\) 且 \(0<\mu_{k_0}/\mu_1<1\)。选 \(c>1\) 使 \(\beta/\alpha=-\mu_{k_0}/\mu_1\)，便有两个不同的零频位 \(k_0,t-k_0\)，即零度至少二。结合 (2) 得等号。

## 2. 接近精确时：等距谱上的定量版本

设 \(a_i=i\)（平移缩放不影响结论），把 (1) 换为
\[
 (1-\varepsilon)S_{ij}\le u_i v_j H_{ij}H_{i,j+1}\le(1+\varepsilon)S_{ij},
 \qquad 0<\varepsilon\le1/2 . \tag{5}
\]
则有绝对常数 \(c_0>0\) 使
\[
 \operatorname{rank}H\ge c_0\min(t,\varepsilon^{-2/3}). \tag{6}
\]

**证明。** 依 §1 归一化前 \(t-1\) 条边，仍有零对角与正的非对角。对同侧的 \(j,j+2\) 取相邻乘积之比，得
\[
 \frac{1-\varepsilon}{1+\varepsilon}\le \frac{r_{i,j+2}}{r_{ij}}\le\frac{1+\varepsilon}{1-\varepsilon}.
\]
取前 \(m\le\lceil t/2\rceil\) 个奇数标签的主子矩阵。每行除以该行所选非对角比值的最大值，再除以 2。于是子矩阵写为 \(C_{ij}=|i-j|z_{ij}\)（现按 \(1,\ldots,m\) 编号），其中每行 \(0<z_{ij}\le1\)（\(j\ne i\)）且有一项等于 1，同侧相邻的 \(z\) 之差的绝对值至多 \(4\varepsilon\)。

在每行沿列号取二阶差分 \(C_{i,j-1}-2C_{ij}+C_{i,j+1}\)，仅保留内点行与内点中心列 \(2\le i,j\le m-1\)，所得矩阵秩不超过 \(\operatorname{rank}H\)。当 \(j\ne i\) 时，减去以固定 \(z_{ij}\) 代替同侧全部系数所给的零差分，余项绝对值至多 \(8m\varepsilon\)；遇到对角点时其距离系数为零，不需要跨越两侧比较。对角项为 \(z_{i,i-1}+z_{i,i+1}\)，至少 \(1-4m\varepsilon\)，只需从该行最大比值沿同侧走到内邻点。若 \(4m\varepsilon\le1/2\)，除以各行的对角值后得到 \(I+E\)，其中 \(\|E\|_F\le16m^2\varepsilon\)。因为对每个单位核向量 \(u\) 有 \(Eu=-u\)，零度至多 \(\|E\|_F^2\)。故
\[
 \operatorname{rank}H\ge m-2-256m^4\varepsilon^2 .
\]
取 \(m=\min\{\lceil t/2\rceil,\lfloor(1024\varepsilon^2)^{-1/3}\rfloor\}\)。若 \(m\ge8\)，则 \(4m\varepsilon\le1/2\)，右端至少 \(m/2\)；否则 \(\min(t,\varepsilon^{-2/3})\) 有绝对上界，用 \(\operatorname{rank}H\ge1\) 即可。证毕。

[M11 的引理 1](<11-relative-slacks.md#L19-L58>) 给 (5) 的非负表 \(H\)，其普通秩为 \(O(\varepsilon^{-2/3}\log(2/\varepsilon))\)，同时也总可取精确距离表，秩至多 \(t\)。所以即使只近似两个端点的乘积而不近似每个距离，(6) 的精度幂次仍然最优，至多差对数因子。

## 3. 对 5-局部矩阵问题的含义

若试图用同一组 \(b\) 阶实 PSD 因子先给 \(H_{ij}=\operatorname{Tr}(U_i V_j)\)，再按 (1) 相乘，则必有 \(T_b=b(b+1)/2\ge t-2\)。若试图先把 \(H\) 实现为 \(b\) 维平方欧氏距离表，则还须 \(b+2\ge t-2\)。故在 \(t=2^n\) 的局部单谱例上，这些**精确端点构造**本身不能以次指数规模实现。与 [M10](<10-moment-reductions.md#L20-L62>) 不同，证明没有使用函数的多项式次数或稀疏性。

这个结论不能移除“共享端点”前提。事实上 [M7 §1](<07-local-moments.md#L5-L28>) 已给出等距 \(2^n\) 点的精确 \((2n,n-2)\) 提升；(2) 在同一输入上仍成立。一般 PSD 分解可直接分解 \(S\)，无需先分解 \(H\)，两者的普通秩也完全不同（\(\operatorname{rank} S=3\)）。
