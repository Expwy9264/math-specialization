# M39｜勘误：M36 定理 A 撤回及低次布尔像的分划上界

## 1. 必须撤回的前结论

[M36 §1](<36-inverse-spectrum-and-lipschitz.md>) 把各五位张量块上的对角矩阵之和当作 Hilbert 空间直和，并把谱当作并集，这是错误的。**定理 A（任意 $t$ 点集由 $5\lceil t/32\rceil$ 位 5-局域块精确实现）及其 $R_n$ 关系不是已证结论，立即停用。** 同理，$n_{\min}(t)\le5\lceil t/32\rceil$ 的上界也撤回。

正确的算符等式是
$$\sigma\!\left(\sum_b I\otimes B_b\otimes I\right)
=\left\{\sum_b\lambda_b:\lambda_b\in\sigma(B_b)\right\},$$
即 Minkowski 和。真正的直和 $\bigoplus_bB_b$ 谱才是并集，但其作用空间是自然维数相加，不是 $5k$ 个量子比特的张量积空间。

[M36 §2](<36-inverse-spectrum-and-lipschitz.md>) 的半代数参数界、§3 的抛物线逐点插删界不依赖该错误，可以保留；其 §1 的结论不得再用于后继证明或对话，[M36](<36-inverse-spectrum-and-lipschitz.md>)的原文件保留作历史记录而不覆盖。

## 2. 低次布尔多项式的独立像至多 $2^d$

**定理.** 令 $n\ge d$。若多线性 $f:\{0,1\}^n\to\mathbb R$ 的总次数至多 $d$，且完整像集 $E=f(\{0,1\}^n)$ 在 $\mathbb Q$ 上线性无关，则 $|E|\le2^d$。反之，任意至多 $2^d$ 个实数都可成为某个至多 $d$ 次多线性函数的完整像集。

### 证明

对每条 $e\in E$，令 $F_e=f^{-1}(e)\subseteq\{0,1\}^n$ 并取其指示函数 $u_e$。若 $M$ 是所有至多 $d$ 次多线性单项式的 $0,1$ 评价矩阵，则 $f=Mc$，其中 M 的系数均在 $\mathbb Q$。函数向量也可以写为 $\sum_e e u_e$。

对任何有理行向量 $\ell$ 使 $\ell M=0$，有 $\ell(\sum_e e u_e)=\sum_e e(\ell u_e)=0$。有理系数 $\ell u_e$ 组成的有理组合若仍为零，因各 $e$ 在 $\mathbb Q$ 上线性无关，每个 $\ell u_e=0$。有理高斯消元生成的右、左零关系基足以覆盖全部实左零关系，所以同理每个 $\ell u_e=0$。故 $u_e$ 属于 $M$ 的实列空间，也就是 $F_e$ 的实多线性次数至多 $d$。

设整数 Möbius 系数为 $\alpha_S$，则
$$1_{F_e}(x)=\sum_{|S|\le d}\alpha_Sx_S,\qquad
\alpha_S=\sum_{T\subseteq S}(-1)^{|S\setminus T|}1_{F_e}(1_T)\in\mathbb Z.$$
以 $z_i=1-2x_i$ 代入 $x_i=(1-z_i)/2$。每个次数至多 $d$ 的单项式的 Fourier 展开分母至多 $2^d$，所以每个 Fourier 系数乘 $2^d$ 后是整数，特别是常数项：
$$2^d\widehat{1_{F_e}}(\varnothing)=2^d|F_e|/2^n\in\mathbb Z.$$
于是 $2^{n-d}\mid|F_e|$，从而非空纤维 $|F_e|\ge2^{n-d}$。纤维把立方体分划，立刻得 $t\le2^d$。

反向取至多 $2^d$ 种前 $d$ 位模式，给它们分配所给像值并用立方体插值即可，每项至多 $d$ 次，不再涉及其像值是否独立。因此常数 $2^d$ 对非空一般像集而言不能改进。

## 3. 对 5-局域对角实现的无条件反例

取 $d=5$。任何对角 5-局域 Hermitian 的对角值函数都是至多五次实多线性函数。若它所有像值在 $\mathbb Q$ 上线性无关，则不论 $n$ 多大，都至多 32 个不同值。

因此，任意 33 个代数无关实数构成无条件反例：它们不能作为任意位数对角 5-局域 Hermitian 的完整谱。这直接推翻 [M36](<36-inverse-spectrum-and-lipschitz.md>)所说的那些输入也能用给定块数实现的断言，而不仅是某个特殊权重选择困难。$n=5$ 的完整插值可达到 32，故 32 是确界。

这也说明旧构造的 $5\lceil t/32\rceil$ 分块法恰好跨过刚证明的上限时失败，不能用更多 padding 修复。

## 4. 保留的开放问题

非对角 5-局域系统有 $D(n)$ 个参数，其代数独立谱坐标仍受已有半代数计数限制，不受本文影响。受控根谱等机制也允许超过 32 个谱点。尚未证明或否定非对角的压缩精确实现 $n_{\min}(t)=O(t^{1/5}\operatorname{polylog}t)$。没有由此产生 $R_n,B_n$ 的新上下界，也没有给出一般提升压缩。

主问题全局界仍以 ([M19](<19-local-spectral-dimension.md>))为准。本文的用途是纠正逆向谱路线并给后续编码附加一个不可回避的分划条件。
