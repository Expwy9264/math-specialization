# M31｜置换与 $SU(2)$ 对称性的不同谱尺寸后果

## 1. 全局置换对称排除为极值候选

令 $n\ge1$。Schur–Weyl 分解为
$$(\mathbb C^2)^{\otimes n}\cong
\bigoplus_{k=0}^{\lfloor n/2\rfloor}
 \mathbb S_{(n-k,k)}\mathbb C^2\otimes[n-k,k],$$
且 $\dim\mathbb S_{(n-k,k)}\mathbb C^2=n-2k+1$。若 $n$ 位 Hermitian $H$ 与所有张量因子的置换 $S_n$ 交换，则 Schur 引理给
$$H=\bigoplus_{k=0}^{\lfloor n/2\rfloor}I_{[n-k,k]}\otimes A_k,$$
其中 $A_k$ 是至多 $n-2k+1$ 阶的 Hermitian 块。注意 $H$ 本身不必具有低局域度；以下给定的是对称输入类，局域度只是可附加的题设条件。

不同谱点的并集至多为
$$\boxed{t(H):=|\sigma(H)|\le\sum_{k=0}^{\lfloor n/2\rfloor}(n-2k+1)
=\left\lfloor\frac{(n+2)^2}{4}\right\rfloor.} \tag{1}$$
因为 $n=2m$ 时和为 $(m+1)^2$，而 $n=2m+1$ 时为 $(m+1)(m+2)$。

由 [M15](<15-cubic-root-lift.md>)的任意 $t$ 谱点立方根阶提升及 [M8](<08-local-algebraic-rank.md>)的对角提升界，可取
$$s(\sigma(H))=O(t^{1/3})=O(n^{2/3}),$$
并另取矩阵阶和辅助数均为 $O(t^{1/2})=O(n)$。因此在充分大 $n$ 上，所有 $S_n$ 对称输入都不能达到当前全局下界的尺度 $R_n\ge c_0n^{5/4}$、$B_n\ge c_1n^{5/3}$，不能是坏的最坏候选。这里并没有构造非对称 5-局域谱的压缩。

## 2. $SU(2)$ 对称不减少表示重数空间

将 (1) 换成 $SU(2)$ 逐张量因子同时作用时，等价的 Schur–Weyl 形式给其交换子为 $\mathbb C[S_n]$ 在希尔伯特空间上的像。因此 $SU(2)$ 不变块只能写成
$$H=\bigoplus_{k=0}^{\lfloor n/2\rfloor}
 I_{\mathbb S_{(n-k,k)}\mathbb C^2}\otimes B_k,$$
其中 $B_k$ 作用于 Specht 模 $[n-k,k]$。这些重数空间维数为
$$f^{(n-k,k)}=\frac{n-2k+1}{n-k+1}\binom nk,$$
并且
$$\sum_{k=0}^{\lfloor n/2\rfloor}f^{(n-k,k)}
=\binom{n}{\lfloor n/2\rfloor}.$$
于是
$$\max_k f^{(n-k,k)}
\ge\frac1{\lfloor n/2\rfloor+1}\binom{n}{\lfloor n/2\rfloor}
\ge c\,2^n/n^{3/2},$$
对一个绝对正常数 $c$ 成立。这里用的是 Schur–Weyl 的复线性分解，$SU(2)$ 与 $U(2)$ 的群代数在这一表示中有相同交换子；不是把 $SU(2)$ 直接替换成一般线性群的不变子空间。

所以 $SU(2)$ 对称并不提供多项式数目的独立小控制块。它也不自动给同样多的不同谱点；实际不同根仍可很少。这里否定的只是类似 (1) 的块维数压缩，而不是为 $SU(2)$ 对称输入另证一个最小阶下界。

## 3. 分裂乘积对称也不能给出一般压缩

若 $n=n_1+\cdots+n_r$ 且 $H$ 与 $S_{n_1}\times\cdots\times S_{n_r}$ 交换，各因子的中央化子分解作张量积，得到
$$t(H)\le\prod_{a=1}^r\left\lfloor\frac{(n_a+2)^2}{4}\right\rfloor. \tag{2}$$
当每个 $n_a$ 有界而 $r\asymp n$ 时，这个乘积上界已指数增长；也不再排除候选具有指数多谱点。故只有单一全局置换对称给出 (1) 的多项式不同值数估计。

## 4. 对核心问题的边界

这一分类把寻找极端输入的主要范围进一步限制在非全局置换对称族内；同时表明不能只把“对称”换成 $SU(2)$ 或分裂乘积对称以继续压缩。全局未证问题仍是非对称 5-局域谱的系统提升构造或一般下界。

## 附：奇偶计数核验

(1) 的右侧不写奇偶时也直接由奇数列求和得到；对所有 $n\ge1$ 与 $\lfloor(n+2)^2/4\rfloor$ 一致。Specht 维数和恒等式是标准表格计数，无需把重数维数误作同位角动量块维数 $n-2k+1$ 的两倍或换成中心二项式系数本身。
