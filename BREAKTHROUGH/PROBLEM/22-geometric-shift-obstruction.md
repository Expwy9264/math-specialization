# M22｜几何谱的双曲倍增与无限平移障碍

## 结论和量词

固定 $r>1$、整数 $t\ge3$，令 $E_r=\{1,r,\ldots,r^{t-1}\}$。本文证明两件事：其下边松弛矩阵经正行列缩放后有 Toeplitz 形式；所用双曲倍增方案的每一个基函数平方根都具有无限维双向平移张成空间。因此这条**无限平稳平移证书路线**不能产生有限维公共空间。

这不是一般 LMI 下界，也不是几何谱的新提升上界；不排除有限 $t$ 的非平稳空间、不同的基底恒等式或任意实对称提升。也不主张任意几何谱可由 5 局部矩阵实现。

## 1. Toeplitz 松弛和双曲递推

对第 $j$ 条下边，顶点 $a_i=r^i$ 的松弛为
$$S_{ij}=(r^i-r^j)(r^i-r^{j+1}).$$
将第 $i$ 行除以 $r^i$、第 $j$ 列除以 $r^j$，得
$$\widetilde S_{ij}=g_r(i-j),\qquad
 g_r(d)=(r^d-1)(1-r^{1-d})=r^d+r^{1-d}-1-r. \tag{1}$$
正缩放保持 PSD 因子分解的矩阵阶和左因子跨度。首尾上边不在这一 Toeplitz 形式内；本文没有处理它。

写 $r=e^{2\eta}$，$\eta>0$，则
$$g_r(d)=4e^\eta\sinh(d\eta)\sinh((d-1)\eta)
=2e^\eta\bigl(\cosh((2d-1)\eta)-\cosh\eta\bigr). \tag{2}$$
故 $g_r(d)=0$ 恰在 $d=0,1$，而在其余实 $d$ 上严格为正。

再对 $\alpha>0$、非负整数 $k$ 定义
$$F_k^\alpha(\theta)=\cosh(2^k\theta)-\cosh(2^k\alpha).$$
由 $\cosh(2x)=2\cosh^2x-1$ 直接得到正系数递推
$$F_{k+1}^\alpha=2(F_k^\alpha)^2
+4\cosh(2^k\alpha)F_k^\alpha. \tag{3}$$

若有限实集 $\Omega$ 上 $F_0^\alpha\ge0$，令
$$W_n=\operatorname{span}\{\sqrt{F_0^\alpha},F_0^\alpha,F_1^\alpha,\ldots,F_{n-1}^\alpha\},$$
则 $\dim W_n\le n+1$，且 $F_0^\alpha,\ldots,F_n^\alpha$ 都在 $\Omega$ 上非负并可写成 $W_n$ 中有限个函数的平方和。事实上 $|	heta|\ge|\alpha|$ 蕴含 $F_k^\alpha(\theta)\ge0$；(3) 的右端两项分别是 $(\sqrt2F_k^\alpha)^2$ 和 $(2\sqrt{\cosh(2^k\alpha)F_k^\alpha})^2$，归纳即得。

对第 $j$ 列取 $\alpha=\eta/2^n$、$\theta=(2(i-j)-1)\alpha$。因为 $2^n\theta=(2(i-j)-1)\eta$、(2) 及 (3) 给该列一个至多 $n+1$ 维的平移轨道平方证书，通常取 $n=\lceil\log_2t\rceil$。这里非平凡的是平移结构，而不是单列非负向量一向可写成一个平方。除基函数平方根外，轨道中各函数都只是三个指数函数的线性组合；障碍恰在这些平方根。

## 2. 有限指数多项式的渐近消元

称有限和
$$E(n)=\sum_{\ell=1}^L p_\ell(n)\lambda_\ell^n$$
为指数多项式，其中 $\lambda_\ell$ 为互异非零复数、$p_\ell$ 为非零复多项式。以下消元引理是主定理的核心；只对一个有限指数多项式反复消项，不对未知序列假设它满足递推。

**引理 A.** 设 $\rho>0,R>1$，$H(x)=\sum_{m\ge M}c_mx^m$ 在零点解析且首个系数 $c_M\ne0$。若对所有充分大的整数 $n$ 有
$$E(n)=\rho^nH(R^{-n}), \tag{4}$$
则 $E(n)$ 必含项 $c_M(\rho/R^M)^n$。消去这项后，对一个新的解析函数 $H(x)-c_Mx^M$ 仍有同样的恒等式。

**证明.** 将 (4) 除以 $\rho^nR^{-Mn}$。右端趋于 $c_M$，左端仍是有限指数多项式，只是各根变为 $\mu_\ell=\lambda_\ellR^M/\rho$。先比较最大的 $|\mu_\ell|$。若它大于 1，按该模及最大多项式次数归一化，较小项趋于 0，余下是频率互异的非零三角多项式。若它也趋于 0，对每个频率作普通平均将迫使所有系数为 0，矛盾。因此左端不能随 $n$ 趋于 0；这与归一化后的右端矛盾。同理，最大模必须等于 1，而且该模上的最大多项式次数必须为 0，否则再次归一化并用同一平均论证仍与右端有界收敛矛盾。

较小模的项趋于 0，留下有限三角多项式 $T(n)=\sum_l a_le^{\mathrm i\theta_ln}$，频率互异。因为 $T(n)\to c_M$，对固定频率作平均得
$$a_l=\lim_{N\to\infty}N^{-1}\sum_{n=1}^NT(n)e^{-\mathrm i	heta_ln}.$$
若 $\theta_l$ 非零模 $2\pi$，右端用有界几何级数得 0。因此所有非零频率项消失。剩下的根 $\mu=1$ 给出唯一常数极限 $c_M$，即原序列中有且只有所需的主项 $c_M(\rho/R^M)^n$。消元后的断言立即成立。证毕。

## 3. 基函数平方根具有无限双向平移跨度

**定理 B.** 对每个 $\alpha>0$，函数列
$$u_\alpha(d)=\sqrt{\cosh((2d-1)\alpha)-\cosh\alpha}\qquad(d\in\mathbb Z)$$
满足
$$\boxed{\dim_\mathbb R\operatorname{span}\{d\mapsto u_\alpha(d+j):j\in\mathbb Z\}=\infty.}$$

**证明.** 反设该双向平移空间 $V$ 有限维。左、右平移都在 $V$ 上定义且互逆。对左平移用 Cayley–Hamilton，得到一个非平凡常系数递推。解此递推后，$u_\alpha(n)$ 在 $n\ge2$ 上就是一个指数多项式 $E(n)$。

令 $R=e^{2\alpha}>1$、$\rho=\sqrt R$。由 (2) 有正常数 $C$ 使
$$u_\alpha(n)=C h_R(n),\qquad h_R(n)=\sqrt{R^n+R^{1-n}-1-R}.$$
常数伸缩不改变指数多项式性，故可改设 $E(n)=h_R(n)$。当 $n\ge2$ 时，令 $x=R^{-n}$，则 $0<x<1/R$，且
$$h_R(n)=\rho^n\sqrt{(1-x)(1-Rx)}=\rho^nH(x), \tag{5}$$
其中
$$H(x)=\sqrt{(1-x)(1-Rx)}=\sum_{m\ge0}c_mx^m \tag{6}$$
是在零点取 $H(0)=1$ 的实解析支，级数在 $|x|<1/R$ 绝对收敛。

$H$ 有无穷多个非零 Taylor 系数。否则它是多项式 $P$，而 $P(x)^2=(1-x)(1-Rx)$ 右端在 $x=1$ 有单重零点；实系数多项式的平方不可能有奇数重零点。

可是，从 $E(n)$ 开始反复应用引理 A。第一次消去 $c_0\rho^n$，以后每次都精确消去一个尚未消去的非零 Taylor 项，形式为 $c_m(\rho/R^m)^n$。有限指数多项式的项数有限，故有限步后左侧成为零，而右侧仍有非零 Taylor 系数，矛盾。所以 $u_\alpha$ 不能是指数多项式，$V$ 不可能有限维。证毕。

## 4. 精确的方法边界

因此，对 (3) 的每一个基尺度 $\alpha=\eta/2^n$，所需基函数平方根本身就具有无限双向平移跨度，不能将它们放入有限维、双向平移不变的函数空间。周期正余弦情形可在有限样本上靠最高频率恒零来结束这个根项负担；双曲几何轨道没有这种周期性。

完整的新构造必须另找有限公共空间的基恒等式，或绕过这一平方根起点，并另行处理首尾上边。定理 B 不排除这些方案，更不是 $s(E_r)$ 的增长下界。

## 5. 周期构造的文献定位

周期比较所用原文是 H. Fawzi、J. Saunderson、P. A. Parrilo，[*Equivariant semidefinite lifts of regular polygons*，Proposition 8 与 §3.1](https://arxiv.org/html/1409.4379v1#S3.SS1)。本文的双曲恒等式、引理 A 和定理 B 均独立写出并证明，没有从该文推断几何谱的 LMI 尺寸。
