# M80｜高秩入射分摊：多边形普适顶点指数的 $1/2\to3/8$ 改进

## 0. 结论与边界

本文给出一个针对**任意满维凸多边形、任意固定实对称 PSD 松弛因子分解**的有限顶点上界。它不假设因子秩有界，不假设提升 Slater，不限辅助变量数，也不使用谱参数的超越次数。方法只用两块已严格表述的输入：高秩顶点—入射边秩互补，以及四次罚函数的代数临界点计数。

置
$$
C(s,k):=\prod_{j=s-k+1}^{s}\frac{3^j+1}{2}-1
\quad(1\le k\le s-2),\qquad C(s,0):=0. \tag{1}
$$

**定理 A（高秩阈值分割）**. 若一个 $N$ 边形有阶 $s\ge3$ 的实对称 PSD 松弛因子分解，则
$$
\boxed{\qquad N\le
\min_{0\le k\le s-2}\Bigl(C(s,k)+C(s,s-k-2)\Bigr).\qquad} \tag{2}
$$

取 $k=0$ 就恢复 Bhardwaj 的普适界 $N\le C(s,s-2)$，故 (2) 在全部整数参数上都不弱于该界。

**定理 B（平衡后的指数）**. 特别地，在 (2) 中取
$$k=\left\lfloor\frac{s-2}{2}\right\rfloor,\qquad \ell=s-2-k$$
得到
$$
\boxed{\qquad
\log_2(N+1)\le \frac38(\log_2 3)s^2+O(s).
\qquad} \tag{3}
$$
等价地，随 $N\to\infty$，任意这样的矩阵阶满足
$$
\boxed{\qquad
s\ge\left(\sqrt{\frac{8}{3\log_2 3}}-o(1)\right)\sqrt{\log_2 N}
=(1.297104\ldots-o(1))\sqrt{\log_2 N}.
\qquad} \tag{4}
$$
原有普适界给的是常数 $\sqrt{2/\log_2 3}=1.123325\ldots$。指数中 $s^2$ 的系数由 $0.792481\ldots=(\log_2 3)/2$ 降为 $0.594360\ldots=3(\log_2 3)/8$。

这只是严格限量的新下界：$\sqrt{\log N}$ 的增长阶没有改变，Bhardwaj 提出的“多边形是否至少有 $\Omega(\log N)$ 阶”仍未解决。对抛物线谱 $P_E$ 虽然同样适用，但由 $N\le2^n$ 只得到 $s=\Omega(\sqrt n)$，弱于现有 $R_n\ge cn^{5/4}$，所以**不改变 $R_n,B_n$ 的渐近区间**。

## 1. 使用的两条原文结果及其准确量词

以下将任意阶 $s$ 的松弛分解写为
$$
\ell_e(v)=\langle U_v,W_e\rangle,
\qquad U_v,W_e\in\mathbb S_+^s, \tag{5}
$$
其中 $v$ 遍历顶点、$e$ 遍历边，$\ell_e$ 是边松弛。所有因子都非零。记 $b_v=\operatorname{rk}U_v$、$a_e=\operatorname{rk}W_e$。

**引理 1（代数临界值计数）**. 在任意固定分解 (5) 中，对每个 $1\le k\le s-2$，秩不超过 $k$ 的顶点因子数不超过 $C(s,k)$。对极体应用同一结论可得：秩不超过 $k$ 的边因子数也不超过 $C(s,k)$。

这是 A. Bhardwaj, [*Rank-sensitive vertex bounds for semidefinite lifts*, v2, Theorem 1.1](https://arxiv.org/html/2610.04498v2#S1.Thmtheorem1) 的原结论。其证明取秩至多 $k$ 矩阵的三角 Gram 坐标，以仿射松弛方程的平方和作四次罚函数；球面临界点经缩放满足 $\nabla p(x)=x$，再用 Bézout、独立列号变号和 Burnside 引理计数。原文 §3.2–3.3 给出完整证明，并对约化积及其零因子作了处理。极体版本来自同一原文 Lemma 2.2 的“极体不增大 PSD 阶、松弛矩阵转置只差正行列缩放”，见 §4.4 首段。这里不引用原文更高维度的维数项，只使用其实对称、任意固定分解的形式。

**引理 2（入射秩互补）**. 二维时有
$$
a_e\le s-2,\qquad b_v\le s-2, \tag{6}
$$
并且若 $v$ 是 $e$ 的端点，则
$$
a_e+b_v\le s-1. \tag{7}
$$
这是同一原文 Proposition 2.3 在 $d=2$ 的精确特化。其证明把 $e$ 的两个端点因子压到 $\ker W_e$ 上，再对一维边应用顶点秩界；转置给出另一侧。没有要求 $U_v$ 或 $W_e$ 秩一，也没有选择另外的因子。

此外，将原点移到多边形内部后，极体的一支同阶因子分解只是把 (5) 转置并作正行列缩放，故顶点和边的因子秩互换。这就是引理 1 后半句的全部所需操作。

## 2. 定理 A 的完整证明

固定 $0\le k\le s-2$，写
$$
\ell:=s-k-2.
$$
注意 $\ell\ge0$，且 $k+\ell=s-2$。分解顶点集为
$$
\mathcal L:=\{v:b_v\le k\},\qquad
\mathcal H:=\{v:b_v>k\}.
$$
由引理 1（$k=0$ 时 $\mathcal L$ 为空）立即得到
$$
|\mathcal L|\le C(s,k). \tag{8}
$$

若 $\mathcal H\ne\varnothing$，则 $k\le s-3$。任取 $v\in\mathcal H$，有 $b_v\ge k+1$。它的两条入射边 $e$ 由 (7) 必须满足
$$
a_e\le s-1-b_v\le s-k-2=\ell. \tag{9}
$$
记 $\mathcal E_\ell$ 为秩至多 $\ell$ 的边集合。于是 $\mathcal H$ 的全部入射边都在 $\mathcal E_\ell$ 中。计算 $\mathcal H$ 与 $\mathcal E_\ell$ 的端点入射关系数：每个高秩顶点恰贡献两次，而每条边至多有两个端点，故至多贡献两次，得到
$$
2|\mathcal H|\le2|\mathcal E_\ell|,
\qquad\text{即}\qquad
|\mathcal H|\le|\mathcal E_\ell|. \tag{10}
$$
当 $\ell=0$ 时 $\mathcal E_\ell$ 为空，因而 $\mathcal H$ 也为空；当 $\ell\ge1$ 时由引理 1 的极体版本，
$$
|\mathcal E_\ell|\le C(s,\ell). \tag{11}
$$
合并 (8)、(10)、(11) 得
$$
N=|\mathcal L|+|\mathcal H|
\le C(s,k)+C(s,\ell).
$$
$k=0$ 时 (8) 给 $|\mathcal L|=0$，$\ell=s-2$，(10) 已包含所有 $N$ 个顶点；$k=s-2$ 时 (6) 给 $\mathcal H=\varnothing$，而 $C(s,0)=0$。因此两个端点也无需另加假设。对全部 $k$ 取最小值即得 (2)。

关键量词是 $\mathcal E_\ell$ 在原分解内计数，不是另选一个低边秩代表；(10) 使用同一分解中每个高秩顶点的两条真实入射边。因此没有把“存在另一支提升”误用于当前提升。

## 3. 定理 B 的次数核算

写
$$
M(s,k):=sk-\frac{k(k-1)}2
=\sum_{j=s-k+1}^{s}j. \tag{12}
$$
由 (1)，
$$
\log_3(C(s,k)+1)
=M(s,k)-k\log_3 2
+\sum_{j=s-k+1}^{s}\log_3(1+3^{-j})
\le M(s,k)+H, \tag{13}
$$
其中
$$
H:=\sum_{j=3}^{\infty}\log_3(1+3^{-j})<\infty.
$$

取 $k=\lfloor(s-2)/2\rfloor$，$\ell=s-2-k$，并令 $x=k/s=1/2+O(1/s)$。直接展开 (12) 得
$$
M(s,k)=\left(x-\frac{x^2}{2}\right)s^2+O(s)
=\frac38s^2+O(s), \tag{14}
$$
而 $\ell/s=1-x+O(1/s)$，故
$$
\begin{aligned}
M(s,\ell)
&=\left((1-x)-\frac{(1-x)^2}{2}\right)s^2+O(s)\\
&=\left(\frac12-\frac{x^2}{2}\right)s^2+O(s)
=\frac38s^2+O(s).
\end{aligned} \tag{15}
$$
另一方面，
$$
N+1\le C(s,k)+C(s,\ell)+1
\le2\max\{C(s,k)+1,C(s,\ell)+1\}.
$$
取以 3 为底的对数并代入 (13)–(15)，得到
$$
\log_3(N+1)\le\frac38s^2+O(s)+H+\log_3 2.
$$
乘以 $\log_2 3$ 即得 (3)。当 $N\to\infty$ 时任意固定 $s$ 的有限上界迫使 $s\to\infty$；同时 $\log_2(N+1)=\log_2 N+o(1)$，对二次不等式取主项就得到 (4)。

## 4. 精确数值核验和与小子类的区分

随附 `verify-threshold-splitting.py` 只做大整数算术，检查 $3\le s\le30$、全部 $0\le k\le s-2$ 的以下事项：

* (2) 的右端逐 $k$ 不超过旧界 $C(s,s-2)$；
* 阈值 $\ell=s-k-2$ 总落在允许区间；
* (12) 的求和恒等式；
* 本文平衡选择确实算得脚本输出的 `balanced` 值。

例如输出为
$$
\begin{array}{c|r|r}
s&\text{旧 }C(s,s-2)&\min_k(C(s,k)+C(s,s-k-2))\\ \hline
3&13&13\\
4&573&80\\
5&70027&5122\\
6&25560219&89058.
\end{array}
$$
$ s=3$ 无高秩阈值可省，$s=4$ 已有原文更强的十二顶点定理，所以本文不声称这些小子类最优，也不以它们作为渐近证据。新内容是 (2) 对所有 $s$ 的阈值分割及 (3) 的指数主项。

## 5. 为什么这不是主问题的新渐近下界

定理 A 对任意多边形成立，所以自然覆盖全部
$$
P_E=\operatorname{conv}\{(a,a^2):a\in E\},
$$
包括局部 Hamiltonian 的谱矩多边形。它只是从**边界的真实秩互补**改变已有代数临界计数的收费方式，并没有把输入局域性、谱数值、谱分裂域或共同函数坐标变成额外约束。故对 $N=2^n$ 所得的 $\sqrt n$ 阶界仍远弱于已有 $n^{5/4}$。

若要把这一接口用于 $R_n$，首个尚未解决的量词是：在同一固定分解中，是否存在比 (7) 更强的、跨多条边的全局互补约束，使 (2) 中两个阈值能同时取成 $o(s)$ 或者使 $M(s,k)$ 的主项继续下降。单个顶点的 (7) 和原文逐阈值临界点计数已经用毕；直接把 (3) 写成 $\log N=O(s)$ 会把未证明的全局量词补入。

**比较基准补充。** 这里所谓“改进原有普适界”专指相对 Bhardwaj 原文用同一类计数得到的 $1.123325\ldots$ 常数。仓库 M4 定理 1 已给出 $\log_2N\le s(s+1)/2$，其渐近常数 $\sqrt2=1.414214\ldots$ 更强；FSD 的 $\log_2N\le s^2$ 则较弱。故 M80 提供的是 Bhardwaj 计数体系内的精确阈值改进，并不改写目前已知最好的统一 $\sqrt{\log N}$ 型系数。比较时也不能删去 (3) 的 $O(s)$ 项而推出有限阶强弱。详见 [M84 §8](<84-literature-quantifier-audit.md>)。
