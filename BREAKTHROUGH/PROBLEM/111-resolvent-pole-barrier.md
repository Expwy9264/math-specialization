# M111｜谱自适应预解式特征的极点次数翻倍障碍

## 0. 结论与完整量词

固定整数 $t\ge3$ 和实谱 $E=\{a_1<\cdots<a_t\}$。令
$$f(x)=\prod_{i=1}^t(x-a_i),\qquad q_j(x)=(x-a_j)(x-a_{j+1})\quad(1\le j<t).$$
这里 $q_j$ 是抛物线二阶谱矩多边形的下边松弛函数；证明甚至不需要首尾上边。

固定整数 $K\ge1$ 和首一实多项式 $\Delta$，满足 $\deg\Delta=K$ 且 $\Delta(a_i)\ne0$ 对每个 $i$ 成立。定义
$$\mathcal R_K(\Delta)=\{P/\Delta:P\in\mathbb R[x],\ \deg P\le K\},$$
以及其真分式子空间
$$\mathcal R_K^-(\Delta)=\{P/\Delta:P\in\mathbb R[x],\ \deg P\le K-1\}.$$
极点和 $\Delta$ 都可以随实际谱 $E$ 任意选取，也不要求极点为实数；$\Delta$ 是实多项式即可。

**单边引理。** 若某一条 $q_j$ 在 $E$ 上是 $\mathcal R_K(\Delta)$ 中有限多个函数的平方和，则 $t\le2K+2$。这里不要求其他边有证书，不要求特征张满空间，也不要求任何统一矩关系。

**共同分母定理。** 若所有 $q_1,\ldots,q_{t-1}$ 都在 $E$ 上是同一个 $\mathcal R_K(\Delta)$ 中函数的平方和（每边的项数和 PSD Gram 均可不同且任意有限），则
$$\boxed{t\le2K.}$$

特别地：

1. 对互不相同的实极点 $r_1,\ldots,r_s\notin E$，部分分式恒等式给出
   $$V_s:=\operatorname{span}\{1/(x-r_\ell):1\le\ell\le s\}
   =\mathcal R_s^-\bigl(\prod_{\ell=1}^s(x-r_\ell)\bigr).$$
   因而共同 $s$ 极点 Cauchy/预解式空间若证明全部下边，必有 $t\le2s$，即 $s\ge\lceil t/2\rceil$。预解式的高阶极点及其差商也包含在相同总极点次数的真分式空间中。
2. 对 $V_s^+=V_s\oplus\operatorname{span}\{1\}=\mathcal R_s(\Delta)$，维数为 $s+1$，故全部下边证书要求 $s\ge\lceil t/2\rceil$，也就是 $\dim V_s^+\ge\lceil t/2\rceil+1$。
3. 若 rank-one 顶点写成 $U_i=v(a_i)v(a_i)^T$，其中 $v$ 的坐标属于上述 $V_s$（或 $V_s^+$），并且每条边有实对称 PSD $W_j$ 使 $q_j(a_i)=v(a_i)^TW_jv(a_i)$，则同一阶数下界成立。额外的闭 Gram 条件、辅助变量选取和 Slater 条件只会增加限制，不能绕过该障碍。

这排除了用低维共同预解式/Loewner 特征空间获得 $o(t)$ 阶，更谈不上优于 M15 的 $O(t^{1/3})$。它不是任意实函数空间或任意 LMI 的下界；特别是不覆盖逐顶点任意正权 $\sqrt{h_i}$ 缩放后的非有理函数空间，也不覆盖高秩顶点因子。没有构造新铅笔，$R_n,B_n$ 的区间均不改变。

## 1. 清分母后的全局非负多项式

固定一个证书空间 $\mathcal R_K(\Delta)$。取其多项式分子基 $1,x,\ldots,x^K$，写 $N(x)=(1,x,\ldots,x^K)^T$。若某个 $q_j$ 是有限平方和，则存在实对称 $W_j\succeq0$ 使
$$q_j(a_i)=\frac{N(a_i)^TW_jN(a_i)}{\Delta(a_i)^2}\qquad(1\le i\le t).$$
定义
$$S_j(x)=N(x)^TW_jN(x).$$
则 $S_j$ 是多项式，$\deg S_j\le2K$，且 $S_j(x)\ge0$ 对所有实 $x$ 成立。再定义
$$R_j(x)=\Delta(x)^2q_j(x)-S_j(x).$$
由谱点上的证书恒等式，$R_j(a_i)=0$ 对所有 $i$ 成立。因为 $\deg S_j\le2K$ 而 $\Delta^2q_j$ 是次数恰为 $2K+2$ 的首一多项式，
$$\deg R_j\le2K+2,\qquad R_j\text{ 的首项系数为 }1.$$

固定 $j$，写 $a=a_j,b=a_{j+1}$，并分解
$$f=q_jp_j,\qquad p_j(x)=\prod_{k\ne j,j+1}(x-a_k).$$
在两个端点 $\alpha\in\{a,b\}$，证书给出 $S_j(\alpha)=0$。全局非负性继而给出 $S_j'(\alpha)=0$。因此在端点
$$R_j'(\alpha)=\Delta(\alpha)^2q_j'(\alpha).\tag{1}$$

以下只使用上述事实，分别排除 $t>2K$ 的三种次数位置。

## 2. 情形 $t\ge2K+3$：单边即可排除

此时 $R_j$ 有 $t$ 个不同实根，而 $\deg R_j\le2K+2<t$，故 $R_j\equiv0$，即
$$S_j(x)=\Delta(x)^2q_j(x).$$
在开区间 $(a,b)$ 内 $q_j<0$。取其中一点 $x$ 避开 $\Delta$ 的有限个零点，就有 $\Delta(x)^2q_j(x)<0$，与 $S_j(x)\ge0$ 矛盾。这证明单边引理。

## 3. 情形 $t=2K+2$：相邻边的次首项不能同时匹配

现在 $t$ 为偶数。由于 $R_j$ 与 $f$ 都是次数 $t=2K+2$ 的首一多项式，且 $f\mid R_j$，必有 $R_j=f$。于是
$$S_j=q_j(\Delta^2-p_j).\tag{2}$$
令 $\delta=[x^{K-1}]\Delta$，并记
$$P_{1,j}=\sum_{k\ne j,j+1}a_k=\sum_{k=1}^ta_k-a_j-a_{j+1}.$$
在 (2) 中，$\Delta^2-p_j$ 的次数 $2K$ 首项已经抵消。直接比较系数得
$$[x^{2K+1}]S_j=2\delta+P_{1,j}.$$
但 $\deg S_j\le2K$，故
$$P_{1,j}=-2\delta\qquad(1\le j<t).\tag{3}$$
然而 $t\ge3$ 时前两条下边给出
$$P_{1,1}-P_{1,2}=a_3-a_1>0,$$
与 (3) 矛盾。因此共同分母次数 $K$ 不能达到这个边界。

## 4. 情形 $t=2K+1$：端点导数与 Lagrange 首项恒等式不相容

现在 $t$ 为奇数。因为 $R_j$ 是次数 $t+1=2K+2$ 的首一多项式且被 $f$ 整除，存在实数 $c_j$ 使
$$R_j=(x+c_j)f=(x+c_j)q_jp_j.$$
令 $h=\Delta^2$。由 (1)，在端点 $\alpha\in\{a,b\}$ 有
$$\Delta(\alpha)^2q_j'(\alpha)=(\alpha+c_j)f'(\alpha)
=(\alpha+c_j)q_j'(\alpha)p_j(\alpha).$$
由于 $q_j'(\alpha)\ne0$，
$$h(\alpha)=(\alpha+c_j)p_j(\alpha).\tag{4}$$
定义与边无关的数
$$z_i=\frac{h(a_i)}{f'(a_i)}\qquad(1\le i\le t).$$
注意 $f'(\alpha)=q_j'(\alpha)p_j(\alpha)$。用 (4) 在 $a,b$ 两端代入，并利用 $q_j'(a)=a-b$、$q_j'(b)=b-a$，得到
$$z_j+z_{j+1}
=\frac{a+c_j}{a-b}+\frac{b+c_j}{b-a}=1.$$
这对所有 $j=1,\ldots,t-1$ 成立，所以 $z_{i+1}=1-z_i$。

另一方面，$h=\Delta^2$ 是次数 $2K=t-1$ 的首一多项式。Lagrange 插值的首项系数恒等式给出
$$\sum_{i=1}^tz_i=\sum_{i=1}^t\frac{h(a_i)}{f'(a_i)}=1.\tag{5}$$
把 $t=2K+1$ 个交替为 $z_1,1-z_1$ 的项相加，得到 $\sum_i z_i=K+z_1$，故
$$z_1=1-K\le0.$$
但 $t$ 为奇数时 $f'(a_1)=\prod_{i=2}^t(a_1-a_i)>0$，且 $h(a_1)=\Delta(a_1)^2>0$，故 $z_1>0$，矛盾。

三种情形合并即得 $t\le2K$。$\square$

## 5. 与已关闭路线的区别及范围

- 论证没有预设首段幂矩、正交/Newton 基、汇合关系或统一 $\deg R\le D$ 特征空间。每边的 $W_j$ 只须对该边实际 SOS 因子成立；单边引理甚至完全不使用其他边。
- M10 §3 的一般有理顶点曲线次数障碍在本模型只对应逐边的 $2K+2$ 界。本文新增的内容是共同分母下 $2K+2$、$2K+1$ 两个边界的跨边刚性，把全下边证书的共同极点预算压到 $t\le2K$。
- 极点、分子和分母均可逐谱选择，$\Delta$ 不必分裂，所以这不是实简单极点模型的特例，也不是把有理分母统一吸收回某个多项式矩核。
- 共同分母定理在两个边界使用了不同下边之间的比较；这正是它比逐边次数界再低二阶的原因。
- 结论只针对共同有理 rank-one 特征曲线。M15 的高秩顶点、M96/M104 的任意谱上函数空间，以及任意实 PSD 提升均不在本定理量词内。不能把它解释为一般 $\Omega(t)$ 下界。

## 6. 可运行核验

同目录 `verify-resolvent-pole-barrier.py` 使用 SymPy 精确核验：

1. Cauchy 部分分式分子张成全部相应次数多项式，从而核对 $V_s=\mathcal R_s^-(\Delta)$；
2. 对多组非等距有理谱和首一分母，核对 $R$ 的次数/首项、端点导数公式；
3. 在 $t=2K+2$ 逐项核对次首项公式及 $P_{1,1}-P_{1,2}=a_3-a_1$；
4. 在 $t=2K+1$ 核对 $z_j+z_{j+1}=1$、Lagrange 首项和为 $1$、交错和为 $K+z_1$ 以及 $f'(a_1)>0$；
5. 在 $t\ge2K+3$ 显式找到间隙内非极点并核对符号矛盾。

运行：
```bash
python3 verify-resolvent-pole-barrier.py
```
脚本只是对证明中的代数恒等式作独立有限实例核验；上述第 1–4 节是全部 $t,K$ 的完整证明。
