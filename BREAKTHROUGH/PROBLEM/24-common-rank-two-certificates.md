# M24｜任意有限谱的公共秩二平方证书

## 结果

令 $E=\{a_1<\cdots<a_t\}$，$t\ge4$，记
$$p_E(z)=\prod_{k=1}^t(z-a_k),\qquad c_i=|p_E'(a_i)|^{-1/2}.$$
在函数空间 $\mathbb R^E$ 中定义
$$V=\left\{f:\sum_{i=1}^tc_i f(a_i)=0\right\},\qquad\dim V=t-1.$$
则 [M10](<10-moment-reductions.md>)中用于谱矩多边形的每个相邻下边
$$q_j(z)=(z-a_j)(z-a_{j+1})\quad(j<t),$$
以及首尾上边 $q_t(z)=(z-a_1)(a_t-z)$，限制于 $E$ 后都可以写成 $V$ 中**至多两个**函数的平方和。同一个 $V$ 同时服务全部 $t$ 条边，因此
$$\boxed{b(E)\le t-1,\qquad s(E)\le b(E)\le t-1.} \tag{1}$$
这里 $s(E)$ 允许任意实系数、任意辅助变量。该线性上界不改进 [M15](<15-cubic-root-lift.md>)的 $O(t^{1/3})$；新内容是与边无关的公共超平面以及每个证书至多两个平方项。不能由 (1) 推出辅助变量数为 $t-4$：外积 PSD 因子的张成维数可以大于 $t-1$。

结合 [M3 §4](<03-spectral-moments.md>)的小阶下界，仍得到 $t=3,4$ 时 $s(E)=b(E)=3$，$t=5$ 时 $s(E)=b(E)=4$。这是与已有分类的一致性核验，不单独宣称新的小阶结果。

## 1. 拉格朗日权重的平面闭合引理

先证明一个纯组合引理。任取 $x_1<\cdots<x_r$，$r\ge2$，写
$$p_T(z)=\prod_{k=1}^r(z-x_k),\qquad
 \beta_i=\frac1{p_T'(x_i)},\qquad w_i=|\beta_i|^{1/2}.$$
由常数多项式的拉格朗日插值，
$$\sum_{i=1}^r\beta_i=0. \tag{2}$$
若 $w_m$ 最大且 $w_m>\sum_{i\ne m}w_i$，则
$$w_m^2>w_m\sum_{i\ne m}w_i\ge\sum_{i\ne m}w_i^2.$$
另一方面，$|\beta_m|=|\sum_{i\ne m}\beta_i|\le\sum_{i\ne m}|\beta_i|$，恰为相反不等式。因此
$$\max_iw_i\le\sum_{k\ne i}w_k. \tag{3}$$

平面上因而存在单位向量 $u_1,\ldots,u_r$ 使
$$\sum_{i=1}^rw_i u_i=0. \tag{4}$$
这正是平面多边形各边长度能闭合的充要条件。也可直接归并：$r=2$ 时两边反向；$r=3$ 用三角形不等式；$r\ge4$ 时将最小两边 $w_1,w_2$ 合成长度
$$\rho=\max\{w_2-w_1,\ 2w_r-w_3-\cdots-w_r,\ 0\}$$
的一边。其处于 $|w_2-w_1|$ 与 $w_1+w_2$ 之间，新长度列仍满足多边形不等式；$\rho=0$ 时最小两边直接反向消去，归纳即得 (4)。共线配置也允许。

## 2. 同一个超平面中的秩二 Gram 因子

固定任一条边 $q$，其在 $E$ 中恰有两个零点，构成集合 $Z$。写 $T=E\setminus Z=\{x_1<\cdots<x_r\}$，其中 $r=t-2\ge2$。在 $x_i\in T$ 上 $q(x_i)>0$，而且无论 $q$ 是下边还是首尾上边，都有
$$|p_E'(x_i)|=q(x_i)|p_T'(x_i)|,$$
因而
$$w_i=c_i\sqrt{q(x_i)}=|p_T'(x_i)|^{-1/2}. \tag{5}$$
首尾边中出现的负号已被绝对值消去。由 (4) 选择单位向量 $u_i$。令
$$D=\operatorname{diag}(\sqrt{q(x_i)}),\qquad
K_{ik}=u_i\cdot u_k,\qquad H=DKD.$$
则 $H$ 是实 PSD，$\operatorname{rank}H\le2$，且 $H_{ii}=q(x_i)$。由于 $w=Dc$（限制到 $T$），
$$Hc=DKw=0,\qquad(Kw)_i=u_i\cdot\sum_kw_ku_k=0.$$
作实分解 $H=FF^T$，$F$ 至多两列。由 $c^THc=\|F^Tc\|^2=0$ 得 $F^Tc=0$。把 $F$ 的每一列在 $Z$ 上补零，所得函数在 $T$ 上平方和为 $q(x_i)$，在 $Z$ 上平方和及 $q$ 都为零；它们又都满足公共线性关系 $\sum c_if(a_i)=0$。故至多两个函数均在 $V$ 中。$q$ 是任意边，而 $c,V$ 不依赖 $q$，定理得证。

(1) 的第二式使用 [M10](<10-moment-reductions.md>)的共同函数空间与 LMI 阶数关系 $s(E)\le b(E)$，只限制矩阵阶数；辅助变量仍须另行按 [M3 (5)](<03-spectral-moments.md>)的外积因子张成维数计算。

## 3. 与核心问题的边界

本构造给出一种一般的短平方证书结构，但没有使 $b(E)$ 渐近低于已有立方根构造，也没有使用局部输入。若要把加权恒等式用于 $R_n$，还需要新的共同线性关系或其他实质降维机制；目前未得到这种机制。[M22](<22-geometric-shift-obstruction.md>)的几何谱障碍针对另一条双曲平移路线，与本定理不冲突。
