# M98｜秩一 facet 的射影正则谱：线性包络不成立

## 0. 严格量词与结论

固定 $k\ge1$。对 $s\ge k+2$，令 $T_k(s)$ 为所有满足以下条件的整数 $t$ 的上确界：

* 存在 $t$ 个互异实数 $a_1<\cdots<a_t$，记
  $P_E=\operatorname{conv}\{(a_i,a_i^2):1\le i\le t\}$；
* 存在 $P_E$ 的 order-$s$ 实对称 PSD slack 因子分解
  $$\ell_j(v_i)=\langle U_i,W_j\rangle,\qquad U_i,W_j\succeq0,$$
  其中所有 facet 因子满足 $\operatorname{rk}W_j\le k$。

**顶点因子 $U_i$ 的秩完全不受限；系数为任意实数；不要求不可冗余，也不要求该阶是最小 LMI 阶。** 任意辅助变量产生的 slack 因子都在这个量词内。

本文证明：

1. 对每一个 $N\ge3$，都可取一个由正则 $N$ 边形作有界实射影变换得到的抛物线多边形 $P_{E_N}$，使其具有阶
   $$q_N=2\lceil\log_2N\rceil$$
   的 PSD slack 因子分解，并且**全部 facet 因子秩一**。顶点因子是对角矩阵，秩可以高达 $q_N$。
2. 因而对 $s\ge4$，
   $$\boxed{T_1(s)\ge2^{\lfloor s/2\rfloor}}.$$
   特别地，$N=2^k$ 时 $t=N,s=2k$，故 $t/s=2^{k-1}/k\to\infty$。所以 $t\le2s+O(1)$ 即使把 facet 秩从二进一步加强为一也仍然为假。
3. 反向使用 M80 的固定分解低秩顶点计数及极体，得到
   $$\boxed{T_k(s)\le C(s,k):=
   \prod_{r=s-k+1}^{s}\frac{3^r+1}{2}-1.}$$
   因此对每个固定 $k\ge1$，
   $$\boxed{2^{\lfloor s/2\rfloor}\le T_k(s)\le C(s,k),\qquad
   \log_2T_k(s)=\Theta_k(s).}$$
   特别是 $k=2$ 时有显式包络
   $$\boxed{2^{\lfloor s/2\rfloor}\le T_2(s)\le
   \frac{3^{2s-1}+4\cdot3^{s-1}-3}{4}\qquad(s\ge4).}$$
   所以正确的增长包络是 $\log t=\Theta(s)$，而不是 $t=O(s)$。上下两式的指数底数并未被认定为最佳；这里确定的是对数包络的增长阶。

这不否定 M96 在“交替导数插值 + 拉格朗日矩认证”接口内的最优性，但否定它在全部 rank-$\le2$ facet PSD 因子分解中的最优性。高秩顶点正是线性证明无法绕过的情形。

## 1. 非负分解自动给出秩一 facet 的 PSD 分解

设一个 $N$ 边形的 slack 矩阵 $S=(S_{fv})$ 有内维 $q$ 的非负分解
$$S=TU,\qquad T\in\mathbb R_+^{N\times q},\quad
U\in\mathbb R_+^{q\times N}.$$
对每个 facet $f$ 和顶点 $v$，定义
$$x_f=(\sqrt{T_{f1}},\ldots,\sqrt{T_{fq}})^T,\qquad
X_f=x_fx_f^T,$$
$$Y_v=\operatorname{diag}(U_{1v},\ldots,U_{qv}).$$
则 $X_f,Y_v\in\mathbb S_+^q$，$\operatorname{rk}X_f\le1$，且
$$\langle X_f,Y_v\rangle
=\sum_{r=1}^qT_{fr}U_{rv}=S_{fv}.\tag{1}$$
这里没有把 $Y_v$ 换成秩一矩阵；它通常是高秩对角矩阵。这一侧不受限正是反例的来源。

## 2. 正则多边形的精确折叠分解

采用 Fiorini–Rothvoß–Tiwary 的条件反射折叠（arXiv:1107.0371v2，§3，Theorem 2），并核对其阶数递推。取中心在原点的正则 $N$ 边形，顶点逆时针记为 $v_1,\ldots,v_N$。令 $k_0=N$、$k_{i+1}=\lceil k_i/2\rceil$，直到 $k_q=1$。显然 $q=\lceil\log_2N\rceil$。

在第 $i$ 步，取过原点及
$$v_{\lceil k_i/2\rceil},\qquad v_{\lceil(k_i+1)/2\rceil}$$
中点的对称轴 $\mathcal L_i$（两点相同时就是过该顶点的轴）。令 $\mathcal L_i^+$ 为含 $v_1$ 的闭半平面。对每个顶点 $v$ 和 facet 法向 $a$，分别作折叠序列 $v^{(i)},a^{(i)}$：若当前点在 $\mathcal L_i^+$ 中则不动，否则关于 $\mathcal L_i$ 反射。facet 不等式写为 $\beta-a^Tx\ge0$，反射只改变 $a$ 而保持 $\beta$。

若 $a^{(i)},v^{(i)}$ 在轴同侧，则折叠前后 slack 相同；若在异侧，则
$$\beta-a^{(i)T}v^{(i)}
=\beta-a^{(i+1)T}v^{(i+1)}
+2d(a^{(i)},\mathcal L_i)d(v^{(i)},\mathcal L_i).\tag{2}$$
反射等距性直接给出 (2)。折叠 $q$ 步后，顶点成为 $v_1$，facet 成为 $[v_1,v_2]$ 或 $[v_1,v_N]$，故最终 slack 为零。

按 FRT 的两坐标写法定义 $T,U$。若 $a^{(i)}$ 在负侧，置该 facet 行的第 $i$ 对为 $(\sqrt2d(a^{(i)},\mathcal L_i),0)$，否则置为 $(0,\sqrt2d(a^{(i)},\mathcal L_i))$。若 $v^{(i)}$ 在负侧，置该顶点列的第 $i$ 对为 $(0,\sqrt2d(v^{(i)},\mathcal L_i))^T$，否则置为 $(\sqrt2d(v^{(i)},\mathcal L_i),0)^T$。同侧时点积为零，异侧时点积恰为 (2) 的修正项。对 $i$ 求和并用最终 slack 为零，得到
$$S=TU,\qquad T,U\ge0,$$
内维恰为 $2q=2\lceil\log_2N\rceil$。代入第 1 节，即得正则 $N$ 边形的同阶、全部 facet 秩一的实 PSD slack 因子分解。

## 3. 从圆到抛物线的有界射影转移

把上述正多边形取在单位圆内接位置，并旋转使 $(-1,0)$ 不是顶点。一个完全显式的选择是
$$\theta_i=\frac{\pi}{2N}+\frac{2\pi i}{N},\qquad
v_i=(\cos\theta_i,\sin\theta_i)\quad(0\le i<N).$$
若某 $	heta_i=\pi$，则 $1+4i=2N$，奇偶矛盾，故极点确实被避开。于是在整个紧致多边形 $R_N$ 上
$$D(x,y)=1+x>0.$$
定义
$$F(x,y)=\left(\frac{y}{1+x},\frac{1-x}{1+x}\right).\tag{3}$$
若 $x^2+y^2=1$，令 $a=y/(1+x)$，则
$$a^2=\frac{y^2}{(1+x)^2}=\frac{1-x}{1+x}.$$
故每个顶点 $(x_i,y_i)$ 都映为 $(a_i,a_i^2)$。在上述显式选择中
$$a_i=\frac{\sin\theta_i}{1+\cos\theta_i}=\tan(\theta_i/2),$$
所以谱点本身也已精确给出；$	heta_i/2\in(0,\pi)$ 且这些角互异，故 $a_i$ 互异。齐次形式
$$[X:Y:Z]\longmapsto[Y:Z-X:Z+X]$$
的行列式非零，且分母在 $R_N$ 上严格为正，所以 $F$ 在 $R_N$ 上有界、单射并把线段映为线段。因此 $F(R_N)=P_{E_N}$，其中 $E_N$ 恰有 $N$ 个不同实数。

还需核对秩在 slack 层面保持。设目标 facet 函数为 $g_j(z)\ge0$。则 $D(x)g_j(F(x))$ 是 $x$ 的仿射函数，在 $R_N$ 上非负，且其零线恰为对应源 facet 的零线。因此存在 $\kappa_j>0$ 使
$$g_j(F(x))=\kappa_j\frac{\ell_j(x)}{D(x)}.$$
在源顶点 $v_i$ 写 $\delta_i=D(v_i)>0$。若源因子为 $(Y_i,X_j)$，则目标因子
$$\widetilde Y_i=\delta_i^{-1}Y_i,\qquad
\widetilde X_j=\kappa_jX_j$$
满足全部目标 slack 等式，并且每个因子的秩不变。结合第 2 节，完成第 0 节第 1 项的证明。

对任意 $s\ge4$，取 $N=2^{\lfloor s/2\rfloor}$。所得阶为 $2\lfloor s/2\rfloor\le s$；若 $s$ 为奇数，给全部因子直和一个零块即可补到阶 $s$，秩不变。这证明 $T_1(s)\ge N$。

## 4. 匹配到增长阶的反向包络

将原点平移到 $P_E$ 内部并规范化 facet 函数。极体 $P_E^\circ$ 仍是 $t$ 边形，其 slack 矩阵与原矩阵的转置只差正行、正列缩放。原 facet 因子因而成为极体的顶点因子，秩不变。M80 §1 的引理 1（对任意固定 order-$s$ PSD 因子分解）给出：极体中秩至多 $k$ 的顶点因子数至多 $C(s,k)$。当前全部 $t$ 个极体顶点都满足该秩条件，故 $t\le C(s,k)$。没有另选因子，也没有把最小阶代表与当前代表混用。

将上下界合并，并使用
$$\log_3(C(s,k)+1)
=ks-\frac{k(k-1)}2+O_k(1),$$
即得 $\log_2T_k(s)=\Theta_k(s)$。这里 M80 只用于反向包络；反例本身完全由第 1–3 节的显式构造给出。

## 5. 对 $R_n,B_n$ 的影响

**不改变已知区间。** 本文只构造一列特殊的射影正则谱，并未把所有 $t$ 点谱或所有 5-local 输入归入该类，也没有给出其短局域实现。因此不能由这些特殊输入的 $O(\log t)$ 阶推出最坏值 $R_n$ 或 $B_n$ 的新上界；同样，反向包络只是该秩限制类的计数界，不是一般 LMI 下界。

## 6. 可运行核验

`verify-rank-facet-envelope.py` 实际执行第 1–3 节：

* 对 $N=3,4,5,8,16,32$ 构造 FRT 的 $T,U$，核对全部 $S=TU$ 条目及 $q=2\lceil\log_2N\rceil$；
* 构造 $X_f=x_fx_f^T$、$Y_v=\operatorname{diag}(U_{\cdot v})$，核对全部 PSD slack 条目和 facet 秩；
* 旋转后计算 (3)，核对全部目标顶点在抛物线上、分母为正，并直接由目标边线计算每个目标 slack，验证正行列缩放后的全部因子等式。

运行 `python3 verify-rank-facet-envelope.py`。本次运行全部通过；最大 FRT/PSD 误差约 $10^{-15}$，最大射影 slack 误差约 $5.9\times10^{-10}$（$N=32$）。这些数值只核验构造，不代替上面的全称证明。

## 参考原文

* S. Fiorini, T. Rothvoß, H. R. Tiwary, *Extended formulations for polygons*, §3 Theorem 2，https://arxiv.org/html/1107.0371v2 ：条件反射折叠及非负分解。
* A. Bhardwaj, *Rank-sensitive vertex bounds for semidefinite lifts*, Proposition 2.5，https://arxiv.org/html/2610.04498v2 ：非负分解与一侧秩一 PSD 因子的标准转换。本文第 1 节使用其转置方向并完整写出等式。
* 仓库 M80 §1：任意固定分解的低秩顶点计数，用于第 4 节。
