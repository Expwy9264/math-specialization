# M103｜实闭多边形框架中 M96 已经给出 order $\lfloor(t+3)/2\rfloor$

## 0. 结论与严格范围

固定任意 $t\ge4$ 个实数 $a_1<\cdots<a_t$，令
$$
P_E=\operatorname{conv}\{(a_i,a_i^2):1\le i\le t\},\qquad
f(T)=\prod_{i=1}^t(T-a_i).
$$
边函数取
$$
q_e(T)=(T-a_e)(T-a_{e+1})\quad(1\le e<t),\qquad
q_t(T)=(T-a_1)(a_t-T).
$$

**定理 A.** 对上述每一个有序实谱，存在实对称 PSD slack 因子
$$U_i,W_e\in\mathbb S_+^s,\qquad
\operatorname{Tr}(U_iW_e)=q_e(a_i),\qquad
s=\left\lfloor\frac{t+3}{2}\right\rfloor,$$
使全部 $U_i$ 秩一、全部 $W_e$ 秩至多二，并且它满足以下加强的 M102 闭多边形条件：有正数 $h_i$ 和实 $t\times s$ 矩阵 $C$，使得
$$U_i=h_iC_iC_i^T,\qquad C^T\mathbf1=0,$$
$$M_e:=CW_eC^T,\qquad M_e\mathbf1=0,\qquad
(M_e)_{ii}=\frac{q_e(a_i)}{h_i}.$$
这里 $C_i$ 是 $C$ 的第 $i$ 行。特别地，若 $W_e=A_e^TA_e$（$A_e$ 至多两行），则平面向量
$$v_{e,i}=A_eC_i^T$$
满足 $\sum_i v_{e,i}=0$ 且 $\|v_{e,i}\|^2=q_e(a_i)/h_i$。所以所有边都有真正的闭合平面多边形，而不只是个别 Gram 矩阵可写。

对每一个 $t\ge6$ 都有 $s<t-1$。因此，“任意实系数、任意 rank-one 顶点、任意正权 $h$、任意逐边平面闭向量的 M102 框架必须有 order $r\ge t-1$”这一命题为假。反例是一个对全部 $t$ 的统一构造，不是有限数值搜索。

**范围。** 这是逐谱的实代数构造。它不声称系数属于预先给定的 $K$，也不声称关于 $\operatorname{Gal}(f/K)$ 等变；符号 $\operatorname{sgn} f'(a_i)$ 和实平方根正是有理/等变结论不能直接使用本构造的原因。它不排除 centered-power 的单一 $C$ 或额外 Galois 等变条件下的下界，更不是任意 PSD 提升下界。所得 LMI 阶已与 M96 相同，故不优于 M15 的渐近，也不改变 $R_n,B_n$。

证明分两步：先自包含复述 M96 的两平方引理，再证明新的闭多边形归一和精确投影。

## 1. 共同空间中的两平方边证书

置
$$
n=t-2,\qquad d=\left\lfloor\frac{n-1}{2}\right\rfloor,
\qquad L=n-2-d.
$$
记 $\eta_i=\operatorname{sgn}(f'(a_i))\,|f'(a_i)|^{-1/2}$，并定义
$$
V=\left\{\phi:E\to\mathbb R:\
\sum_{i=1}^t\eta_i a_i^\ell\phi(a_i)=0\quad(0\le\ell\le L)\right\}.
\tag{1}
$$

### 1.1 交替导数插值引理

对任意 $n$ 个不同实节点 $x_1<\cdots<x_n$，写 $p(T)=\prod_{k=1}^n(T-x_k)$ 和
$$
h(T)=\sum_{i=1}^n(-1)^{n-i}\prod_{k\ne i}(T-x_k).
\tag{2}
$$
则
$$h(x_i)=|p'(x_i)|,\qquad \deg h=2d,\qquad h(x)>0\quad(x\in\mathbb R).
\tag{3}$$
并且存在实多项式 $f_1,f_2$，使
$$h=f_1^2+f_2^2,\qquad \deg f_1,\deg f_2\le d.
\tag{4}$$

**证明.** 节点值直接由 (2) 得到。$T^{n-1}$ 的系数为 $\sum_i(-1)^{n-i}$：$n$ 为奇数时为 $1$，$n$ 为偶数时为 $0$。偶数 $n$ 时 $T^{n-2}$ 的系数为
$$\sum_i(-1)^{n-i}x_i=(x_2-x_1)+(x_4-x_3)+\cdots+(x_n-x_{n-1})>0,$$
故次数恰为 $2d$，最高次系数为正。

正性用 $h/p$ 证明。固定非节点 $x$，设 $x_l<x<x_{l+1}$（$l=0,n$ 时含义显然），$\sigma_i=(-1)^{n-i}$。则 $\operatorname{sgn}p(x)=\sigma_l$，且
$$\frac{h(x)}p(x)=\sum_{i=1}^n\frac{\sigma_i}{x-x_i}.$$
当 $i\le l$ 时令 $y_i=1/(x-x_i)>0$，它随 $i$ 严格递增，相应和为
$$\sigma_l\sum_{i=1}^l(-1)^{l-i}y_i\ge0;$$
从右向左两项配对，非空时严格为正。当 $i>l$ 时令 $z_i=1/(x_i-x)>0$，它随 $i$ 严格递减，相应和为
$$\sigma_l\sum_{i=l+1}^n(-1)^{i-l-1}z_i\ge0;$$
从左向右配对，非空时也严格为正。两侧至少一侧非空，所以 $h/p$ 与 $\sigma_l$ 同号，即 $h(x)>0$。节点处也已知严格为正。

最后，$h$ 无实根且最高次系数为正。将其复根配对，取 $F=\sqrt c\prod_\nu(T-z_\nu)$，则 $h=|F|^2=(\Re F)^2+(\Im F)^2$，得 (4)。$\square$

同一 Lagrange 插值还给出
$$
\sum_{i=1}^n\frac{x_i^k}{p'(x_i)}=0\quad(0\le k\le n-2).
\tag{5}
$$
事实上，对 $\deg Q\le n-1$ 的 $Q$ 作 Lagrange 插值并比较首项系数即可；左端在 $k=n-1$ 时为 $1$。

### 1.2 每条边的两个函数都在 $V$ 中

固定边 $e$，其零点集为 $Z_e$，令 $T_e=E\setminus Z_e=\{x_1<\cdots<x_n\}$。对这组节点使用 (2)–(4)，得到 $p_e,h_e,f_{e,1},f_{e,2}$。在 $x\in T_e$ 上令
$$\alpha_x=\sqrt{\frac{q_e(x)}{h_e(x)}},$$
并定义
$$
F_{e,\nu}(a)=
\begin{cases}
\alpha_a f_{e,\nu}(a),&a\in T_e,\\
0,&a\in Z_e.
\end{cases}
\tag{6}
$$
由 $h_e=f_{e,1}^2+f_{e,2}^2$ 立即得到
$$q_e(a_i)=F_{e,1}(a_i)^2+F_{e,2}(a_i)^2\qquad(1\le i\le t).
\tag{7}$$

无论下边还是首尾边，在 $T_e$ 上都有
$$f'(x)=\varepsilon_e q_e(x)p_e'(x),\qquad
q_e(x)h_e(x)=|f'(x)|,$$
其中下边 $\varepsilon_e=1$，首尾边 $\varepsilon_e=-1$。因此
$$\alpha_x\eta_x=\frac{\varepsilon_e}{p_e'(x)}.
\tag{8}$$
对 $0\le\ell\le L$，由 $\deg(T^\ell f_{e,\nu})\le L+d=n-2$ 和 (5) 得
$$
\sum_{a\in E}\eta_a a^\ell F_{e,\nu}(a)
=\varepsilon_e\sum_{x\in T_e}\frac{x^\ell f_{e,\nu}(x)}{p_e'(x)}=0.
\tag{9}
$$
所以 $F_{e,\nu}\in V$。

最后，(1) 的关系彼此独立：其非平凡线性组合会给出次数至多 $L<t$、却在全部 $t$ 个 $a_i$ 为零的多项式。故
$$
\dim V=t-(L+1)=d+3=\left\lfloor\frac{t+3}{2}\right\rfloor=s.
\tag{10}
$$

## 2. 闭多边形归一：新的接口观察

取 $V$ 的基 $b_1,\ldots,b_s$，写 $b(a)=(b_1(a),\ldots,b_s(a))^T$。由 (7) 为每边取坐标向量 $g_{e,1},g_{e,2}$，使 $F_{e,\nu}(a_i)=b(a_i)^Tg_{e,\nu}$。置
$$
W_e=g_{e,1}g_{e,1}^T+g_{e,2}g_{e,2}^T\succeq0,\qquad \operatorname{rk}W_e\le2,
\tag{11}$$
以及实际顶点因子
$$U_i=b(a_i)b(a_i)^T\succeq0,\qquad \operatorname{rk}U_i=1.$$
则原始 slack 恒等式逐项成立：
$$\operatorname{Tr}(U_iW_e)=b(a_i)^TW_eb(a_i)=q_e(a_i).
\tag{12}$$

现在令
$$h_i=|f'(a_i)|>0,\qquad C_i=\eta_i b(a_i)^T,\qquad C=(C_i)_{1\le i\le t}.
\tag{13}$$
由 $\eta_i^2h_i=1$ 得 $U_i=h_iC_iC_i^T$。由于基的每个函数都属于 $V$，取 (1) 的 $\ell=0$ 关系得
$$C^T\mathbf1=0.
\tag{14}$$
于是 $M_e=CW_eC^T$ 满足
$$M_e\mathbf1=CW_e(C^T\mathbf1)=0,\qquad \operatorname{rk}M_e\le2,$$
而由 (12)、$h_iC_iC_i^T=U_i$ 得
$$(M_e)_{ii}=\frac{q_e(a_i)}{h_i},\qquad M_e\succeq0.
\tag{15}$$
若写 $A_e=(g_{e,1},g_{e,2})^T$，则 $v_{e,i}=A_eC_i^T$ 给出定理 A 所显式要求的全部平面向量：
$$\sum_i v_{e,i}=A_eC^T\mathbf1=0,\qquad
\|v_{e,i}\|^2=(M_e)_{ii}=\frac{q_e(a_i)}{h_i}.$$
注意 (12) 的左侧始终是原多边形 slack $q_e(a_i)$；$h_i$ 只用于检查闭多边形，并没有把问题换成另一个缩放多边形。

最后，$t\ge6$ 时直接按奇偶展开得 $s<t-1$。这完成定理 A。

## 3. 所有辅助变量与精确投影

令 $\mathcal U=\operatorname{span}\{U_i:1\le i\le t\}$，$m_i=(1,a_i,a_i^2)$。映射
$$L:\mathcal U\to\mathbb R^3,\qquad L(U_i)=m_i$$
是良定义的。若 $\sum_i\gamma_iU_i=0$，则对每边由 (12) 得 $\sum_i\gamma_iq_e(a_i)=0$。而下边函数张成 $\mathbb R_{\le2}[T]$：相邻下边的差给出足够的一次函数，再加入一个二次下边函数即得三维。因此 $\sum_i\gamma_i(1,a_i,a_i^2)=0$。

取 $L$ 的右逆 $J$ 和 $\ker L$ 的任意基 $B_1,\ldots,B_m$，其中
$$m=\dim\mathcal U-3\le \min\left\{t,\frac{s(s+1)}2\right\}-3.$$
定义实对称铅笔
$$
\boxed{\quad X(x,y,u)=J(1,x,y)+\sum_{q=1}^m u_qB_q\succeq0.\quad}
\tag{16}$$
这里把 $J$ 写成取值于 $\mathcal U$ 的线性映射；坐标实现只需一次实线性消元。

若 $X\succeq0$，与 $W_e$ 配对得到第 $e$ 个原始仿射边不等式；核方向不贡献边式，所以 $(x,y)\in P_E$。反之，若 $(x,y)\in P_E$，取 $\beta_i\ge0$ 使 $\sum_i\beta_im_i=(1,x,y)$。矩阵 $Y=\sum_i\beta_iU_i\succeq0$ 属于 $\mathcal U$ 且 $L(Y)=(1,x,y)$，故 $Y-J(1,x,y)\in\ker L$；选相应 $u$ 即得 $X=Y$。所以 (16) 的投影恰好是 $P_E$，没有附加等式。

在均匀质心 $(\bar a,\overline{a^2})$ 取 $\beta_i=1/t$。由于 $C$（等价地，行向量为 $b(a_i)^T$ 的矩阵）秩为 $s$，
$$X_0=\frac1t\sum_iU_i\succ0,$$
故 (16) 严格可行。上述 $J,B_q$ 给出全部辅助方向，辅助数为 $m$，不需要把 $m$ 误写成 $s-3$。

## 4. 对 M102 下界路线和主问题的影响

1. 任何希望证明“实 rank-one 顶点 + 平面闭多边形 facet 蕴含 $r\ge t-1$”的路线，从 $t=6$ 起就被定理 A 排除；即使额外要求公共 $C^T\mathbf1=0$ 也仍被排除。
2. 若下界证明确实必要，必须额外使用 Galois 等变性、指定 centered-power 的 $C$、系数域或其他尚未在此模型中出现的条件，并给出相应完整量词。
3. 本结果只是发现 M96 的原提升经过符号化重量归一后已经满足 M102 的闭包结构；它不是新的 LMI 渐近上界，不改变 $R_n,B_n$，也不支持任何 $o(t)$ 或 $K$-有理结论。

## 5. 可运行核验

同目录 `verify-closed-polygon-counterexample.py` 用 SymPy 对三个有序整数谱 $t=4,5,6$ 完成 427 项精确代数检查：
- 构造共同空间基、全部边（含首尾边）的两平方坐标与 $W_e$；
- 检查原 slack 迹恒等式、$U_i=h_iC_iC_i^T$、$C^T\mathbf1=0$、所有 $M_e$ 的秩、对角及闭合；
- 直接构造每个 $v_{e,i}$ 并检查其长度和零和；
- 构造右逆 $J$、核基 $K$ 并核验每个顶点纤维，另以精确 LDL 检查 Slater 点。

运行：
```bash
python3 verify-closed-polygon-counterexample.py
```
本次输出为：
```text
PASS: 427 exact algebraic checks
(t, closed-polygon order, auxiliary dimension) = [(4, 3, 1), (5, 4, 2), (6, 4, 3)]
PASS: all original slack traces, diagonal identities, closed planar vectors,
      right-inverse/kernel fibers, and exact Slater LDL tests passed
For t=6: order 4 < t-1=5; all coefficients remain exact real algebraic numbers.
```
脚本只核验小阶代数恒等式；定理 A 对全部 $t$ 的证明不依赖这些计算。
