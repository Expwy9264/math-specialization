# M55｜饱和平衡 PSD 因子的三维骨架与不定性边界

## 结论与范围

设 $P$ 是满维多边形，齐次顶点向量为 $v_i\in\mathbb R^3$，规范化边泛函为 $\ell_j$。任意实对称 PSD 松弛因子分解写为
$$
\ell_j(v_i)=\langle U_i,W_j\rangle,\qquad U_i,W_j\succeq0.
$$
记 $\mathcal U,\mathcal W$ 为两类因子的张成空间，维数为 $u,w$，并令 $T_s=s(s+1)/2$。本文刻画精确饱和情形 $u+w=T_s+3$：三维交空间、满联合张成和正交三部分骨架严格成立。

骨架代表可以不定，故该结果不能自动降到 M30 的三维 PSD 铅笔，也不推出新的 $s(E)$ 或 $R_n,B_n$ 尺寸界。

## 1. 饱和条件迫使三维交与满联合张成

整体 Frobenius 配对 $\mathcal U\times\mathcal W$ 的秩为 $3$，因为全部 $v_i$ 张成 $\mathbb R^3$。令
$$K_{\mathcal U}=\mathcal U\cap\mathcal W^\perp,\qquad
K_{\mathcal W}=\mathcal W\cap\mathcal U^\perp,$$
其维数分别为 $u-3,w-3$。在 $\mathcal I=\mathcal U\cap\mathcal W$ 上迹内积正定，故 $\dim\mathcal I\le3$。于是
$$
\dim(\mathcal U+\mathcal W)=u+w-\dim\mathcal I
\ge T_s+3-3=T_s.
$$
所以 $u+w=T_s+3$ 时必有
$$
\boxed{\dim\mathcal I=3,\qquad \mathcal U+\mathcal W=\mathbb S^s.}
$$

记由顶点和边确定的兼容线性映射为
$$L:\mathcal U\to\mathbb R^3,\qquad M:\mathcal W\to(\mathbb R^3)^*,$$
使 $\langle U,W\rangle=M(W)(L(U))$。$L$ 的核为 $K_{\mathcal U}$。若 $Z\in\mathcal I\cap K_{\mathcal U}$，则 $\langle Z,Z'\rangle=0$ 对任意 $Z'\in\mathcal I\subseteq\mathcal W$ 成立，取 $Z'=Z$ 即得 $Z=0$。故 $L|_{\mathcal I}$ 是三维同构；$M|_{\mathcal I}$ 同理。因而有唯一骨架代表
$$
\boxed{X_i,Y_j\in\mathcal I,\qquad
L(X_i)=v_i,\quad M(Y_j)=\ell_j,\quad
\ell_j(v_i)=\langle X_i,Y_j\rangle.}
$$

## 2. 正交补全与真实完成

饱和条件下，更强的直和为
$$
\boxed{\mathbb S^s=\mathcal I\oplus K_{\mathcal U}\oplus K_{\mathcal W}.}
$$
三部分两两 Frobenius 正交，且维数和为 $3+(u-3)+(w-3)=T_s$，故确实填满全空间。由此立刻得到
$$
K_{\mathcal W}=\mathcal U^\perp,\qquad K_{\mathcal U}=\mathcal W^\perp,
$$
$$
\mathcal U=\mathcal I\oplus K_{\mathcal U},\qquad
\mathcal W=\mathcal I\oplus K_{\mathcal W}.
$$
所以每个真实因子唯一写为
$$
U_i=X_i+A_i,\qquad W_j=Y_j+B_j,
$$
其中 $X_i,Y_j\in\mathcal I$ 是上述骨架，$A_i\in K_{\mathcal U}$、$B_j\in K_{\mathcal W}$ 是落在两个固定补空间中的完成项。

若矩阵阶 $s$ 最小，则 $\sum_iU_i$ 与 $\sum_jW_j$ 都必须正定。否则某个公共核向量同时被一类全部因子零化，把两侧共同压缩到该向量正交补，保持所有迹配对并严格降低阶数。这给补全空间额外的可行性约束，但不等于骨架本身正定。

## 3. 抛物线代表与不能跨过的推理边界

对谱顶点 $v_i=(1,a_i,a_i^2)$，令 $H_r=(L|_{\mathcal I})^{-1}(e_r)$（$r=0,1,2$）。相邻下边骨架恰为
$$
Y_j=N(a_j,a_{j+1})
=H_2-(a_j+a_{j+1})H_1+a_ja_{j+1}H_0.
$$
凹上边按已单列的负号边法向写出；骨架中没有逐边附加核方向，修正全部集中在固定补空间的完成项里。

若某个 $Y_j$ **另外已知 PSD**，则 $\langle U_j,Y_j\rangle=\langle U_{j+1},Y_j\rangle=0$ 才可用 PSD 正交推出 $Y_jU_j=Y_jU_{j+1}=0$。在只有本定理时，$Y_j$ 可以不定，迹正交并不推出矩阵乘积零、秩下降或子式消失。三维全系不定矩阵子空间也确实存在。因此，剩余问题必须使用真实完成项的 PSD 性及相邻零配对，不能只把三维骨架当成 M30 假设。
