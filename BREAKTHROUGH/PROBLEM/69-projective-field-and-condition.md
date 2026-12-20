# M69｜抛物线射影的系数域传输与条件数下界反例

## 结论与范围

M21 已经证明有界实射影变换保持完整的 $(s,m)$ 提升剖面，本文不重复这一尺寸不变性。新增记录两点：有理 Möbius 变换可以保持所选提升的总系数域；以及一个至多二局域 Hermitian 输入族的条件数发散，但其最小 PSD 阶恒定。因此任何仅依赖条件数的无界下界 $\rho(K(H))\ge f(\kappa(H))$ 均不成立。

这些结果不提供新渐近界，也不声称一般 Möbius 变换保持 5-局域性。

## 1. 对称平方与系数域传输

设有限互异谱集为 $\Lambda$，$v(\lambda)=(1,\lambda,\lambda^2)^T$，$C_\Lambda=\operatorname{cone}\{v(\lambda):\lambda\in\Lambda\}$。对
$$
g(\lambda)=\frac{a\lambda+b}{c\lambda+d},\qquad \Delta=ad-bc\ne0,
$$
令
$$
M_g=\begin{pmatrix}
 d^2&2cd&c^2\\
 bd&ad+bc&ac\\
 b^2&2ab&a^2
\end{pmatrix}.
$$
直接展开有
$$
M_gv(\lambda)=(c\lambda+d)^2v(g(\lambda)),\qquad
\det M_g=\Delta^3.
$$
只要 $g$ 的极点不在 $\Lambda$ 中，便有 $M_gC_\Lambda=C_{g(\Lambda)}$。这个线性可逆变换把任意锥 LMI 表示和全部暴露面传给目标锥，反向亦同。

假设 $a,b,c,d$ 均在域 $F\subseteq\mathbb R$ 中，而某个表示的全部铅笔、投影和其他线性消元系数都在域 $E\supseteq F$ 中。左乘 $M_g$、应用 $g^{-1}$ 及在 $E$ 内消元不会离开 $E$，所以两个谱集具有完全相同的可采用系数域：
$$
\boxed{\text{有理 Möbius 归一化不额外增大总系数域 }E/F\text{ 的需求}.}
$$
每个新系数仍在 $E$ 中，因此其相对 $F$ 的次数至多 $[E:F]$。这不等于每个根或条目的次数在变换前后数值相等，也不解决原始根域和完整因子域的区分问题；后者已由 M67 分开记录。

## 2. 二量子位的条件数反例

取 $A=\operatorname{diag}(1,2,3,4)$，其谱为 $\{1,2,3,4\}$。对 $0\le t<1/4$ 定义
$$
B_t=A(I-tA)^{-1},\qquad g_t(\lambda)=\frac{\lambda}{1-t\lambda}.
$$
$B_t$ 是对角二量子位 Hermitian 矩阵，也即 $I,Z_1,Z_2,Z_1Z_2$ 的实线性组合，故至多二局域。因 $g_t$ 在该区间严格递增且所有谱值为正，
$$
\lambda_{\min}(B_t)=\frac1{1-t},\qquad
\lambda_{\max}(B_t)=\frac4{1-4t},
$$
所以
$$
\kappa(B_t)=\frac{4(1-t)}{1-4t}\longrightarrow\infty\qquad(t\uparrow1/4).
$$
但 $g_t$ 的极点不在谱中，射影不变性给出
$$
\rho(K(B_t))=\rho(K(A))
$$
对每个 $t$ 成立。这个共同值是有限的：直接对角提升即用四阶。于是只要 $f$ 在 $[4,\infty)$ 上无界，就不可能有普遍估计 $\rho(K(H))\ge f(\kappa(H))$。向额外量子位张量单位阵可保持相同谱、阶及二局域性，故各 $n$ 的版本也无法靠条件数单独挽救。

同理，对任意可逆 Hermitian $H$ 和 $g(\lambda)=1/\lambda$，有
$$
M_g=\begin{pmatrix}0&0&1\\0&1&0\\1&0&0\end{pmatrix},
\qquad
\rho(K(\sigma(H)))=\rho(K(\sigma(H^{-1}))).
$$
但 $H^{-1}$ 未必保持 5-局域，本结论只讨论精确 LMI 复杂度，不讨论算符局域性保持。

## 3. 限制

绝对直径、条件数及归一化谱隙的数值大小本身不是低阶精确提升的充分障碍。下界证明仍可以同时使用局域性、交比或其他代数结构，本反例不否定那些复合量词。主问题的全局 $R_n,B_n$ 界未变。
