# M35｜权重截断 Pauli 矩松弛的近等差不精确性

## 结论

存在绝对常数 $c_0>0$，使对每个 $d<c_0n$ 与充分大的 $n$，都存在具有 $2^n$ 个不同谱点的 1-局域对角 Hamiltonian $A_\varepsilon$，其权重至多 $d$ 的 Pauli 矩松弛投影**严格大于**真实二阶谱矩多边形 $P_{\sigma(A_\varepsilon)}$。故不存在对所有 1-局域（因而 5-局域）输入都精确的固定或次线性 Pauli 权重截断。

**这只是矩层级机制的障碍，不是任意 LMI 提升的下界。** 一般非对角、增长辅助数的 PSD 提升不必经过截断 Pauli 矩锥。

## 1. 相邻中间簇边的 SOS 分离

沿用 [M33](<33-near-arithmetic-degree-obstruction.md>)的近等差构造：$S_\varepsilon(x)=\sum_i(1+\varepsilon_i)x_i$。取 $k=\lfloor n/2\rfloor$，令第 $k$ 层最大值 $u_\varepsilon$ 与第 $k+1$ 层最小值 $v_\varepsilon$。它们是 $S_\varepsilon$ 的全局相邻谱值，且
$$q_\varepsilon(x)=(S_\varepsilon(x)-u_\varepsilon)(S_\varepsilon(x)-v_\varepsilon)\ge0
\quad\longrightarrow\quad f_k(x)=(|x|-k)(|x|-k-1)$$
逐点成立（$\varepsilon\to0$）。

Lee–Prakash–de Wolf–Yuen 的 [Theorem 2.5](https://arxiv.org/html/1601.02311v2#S2.SS2) 给 $\operatorname{sosdeg}(f_k)=\Omega(\sqrt{k(n-k)})$。取相应绝对常数 $c_0$，$d<c_0n$ 时 $f_k$ 不属于次数至多 $d$ 的多线性多项式平方和锥。该锥由迹为一 PSD Gram 矩阵的连续像给出，故闭合。用闭锥的严格分离和小扰动，可使某个 $q_\varepsilon$ 仍不属于同一锥。这一步只用于 $q_\varepsilon$，其余边无需另行讨论。

因此存在布尔矩泛函 $L_Z$，归一化 $L_Z(1)=1$ 且
$$\bigl(L_Z(\chi_S\chi_T)\bigr)_{|S|,|T|\le d}\succeq0,
\qquad L_Z(q_\varepsilon)<0. \tag{1}$$
归一化可通过添加足够小的正评估泛函取得，因为除两根外 $q_\varepsilon$ 还有严格正值，扰动后仍保持左边严格为负。矩 PSD 条件等价于 $L_Z(g^2)\ge0$ 对所有次数至多 $d$ 的多线性 $g$ 成立。

## 2. 完整非交换 Pauli 矩扩张

以 $P_{a,b}=X^aZ^b$（$a,b\in\{0,1\}^n$，$X_iZ_i$ 的单体串）表示 Pauli 基，权重为 $|a\cup b|$。其复线性组合包括通常含 $Y$ 的串。在权重不超过 $2d$ 上定义
$$L(P_{a,b})=\begin{cases}
L_Z(\chi_b),&a=0,\\0,&a\ne0.
\end{cases}$$

**扩张引理.** $\mathcal M_d(L)=(L(P_\alpha^*P_\beta))_{|\alpha|,|\beta|\le d}\succeq0$。

**证明.** 对任意系数 $c_{a,b}$，$P=\sum c_{a,b}P_{a,b}$ 均按 $|a\cup b|\le d$ 约束。因 $(P_{a,b})^*P_{a',b'}$ 的 $X$-支撑为 $a+a'$（模二），唯有 $a=a'$ 的块不对 $L$ 自动为零。每个固定 $a$ 的子块是
$$\sum_{b,b'}\overline{c_{a,b}}c_{a,b'}L_Z(\chi_{b+b'})
=L_Z\!\left(\left|\sum_bc_{a,b}\chi_b\right|^2\right)\ge0,$$
因为出现的 $b$ 满足 $|b|\le d$。将所有 $a$ 的子块相加得到 $L(P^*P)\ge0$，于是整个 Hermitian Gram 矩阵为 PSD。这只是把布尔平方矩锥扩张到完整 Pauli 基，而不是只检查对角矩阵或实对角块。证毕。

## 3. 在真实边的半空间之外

取 $A_\varepsilon=\sum_i(1+\varepsilon_i)Z_i$、$\Lambda=\sum_i(1+\varepsilon_i)$。其谱值为 $\Lambda-2S_\varepsilon(x)$。相应的 $u_\varepsilon'=\Lambda-2u_\varepsilon$、$v_\varepsilon'=\Lambda-2v_\varepsilon$ 仍相邻，并且实谱矩多边形所有点都满足
$$y-(u_\varepsilon'+v_\varepsilon')x+u_\varepsilon'v_\varepsilon'\ge0.$$

但由 (1) 构造的矩伪解 $(L(A_\varepsilon),L(A_\varepsilon^2))$ 满足
$$L\bigl((A_\varepsilon-u_\varepsilon'I)(A_\varepsilon-v_\varepsilon'I)\bigr)
=4L_Z(q_\varepsilon)<0. \tag{2}$$
左侧展开恰为 $L(A_\varepsilon^2)-(u_\varepsilon'+v_\varepsilon')L(A_\varepsilon)+u_\varepsilon'v_\varepsilon'$，故伪点在真实边的严格外侧。结算使投影严格包含 $P_{\sigma(A_\varepsilon)}$。截取每个 $d<c_0n$ 得开头命题。

## 4. 对核心问题的边界

本结论说明全局小尺寸解不能仅来自固定或次线性 Pauli 权重的 N-representability/矩截断。它没有限制非矩型 LMI 铅笔、自由 PSD 松弛分解或任意函数空间，故也不产生 $R_n,B_n$ 新下界。下一步必须是越过这种截断锥的精确提升，或在任意一般提升中建立下界；不能把 (2) 自动推广为这些模型的障碍。
