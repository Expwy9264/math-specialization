# M84｜候选提升定理的原始文献量词审计与精确缺口

**范围声明。** 本文只做独立文献/量词审计，不声称解决主问题。审计结论是：未发现能关闭 \(R_n/B_n\) 次指数缺口的已发表定理；下列若干看似可用的“对数阶提升”或“参数下界”均在量词、点集族、提升类型或等变性上不匹配。主问题全局区间
\[
 c_0 n^{5/4}\le R_n\le C\,2^{n/3},\qquad
 c_1 n^{5/3}\le B_n\le 24\,2^{n/2}
\]
不变。

## 0. 定义对齐

对有限集 \(E\subset\mathbb R\)，记 \(P_E=\operatorname{conv}\{(\lambda,\lambda^2):\lambda\in E\}\)。本文题面的实对称 LMI 描述
\[
 K=\{x\in\mathbb R^d:\exists y\in\mathbb R^m,\ L_0+\sum x_iL_i+\sum y_jM_j\succeq0\}
\]
正是 \(P_E\) 的一个尺寸 \(s\) 的 spectrahedral lift（矩阵阶 \(s\)，辅助变量 \(m\)）。由 Yannakakis/Gouveia–Parrilo–Thomas 的锥分解定理，允许任意实系数和任意有限辅助变量时的最小矩阵阶 \(s(P_E)\) 等于松弛矩阵的实 PSD rank，即文献中的 \(\operatorname{xc}_{\mathrm{PSD}}(P_E)\)。辅助数可由 M2/M4 界为 \(m\le T_s-3\)，\(T_s=\binom{s+1}{2}\)；故 \(s\) 的次指数性等价于 \(\max(s,m)\) 的次指数性，与题面 \(R_n,B_n\) 一致。

---

## 1. FSP16：正则三角循环多边形的 \(O(\log N)\) 提升不是任意抛物线点集

**原文。** H. Fawzi, J. Saunderson, P. A. Parrilo, *Sparse sums of squares on finite abelian groups and improved semidefinite lifts*, Math. Program. 160 (2016), 149–191；arXiv:1503.01207。

**准确陈述（Theorem D 与实版本）。** 设整数 \(d\mid N\)，定义
\[
 \mathrm{TC}(N,2d)=\operatorname{conv}\bigl\{M(2\pi x/N):x=0,\ldots,N-1\bigr\}\subset\mathbb R^{2d},
\]
\[
 M(\theta)=(\cos\theta,\sin\theta,\cos2\theta,\sin2\theta,\ldots,\cos d\theta,\sin d\theta).
\]
则 \(\mathrm{TC}(N,2d)\) 有阶至多 \(3d\log(N/d)\) 的 Hermitian PSD lift（Theorem D），并且有阶至多 \(4d\log(N/d)\) 的**实** PSD lift（原文 §5.2.2 “Real positive semidefinite lifts”）。当 \(d=1\) 时，\(\mathrm{TC}(N,2)=\{( \cos(2\pi x/N),\sin(2\pi x/N))\}\) 就是**正则 \(N\) 边形**。

**量词不匹配。** 任意 \(t\) 点抛物线多边形经中心投影对应单位圆上的**任意** \(t\) 点，而不是等角分布的正则 \(t\) 边形。三点情形可由 \(\mathrm{PGL}_2(\mathbb R)\) 三传递任意归一化；从四点起有 \(t-3\) 个射影模参数。显式反例：四点 \(\{0,1,2,3\}\) 的交比
\[
 \mathrm{CR}(0,1;2,3)=\frac{(2-0)(3-1)}{(2-1)(3-0)}=\frac43 .
\]
另一方面，令 \(h=2\pi/N\)。正则 \(N\) 边形四个连续顶点的相应交比由弦长公式给出
\[
 C_N=\frac{\sin^2h}{\sin(h/2)\sin(3h/2)}
 =\frac{2+2\cos h}{1+2\cos h}.
\]
若 \(C_N=4/3\)，则 \(6+6\cos h=4+8\cos h\)，即 \(\cos h=1\)；这对有限的 \(N\ge4\) 不可能。例如今式在 \(N=4,5,6\) 时分别给 \(2,(1+\sqrt5)/2,3/2\)，而 \(N\to\infty\) 时趋于 \(1\)。PGL\(_2\) 保交比，故四点等差抛物线构型不射影等价于任何正则 \(N\) 边形的四个连续顶点。更一般地，\(t\ge5\) 的一般点集模参数为 \(t-3\)，而正则族模 PGL\(_2\) 为离散零模，不能由 M21 的有界实射影不变性把正则提升拉回到一般构型。

**等变性限制。** FSP14（arXiv:1409.4379）Theorem 9 给出正则 \(N\) 边形任意 **\(\mathbb Z_N\)-等变** Hermitian PSD lift 的阶至少 \(\ln(N/2)\)；它不对任意（非等变）实 PSD lift 成立。Bhardwaj 2026（arXiv:2610.04498v2）§4.3 明确把“每个凸 \(N\) 边形是否有 \(\operatorname{xc}_{\mathrm{PSD}}=\Omega(\log N)\)”列为公开问题 P4，并指出等变下界不能解决它。因此即使正则点集也只有 \(O(\log N)\) 上界与 \(\Omega(\sqrt{\log N})\) 下界之间的缺口，不能引用为任意抛物线点集的下界。

---

## 2. BFMP14 与 M7：整数等差抛物线的 \(O(\log n)\) 提升依赖等差对称性

**原文。** Y. Bogomolov, S. Fiorini, A. Maksimenko, K. Pashkovich, *Small extended formulations for cyclic polytopes*, Discrete Comput. Geom. 54 (2015), 1–12；arXiv:1401.8138。

**准确陈述。** 对整数顶点循环多面体
\[
 P_n^d=\operatorname{conv}\{(i,i^2,\ldots,i^d):i\in[n]\},
\]
Lemma 1 给出 \(P_n^2\) 的 LP extension（非负分解）大小至多 \(2\lfloor\log_2(n-1)\rfloor+2\)；一般 \(d\) 的大小为 \(O(\log n)^{\lfloor d/2\rfloor}\)。LP extension 经 M8 §2 转成同宽度对角实 PSD lift。

**量词不匹配。** 该证明只处理整数集合 \([n]\)（等价于任意等差序列），且核心步骤是
\[
 P_{[-k,k]}^2=\operatorname{conv}\big(P_{[-k,0]}^2\cup P_{[0,k]}^2\big)
\]
及反射 \((x_1,x_2)\mapsto(-x_1,x_2)\) 将 \(P_{[-k,0]}^2\) 仿射同构到 \(P_{[0,k]}^2\)。对任意实点列 \(t_1<\cdots<t_n\)，该反射/平移对称性一般不存在；例如集合 \(\{0,1,2,4\}\) 的相邻差为 \(1,1,2\)，倒序为 \(2,1,1\)，不只含恒等平移而无反射仿射对称。故 BFMP14 递归的第一步对一般 \(t_i\) 即失效。

另取 1-局域对角 \(H=\sum_{i=1}^n a_iP_i\)，其中 \(a_i\) 在 \(\mathbb Q\) 上线性无关且 \(n\ge3\)；其谱是全部子集和 \(\sum_{i\in S}a_i\)，张成的 \(\mathbb Q\)-线性空间维数为 \(n>2\)，不可能包含在任何二参数等差数列 \(\{c+k\delta\}\) 中。这也给出等差类不能覆盖局部谱的反例。

**删点不保 PSD 阶。** Bhardwaj 2026 在 Proposition 2.3 后明确写道：与半空间相交不是仿射截面；“任意删去或截断多边形顶点”并不是已知保持 PSD 阶不增的操作。仓库 M79 给出一个严格反例：完整等差谱 \(U\) 的锥只有 \(O(q)\) 阶提升，而某个子带 \(U_{I_*}\) 的任意实 PSD 提升却需 \(2^{q/4-o(q)}\)。因此不能由 BFMP14/M7 的等差整多边形上界推出一般子集/子带的提升上界。

---

## 2bis. Scheiderer 的定性半定表示定理不含量化尺寸界

C. Scheiderer, *Semidefinite representation for convex hulls of real algebraic curves*, SIAM J. Appl. Algebra Geom. 2 (2018), 1–25；arXiv:1208.3865。该文证明任意一维半代数子集的闭凸包有半定表示，且 \(\mathbb R^2\) 中每个凸半代数子集都有半定表示。这是**定性存在性**定理：证明经矩松弛与预序稳定化，未给出矩阵阶对点数 \(t\)、次数或几何分离量的次指数统一界。对有限点集 \(E\)（本身是 \(t\) 边形）直接顶点提升已有阶 \(t\)，故该定理不能推出 \(s(P_E)=2^{o(t)}\)，也不能代替 M15 的 \(C t^{1/3}\) 上界或 M4 的下界。任何把“存在某个 LMI”当成“存在小尺寸 LMI”的引用都是量词错误。

---

## 3. KSZ22 与 FRT12：LP extension 的下界不能当作 PSD 下界

**原文。** M. Kwan, L. Sauermann, Y. Zhao, *Extension complexity of low-dimensional polytopes*, Trans. Amer. Math. Soc. 375 (2022), 4209–4250；arXiv:2006.08836。S. Fiorini, T. Rothvoß, H. R. Tiwary, *Extended formulations for polygons*；arXiv:1107.0371。

**准确陈述。**
- KSZ Theorem 1.3：任意圆内接 \(n\) 边形 \(P\) 有 \(\operatorname{xc}_{\mathrm{LP}}(P)\le24\sqrt n\)。Theorem 1.1 的 \(d=2\) 情形给出随机圆内接多边形的 LP extension 下界 \(\Omega(\sqrt n)\)。
- FRT12：正则 \(n\) 边形 \(\operatorname{xc}_{\mathrm{LP}}=O(\log n)\)；\(\mathbb R^{2n}\) 中一般位置 \(n\) 边形 \(\operatorname{xc}_{\mathrm{LP}}\ge\sqrt{2n}\)。

**可用的正确推论。** 任意 \(t\) 点抛物线多边形经 M21 有界射影变换对应圆内接 \(t\) 边形，故由 KSZ 得 LP extension \(\le24\sqrt t\)，再经 M8 §2 的对角化得实 PSD lift 阶 \(\le24\sqrt t\)。这是任意抛物线点集的有效上界，但对大 \(t\) 弱于 M15 的 \(C t^{1/3}\)。

**不能推的结论。** \(\operatorname{xc}_{\mathrm{PSD}}(P)\le\operatorname{xc}_{\mathrm{LP}}(P)\)；上界可转移，下界不能反向转移。KSZ/FRT 的下界都是 \(\operatorname{xc}_{\mathrm{LP}}\)（非负 rank）下界，不能推出 \(\operatorname{xc}_{\mathrm{PSD}}\) 下界。对称情形下两者甚至指数分离：FSP14 指出正则 \(2^k\) 边形的等变 LP lift 至少 \(2^k\) 阶，而等变 PSD lift 只有 \(O(k)\) 阶。另 FRT 的“generic”是 \(\mathbb R^{2t}\) 顶点坐标代数独立，抛物线点集满足 \(y_i=x_i^2\)，并非该意义的一般位置；其 LP 下界也不能直接套到抛物线。

---

## 4. GRS13 与 FSD17：一般 PSD 下界只到 \(\frac14\) 次或 \(\sqrt{\log t}\)

**原文。** J. Gouveia, R. Z. Robinson, R. R. Thomas, *Worst-case results for positive semidefinite rank*, Math. Program. 153 (2015), 201–212；arXiv:1305.4600。H. Fawzi, M. Safey El Din, *A lower bound on the positive semidefinite rank of convex bodies*, arXiv:1705.06996v2。

**准确陈述。**
- GRS Theorem 2.1：若 \(P\subset\mathbb R^n\) 是 generic 多面体（定义：全部顶点坐标在 \(\mathbb Q\) 上代数独立）且 \(v\) 个顶点，则 \(\operatorname{rank}_{\mathrm{psd}}(P)\ge(nv)^{1/4}\)。对 \(n=2\) 给 \(v^{1/4}\) 量级。
- FSD Theorem 1：闭凸体 \(C\) 的极体边界最小消零多项式次数为 \(d\)，则 \(\operatorname{rank}_{\mathrm{psd}}(C)\ge\sqrt{\log_2 d}\)。对 \(t\) 边形 \(d=t\)，即至少 \(\sqrt{\log_2 t}\)。Theorem 4：有尺寸 \(m\) 半定表示的凸体至多 \(2^{m^2}\) 个顶点。文末公开问题明确问多边形能否改到 \(\log d\)。

**量词检查。** 抛物线点集坐标的超越次数至多 \(t\) 而非 \(2t\)，不满足 GRS 的 \(\mathbb R^{2t}\) 代数独立 generic 条件；不能直接引用其 generic 下界。仓库 M4 Theorem 2 对代数独立的 \(t\) 个 \(t_i\) 独立给出 \(\operatorname{trdeg}\) 计数 \(h\le(T_s+3)^2/4\)，从而 \(s=\Omega(t^{1/4})\)；这是自足的替代证明。FSD 的 \(\sqrt{\log_2 t}\) 与 Bhardwaj 2026 的 \(\Omega(\sqrt{\log t})\) 同阶（均为下界），均不足以给出 \(s=2^{o(t)}\) 或 \(s=\Omega(t^\alpha),\alpha>1/4\)。未检索到已发表定理把 \(t^{1/4}\) 下界推向 \(t^{1/3}\)。

---

## 5. Bhardwaj 2026 与 AKW18 的准确量词

**原文。** A. Bhardwaj, *Rank-sensitive vertex bounds for semidefinite lifts*, arXiv:2610.04498v2。G. Averkov, V. Kaibel, S. Weltge, *Maximum semidefinite and linear extension complexity of families of polytopes*, Math. Program. 167 (2018), 381–394；arXiv:1605.08538。

**Bhardwaj 2026。**
- Theorem 1.1：固定一个阶 \(r\) 的实 PSD slack 因子分解，秩至多 \(k\) 的顶点因子数满足
  \[
   N_{\le k}\le \prod_{i=r-k+1}^{r}\frac{3^i+1}{2}-1
   \le \frac{3^{\,rk-\binom{k}{2}}-1}{2}.
  \]
- Proposition 2.3：对 \(d\) 维多面体，任意顶点/边面因子秩至多 \(r-d\)；若顶点 \(v\) 在面 \(F\) 上，\(\operatorname{rank}A_F+\operatorname{rank}B_v\le r-d+1\)。对 \(d=2\) 给 M80 所用的秩互补。
- §4.3 式 (22)：每个凸 \(N\) 边形满足
  \[
   \operatorname{xc}_{\mathrm{PSD}}(P)\ge
   \left\lceil\frac{\sqrt{25+8\log_3(2N+1)}-1}{2}\right\rceil
   =\Theta(\sqrt{\log N}).
  \]
  文章 P4 明确把 \(\Omega(\log N)\) 列为未解，等变下界不能解决。
- Theorem 1.2：\(8\le V_2(4)=V(4)\le12\) 只是有限阶分类，不提供渐近下界。
- 文章还明确指出删点/截断不是保持 PSD 阶的操作（见本文 §2）。

**AKW18。** Theorem 1：若有限族 \(\mathcal P\) 的多面体均含于 \(\rho B^d\)，两两 Hausdorff 距离至少 \(\Delta\)，则
\[
 \ell^2m^4\ge \frac{\log|\mathcal P|}{8d\bigl(1+\log(2\rho/\Delta)+\log\log|\mathcal P|\bigr)}.
\]
对单支 LMI 取 \(\ell=1\)，得 \(m\ge(\log|\mathcal P|/(8d(\cdot)))^{1/4}\)。这里 \(m\) 正是矩阵阶，允许任意实系数与辅助变量。该定理只保证有限族中存在一个成员，不给出显式成员；M79 在 \(d=2\) 的适用量词正确，得到的困难子带不是短局域 Hamiltonian 的完整谱，故不能作为 \(R_n\) 下界。

---

## 6. FSP16 稀疏 Fourier 路线不能直接用于局部 Pauli 矩

**命题。** 取 \(G=(\mathbb Z_2)^n\)，特征标由子集 \(S\subseteq[n]\) 编号，\(\chi_S(x)=\prod_{i\in S}x_i\)。令 \(S_{\le10}=\{S:|S|\le10\}\)。任何由 FSP16 Theorem 1/1D 的弦图覆盖 Fourier 支撑 \(T\) 给出的 \(M(G,S_{\le10})\) 的 PSD lift，都满足 \(|T|\ge 2^{cn}/C\)（\(c>0\) 为 M6 的绝对常数，\(C\) 为实/复转换常数）。

**证明。** 将坐标投影到全部三元子集 \(|S|=3\)。投影后的凸包正是
\[
 M(G,S_{=3})=\operatorname{conv}\{(x_ix_jx_k)_{i<j<k}:x\in\{\pm1\}^n\}
 =\operatorname{conv}\{(x_ix_jx_k):x\in\{\pm1\}^n\},
\]
即 M6 中的三体联合体；PSD lift 投影后阶不增。M6 已证明该联合体任意实 PSD lift 的阶至少 \(2^{cn}\)，故 \(|T|\ge2^{cn}/2\)。∎

对一般系数（避开有限个消去多项式零点）的 5-局域对角多项式 \(f\)（次数至多 5 且所有至多 5 元系数非零），\(f^2\) 的 Fourier 支撑包含所有次数至多 10 的子集（每个子集可分成两个至多 5 元子集）；于是 FSP16 对完整矩多面体 \(M(G,S_{\le10})\) 的任何 Fourier 支撑 \(T\) 都是指数大。**精确缺口**是：\(K_M^{(2)}(A)\) 只是这个高维矩多面体的二维线性投影；现有 FSP16 定理提升的是完整矩多面体而不是二维投影。不能把 M6 的高维下界用来否定二维投影，也不能把 FSP16 的高维构造直接当作局部谱提升。M15/M79 正是处理这种投影结构的现有结果。

---

## 7. 短局域实现文献审计：没有可用的精确完整谱实现定理

1. **局域性约化/微扰 gadget。** Kempe–Kitaev–Regev 的局域 Hamiltonian 复杂性及 Kitaev 微扰 gadget 是**近似低能谱 + 辅助比特**的约化，不是把任意 \(2^n\) 个特征值精确实现为至多 5-局域 \(n\) 比特 Hamiltonian 的完整谱；辅助比特数和误差控制也改变题面要求的 \(n\leftrightarrow n'\) 关系。QMA 完备性是计算复杂性陈述，不是代数谱实现定理。未检索到反向的精确任意谱实现定理。
2. **参数维数。** 至多 5-局域 \(n\) 比特 Hermitian 空间在 Pauli 基下维数
   \[
   D_5(n)=\sum_{j=0}^{\min(5,n)}3^j\binom nj=O(n^5).
   \]
   谱映射 \(\mathbb R^{D_5(n)}\to\mathbb R^{2^n}\) 的像实维数至多 \(O(n^5)\)，不可能包含 \(\mathbb R^{2^n}\) 的开集；故一般/随机 \(2^n\) 个特征值不可能由短局域 Hamiltonian 精确实现。这只是参数计数，不能排除特定代数序列。
3. **对角 5-局域限制。** M39 定理：次数至多 \(d\) 的布尔多项式的像集若在 \(\mathbb Q\) 上线性无关，则至多 \(2^d\) 个值。对 \(d=5\) 给 32。故任意 33 个 \(\mathbb Q\)-线性无关谱值不能成为对角 5-局域 Hamiltonian 的完整谱。非对角情形没有相应限制。
4. **M79 困难子带规模。** M79 中 \(|I_*|\ge s(P_{R_{I_*}})\ge \beta_s=2^{q/4-o(q)}\)（因任意 \(t\) 边形有直接阶 \(t\) 的顶点提升）。若存在把 \(F_{I_*}\) 实现为至多 5-局域 \(n'\) 比特 Hamiltonian 完整谱的定理且 \(n'=\Theta(q)\)，则立刻给出 \(R_{n'}\ge2^{n'/4-o(n')}\)，远强于现有 \(n^{5/4}\)。**精确缺失量词**：需要显式构造一列 \(n'=\Theta(q)\) 比特、至多 5-局域的 \(A_{n'}\) 及非空 \(I_{n'}\subset\{0,\ldots,s-1\}\)，使
   \[
   \sigma(A_{n'})=\{\pm\sqrt{h^2+u^2}:u\in U_{I_{n'}}\}
   \]
   且全部 \(2^{n'}\) 个谱值/重数受控；或给出保持完整谱、无指数辅助/局域性膨胀的精确 gadget。现有文献与 M79 均未提供。

---

## 8. 附：常数比较的独立核对

按仓库 M4 定理 1 的展示公式 \(t\le\binom{T_s}{p+1}\le2^{T_s}\)，\(T_s=s(s+1)/2\)，给出
\[
 \log_2 t\le \frac{s(s+1)}2=0.5s^2+O(s),
 \qquad s\ge(\sqrt2-o(1))\sqrt{\log_2 t}\approx1.4142\sqrt{\log_2 t}.
\]
Bhardwaj 2026 的 \(N\le(3^{T_s-3}-1)/2\) 给
\[
 s\ge \left(\sqrt{\frac{2}{\log_2 3}}-o(1)\right)\sqrt{\log_2 N}
 \approx1.1233\sqrt{\log_2 N};
\]
M80 平衡选择给 \(\sqrt{8/(3\log_2 3)}\approx1.2971\)。因此 M80 的常数改进是相对于 Bhardwaj 的 \(1.1233\)，但仍弱于 M4 已有的 \(1.4142\)。这里比较的是渐近主项，**不能**把 M80 的 \(O(s)\) 项删去后，再声称某个有限 \(s\) 起谁更强。另由 FSD Theorem 4，\(\log_2N\le s^2\) 的主项系数为 \(1\)，同样弱于 M4 的 \(1/2+o(1)\)。这些比较只针对统一 \(\sqrt{\log N}\) 型界，不与代数独立谱的 \(t^{1/4}\) 下界混用，也不改变主问题区间。

---

## 9. 审计结论与来源

**结论。** 未发现已发表定理给出任意抛物线点集的 \(2^{o(t)}\) PSD/LMI 提升，或任意 5-局域短局域 Hamiltonian 完整实现 M79 困难子带；也未发现 \(\operatorname{xc}_{\mathrm{PSD}}\) 的 \(\Omega(\log t)\) 一般下界。可正确引用的上界仍是 M15 的 \(O(t^{1/3})\)（任意实系数、任意辅助变量）；可正确引用的普遍下界仍是 M4/GRS 的 \(\Omega(t^{1/4})\) 或 Bhardwaj/M80 的 \(\Omega(\sqrt{\log t})\)（后者更弱）。主问题精确缺口与 M79/M81 所述一致，未被文献捷径填补。

**主要原始来源。**
- arXiv:1503.01207（Fawzi–Saunderson–Parrilo 2016，Theorem D 与 §5.2.2 实提升）
- arXiv:1409.4379（Fawzi–Saunderson–Parrilo 2014，Theorem 9 等变下界）
- arXiv:1401.8138（Bogomolov–Fiorini–Maksimenko–Pashkovich 2015，Lemma 1）
- arXiv:2006.08836（Kwan–Sauermann–Zhao 2022，Theorem 1.1/1.3）
- arXiv:1107.0371（Fiorini–Rothvoß–Tiwary 2012）
- arXiv:1305.4600（Gouveia–Robinson–Thomas 2015，Theorem 2.1）
- arXiv:1705.06996（Fawzi–Safey El Din 2017，Theorem 1、Theorem 4）
- arXiv:2610.04498v2（Bhardwaj 2026，Theorem 1.1、Proposition 2.3、§4.3、P4）
- arXiv:1605.08538（Averkov–Kaibel–Weltge 2018，Theorem 1）
- 仓库内部依赖：M4、M6、M7、M8、M15、M19、M21、M39、M79、M80、M81。
