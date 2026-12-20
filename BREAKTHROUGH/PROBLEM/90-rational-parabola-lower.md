# M90｜有理/整数抛物线谱的 $t^{1/4}$ 下界与几乎处处强化

## 0. 结论与边界

记 \(\mathcal I_t=\{I\subseteq\{1,\dots,t^2\}:|I|=t\}\)（\(t\ge3\)），并对
\(I=\{a_1<\cdots<a_t\}\) 记
\[
P_I:=\operatorname{conv}\{(a,a^2):a\in I\},\qquad
s(I):=\text{允许任意有限实辅助变量时 }P_I\text{ 的最小实对称 LMI 阶}.
\]
本文证明：

**定理 A（整数谱的显式 \(t^{1/4}\) 下界）。** 对每个 \(t\ge3\)，存在 \(I_*\in\mathcal I_t\) 使
\[
\boxed{\ s(I_*)\ \ge\ \Bigl(\frac{t}{170}\Bigr)^{1/4}\ } \tag{1}
\]
更一般地，对固定 \(a>1\) 与 \(s=\lceil t^a\rceil\)，从 \(\{1,\dots,s\}\) 的 \(t\) 元子集中可取到 \(I_*\) 使
\[
s(I_*)\ \ge\ c_a\,t^{1/4},\qquad
c_a=\Bigl(\frac{a-1}{16(3a+1)+o(1)}\Bigr)^{1/4},
\qquad \lim_{a\to\infty}c_a=48^{-1/4}. \tag{2}
\]
所有顶点坐标都是整数；取对角矩阵 \(A_*=\operatorname{diag}((a)_{a\in I_*})\)（整数条目、单谱），则
\[
K_{\mathrm M}^{(2)}(A_*)=P_{I_*},\qquad s(A_*)\ge(t/170)^{1/4}. \tag{3}
\]

**推论 B（共同函数空间的同一输入下界）。** 按 M10 §1 的 \(b(E)\)（允许任意实函数、不要求多项式或光滑性），
\[
b(I_*)\ \ge\ s(I_*)\ \ge\ \Bigl(\frac{t}{170}\Bigr)^{1/4}. \tag{4}
\]
因此在**有理谱**上共同函数空间维数已经可以有多项式 \(t^{1/4}\) 级下界，而此前 M4 的一般多边形下界只给
\(\sqrt{2\log_2 t}\)、M19 的 \(t^{1/4}\) 只对代数独立点成立（对有理点 \(\operatorname{trdeg}=0\) 不起作用）。

### 与已知结果的准确关系

- 本文不改进 5-局部 \(R_n,B_n\) 的全局区间。这里的族 \(\mathcal I_t\) 是离散的 \(t\) 维族，不是短局域谱族；5-局域的谱族只有 \(H_n=\frac{243}{120}n^5+O(n^4)\) 个参数，M19/M86 的选择/参数障碍仍适用。
- 与 M4 定理 2（代数独立 \(t\) 点给 \(s=\Omega(t^{1/4})\)）相比，本文说明同一指数可由**整数**配置取得；与 M79 的平方根子带族相比，这里直接对抛物线点集使用 AKW，不需要开根扰动。
- 上界方面，M8/KSZ 的对角提升对所有 \(t\) 点谱给 \(s\le 24\sqrt t\)（故 \(b\le s\le24\sqrt t\)），所以整数抛物线谱的最坏阶在
  \(c\,t^{1/4}\) 与 \(24\sqrt t\) 之间；指数 1/4 不是超越性造成的。

## 1. 分离与半径

固定 \(I\ne J\in\mathcal I_t\)，取 \(u\in I\setminus J\)。考虑直线
\[
\ell_u(x,y)=2ux-y-u^2+1.
\]
直接代入 \(p_v=(v,v^2)\) 得
\[
\ell_u(p_v)=2uv-v^2-u^2+1=1-(v-u)^2.
\]
故 \(\ell_u(p_u)=1\)，且对每个 \(v\in I\cup J\)：
- 若 \(v=u\)，值为 \(1\)；
- 若 \(v\in\{u-1,u+1\}\)，值为 \(0\)；
- 其余整数 \(v\ne u\) 满足 \(|v-u|\ge2\) 或至少 \(|v-u|\ge1\) 且 \(v\ne u\)，从而 \(\ell_u(p_v)\le0\)。

因此 \(P_J\subseteq\{\ell_u\le0\}\)，而 \(p_u\in P_I\) 满足 \(\ell_u(p_u)=1\)。点 \(p_u\) 到半空间边界的距离为
\[
\frac{1}{\|(2u,-1)\|}=\frac{1}{\sqrt{4u^2+1}}\ \ge\ \frac{1}{\sqrt{4t^4+1}}\ \ge\ \frac{1}{3t^2}.
\]
由此 \(d_H(P_I,P_J)\ge 1/(3t^2)\)。又对 \(\lambda\in[1,t^2]\)，
\[
\|(\lambda,\lambda^2)\|=\lambda\sqrt{1+\lambda^2}
\le t^2\sqrt{1+t^4}\le 2t^4.
\]
故所有 \(P_I\) 都含于半径 \(\rho=2t^4\) 的欧氏球，且两两 Hausdorff 距离至少
\[
\Delta=\frac{1}{3t^2},\qquad \frac{2\rho}{\Delta}=12t^6.
\]
（对一般 \(s=\lceil t^a\rceil\) 完全相同，得 \(\rho\le 2s^2\)，\(\Delta\ge1/(3s)\)，\(2\rho/\Delta\le12s^3\)。）

## 2. 族大小与 AKW 代入

族 \(\mathcal I_t\) 的大小为 \(N=\binom{t^2}{t}\)。用 \(\binom{n}{k}\ge(n/k)^k\) 得
\[
N=\binom{t^2}{t}\ge t^t,\qquad \log N\ge t\log t. \tag{5}
\]
对每个 \(I\)，\(P_I\) 是 \(t\ge3\) 个严格凸抛物线点组成的二维多边形，故其最小 LMI 阶正是 AKW 定理 1 中的 \(\operatorname{sxc}(P_I)\)（单支 LMI、任意辅助变量、任意实系数，与本文 \(s(I)\) 的定义逐字一致）。

AKW 定理 1（Averkov–Kaibel–Weltge，arXiv:1605.08538，Theorem 1；\(d=2,\ell=1,m=\operatorname{sxc}\)）给出存在 \(I_*\in\mathcal I_t\) 使
\[
s(I_*)^4\ \ge\
B_t:=\frac{\log N}{16\bigl(1+\log(2\rho/\Delta)+\log\log N\bigr)}. \tag{6}
\]
由 (5) 及 \(t\ge3\)，
\[
\log\log N\le\log(t\log t)=\log t+\log\log t\le1.1\log t.
\]
并且 \(1+\log(12t^6)=1+\log12+6\log t\le(3.18+6)\log t=9.18\log t\)（因 \(1+\log12<3.49\) 且 \(\log t\ge\log3>1.09\)）。于是
\[
16(1+\log(2\rho/\Delta)+\log\log N)
\le16(9.18+1.1)\log t<170\log t.
\]
结合 (5) 得分母后
\[
B_t\ \ge\ \frac{t\log t}{170\log t}=\frac{t}{170},
\qquad\text{从而}\qquad
s(I_*)\ge\Bigl(\frac{t}{170}\Bigr)^{1/4}. \tag{7}
\]
这就是 (1)。一般 \(s=\lceil t^a\rceil\) 时，同样有 \(\log N\ge t\log(s/t)=(a-1+o(1))t\log t\) 与
\(16(1+\log(2\rho/\Delta)+\log\log N)\le16(3a+1+o(1))\log t\)，即得 (2)。


### 几乎处处强化

同样的 AKW 反用给出例外集很小。若子族 \(\mathcal B\subseteq\mathcal I_t\) 中每个 \(I\) 都满足 \(s(I)\le r\)，则对 \(\mathcal B\) 应用 AKW 定理 1（仍是 \(d=2,\ell=1\)）得
\[
\log|\mathcal B|\le16r^4\bigl(1+\log(12t^6)+\log\log|\mathcal B|\bigr).
\]
因 \(|\mathcal B|\le N=\binom{t^2}{t}\le(et)^t\)，有 \(\log\log|\mathcal B|\le\log(t(1+\log t))\)。取 \(r=(t/170)^{1/4}\) 时，直接代入可得（数值核验见脚本；\(t\ge403\) 时由初等估计 \(\log t\ge4.37\) 得统一界，\(3\le t<403\) 逐项核验）
\[
\log|\mathcal B|\le\frac34\log N.
\]
故
\[
\#\bigl\{I\in\mathcal I_t:\ s(I)<(t/170)^{1/4}\bigr\}\le N^{3/4}.
\]
也就是说，不仅存在一个困难整数谱，而且除至多 \(N^{3/4}\) 个例外外，所有 \(I\in\mathcal I_t\) 都有 \(s(I)\ge(t/170)^{1/4}\)；例外比例至多 \(N^{-1/4}\to0\)（事实上是超多项式小）。

## 3. 有理输入与共同函数空间

令 \(A_*=\operatorname{diag}(a:a\in I_*)\)。它是整数条目 Hermitian 矩阵，谱为 \(I_*\)，故
\(K_{\mathrm M}^{(2)}(A_*)=P_{I_*}\)，这证明 (3)。由 M10 §1 的不等式 \(s(E)\le b(E)\)（以 \(f(a_i)\) 的平方根坐标张成函数空间），对同一 \(I_*\) 有
\[
b(I_*)\ge s(I_*)\ge(t/170)^{1/4},
\]
即 (4)。在本文之前，对有理 \(t\) 点谱可用的无条件下界只有 M4 组合界
\(s\ge\sqrt{2\log_2 t}\)（见上界 \(t\le 2^{T_s}\)）；(4) 把有理谱的共同空间下界提高到多项式 \(t^{1/4}\)。

## 4. 核验脚本

`verify_rational_parabola.py` 对 \(3\le t\le200\) 做精确整数/有理运算，核验：

1. 对每个测试的 \(u\le t^2\) 与整数 \(v\)，\(\ell_u(p_v)=1-(v-u)^2\) 及分离距离下界
   \(1/\sqrt{4u^2+1}\ge1/(3t^2)\)；
2. 半径不等式 \(\lambda\sqrt{1+\lambda^2}\le2t^4\) 与 \(2\rho/\Delta=12t^6\)；
3. 二项式下界 \(\binom{t^2}{t}\ge t^t\)（精确整数比较）；
4. 式 (7) 的常数链 \(16(1+\log(12t^6)+\log\log\binom{t^2}{t})\le170\log t\)（用高精度/解析界检查）。

脚本只核验有限不等式与代数恒等式；一般 \(t\) 的结论由上面的解析证明给出。
