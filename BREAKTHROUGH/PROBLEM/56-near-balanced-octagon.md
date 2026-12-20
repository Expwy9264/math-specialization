# M56｜一个射影正则八谱的近平衡四阶分解

## 结论与范围

正则八边形有一个四阶实对称 PSD 松弛因子分解，其因子空间满足
$$
\boxed{u=5,\qquad w=7,\qquad
\dim(\mathcal U+\mathcal W)=10,\qquad \dim(\mathcal U\cap\mathcal W)=2.}
$$
八个顶点因子全为秩二，八个边因子全为秩一。因此 $u+w=T_4+2$，属于差一维饱和的近平衡，不能自动降为 M30 的 $w=3$ 或依赖秩一曲线。

有界射影变换把同一数据传给一个显式八点谱矩多边形。该实例与 M55 的精确饱和假设 $u+w=T_s+3$ 不矛盾；它只排除近平衡时的无条件结构简化，不分类一般阶四提升，也不给出全局下界。

## 1. 显式因子与尺寸核验

采用 [Bhardwaj, arXiv:2610.04498v1，§7，Theorem 7.1、Remark 7.2](https://arxiv.org/html/2610.04498v1#S7) 的构造并写出因子。取 $h>1$ 和
$$a=\sqrt{2(1-h^{-1})},\quad b=\sqrt{2(1+h^{-1})},\quad
\rho=\frac h{h+1},\quad\alpha=\frac{a+b}2,\quad\beta=\frac{a-b}2,$$
$$a_\varepsilon=\sqrt{2(1-\varepsilon/h)},\qquad
b_\varepsilon=\sqrt{2(1+\varepsilon/h)}.$$
对 $s,t,\varepsilon\in\{\pm1\}$，令
$$q_{s,t,\varepsilon}=(1,\varepsilon,sa_\varepsilon,tb_\varepsilon)^T,
\qquad W_{s,t,\varepsilon}=q_{s,t,\varepsilon}q_{s,t,\varepsilon}^T,$$
以及
$$c_{u_s}=\frac12(\alpha,\beta,-s,0)^T,\qquad
c_{v_t}=\frac12(\alpha,-\beta,0,-t)^T,$$
$$c_{w_\pm}=\frac1{\sqrt2}(1,\mp1,0,0)^T.$$
八个顶点因子为
$$D_{s,t}=\tfrac12(c_{u_s}c_{u_s}^T+c_{v_t}c_{v_t}^T),$$
$$X_s=\rho c_{u_s}c_{u_s}^T+(1-\rho)c_{w_-}c_{w_-}^T,$$
$$Y_t=\rho c_{v_t}c_{v_t}^T+(1-\rho)c_{w_+}c_{w_+}^T.$$
它们分别对应顶点 $(s/2,t/2)$、$(\pm\rho,0)$、$(0,\pm\rho)$。注意 $Y_t$ 中 $\rho$ 乘 $c_{v_t}$、$1-\rho$ 乘 $c_{w_+}$，不可误换。边松弛为
$$
\ell_{s,t,\varepsilon}(x,y)=1-s(1-\varepsilon/h)x-t(1+\varepsilon/h)y.
$$
逐项代入构造即得到全部 $8\times8$ 个松弛等式；每个 $W$ 秩一，每个 $D,X,Y$ 的两个独立外积向量使其秩二。

对顶点因子按
$$D_{++},D_{+-},D_{-+},D_{--},X_+,X_-,Y_+,Y_-$$
排序，三个精确依赖关系为
$$D_{--}=D_{+-}+\frac1{2\rho}(X_--X_+),\qquad
D_{-+}=D_{++}+\frac1{2\rho}(X_--X_+),$$
$$Y_-=Y_++2\rho(D_{+-}-D_{++}).$$
其余五个矩阵线性独立，故 $u=5$。同一上三角坐标精确消元还给 $w=7$、联合张成维数 $10$，交维数由 $5+7-10$ 得 $2$。这可由有理特化
$$h=25/7,\qquad a=6/5,\qquad b=8/5,\qquad\rho=25/32$$
及正则值 $h=1+\sqrt2$ 分别逐条复核。

## 2. 到八点谱矩体的射影转移

令 $a_k=\cot(\pi/4+\pi k/8)$，$k=0,\ldots,7$，其中 $a_6=\infty$；取 $\tau(z)=1/(z-2)$ 及 $\tau(\infty)=0$。显式计算并按实数排序得
$$
\begin{aligned}
E=\Big\{&-1,\ -\frac{3+\sqrt2}{7},\ -\frac12,\ 1-\sqrt2,\\
&-\frac13,\ \frac{\sqrt2-3}{7},\ 0,\ 1+\sqrt2\Big\}.
\end{aligned}
$$
由 M20 §4 的圆锥参数化，$B_\tau\circ\Phi$ 把正则八边形映到 $P_E=\operatorname{conv}\{(e,e^2):e\in E\}$；极点不接触所选顶点，故在整个紧致八边形上有界。

射影转移只是把每个松弛条目变为正行缩放、正列缩放和重排。若目标边与源边满足
$$
\ell_j'(F(v_i))=\kappa_j\ell_j(v_i)/W(v_i),
\qquad \kappa_j,W(v_i)>0,
$$
则源因子变为 $U_i/W(v_i)$ 和 $\kappa_jW_j$ 即得目标因子。缩放可逆并保持每项秩、双方各自张成维数和交维数。所以显式谱 $E$ 也具有同一 $(u,w,\dim I)=(5,7,2)$ 和联合满张成的四阶分解。

## 3. 剩余缺口

本结果是一个射影正则谱实例，不是任意代数谱或任意四阶分解的分类。它没有给出精确饱和的反例，也没有增长族、超越度改进或指数界。后续若研究近平衡 $w>3$，必须允许这里的顶点秩二、交维数二和补空间维数 $u-3=2$、$w-3=4$，不能把 $w=3$ 或秩一轨迹作为无损失的起点。
