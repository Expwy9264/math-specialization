# M102｜A rational order-$(t-1)$ lift for every real spectrum with $t\ge5$

## 0. Result and scope

For a monic separable polynomial
\[
f(T)=\prod_{i=1}^t(T-\lambda_i),\qquad \lambda_1<\cdots<\lambda_t,
\]
write
\[
P_f=\operatorname{conv}\{(\lambda_i,\lambda_i^2):1\le i\le t\}.
\]
The edges have slack polynomials
\[
q_k(T)=(T-\lambda_k)(T-\lambda_{k+1})\quad(1\le k<t),\qquad
q_t(T)=(T-\lambda_1)(\lambda_t-T).
\]
Thus $q_k(\lambda_i)\ge0$, and the corresponding affine inequalities define $P_f$.

**Theorem A.** Let $K\subseteq\mathbb R$ be a field and let $f\in K[T]$ be monic and separable of degree $t\ge5$, with all its roots real. Then $P_f$ has a real symmetric PSD lift
\[
X(x,y,u_1,\ldots,u_{t-3})\succeq0
\]
of order $t-1$, with $t-3$ auxiliary variables, whose every coefficient is in $K$. The pencil is given explicitly by symmetric power sums of the roots, hence does not require taking a root or sorting roots in order to write its entries.

No hypothesis on $\operatorname{Gal}(f/K)$ is needed. In particular, for every $t\ge5$ there are $S_t$ examples with a $K$-rational lift of order $t-1<t$. Consequently M101's exclusion for $S_4$ does not extend to a general exclusion of $r<t$ for $S_t$.

For $t=4$, the same construction works only when an additional non-strict equality condition admits an equivariant weight; M101 shows that this cannot happen for $S_4$. For $t=3$, order two is impossible for a full-dimensional polygon.

This is only a one-order improvement of M3's rational $(t,t-3)$ formula. It does not determine the minimum order when $t\ge5$, and it does not change any asymptotic bound on $R_n$ or $B_n$.

The proof has three independent ingredients: a Lagrange-distance polygon lemma, a symmetric PSD slack factorization, and Galois descent by power sums.

## 1. A distance-product polygon lemma

For distinct real numbers $x_1,\ldots,x_n$, define
\[
a_i=\prod_{j\ne i}|x_i-x_j|^{-1/2}\qquad(1\le i\le n).
\]

**Lemma 1 (Lagrange-distance lemma).** For every $i$,
\[
a_i\le\sum_{k\ne i}a_k.
\]
If $n\ge3$, the inequality is strict. If $n=2$, it is equality.

**Proof.** Fix $i$. For $k\ne i$, consider the Lagrange basis polynomial on the nodes $\{x_j:j\ne i\}$:
\[
L_k(T)=\prod_{j\ne i,k}\frac{T-x_j}{x_k-x_j}.
\]
Put $R_k=|L_k(x_i)|$. Cancellation of the factor $|x_i-x_k|$ gives
\[
R_k=\prod_{j\ne i,k}\frac{|x_i-x_j|}{|x_k-x_j|}
=\left(\frac{a_k}{a_i}\right)^2.
\]
Constant interpolation gives $\sum_{k\ne i}L_k(T)=1$, hence
\[
\sum_{k\ne i}R_k\ge\left|\sum_{k\ne i}L_k(x_i)\right|=1.
\]
Since $\sqrt{\sum R_k}\le\sum\sqrt{R_k}$,
\[
\sum_{k\ne i}a_k
=a_i\sum_{k\ne i}\sqrt{R_k}
\ge a_i\sqrt{\sum_{k\ne i}R_k}\ge a_i.
\]
For $n\ge3$ there are at least two positive $R_k$, so the square-root inequality is strict. For $n=2$, the only $R_k$ is $1$. $\square$

We also record the elementary closed-polygon criterion. Given nonnegative lengths $\ell_1,\ldots,\ell_n$, there are planar vectors $v_i$ with
\[
\sum_i v_i=0,\qquad \|v_i\|=\ell_i
\]
if and only if the largest length is at most the sum of all the others (with the evident degenerate conventions for $n=1,2$). Indeed, order the lengths increasingly and put $A=\ell_1+\cdots+\ell_{n-2}$, $M=\ell_{n-1}$, $L=\ell_n$. The condition is equivalent to $|L-M|\le A\le L+M$. Thus the first $n-2$ vectors can be put on one ray and the last two can close the resulting triangle. This also gives a deterministic algorithm used in the verification script.

## 2. The equivariant vertex factors

Let $K$ be formally real, with a fixed real closed extension $\mathscr R$ containing the roots. Define the power sums and the trace functional
\[
p_m=\sum_{i=1}^t\lambda_i^m\in K,\qquad
\tau(g)=\sum_{i=1}^tg(\lambda_i)\in K\quad(g\in K[T]).
\]
Newton's identities compute $p_m$ rationally from $f$. For $1\le a\le t-1$, define
\[
\psi_{i,a}=\lambda_i^a-\frac{p_a}{t},\qquad
\psi_i=(\psi_{i,1},\ldots,\psi_{i,t-1})^T\in\mathscr R^{t-1}.
\]
Let $C$ be the $t\times(t-1)$ matrix whose rows are $\psi_i^T$. Then
\[
C\mathbf1=0,\qquad \operatorname{rank}C=t-1.
\]
For the rank assertion, first note that the uncentered power matrix has rank $t-1$. If centering created a kernel vector, a polynomial $q(T)$ of degree at most $t-1$, with zero constant term, would be constant on all $t$ roots; then $q-c$ would have $t$ roots and would force $q=c=0$.

Choose $h\in K[T]$ and assume for the moment only that $h(\lambda_i)>0$ for every $i$. Define rank-one PSD matrices
\[
U_i=h(\lambda_i)\psi_i\psi_i^T\in\mathbb S_+^{t-1}(\mathscr R).
\]
These are equivariant: every $\sigma\in\operatorname{Gal}(f/K)$ satisfies
\[
\sigma(U_i)=U_{\sigma(i)}.
\]
This uses the centered algebraic vectors $\psi_i$, not rational index vectors such as $e_i-t^{-1}\mathbf1$; the latter would not have the required entrywise Galois action.

For an edge $e$, set
\[
d_{e,i}=\frac{q_e(\lambda_i)}{h(\lambda_i)},\qquad \ell_{e,i}=\sqrt{d_{e,i}}.
\]
Assume that for every $e$ these lengths satisfy the closed-polygon criterion. Choose vectors $v_{e,i}\in\mathscr R^2$ with $\sum_i v_{e,i}=0$ and $\|v_{e,i}\|=\ell_{e,i}$, and let $M_e$ be the Gram matrix of these vectors. Then
\[
M_e\succeq0,\qquad M_e\mathbf1=0,\qquad (M_e)_{ii}=d_{e,i}.
\]
Because the columns of $C$ are exactly $\mathbf1^\perp$, there is a PSD matrix $W_e$ with $M_e=CW_eC^T$; explicitly one may take
\[
W_e=(C^TC)^{-1}C^TM_eC(C^TC)^{-1}.
\]
It follows that
\[
\operatorname{Tr}(U_iW_e)=h(\lambda_i)(M_e)_{ii}=q_e(\lambda_i).
\tag{1}
\]

### 2.1. Why the weights $|f'(\lambda_i)|$ work

For an edge with endpoints $\lambda_a,\lambda_b$, put $S=\{\lambda_j:j\ne a,b\}$. At the target weights $h_*(\lambda_i)=|f'(\lambda_i)|$, every $i\in S$ has
\[
\ell_{e,i}^2
=\frac{|(\lambda_i-\lambda_a)(\lambda_i-\lambda_b)|}
{\prod_{j\ne i}|\lambda_i-\lambda_j|}
=\prod_{j\in S\setminus\{i\}}|\lambda_i-\lambda_j|^{-1}.
\]
Lemma 1, applied to $S$, therefore proves the closed-polygon condition. It is strict when $|S|=t-2\ge3$, namely exactly when $t\ge5$. When $t=4$, Lemma 1 gives only equality between two lengths, so an arbitrarily small perturbation of the weights cannot be used to preserve the condition.

## 3. A power-sum pencil and its projection

Let
\[
G=(p_{a+b})_{0\le a,b\le2}.
\]
The Vandermonde rank of the roots makes $G$ invertible. Define
\[
\alpha(T;x,y)=(1,T,T^2)G^{-1}(1,x,y)^T\in K[x,y,T].
\]
By construction,
\[
\sum_i\alpha(\lambda_i;x,y)=1,\qquad
\sum_i\alpha(\lambda_i;x,y)\lambda_i=x,\qquad
\sum_i\alpha(\lambda_i;x,y)\lambda_i^2=y.
\tag{2}
\]
Next let $\kappa_1,\ldots,\kappa_{t-3}\in K[T]$ be a basis of
\[
\mathcal N_K=\{\kappa:\deg\kappa<t,\ \tau(\kappa)=\tau(T\kappa)=\tau(T^2\kappa)=0\}.
\]
The defining map has rank three, so the displayed dimension is correct. Put
\[
c(T;x,y,u)=\alpha(T;x,y)+\sum_{q=1}^{t-3}u_q\kappa_q(T)
\]
and define the order-$(t-1)$ pencil
\[
\boxed{\quad
X(x,y,u)=\sum_{i=1}^t c(\lambda_i;x,y,u)h(\lambda_i)\psi_i\psi_i^T.
\quad}\tag{3}
\]
Its entries can be written without roots as
\[
X_{ab}=\tau\!\left(c\,h\,(T^a-p_a/t)(T^b-p_b/t)\right),
\qquad 1\le a,b\le t-1.
\]
Thus every coefficient of $x,y,u_q$ in $X$ belongs to $K$. Equivalently, (3) is fixed by Galois conjugation because $c$ is equivariant and $\sigma(U_i)=U_{\sigma(i)}$.

**Theorem B (general factorization theorem).** With $K,\mathscr R,f,h$ as above, if $h(\lambda_i)>0$ and every edge satisfies the closed-polygon condition, then (3) is a $K$-rational order-$(t-1)$ lift of $P_f$ with $t-3$ auxiliary variables.

**Proof.** For each edge, (1), (2), and the definition of $\kappa_q$ give
\[
\operatorname{Tr}(X(x,y,u)W_e)=\ell_e(x,y),
\]
where $\ell_e$ is the affine edge inequality represented by $q_e$. If $X\succeq0$, the right side is nonnegative, so $(x,y)\in P_f$.

Conversely, let $(x,y)\in P_f$. Choose $\beta_i\ge0$ with
\[
\sum_i\beta_i(1,\lambda_i,\lambda_i^2)=(1,x,y).
\]
The vectors $(\beta_i)$ and $(\alpha(\lambda_i;x,y))$ differ by an element of the kernel of the first three moment equations. The evaluations of $\kappa_1,\ldots,\kappa_{t-3}$ span that kernel. Hence there is $u$ for which $c(\lambda_i;x,y,u)=\beta_i$ for every $i$, and (3) gives $X=\sum_i\beta_iU_i\succeq0$. This proves exact projection.

Finally, choose $u$ so that $c(\lambda_i)=1/t$ at the centroid $(p_1/t,p_2/t)$. There $X=t^{-1}\sum_iU_i\succ0$, because $h(\lambda_i)>0$ and the $\psi_i$ span $\mathscr R^{t-1}$. Thus the lift is strictly feasible. $\square$

## 4. Proof of Theorem A and the generic real function-field case

For $K\subseteq\mathbb R$, let $h_*\in\mathbb R[T]$ interpolate
\[
h_*(\lambda_i)=|f'(\lambda_i)|.
\]
Section 2.1 shows that all edge polygon inequalities are strict for $t\ge5$. These conditions, together with $h_*(\lambda_i)>0$, remain valid in an open neighborhood of the coefficient vector of $h_*$. Since $K$ contains $\mathbb Q$, it is dense in $\mathbb R$; approximate the coefficients of $h_*$ by elements of $K$. We obtain $h\in K[T]$ satisfying all the strict conditions. Theorem B now proves Theorem A. Reducing $h$ modulo $f$ if desired gives $\deg h<t$.

### Generic real rational-function coefficients

The same argument covers the generic real symmetric local family over $K=\mathbb R(V)$, after choosing a real germ order. At a real parameter point $v_0$ where the specialized $f$ has $t$ distinct real roots, choose $h\in\mathbb R[T]$ interpolating $|f'|$ at those specialized roots. The simple real roots and all the strict inequalities persist on a real neighborhood of $v_0$. In the order of real analytic/Puiseux germs at $v_0$, Theorem B therefore applies, while (3) still has coefficients in $K=\mathbb R(V)$. In particular, the generic $S_D$ local spectrum has a $K$-rational order-$(D-1)$ lift for $D\ge5$. This germ statement does not assert one polynomial weight valid at every real parameter point, nor does it assert any non-Archimedean general-field analogue of the density step.

## 5. An exact $S_5$ example

Take
\[
f(T)=T^5-10T^3-5T^2+10T+5,
\qquad h(T)=T^4+5T^2+9T+11.
\]
SymPy certifies five real roots and $\operatorname{Gal}(f/\mathbb Q)=S_5$. The formulas above produce a rational $4\times4$ pencil with two auxiliary variables. The two moment-kernel polynomials are
\[
\begin{aligned}
\kappa_1&=T^3-\frac{36}{55}T^2-\frac{413}{55}T-\frac{21}{55},\\
\kappa_2&=T^4-\frac{533}{55}T^2-\frac{219}{55}T+\frac{372}{55}.
\end{aligned}
\]
The complete five rational matrices are printed by the script and stored in `verify-secant-polygon-lift-output.txt`.

The script uses exact real-algebraic sign tests to verify $h(\lambda_i)>0$ and all $15$ strict polygon inequalities, and an exact rational LDL decomposition to certify a Slater point. It additionally constructs all edge factors and checks every slack identity numerically. The minimum strict polygon margin is approximately $0.139607120758$; the maximum edge-identity error is approximately $7.11\times10^{-11}$. One hundred random convex-combination preimages were PSD; the smallest sampled eigenvalue was approximately $0.07277$.

Run:
```bash
python3 verify-secant-polygon-lift.py
```

## 6. Consequences and non-consequences

- M101 remains correct: $t=4$ is the degenerate boundary of the distance lemma, and its $S_4$ obstruction is exact.
- For every $t\ge5$, rationality and full Galois group $S_t$ do **not** exclude order $t-1$. Thus any general $S_t$ proof of rational $r\ge t$ is false.
- The result does not say that $t-1$ is minimal, and it gives no new lower bound.
- It improves only a coefficient-field upper bound by one order. The existing intervals for the arbitrary-real local quantities remain
  \[
  c_0n^{5/4}\le R_n\le C2^{n/3},\qquad
  c_1n^{5/3}\le B_n\le24\,2^{n/2}.
  \]
  Hence this result changes neither $R_n$ nor $B_n$.
