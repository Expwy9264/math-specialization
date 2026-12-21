# M104｜A $K$-rational order-$(\lfloor t/2\rfloor+2)$ lift in the M102 framework

## 0. Result and precise scope

Let $K\subseteq\mathbb R$ be a field and let
\[
f(T)=\prod_{i=1}^t(T-\lambda_i)\in K[T],\qquad t\ge5,
\]
be monic and separable, with all roots real.  Put
\[
P_f=\operatorname{conv}\{(\lambda_i,\lambda_i^2):1\le i\le t\}.
\]
The edge slack polynomials are
\[
q_j(T)=(T-\lambda_j)(T-\lambda_{j+1})\quad(1\le j<t),
\qquad
q_t(T)=(T-\lambda_1)(\lambda_t-T).
\]

**Theorem.**  $P_f$ has a real symmetric PSD lift, strictly feasible over the real closed extension containing the roots, of order
\[
\boxed{s=\left\lfloor\frac t2\right\rfloor+2}
\]
with at most $t-3$ auxiliary variables, such that every coefficient of the pencil belongs to $K$.

More specifically, the factorization has precisely the relation-space form used in M102.  There are $h\in K[T]$ and a full-column-rank $t\times s$ matrix $B$ such that:

* the entries of column $a$ of $B$ are $(g_a(\lambda_i))_i$ for some $g_a\in K[T]$;
* $B^T\mathbf1=0$ and $h_i:=h(\lambda_i)>0$;
* with $b_i^T$ denoting row $i$ of $B$ and $U_i=h_i b_i b_i^T$, every edge has a PSD $W_e$ of rank at most two for which
  \[
  \operatorname{Tr}(U_iW_e)=q_e(\lambda_i)\qquad(1\le i\le t).
  \]
  Consequently $M_e=BW_eB^T$ satisfies
  \[
  M_e\succeq0,\quad \operatorname{rank}M_e\le2,\quad M_e\mathbf1=0,
  \quad (M_e)_{ii}=q_e(\lambda_i)/h_i,
  \quad \operatorname{col}M_e\subseteq\operatorname{col}B.
  \]
  If $W_e=A_eA_e^T$ with $A_e$ having two columns, the planar vectors $v_{e,i}=A_e^Tb_i$ obey $\sum_i v_{e,i}=0$ and $\|v_{e,i}\|^2=q_e(\lambda_i)/h_i$.  Thus **all** edges, not merely an individual one, fit the closed-polygon Gram model with the common $s$-dimensional relation space $\operatorname{col}B$.

For $t=5,6$ the order agrees with M102; for every $t\ge7$ it is strictly smaller than $t-1$.  No minimality is claimed.  The arbitrary-real $O(t^{1/3})$ order bound of M15 remains stronger asymptotically, so this theorem does not change $R_n$ or $B_n$.

The proof has four steps: a positive-interpolation perturbation, a common moment kernel, a two-square certificate for every edge, and power-sum Galois descent.

## 1. The base positive interpolant

We first record the M96 interpolation lemma in the notation needed below.  For distinct ordered real nodes $x_1<\cdots<x_r$, $r\ge2$, write $p_T(X)=\prod_{k=1}^r(X-x_k)$ and
\[
h_T(X)=\sum_{i=1}^r(-1)^{r-i}\prod_{k\ne i}(X-x_k).
\tag{1}
\]
Then
\[
h_T(x_i)=|p_T'(x_i)|,\qquad h_T(x)>0\quad(x\in\mathbb R),
\qquad \deg h_T=2\left\lfloor\frac{r-1}{2}\right\rfloor,
\tag{2}
\]
and the leading coefficient is positive.

Indeed, evaluation at a node gives the first equality.  The coefficient of $X^{r-1}$ is $\sum_i(-1)^{r-i}$, which is $1$ for odd $r$ and zero for even $r$; for even $r$, the coefficient of $X^{r-2}$ is a sum of consecutive positive gaps.  For the global positivity, at a nonnode $x$ use
\[
\frac{h_T(x)}{p_T(x)}=\sum_{i=1}^r\frac{(-1)^{r-i}}{x-x_i}.
\]
If $x_l<x<x_{l+1}$, split at $l$.  On the left, the reciprocals $1/(x-x_i)$ decrease as $i$ increases; on the right, $1/(x_i-x)$ decrease as $i$ increases.  Pairing consecutive terms in each alternating sum shows that both sides have the same sign as $p_T(x)$; at least one side is nonempty and strictly nonzero.  Hence $h_T(x)>0$.  This proves (2).

For each edge $e$, let $Z_e$ be its two endpoints and $T_e=E\setminus Z_e$, where $E=\{\lambda_1,\ldots,\lambda_t\}$.  Thus $|T_e|=r:=t-2$.  We use $T_e$ both for the node set and, when no confusion is possible, its ordered list.  Let $p_{T_e}$ and $h_{T_e}$ be as above.  On $T_e$,
\[
|f'|=q_e\,|p_{T_e}'|.
\tag{3}
\]

## 2. Positive interpolation after a small change of weights

Set
\[
D=\left\lfloor\frac r2\right\rfloor.
\]
Thus $2D=r-1$ for odd $r$ and $2D=r$ for even $r$.

For a positive weight vector $h=(h_i)_{i=1}^t$ and an edge $e$, define target values on $T_e$ by
\[
y_{e,i}(h)=\frac{q_e(\lambda_i)p_{T_e}'(\lambda_i)^2}{h_i}
\qquad(\lambda_i\in T_e).
\tag{4}
\]
At the base weights $h_{0,i}=|f'(\lambda_i)|$, equation (3) gives $y_{e,i}(h_0)=|p_{T_e}'(\lambda_i)|$.

**Positive-interpolation lemma.**  There is a neighbourhood of $h_0$ in $(0,\infty)^t$ such that, for every $h$ in that neighbourhood and every edge $e$, there is a polynomial $H_e$ satisfying
\[
H_e(X)>0\quad(X\in\mathbb R),\qquad \deg H_e\le2D,
\qquad H_e(\lambda_i)=y_{e,i}(h)\quad(\lambda_i\in T_e).
\tag{5}
\]
Moreover, $H_e$ can be chosen to vary continuously with $h$.

**Proof.**  Fix $e$ and suppress it temporarily.

*Odd $r$.*  There is a unique interpolating polynomial $H(y)$ of degree at most $r-1=2D$.  At $y=y(h_0)$ it is $h_T$, by (2).  Strict positivity is open here: $h_T$ has exact even degree $2D$, positive leading coefficient, and no real zero.  Coefficient-wise continuity of interpolation therefore gives (5) near the base data.

*Even $r$.*  Now $2D=r$.  For $\sigma\ge0$, let $H_\sigma(y)$ be the unique polynomial
\[
H_\sigma(y)=\sigma X^r+R(X),\qquad \deg R<r,
\]
interpolating the $r$ values $y$.  At the base data, $H_0(y(h_0))=h_T$, since $\deg h_T=r-2<r$.  By linearity,
\[
H_\sigma(y(h_0))=h_T+\sigma Q_T
\]
for a fixed polynomial $Q_T$ of degree at most $r$ whose degree-$r$ coefficient is $1$.

We claim that $h_T+\sigma Q_T>0$ for all sufficiently small $\sigma>0$.  Choose $R>0$ such that $Q_T>0$ outside $[-R,R]$.  On $[-R,R]$, $h_T$ has a positive minimum and $Q_T$ is bounded, so the assertion holds there for small $\sigma$; outside, both summands are nonnegative and $h_T$ is positive.  Fix one such $\sigma_e>0$.  The resulting base polynomial has exact even degree $r$ and positive leading coefficient $\sigma_e$.  Hence its strict positivity persists, under the continuous map $y\mapsto H_{\sigma_e}(y)$, for all $y$ sufficiently close to $y(h_0)$.

Taking the intersection of the finitely many edge neighbourhoods proves the lemma. $\square$

We now choose a rational weight with the required real-algebraic evaluations.  Let $h_*\in\mathbb R[X]$ interpolate the values $|f'(\lambda_i)|$.  Approximate its coefficients, coefficient-wise, by elements of $K$; this is possible because $\mathbb Q\subseteq K$ is dense in $\mathbb R$.  Evaluation at the finitely many roots is continuous.  Therefore there is $h\in K[X]$ for which $h_i=h(\lambda_i)$ is arbitrarily close to $h_{0,i}$, positive, and satisfies the lemma for every edge.  We fix such $h$ and $H_e$ for the rest of the proof.

## 3. One common moment kernel and all edge certificates

Define
\[
L=r-2-D\quad(\ge0),
\]
and the real function space
\[
V_L=\left\{v:E\to\mathbb R:\
\sum_{i=1}^t\lambda_i^\ell v(\lambda_i)=0\quad(0\le\ell\le L)\right\}.
\tag{6}
\]
The Vandermonde matrix of the first $L+1$ powers has full column rank, so
\[
\dim V_L=t-(L+1)=D+3=\left\lfloor\frac t2\right\rfloor+2=s.
\tag{7}
\]

Since $H_e>0$, a real univariate polynomial argument writes
\[
H_e=F_e^2+G_e^2,\qquad \deg F_e,\deg G_e\le D.
\tag{8}
\]
(For example, factor into real linear and conjugate quadratic factors and take the real and imaginary parts of one complex factor polynomial.)  Define two functions on $E$ by
\[
\psi_{e,\nu}(\lambda_i)=
\begin{cases}
R_{e,\nu}(\lambda_i)/p_{T_e}'(\lambda_i),&\lambda_i\in T_e,\\
0,&\lambda_i\in Z_e,
\end{cases}
\qquad R_{e,1}=F_e,\ R_{e,2}=G_e.
\tag{9}
\]
For $0\le\ell\le L$, we have $\ell+\deg R_{e,\nu}\le L+D=r-2$.  The Lagrange interpolation leading-coefficient identity on the $r$ nodes of $T_e$ therefore gives
\[
\sum_{i=1}^t\lambda_i^\ell\psi_{e,\nu}(\lambda_i)
=\sum_{x\in T_e}\frac{x^\ell R_{e,\nu}(x)}{p_{T_e}'(x)}=0.
\]
Thus $\psi_{e,\nu}\in V_L$.  In addition, (4), (5), (8), and (9) yield, at every root,
\[
q_e(\lambda_i)=h_i\big(\psi_{e,1}(\lambda_i)^2+\psi_{e,2}(\lambda_i)^2\big).
\tag{10}
\]
At an endpoint both sides are zero; at a nonendpoint it follows by dividing $H_e$ by $p_{T_e}'^2$.

### A basis defined over $K$

Let $\tau(g)=\sum_{i=1}^tg(\lambda_i)$ for $g\in K[X]$.  Newton's identities compute $\tau(X^m)$ from $f$, hence $\tau(g)\in K$.  Consider
\[
\mathcal P_L=\{g\in K[X]:\deg g<t,\ \tau(X^\ell g)=0\quad(0\le\ell\le L)\}.
\tag{11}
\]
The defining linear map has rank $L+1$ over $K$.  To see this, its square minor on powers $0,\ldots,L$ is
\[
\big(\tau(X^{\ell+k})\big)_{0\le\ell,k\le L}
=\big(\textstyle\sum_i\lambda_i^{\ell+k}\big)_{\ell,k}
=A^TA,
\]
where $A_{i k}=\lambda_i^k$.  It is positive definite over $\mathbb R$, hence nonsingular.  Consequently $\dim_K\mathcal P_L=s$.

After extending scalars to $\mathbb R$, evaluation at the roots gives a linear map $\mathcal P_L\otimes_K\mathbb R\to V_L$.  It is injective: a real polynomial in its kernel has $t$ roots and degree $<t$, hence is the zero polynomial, and a $K$-basis remains linearly independent after scalar extension.  Source and target both have real dimension $s$, so this evaluation map is an isomorphism.  Choose a $K$-basis $g_1,\ldots,g_s$ of $\mathcal P_L$ and set
\[
B_{ia}=g_a(\lambda_i),\qquad b_i^T=(B_{i1},\ldots,B_{is}).
\tag{12}
\]
Then $B$ has rank $s$, its column space is $V_L$, and $B^T\mathbf1=0$ because the $\ell=0$ condition occurs in (11).

Since each $\psi_{e,\nu}$ lies in $V_L$, there are real vectors $w_{e,\nu}\in\mathbb R^s$ with $\psi_{e,\nu}=Bw_{e,\nu}$.  Define
\[
W_e=w_{e,1}w_{e,1}^T+w_{e,2}w_{e,2}^T\succeq0,
\qquad U_i=h_i b_i b_i^T.
\]
Then (10) is exactly
\[
\operatorname{Tr}(U_iW_e)=q_e(\lambda_i).
\tag{13}
\]
All assertions in the second paragraph of Theorem 0 now follow, including the closed planar vectors described there.

## 4. The power-sum pencil and exact projection

We use the same moment parametrization as M102, but with the compressed vertex factors (12).  Let $p_m=\tau(X^m)$ and
\[
G=(p_{a+b})_{0\le a,b\le2},\qquad
\alpha(X;x,y)=(1,X,X^2)G^{-1}(1,x,y)^T.
\]
Vandermonde rank makes $G$ invertible, and $\alpha\in K[x,y,X]$.  Choose a $K$-basis $\kappa_1,\ldots,\kappa_{t-3}$ of
\[
\mathcal N_K=\{\kappa\in K[X]:\deg\kappa<t,\ \tau(\kappa)=\tau(X\kappa)=\tau(X^2\kappa)=0\}.
\]
It has dimension $t-3$ by the same Vandermonde argument.  Put
\[
c(X;x,y,u)=\alpha(X;x,y)+\sum_{j=1}^{t-3}u_j\kappa_j(X).
\]
Its evaluations always satisfy
\[
\sum_i c(\lambda_i;x,y,u)(1,\lambda_i,\lambda_i^2)=(1,x,y).
\tag{14}
\]
Conversely, for fixed $(x,y)$, every real vector with these first three moments differs from $(\alpha(\lambda_i;x,y))_i$ by an evaluation of an element of $\mathcal N_K\otimes_K\mathbb R$; again this uses injectivity of evaluation and equality of the two real dimensions.  Hence it is obtained for some real $u$.

Define the order-$s$ pencil entrywise by
\[
\boxed{\quad
X_{ab}(x,y,u)=\tau\!\left(c\,h\,g_a g_b\right),\qquad1\le a,b\le s.
\quad}
\tag{15}
\]
Every coefficient in (15) belongs to $K$.  Over the splitting field it is simply
\[
X(x,y,u)=\sum_{i=1}^t c(\lambda_i;x,y,u)h_i b_i b_i^T
=\sum_i c(\lambda_i;x,y,u)U_i.
\tag{16}
\]

For an edge $e$, (13), (14), and the definition of $\kappa_j$ give
\[
\operatorname{Tr}(X(x,y,u)W_e)
=\sum_i c(\lambda_i;x,y,u)q_e(\lambda_i)
=\ell_e(x,y),
\]
where $\ell_e$ is the affine edge inequality of $P_f$.  Thus $X\succeq0$ implies $(x,y)\in P_f$.

Conversely, if $(x,y)\in P_f$, choose $\beta_i\ge0$ with
$\sum_i\beta_i(1,\lambda_i,\lambda_i^2)=(1,x,y)$.  By the preceding paragraph there is $u$ for which $c(\lambda_i;x,y,u)=\beta_i$ for every $i$.  Then (16) gives $X=\sum_i\beta_iU_i\succeq0$.  This proves exact projection, with no additional equation on $(x,y)$.

Finally, at the centroid $(p_1/t,p_2/t)$, choose $u$ so that $c(\lambda_i)=1/t$.  There
\[
X=\frac1tB^T\operatorname{diag}(h_1,\ldots,h_t)B\succ0,
\]
because $h_i>0$ and $B$ has full column rank.  This completes the proof. $\square$

## 5. Quantifiers and consequences

* The only approximation is the coefficient-wise choice of $h\in K[X]$ in Section 2.  It is an existence proof, not a claim that sorting roots is a $K$-rational operation.  Once $h$ and the $K$-bases are fixed, (15) contains only power sums and $K$-polynomial operations.
* The dual matrices $W_e$ and the two-square factors are real; they need not have entries in $K$ because they are not coefficients of the output pencil.
* The construction covers every Galois group, including $S_t$, and every $t\ge5$.  It gives a strict improvement of M102's rational order for $t\ge7$.
* It does not prove that $\lfloor t/2\rfloor+2$ is minimal, and it does not alter M15's arbitrary-real upper bounds or the stated intervals for $R_n,B_n$.

## 6. Reproducible verification

Run
```bash
python3 verify-half-order-rational-lift.py
```
The script constructs the output coefficient matrices over $\mathbb Q$ and uses floating point only for independent numerical audits.  It checks:

1. a nonsplit seven-root example with $D=2,L=1$, producing an order-$5$ pencil (M102 would give order $6$), all seven edge slack identities, all common-basis residuals, and 21 convex-combination preimages;
2. a six-root example of the even-$r$ branch with a fixed positive degree-$r$ perturbation;
3. strict feasibility and positivity of the sampled preimage matrices.

Both cases pass.  The seven-root run has minimum Slater/random eigenvalue approximately $0.0013522$ and maximum pencil error approximately $6.41\times10^{-9}$; the six-root run has minimum approximately $0.005174$ and maximum pencil error approximately $1.34\times10^{-9}$.  These computations are checks of the formulas, not substitutes for the proof above.
