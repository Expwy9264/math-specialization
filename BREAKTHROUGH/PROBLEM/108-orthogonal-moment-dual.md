# M108｜Dual rigidity of orthogonal/sparse moment kernels for M104

## 1. Result and exact scope

Let $E=\{\lambda_1<\cdots<\lambda_t\}$, $t\ge5$, and
$$f(X)=\prod_{i=1}^t(X-\lambda_i),\qquad r=t-2.$$
Use all lower edges $(\lambda_j,\lambda_{j+1})$, $j<t$, and the upper edge
$(\lambda_1,\lambda_t)$. For an edge $e$ with endpoints $a,b$, put
$$Q_e(X)=(X-a)(X-b),\qquad p_e=f/Q_e,\qquad T_e=E\setminus\{a,b\}.$$
Thus $p_e$ has the $r$ simple roots $T_e$. On $T_e$,
$$p_e'(x)=\frac{f'(x)}{Q_e(x)}.$$

For $0\le D\le r-2$, define $\mathcal U_D$ to be the set of all functions
$u:E\to\mathbb R$ such that, **for every edge and every polynomial $R$ of
degree at most $D$**,
$$\sum_{x\in T_e}\frac{u(x)R(x)}{p_e'(x)}=0. \tag{1}$$
These are exactly the common linear relations that can be used uniformly with
the whole degree-$D$ polynomial feature space in M104. They may initially be
arbitrary real functions, arbitrary sparse power moments, or moments against
orthogonal/Newton polynomials; no first-segment-power assumption is built into
(1).

**Theorem (dual rigidity).** With $L:=r-2-D$,
$$\boxed{\mathcal U_D=\{U|_E:U\in\mathbb R[X],\ \deg U\le L\}.}$$
Consequently $\dim\mathcal U_D=L+1=r-D-1$. If a common function space $V$ is
cut out by independent relations from $\mathcal U_D$, then
$$\dim V\ge t-(L+1)=D+3.$$
Equality holds only when the relation space is the first $L+1$ power moments,
up to a change of basis. In particular, a sparse, orthogonal, or Newton basis
cannot add another universally valid relation.

This is an exact result for the uniform polynomial-feature interface. Unlike
M96's degree-certified lower bound, condition (1) does not assume at the outset
that the common relations are the first power moments. The new content is that
the full edge conditions themselves force precisely that relation space. The
result does not classify relations that happen to annihilate only a particular
SOS factor, and it is not a lower bound for arbitrary real function spaces or
arbitrary PSD lifts.

## 2. Proof

Define $z_i=u(\lambda_i)/f'(\lambda_i)$; the denominators are nonzero by
simplicity. For every edge and every $R$,
$$\begin{aligned}
\sum_{x\in T_e}\frac{u(x)R(x)}{p_e'(x)}
&=\sum_{x\in T_e}z_xR(x)Q_e(x)\\
&=\sum_{i=1}^t z_iR(\lambda_i)Q_e(\lambda_i).
\end{aligned}\tag{2}$$
The last sum includes the two endpoints for free because $Q_e$ vanishes there.
This also covers the upper edge: replacing M104's positively oriented upper
slack by $Q_e$ only changes a global sign and does not affect (1).

The lower-edge polynomials $Q_{1,2},\ldots,Q_{t-1,t}$ span
$\mathbb R_{\le2}[X]$. Indeed, for $j<t-1$,
$$Q_{j,j+1}-Q_{j+1,j+2}
=(\lambda_{j+2}-\lambda_j)(X-\lambda_{j+1}).$$
These $t-2$ linear polynomials span $\mathbb R_{\le1}[X]$, and adjoining any
one $Q_{j,j+1}$ adds a quadratic leading term. Therefore
$$\operatorname{span}\{RQ_e:\deg R\le D,\ e\text{ an edge}\}
=\mathbb R_{\le D+2}[X]. \tag{3}$$
Equation (2) now shows that $u\in\mathcal U_D$ if and only if
$$\sum_{i=1}^t z_iP(\lambda_i)=0
\qquad(P\in\mathbb R_{\le D+2}[X]). \tag{4}$$

The full-node Lagrange leading-coefficient identity is
$$\sum_{i=1}^t\frac{G(\lambda_i)}{f'(\lambda_i)}=0
\qquad(\deg G\le t-2). \tag{5}$$
If $U$ has degree at most $L$, then $UP$ in (4) has degree at most
$$L+D+2=r=t-2.$$
Thus $z_i=U(\lambda_i)/f'(\lambda_i)$ satisfies (4), proving one inclusion.
The polynomials $U|_E$ of degree at most $L$ form an $(L+1)$-dimensional
space, since $L<t$. On the other hand, (4) imposes $D+3$ independent linear
conditions on $z$, because evaluation of $\mathbb R_{\le D+2}[X]$ on $E$ is
injective. Hence its solution space has dimension $t-D-3=L+1$. The inclusion
and equality of dimensions prove the theorem. $\square$

Now let $f\in K[X]$ with $K\subseteq\mathbb R$. If the original relations are
$\tau(U_\ell g)$ with $U_\ell,g\in K[X]$, the classification over $\mathbb R$,
applied after reduction of $U_\ell$ modulo $f$, forces every universally valid
$U_\ell$ remainder to have degree at most $L$. That remainder again belongs to
$K[X]$. Newton's identities and power-sum descent therefore encounter no extra
hidden relation merely by changing to an orthogonal polynomial basis.

## 3. Positive-interpolation degree and asymptotic consequence

I record why this tradeoff cannot be combined with M104's positive-interpolation
step to obtain an $o(t)$ order. Write
$$d=\left\lfloor\frac{r-1}{2}\right\rfloor.$$
For each edge, M104's base data are $h_{0,x}=|f'(x)|$, and the base positive
interpolant $h_{T_e}$ has exact degree $2d$, positive leading coefficient, and
no real zero.

Suppose $H_e=\sum_{\nu=1}^{k_e}R_{e,\nu}^2$ with every
$\deg R_{e,\nu}\le D$, so $\deg H_e\le2D$. Suppose also that $H_e$ interpolates
M104's target data at a weight vector $h$ sufficiently close to $h_0$, as in
its positive-interpolation lemma. If $D<d$, then $2D<2d\le r-1$. Hence $H_e$
is the unique interpolant of degree at most $r-1$ and tends coefficient-wise
to $h_{T_e}$ as $h\to h_0$. The nonzero degree-$2d$ coefficient of the limit
then contradicts $\deg H_e\le2D$ for all sufficiently small perturbations.
Thus, after shrinking M104's neighbourhood if necessary,
$$D\ge d.$$
The number of squares $k_e$ is irrelevant. Combining this with the theorem
gives, in this uniform-feature positive-interpolation model,
$$\boxed{\dim V\ge d+3=\left\lfloor\frac{t+3}{2}\right\rfloor.}$$
This is linear in $t$ and therefore cannot recover or improve M15's
$O(t^{1/3})$ order. It does not by itself reprove the sharper even-parity
$K$-rational obstruction; that is a separate fixed-$V_L$ result. Nor does it
claim minimality outside the stated interface.

No new pencil is constructed here. M104's auxiliary bound $t-3$ and its
Slater proof remain unchanged; this note supplies neither a smaller auxiliary
bound nor a new strict-feasibility certificate.

## 4. What the argument rules out, and what remains open

The identity (3) is the precise obstruction to the proposed
Christoffel–Darboux/orthogonal-basis compression. Christoffel–Darboux can
change the coordinates used to describe $\mathbb R_{\le D}[X]$, but after
multiplication by all edge quadratics it still describes exactly
$\mathbb R_{\le D+2}[X]$. Dualizing gives (4), whose solution space is already
fully accounted for by (5). Thus there is no additional universal sparse or
orthogonal moment relation to exploit.

The argument deliberately does **not** exclude a certificate whose factors
possess accidental identities valid only for those particular factors, a
construction not uniformly valid on the full degree-$D$ feature space, or an
arbitrary non-polynomial function space. Those possibilities require a
different argument and are not addressed by this negative result.

## 5. Reproducible exact verification

`verify-orthogonal-moment-dual.py` uses rational arithmetic and all lower and
upper edges. For several nonuniform spectra and every $0\le D\le r-2$, it
checks:

1. the lower-edge quadratics have coefficient rank three;
2. the matrix of all left-hand relations in (1) has rank $D+3$;
3. it annihilates the Vandermonde evaluations of degrees $0,\ldots,L$;
4. every vector in an exact nullspace basis, when expressed in the full
   polynomial Vandermonde basis, has zero coefficients above degree $L$;
5. every base interpolant $h_{T_e}$ has exact degree $2d$ and the stated node
   values, in both parity branches.

Run:
```bash
python3 verify-orthogonal-moment-dual.py
```
The computation verifies the finite instances only; Sections 2–3 are the
complete general proof.
