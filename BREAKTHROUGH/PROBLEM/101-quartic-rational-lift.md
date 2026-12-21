# M101｜Exact quartic case: an $S_4$ spectrum has no rational lift of order $<4$

## Scope and conclusion

Let $K$ be a formally real field, contained in a real closed field $\mathscr R$,
and let
$$f(T)=\prod_{i=1}^4(T-\lambda_i)\in K[T]$$
be separable, with $\lambda_1<\lambda_2<\lambda_3<\lambda_4$ in $\mathscr R$.
Write
$$P_f=\operatorname{conv}\{(\lambda_i,\lambda_i^2):1\le i\le4\}.$$

**Theorem.** If $P_f$ has a real symmetric PSD lift of order $3$ whose pencil
coefficients lie in $K$, then $\operatorname{Gal}(f/K)$ preserves the cycle of
four edges of $P_f$. Consequently, if $\operatorname{Gal}(f/K)=S_4$, no such
lift exists. Since orders $1,2$ cannot lift a full-dimensional polygon, the
smallest $K$-rational order is exactly $4$; the order-$4$ moment/Hankel lift
from M3 is $K$-rational.

In particular this applies to the generic real symmetric local matrix over
$K=\mathbb R(V_2)$ when $\operatorname{Gal}(f/K)=S_4$. It also applies to the
explicit rational matrix in M94, with
$$f(T)=T^4-T^3-53T^2+54T+390,\qquad \operatorname{Gal}(f/\mathbb Q)=S_4.$$

This is an exact resolution of the $K$-rational question for $D=4$ only. It
does not settle any $D>4$ case and gives no new asymptotic bound on $R_n$ or
$B_n$.

The proof has two ingredients: a rank drop for the unique auxiliary direction
of an order-$3$ quadrilateral lift, and a discriminant that sees precisely the
four exposed edges.

## 1. Normalization and the slack factors

Write the supposed lift, after only $K$-linear elimination of redundant
auxiliary coordinates, as
$$X(z,t)=A(z)+tQ\succeq0,\qquad z\in\mathscr R^2,$$
where $A$ is affine with coefficients in $K$, $0\ne Q\in\mathbb S^3(K)$, and
its projection is $P_f$. There is one effective auxiliary direction: none gives
a direct order-$3$ description of a quadrilateral, and M2/M3 give at most one
at this order. The affine hull of the feasible set is defined over $K$, so
choosing a basis of it and eliminating the other auxiliary coordinates uses
only $K$-linear algebra. No field-changing Slater normalization is needed. If
the common support had rank $<3$, compressing it would give a real lift of
order at most $2$, impossible for a quadrilateral. Thus a maximum-rank feasible
matrix is positive definite. Similarly, a nonzero PSD auxiliary
recession direction would either give such a low-order compression or make the
projection unbounded. Hence the lift is bounded and $Q$ is indefinite.

Label the edges cyclically, let $\ell_j(z)$ be their affine equations, and put
$v_i=(\lambda_i,\lambda_i^2)$. After harmless positive normalization of the
edge equations, M2/M3 supply $U_i,W_j\in\mathbb S^3_+$ such that
$$S_{ij}:=\ell_j(v_i)=\operatorname{Tr}(U_iW_j).$$

At $v_i$, the two incident dual factors have different zero patterns and
their image spaces have sum of dimension at least $2$. Both are complementary
to $U_i$, so $\operatorname{rk}U_i\le1$. The same argument at the two endpoints
of an edge gives $\operatorname{rk}W_j\le1$. All are nonzero, hence all eight
factors have rank $1$. Write
$$U_i=u_i u_i^T,\qquad W_j=w_jw_j^T,$$
and arrange the vectors as $C=(u_1\cdots u_4)$ and $D=(w_1\cdots w_4)$.

Both $C$ and $D$ have rank $3$. Indeed, if the $u_i$ spanned at most two
dimensions, every $w_j$, being orthogonal to the two independent endpoint
vectors of its edge, would lie in the same one-dimensional orthogonal
complement. Every incident pair of $w_j$ would then be dependent, a
contradiction. The other statement follows by interchanging the two sides.

Let $c\ne0$ be the affine dependence of the four output vertices:
$$\sum_{i=1}^4c_i(1,v_i)=0.$$
Such a vector is unique up to scale, and
$$Q_0:=\sum_i c_iU_i=C\operatorname{diag}(c)C^T$$
is a nonzero scalar multiple of $Q$ (it generates the same one-dimensional
auxiliary relation).

## 2. The auxiliary direction has rank two

Put $B=C^TD$, so $B_{ij}^2=S_{ij}$. Its zero pattern is
$$\begin{pmatrix}
0&*&*&0\\
0&0&*&*\\
*&0&0&*\\
*&*&0&0
\end{pmatrix}.$$
Define
$$T=B^T\operatorname{diag}(c)B=D^TQ_0D.$$
For every $j$, the slack column is affine in the vertex, hence
$$T_{jj}=\sum_i c_iS_{ij}=0.$$
The supports of columns $1,2,3,4$ of $B$ are respectively
$\{3,4\},\{1,4\},\{1,2\},\{2,3\}$. Therefore $T_{13}=T_{24}=0$, and $T$ has
the form
$$T=\begin{pmatrix}
0&a&0&d\\
a&0&b&0\\
0&b&0&c'\\
d&0&c'&0
\end{pmatrix}.$$
After partitioning the indices into $\{1,3\}$ and $\{2,4\}$, it has block form
$\left(\begin{smallmatrix}0&E\\F&0\end{smallmatrix}\right)$. Since $T$ is
symmetric, $F=E^T$. Thus
$\operatorname{rk}T=2\operatorname{rk}E$ is even.

Recall the dimensions $C,D\in\mathscr R^{3\times4}$, so
$D^T\in\mathscr R^{4\times3}$ and $\operatorname{rk}D=3$ makes $D^T$
injective. If $Q_0$ were nonsingular, then $Q_0D$ would also have rank $3$.
Sylvester's rank inequality (or injectivity of $D^T$ on the image of $Q_0D$)
would therefore give
$$\operatorname{rk}T=\operatorname{rk}(D^TQ_0D)
 \ge 3+3-3=3,$$
hence $\operatorname{rk}T=3$. This uses only nonsingularity, not positive
definiteness, of $Q_0$. It contradicts the even rank proved above. Hence $Q_0$
is singular. Since $Q_0$ is a nonzero indefinite symmetric matrix, it has rank
$2$ (and signature $(1,1)$).

## 3. The four edges are exactly the linear factors of a quartic

Because $\operatorname{rk}Q=2$, the determinant has the form
$$F(z,t):=\det X(z,t)=a(z)t^2+b(z)t+c(z),$$
with $a,b,c\in K[z]$ and
$$\deg a\le1,\qquad \deg b\le2,\qquad \deg c\le3.$$
Let
$$\Delta=b^2-4ac\in K[z],\qquad \deg\Delta\le4.$$

At an interior output $z$, the auxiliary fiber is a nondegenerate compact
interval, $F$ is positive on its interior, and $F$ vanishes at its two distinct
endpoints. Thus $\Delta(z)>0$; in particular $\Delta$ is not the zero
polynomial.

Now let $z_0$ lie in the relative interior of an exposed edge. Approach it by
interior outputs and take the unique maximum-determinant centers. The center
equations are $F_t=0$. Compactness gives a subsequential finite limit $t_0$,
and at that limit
$$F(z_0,t_0)=0,\qquad F_t(z_0,t_0)=0.$$
If $a(z_0)\ne0$, this is a double root, so $\Delta(z_0)=0$. If $a(z_0)=0$,
the two equations force $b(z_0)=0$ as well, and again $\Delta(z_0)=0$.
Consequently $\Delta$ vanishes on every edge line. Each of the four distinct
edge lines therefore divides $\Delta$. Since $\deg\Delta\le4$ and
$\Delta\ne0$,
$$\Delta=\kappa\,\ell_1\ell_2\ell_3\ell_4,\qquad \kappa\ne0,$$
and all four linear factors are simple.

## 4. Galois descent

Let $L/K$ be the splitting field of $f$. The normalized edge equations have
coefficients in $L$. Any $\sigma\in\operatorname{Gal}(L/K)$ fixes $a,b,c$ and
hence fixes $\Delta$. Unique factorization in $L[z]$, applied to the displayed
simple linear factors, shows that $\sigma$ permutes the four actual edge lines.
This proves the first assertion of the theorem.

Finally, in the ordering above, the edge pairs are
$$\{1,2\},\{2,3\},\{3,4\},\{1,4\}.$$
If the Galois group is $S_4$, a transposition interchanging roots $2$ and $3$
sends the secant through $(\lambda_1,\lambda_1^2)$ and
$(\lambda_2,\lambda_2^2)$ to the secant through roots $1$ and $3$. The latter
is a diagonal, not an edge. So the edge cycle is not preserved, and the assumed
order-$3$ lift cannot exist.

M3's order-$4$ Hankel/moment lift has coefficients obtained rationally from
$f$, so the rational minimum is $4$.

## 5. Reproducible checks

`verify-quartic-rational-lift.py` reconstructs order-$3$ pencils for two explicit split
spectra, checks all slack identities and the rank drop, and verifies that the
quadratic discriminant is exactly the product of the four true edge equations
(the resultant additionally has the spurious leading-coefficient factor). It
also checks the M94 quartic's four real roots and Galois group with SymPy.
These computations verify the algebra in small examples; the proof above is
independent of them.
