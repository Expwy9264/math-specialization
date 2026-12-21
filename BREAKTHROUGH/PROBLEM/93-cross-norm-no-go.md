# M93｜交叉范数谱接口障碍及其一节化的尺寸等价

## 0. Scope

For a finite set \(E=\{a_1<\cdots<a_t\}\subset\mathbb R\), write
\[
P_E=\operatorname{conv}\{(a,a^2):a\in E\}.
\]
This note concerns only the following two cross-norm interfaces.

1. **Direct shadow interface:** \(P_E\), or \(E\) itself, is an affine image of the unit ball of a norm (in particular, an injective, projective, Schatten, or operator cross norm), possibly after adding finitely many auxiliary coordinates.
2. **Support-pencil interface:** for a real linear matrix pencil \(J(v)\), one requires an identity such as
   \[
   h_{P_E}(v)=c\cdot v+\|J(v)\|,
   \]
   where \(\|\cdot\|\) is any norm, including a cross norm.

Both are proved impossible in the nondegenerate cases. Pointwise formulas \(a=\|X_a\|\) are a different, much weaker assertion and imply nothing about a common LMI; Section 4 makes this quantifier distinction explicit.

Finally, Section 5 analyses the apparent workaround of taking a linear section of a centrally symmetric norm ball. The **existence** of such a formulation is equivalent to the original LMI problem, up to matrix order \(2s+2\); it is not a new lower- or upper-bound mechanism merely by virtue of being a norm formulation. No assertion is made about an unrelated use of tensor norms.

All vector spaces are real and finite-dimensional. A norm need not be Euclidean, but by definition its unit ball is centrally symmetric. No continuity, semialgebraic stratification, coefficient-field, or local-Hamiltonian assumption is needed for Theorems 1--3.

## 1. Parabolic polygons are not centrally symmetric

**Lemma 1.** Every point \((a_i,a_i^2)\) is an extreme point of \(P_E\). The body \(P_E\) is centrally symmetric if and only if \(t\le2\).

**Proof.** Strict convexity of \(a\mapsto a^2\) gives the first assertion: the affine functional \(2a_ix-y\) attains its unique maximum over the parabola at \(a=a_i\), and hence over \(P_E\) at \((a_i,a_i^2)\).

A point and a segment are centrally symmetric. Suppose conversely that \(t\ge3\) and \(P_E\) is centrally symmetric about \(z=(u,v)\). The map \(p\mapsto2z-p\) permutes its extreme points. Thus for every \(i\) there is a \(j\) with
\[
a_j=2u-a_i,\qquad a_j^2=2v-a_i^2.
\]
Eliminating \(a_j\) yields
\[
a_i^2-2ua_i+(2u^2-v)=0. \tag{1}
\]
Hence all \(a_1,\ldots,a_t\) are roots of one quadratic polynomial. This is impossible when \(t\ge3\). \(\square\)

In particular, reflection symmetry \((x,y)\mapsto(-x,y)\) of a symmetric spectrum does **not** imply central symmetry \((x,y)\mapsto-(x,y)\) or central symmetry after a translation.

## 2. Direct norm-ball shadows cannot encode the spectrum or its polygon

**Theorem 1 (polygon shadow).** Let \(B\) be the unit ball of any norm, in any finite-dimensional real auxiliary space, and let \(T\) be affine. If \(P_E=T(B)\), then \(t\le2\).

**Proof.** A norm satisfies \(\|-z\|=\|z\|\), so \(B=-B\). Every affine image is therefore centrally symmetric. Apply Lemma 1. \(\square\)

This covers direct linear images after adding auxiliary variables, because auxiliary variables are precisely the coordinates in the domain of \(T\). It also covers an identity \(P_E-c=T(B)\), after translating \(P_E\).

**Theorem 2 (finite-spectrum shadow).** If \(E=T(B)\) for an affine map \(T\) and a norm ball \(B\), then \(t=1\).

**Proof.** \(B\) is convex and hence connected, so \(T(B)\) is connected. A finite subset of \(\mathbb R\) with at least two points is disconnected. \(\square\)

The two obstructions are different: Theorem 2 already rules out a nonconstant one-dimensional spectral shadow, while Theorem 1 rules out encoding the desired two-dimensional convex hull even after convexification.

## 3. Support functions of norm pencils have the same obstruction

For a compact convex \(K\subset\mathbb R^d\), write \(h_K(v)=\sup_{x\in K}v\cdot x\).

**Theorem 3.** Let \((V,\|\cdot\|)\) be any normed real vector space, let \(J:\mathbb R^d\to V\) be linear, and let \(c\in\mathbb R^d\). If \(t\ge3\), there cannot be an identity
\[
h_{P_E}(v)=c\cdot v+\|J(v)\|\qquad(v\in\mathbb R^d). \tag{2}
\]
In particular, no such identity exists for an operator-norm or Schatten-norm pencil \(J(v)=\sum_i v_iF_i\), of any matrix order.

**Proof.** Since \(\|J(-v)\|=\|J(v)\|\), equation (2) implies
\[
h_{P_E-c}(v)=h_{P_E-c}(-v)=h_{-(P_E-c)}(v).
\]
Two compact convex sets with the same support function coincide. Thus \(P_E-c\) is centrally symmetric, contrary to Lemma 1. \(\square\)

Allowing an affine rather than linear pencil in a positively homogeneous support identity does not bypass the theorem. If
\[
h_K(v)=\|F_0+J(v)\|
\]
for all \(v\), replace \(v\) by \(\tau v\) with \(\tau>0\), use \(h_K(\tau v)=\tau h_K(v)\), and let \(\tau\downarrow0\). This gives \(\|F_0\|=0\), hence \(F_0=0\). A similar remark applies to (2).

## 4. Pointwise SVD or norm formulas are not a common certificate

The preceding results do not depend on the trivial observation that an individual real number can be written as a norm. It is important not to replace the common-lift quantifier by the pointwise one.

For example, for every \(u,h\in\mathbb R\), the real symmetric matrix
\[
X_{u,h}=\begin{pmatrix}u&h\\h&-u\end{pmatrix}
\]
has eigenvalues \(\pm\sqrt{u^2+h^2}\), so
\[
\sqrt{u^2+h^2}=\|X_{u,h}\|_{\mathrm{op}}. \tag{3}
\]
Thus every such root has a fixed-order \(2\times2\) SVD/operator-norm witness. Nevertheless, M79 constructs, for every sufficiently large \(q\), a set of \(2^q\) such roots (with a common \(h\)) and a subset \(R_{I_*}\) for which
\[
s(P_{R_{I_*}})\ge2^{q/4-o(q)}, \tag{4}
\]
where \(s\) is the minimum real symmetric LMI order with arbitrary finite real auxiliary variables. The actual local Hamiltonian in M79 realizes a larger symmetric spectrum with a small lift; (4) concerns a positive-root subset and is not an \(R_n\) lower bound. We use it only to prove the quantifier separation
\[
(\forall a\in E\ \exists X_a:\ a=\|X_a\|)
\quad\not\Longrightarrow\quad
P_E\text{ has a small common LMI}. \tag{5}
\]
The matrices in (3) all have order two, and the lower bound (4) still holds. Thus the displayed pointwise hypothesis in (5), taken for a positive set \(E\), does not bound the common-lift order. Consequently, a list of local SVD calculations, by itself, gives neither an upper nor a lower bound for the common parabolic polygon.

Likewise, a bound on each individual dual norm evaluation \(h_{P_E}(v)\) at finitely many \(v\) is not (2): equation (2) is one identity for every direction, with one pencil and one norm.

## 5. The one-section workaround collapses to the original LMI problem

A norm ball is centrally symmetric, but an asymmetric convex body can be a linear section of a centrally symmetric one. For \(t\ge3\), define
\[
\widehat P_E=\operatorname{conv}\bigl((P_E,1)\cup(-P_E,-1)\bigr)
\subset\mathbb R^3. \tag{6}
\]
This body is centrally symmetric and full-dimensional, and
\[
P_E=\{x:(x,1)\in\widehat P_E\}. \tag{7}
\]
Its Minkowski gauge is therefore a norm on \(\mathbb R^3\). Thus abstract norm language alone cannot exclude the section version. The following exact size equivalence shows what does—and does not—survive.

**Theorem 4.** Let \(P\subset\mathbb R^d\) be any compact convex set having a real symmetric LMI lift of matrix order \(s\) with \(m\) auxiliary variables, and define \(\widehat P\) as in (6). Then \(\widehat P\) has a real symmetric LMI lift of order at most \(2s+2\) with at most \(2m+2d\) auxiliary variables. Conversely, every order-\(r\) LMI lift of \(\widehat P\) gives an order-\(r\) lift of \(P\) by substituting \(z=1\). Hence
\[
s(P)\le s(\widehat P)\le2s(P)+2. \tag{8}
\]

**Proof.** The converse is immediate from (7). For the construction, suppose
\[
P=\left\{p\in\mathbb R^d:\exists y\in\mathbb R^m,\
L_0+\sum_{k=1}^dp_kL_k+\sum_{\ell=1}^my_\ell M_\ell\succeq0\right\}. \tag{9}
\]
Introduce \(u,v\in\mathbb R^d\) and \(y^+,y^-\in\mathbb R^m\), and use output coordinates \((x,z)\in\mathbb R^d\times\mathbb R\). Define the output projection by \(x=u-v\) (equivalently, substitute \(u=x+v\) in the first LMI), and impose the two LMIs
\[
\begin{aligned}
\frac{1+z}{2}L_0+\sum_k u_kL_k+\sum_\ell y^+_\ell M_\ell&\succeq0,\\
\frac{1-z}{2}L_0+\sum_k v_kL_k+\sum_\ell y^-_\ell M_\ell&\succeq0,
\end{aligned} \tag{10}
\]
together with the two scalar inequalities \(1+z\ge0\), \(1-z\ge0\), placed in a diagonal block. The total matrix order is \(2s+2\), and there are \(2m+2d\) auxiliary variables.

Put \(\lambda=(1+z)/2\) and \(\mu=(1-z)/2\), so \(\lambda,\mu\ge0\) and \(\lambda+\mu=1\). If \(\lambda>0\), dividing the first LMI by \(\lambda\) shows \(p=u/\lambda\in P\); if \(\mu>0\), the second shows \(q=v/\mu\in P\).

At a zero weight, compactness forces the corresponding output vector to vanish. For example, if \(\mu=0\) and \(v\ne0\), choose any feasible \((p,y)\) in (9). The second LMI then gives
\[
L(p+\tau v,y+\tau y^-)=L(p,y)+\tau\Bigl(\sum_kv_kL_k+\sum_\ell y^-_\ell M_\ell\Bigr)\succeq0
\]
for every \(\tau\ge0\), forcing \(p+\tau v\in P\) and contradicting compactness. Thus \(v=0\). The case \(\lambda=0\) similarly gives \(u=0\). Consequently every feasible point has
\[
(x,z)=\lambda(p,1)+\mu(-q,-1),
\]
with the corresponding term omitted if its weight is zero, and belongs to \(\widehat P\).

Conversely, consider \(\lambda(p,1)+\mu(-q,-1)\) with \(\lambda,\mu\ge0\), \(\lambda+\mu=1\), and \(p,q\in P\). Set \(u=\lambda p\), \(v=\mu q\), \(z=\lambda-\mu\), and \(x=u-v\). If \(\lambda>0\), choose \(y\) satisfying (9) at \(p\) and put \(y^+=\lambda y\); if \(\lambda=0\), put \(y^+=0\). Construct \(y^-\) similarly from \(q\). These choices satisfy (10), including the zero-weight cases. Hence the projection is exactly \(\widehat P\). The endpoint argument above also proves (7) directly from the lift. \(\square\)

### Consequence for the cross-norm interface

**Corollary 1 (general symmetric-section formulations).** The existence of a small LMI for \(P\) is equivalent, with the losses in Theorem 4, to the existence of a small LMI for some compact centrally symmetric convex body \(C\) together with an affine section/projection recovering \(P\). Indeed, any order-\(r\) LMI for such a \(C\) gives an order-\(r\) LMI for \(P\) by affine substitution. Conversely, Theorem 4 supplies \(C=\widehat P\) with order at most \(2s+2\). After restricting \(C\) to its affine hull and translating its symmetry centre to the origin, its Minkowski gauge is a norm.

If a specially constructed cross-norm ball has \(\widehat P_E\) as an order-\(r\) affine shadow, then \(P_E\) immediately has an order-\(r\) LMI by (7). More generally, this holds for any symmetric cross-norm body with a section/projection equal to \(P_E\). Conversely, any small LMI for \(P_E\) gives a small LMI for the abstract centrally symmetric norm body \(\widehat P_E\). Thus the **existence** question for a symmetric-norm section formulation is not an independent complexity problem: it is the original LMI question with the explicit linear loss in (8). Central symmetry or norm duality alone supplies no additional bound.

Theorem 4 does not assert that the gauge of \(\widehat P_E\) is an injective or projective **tensor** cross norm. That would be an extra hypothesis requiring its own construction. It also does not assert that no such construction can exist; it identifies the exact equivalence that any successful small symmetric-section construction must satisfy.

## 6. Exact conclusion and limitations

For the direct affine-shadow and support-pencil interfaces stated in Section 0, the cross-norm route is closed for every nondegenerate parabolic polygon: Theorems 1 and 3 apply to every \(t\ge3\), every real norm, every finite auxiliary dimension, and every matrix order. The direct finite-spectrum shadow is already impossible for \(t\ge2\).

The one-section formulation is not a loophole giving a free bound: it is order-equivalent to the unrestricted real symmetric LMI problem. Pointwise norm/SVD formulas are weaker still and cannot be promoted to a common certificate, as (3)--(5) show.

This note does not change the known interval for \(R_n\) or \(B_n\), does not give a new short-local Hamiltonian, and does not rule out an asymmetric gauge or an unrelated tensor-norm argument. Its strict no-go concerns precisely the symmetric cross-norm shadow/support interface and the claimed independence of its one-section extension.
