# Finite-time witnesses at the odd-viscosity threshold

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90229 / Partial solution / 18 December 2026

## 1. Main result

Use [1,2]: probability Haar measure on the $2\pi$ cubic torus,
$\|u\|_j^2=\sum_{k\ne0}|k|^{2j}|\widehat u_k|^2$ and real,
mean-zero solenoidal fields. Write $A=-\Delta$, $L=\partial_3
\operatorname{curl}$, $B(u,v)=\mathbb P((u\cdot\nabla)v)$ and consider
$$
 v'+B(v,v)=-Av+rLv+g,\qquad \|v(0)\|_2\le\mu,\quad\|g\|_2\le\phi.
$$
The forcing is steady. A cutoff $a\ge0$ is sufficient if the whole
tail $|r|\ge a$ and both full balls admit global strong solutions
with common bounds on the $H^1,H^2$ norms and the sliding unit integrals
of $\|v\|_3^2$, including uniqueness and the unforced regularity of
[1]. Write $R=R_*(\mu,\phi)$ for the infimum of sufficient cutoffs.
Failure at a coefficient below means **finite maximal strong lifetime**
for some datum and force, not merely failure of a uniform estimate.

Define $b(0)=0$. For $\phi>0$ define $b=b(\phi)>\phi$ by
$$
 b^2=\phi^2+\sqrt{4\pi/27}\ \phi^{3/2}(b^2+3\phi^2/4)^{3/4}.  \tag{1}
$$
Set $M=\max\{\mu,b(\phi)\}$. The following claims do not assume
that singularities exist at any coefficient.

**Theorem.** There is a finite $T=T(M,\phi)$ such that:

1. If $R>0$, there is failure at a coefficient with **exactly**
   $|r|=R$, by time $T$, with the original force radius $\phi$ and
   initial radius $M$. The same holds at zero if $R=0$ but cutoff
   zero is insufficient.
2. If $\mu\ge b(\phi)$, no enlargement is needed. The signed set
   of coefficients admitting failure is compact and is unchanged
   if one requires failure by time $T$. If empty, zero is sufficient.
   Otherwise $R$ is the maximum magnitude in this set and cutoff
   $R$ itself is insufficient.
3. At every $(\mu,\phi)$ with $\mu\ge b(\phi)$ the function $R_*$
   is upper semicontinuous, including along sequences from outside
   this region.

Consequently [1] has answer yes **if and only if** one fixed nonzero
coefficient admits finite-time breakdown for some finite pair of
radii. A failure of uniformity cannot by itself supply an alternative
route to yes without also implying such a breakdown. We do not decide
whether this happens. In particular breakdown only at zero would not
prove positivity.

\newpage

## 2. The return radius

**Relation to earlier work.** We use the large-coefficient theorem
and local theory of Li, Li and Sun [2, Theorem 1.1 and Lemma 15.5].
The earlier endpoint argument [1] uses entry into a global regularity
region when $\phi<2.035$. Here there is no force restriction. Instead
of assuming that the region of return is globally safe, we require
only *one finite interval* of existence there. The compactness
principle has classical precedents for the ordinary periodic equation
[3,4]. We keep track of varying coefficients, the exact parameter
edge and how much the initial ball can change. The result for the
original ball in part 2 and the earlier small-force result have
different ranges.

Write $E=\|v\|_0^2$, $X=\|v\|_1^2$, $D=\|v\|_2^2$. The $L^p$ norms
below are for normalized volume unless Euclidean space is specified.
The kinetic identity gives
$$
 E'+X\le\phi^2,\qquad E(t)\le \phi^2+E(0)e^{-t}.
                                                               \tag{2}
$$
Also $E(t)\le\max\{E(0),\phi^2\}$ by Poincaré. We will use
$$
 \tfrac12 X'\le-D+C X^{3/4}(D+3X/4)^{3/4}+\phi\sqrt X,
                 \qquad C=\sqrt{4\pi/27}.                     \tag{3}
$$
The odd operator is skew-adjoint and commutes with $A$, so contributes
to neither test.

**Strain computation.** Use the strain identity and determinant
bound as in Miller [5, Corollary 4.6 and Proposition 4.8]. To verify
the periodic normalization let $S=(\nabla v+\nabla v^T)/2$,
$\xi=\operatorname{curl}v$. Testing the vorticity equation gives
the nonlinear term $\int\xi^T S\xi$ in $X'/2$.
The integral of $\det\nabla v$ vanishes: the determinant is the
divergence of $v_1(\nabla v_2\times\nabla v_3)$. Expanding the
determinant of its symmetric plus skew parts gives
$\det\nabla v=\det S+\xi^T S\xi/4$, as is seen in an orthonormal
eigenbasis of $S$. Thus
$$
 -\langle B(v,v),Av\rangle=-4\int\det S
             \le\frac4{3\sqrt6}\|S\|_{L^3}^3 .
$$

Here the norm uses Frobenius length. At fixed sum zero and fixed
sum of squares, the extremal product of three real eigenvalues has
two equal by Lagrange multipliers, giving the constant. Incompressibility
gives $\|S\|_{L^2}^2=X/2$ and $\|\nabla S\|_{L^2}^2=D/2$ by
integration by parts. The force contributes at most
$\phi\sqrt E\le\phi\sqrt X$, since $\langle g,Av\rangle=\langle Ag,v\rangle$.
The identities hold first for smooth fields and extend to $H^2$ by
density. The local solutions of [2] allow the energy tests almost
everywhere with absolutely continuous energies on compact time intervals
before their maximal times.

\newpage

## 3. The periodic interpolation and the endpoint

The sharp Euclidean Sobolev inequality at order $1/2$ (Lieb, in the
normalization of [6, Theorem 2.6]) gives
$$
 \|u\|_{L^3(\mathbb R^3)}^2
 \le (2\pi^2)^{-1/3}\|u\|_{\dot H^{1/2}(\mathbb R^3)}^2
 \le (2\pi^2)^{-1/3}\|u\|_{L^2(\mathbb R^3)}
                            \|\nabla u\|_{L^2(\mathbb R^3)}.
$$
Use Lebesgue measure and the square root of $-\Delta$ in the middle
quadratic form. The second inequality is Cauchy--Schwarz in frequency.
It applies also to the length of a vector or matrix field, with its
gradient bounded by the full gradient.

On a translated cell $y+[-\pi,\pi]^3$ take
$\chi_y(x)=\prod_{i=1}^3\cos((x_i-y_i)/2)$ and extend by zero
off the cell. Apply the preceding estimate to $\chi_y S$ extended
by zero; its trace vanishes at the faces. On the torus use the
periodic copy of the cutoff. Converting the volume factors gives
$$
 \|\chi_y S\|_{L^3}^2
 \le(4\pi)^{1/3}\|\chi_y S\|_{L^2}\|\nabla(\chi_y S)\|_{L^2}.
$$
Average over uniform translations. Pointwise
$E_y\chi_y^2=1/8$, $E_y\chi_y\nabla\chi_y=0$,
$E_y|\nabla\chi_y|^2=3/32$. The average left side is at least
$\|E_y(\chi_y^2 |S|^2)\|_{L^{3/2}}=\|S\|_{L^3}^2/8$.
On the right use Cauchy--Schwarz in $y$. Cancelling $1/8$ gives
$$
 \|S\|_{L^3}^2\le(4\pi)^{1/3}\|S\|_{L^2}
   \big(\|\nabla S\|_{L^2}^2+\tfrac34\|S\|_{L^2}^2\big)^{1/2}.
$$
This proves (3), since $4(4\pi)^{1/2}/(3\sqrt6\,2^{3/2})=C$.

**Strict decrease including equality.** For $\phi>0$, the ratio
$(D-\phi^2)/(D+3\phi^2/4)^{3/4}$ increases strictly from zero to
infinity on $D\ge\phi^2$. Thus (1) gives a unique continuous
$b>\phi$. Equivalently
$$
 b=C^2\phi^3(1+3\phi^2/(4b^2))^{3/2}(1-\phi^2/b^2)^{-2}.
$$
This gives $b\sim(4\pi/27)\phi^3$ at infinity. At zero, dividing
(1) by $\phi^2$ shows $b/\phi\to1$.

For $M\ge b(\phi)$, $M>0$, there exist $s>\phi,\delta>0$ such that
$$
               X\le s^2,\quad D\ge M^2
               \quad\Longrightarrow\quad X'/2\le-\delta .      \tag{4}
$$
We mean a bound on the energy right side for all such fields. If
$M>b(\phi)$ this follows from (3) by continuity and sublinear growth
in $D$, also when $\phi=0$. At equality the following compactness
argument is needed.

\newpage

## 4. A uniform return time

Suppose (4) fails with $M=b(\phi)>0$. Take $s_j\downarrow\phi$
and fields with $X_j\le s_j^2$, $D_j\ge M^2$ whose exact right sides
are at least $-1/j$. By (3) the $D_j$ are bounded. Its right side
at $X\le\phi^2$ and $D\ge M^2$ is strictly negative except at
$(\phi^2,M^2)$, by the ratio test of Section 3. Thus
$X_j\to\phi^2$, $D_j\to M^2$, and the force estimate has to saturate
in the limit. In particular $\phi\sqrt{E_j}\to\phi^2$.
Pass to a subsequence weak in $H^2$, strong in $H^\alpha$ for fixed
$3/2<\alpha<2$. Since $E_j,X_j$ have the same limit, the limiting
velocity is supported on $|k|=1$. Its nonlinear enstrophy term
is zero: $Av=v$ and $\langle B(v,v),v\rangle=0$. The cubic converges
by strong convergence of the gradients in $L^3$ and the determinant
identity. This leaves at most $-M^2+\phi^2<0$, a contradiction.

In fact (4) holds with the same $s,\delta$ for all sufficiently close
$(M',\phi')$, using $D\ge (M')^2$ and $\|g\|_2\le\phi'$.
Otherwise use $s_j=\phi+1/j$, $\delta_j=1/j$, and parameters
approaching $(M,\phi)$ in the same contradiction. The strict case
follows directly from (3). This local uniformity will be used below.

**Return.** On a solution initially in the radius $M$ ball,
$E\le M^2$ throughout by (2). Choose
$$
       U>M^2/(s^2-\phi^2),\qquad V>s^2/(2\delta),\qquad T=U+V .
$$
On every closed solution interval of length $T$ there is a time with
$D\le M^2$. In fact integrating (2) over its first $U$ units gives
a time with $X<s^2$. If $D>M^2$ throughout the following $V$
units, (4) keeps $X$ below $s^2$ and drives it negative, impossible.
Strict choices allow the same $T$ for nearby radii $M'\ge b(\phi')$
by the preceding paragraph. At $M=\phi=0$ the solution is identically
zero and any $T>0$ works.

**Example.** For $(M,\phi)=(16,3)$ take $s=3.1$ and $\delta=3$.
At $D=256$ (3) is strictly less than $-3$ for $X\le s^2$ and
the bound persists for $D\ge256$ by the increasing ratio with
$\phi^2$ replaced in its numerator by $\phi s+3$ and in the
denominator by $s^2$. On any 25-unit interval, (2) gives $E<10$
after six units since $e^6>256$. Use the next 17 for averaging:
$10+17\cdot9<17s^2$. The last two suffice for the decrease,
since $2\cdot2\cdot3>s^2$. Thus $T=25$ works. These strict signs
are checked with rational bounds in **check.py**.

\newpage

## 5. Passing to the coefficient edge

**Finite-interval compactness.** Fix $T>0$. Suppose $r_j\to r$, with
initial states and steady forces converging weakly in $H^2$ to
$v_0,g$. If the limiting solution exists through $T$, then eventually
all the solutions exist through $T$ with a common $H^2$ bound.
Closed balls retain their constraints under weak limits. Here and
below, existence through $T$ means maximal time strictly greater
than $T$.

Indeed the data converge strongly in $H^1$. For the difference
$z=v_j-v$ with the limiting solution $v$, test at $H^1$ level.
The skew term at $r_j$ on $z$ drops out and the remaining coefficient
error has $L^2$ norm at most $|r_j-r|\|v\|_2$. The product bounds
$$
 \|B(v,z)\|_0+\|B(z,v)\|_0\lesssim\|v\|_2\|z\|_1,\qquad
 \|B(z,z)\|_0\lesssim\|z\|_1\|z\|_2
$$
follow from $L^\infty,L^2$ and $L^6,L^3$ Hölder pairs. Absorb the
quadratic error while $\|z\|_1$ is small; Young's inequality gives
$$
 (\|z\|_1^2)'+\|z\|_2^2\le C_v(\|z\|_1^2+\|g_j-g\|_0^2+|r_j-r|^2)
$$
where $C_v$ is fixed on $[0,T]$. Gronwall and continuity maintain
smallness up to $T$ or the available lifetime. This bounds the
integral of $D_j$ uniformly there.

By [2, Lemma 15.5], with a universal constant,
$$
            D_j'+\|v_j\|_3^2\le C D_j^2+2\|g_j\|_1^2.         \tag{5}
$$
Here the Wiener norm is bounded by
$(\sum_{k\ne0}|k|^{-4})^{1/2}\sqrt{D_j}$. Gronwall with coefficient
$C D_j$ gives the uniform supremum, which prevents finite-time
termination by the same lemma. This proves the compactness assertion.

**Uniform test on a compact coefficient set.** For an initial ball
of radius $M\ge b(\phi)$ use the $T$ above. If no allowed pair for
any $r$ in a compact set $I$ has maximal time at most $T$, all
solutions there have a common $H^2$ bound through $T$: otherwise
take a weakly convergent subsequence of the data and a convergent
subsequence of coefficients, and apply finite-interval compactness.

Now for each $t\ge T$ before termination, use the return inside
$[t-T,t]$ and restart there with the same force and coefficient.
The finite-interval bound applies to the restarted data, hence at
$t$. Thus the $H^2$ bound persists, preventing any finite termination.
Equation (5) yields the sliding integral bound. Uniqueness and unforced
persistence follow from [2, Lemma 15.5]; for positive-time smoothing,
restart repeatedly at times of finite next norm from the integrated
estimates before the chosen positive time. This gives the full uniform
conclusion on $I$, not just pointwise existence.

\newpage

## 6. Proof of the theorem

For the ball of radius $M$ let $\mathcal D_T$ be the signed coefficients
with a failure by $T$. It is bounded by [2, Theorem 1.1], and closed
by weak subsequence extraction and the finite-interval assertion.
Applying the compact test to singletons shows that $\mathcal D_T$
is exactly the set allowing any finite-time failure. Moreover a
closed tail disjoint from it has a common bound: use the compact
test up to the large-coefficient bound of [2] and use that theorem
beyond it. A tail meeting it fails. This proves part 2, including
the distinction between an empty set and the set $\{0\}$.

For part 1 suppose $R=R_*(\mu,\phi)>0$. Every $a>R$ is sufficient
by upward closure. For $0<\epsilon<R$ consider the compact band
$$
             R-\epsilon\le |r|\le R+\epsilon .
$$
The original ball cannot have the uniform conclusion there: otherwise,
combining with the sufficient tail $R+\epsilon$ gives sufficiency at
$R-\epsilon$. Neither can the larger ball of radius $M$. The compact
test therefore supplies a point of $\mathcal D_T$ in this band.
By compactness it contains a coefficient of magnitude $R$. For
$R=0$ with zero insufficient use $0\le |r|\le\epsilon$ instead.
The converse implication for the sign question follows because a
finite-time failure at $r\ne0$ excludes every cutoff at most $|r|$
on any ball containing the witness.

For part 3 let $(\mu_j,\phi_j)\to(\mu,\phi)$ with $\mu\ge b(\phi)$.
The origin has a zero neighborhood relative to the quadrant by
[2, Theorem 1.3]. Otherwise $M_j=\max(\mu_j,b(\phi_j))\to\mu>0$.
Use a common $T$ by Section 4. The thresholds are bounded by [2]
on a common larger ball. If their limsup is positive, pass to a
subsequence tending to it and apply part 1 with $M_j,\phi_j$ as
the enlarged witness radii. Take weak limits of witness data and
a converging subsequence of signed coefficients. Finite-interval
compactness forces failure by $T$ in the limiting ball, so this
limsup is at most $R_*(\mu,\phi)$. This proves part 3.

## References

1. X. Zhang and Z. Cui, [PC-90229, revised #2015](https://github.com/OpenRSI-Foundation/physics-commons/issues/2015), [previous small-force reduction](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/e287931d261c27c75e78c62847c3b84f5fa62911/odd/endpoint.md).
2. J. Li, Y. Li and H.-Y. Sun, [Quantitative global regularity for Navier–Stokes equations with odd viscosity on the cubic three-torus](https://arxiv.org/pdf/2611.12862v1), Theorems 1.1, 1.3 and Lemma 15.5.
3. T. Tao, [A quantitative formulation of the global regularity problem for the periodic Navier–Stokes equation](https://arxiv.org/pdf/0710.1604v5), Theorem 1.4.
4. T. Tao, [Localisation and compactness properties of the Navier–Stokes global regularity problem](https://arxiv.org/pdf/1108.1165v4), Theorem 1.20(i), Section 7.
5. E. Miller, [A regularity criterion for the Navier–Stokes equation involving only the middle eigenvalue of the strain tensor](https://arxiv.org/pdf/1710.05569v4), Corollary 4.6 and Proposition 4.8.
6. E. Miller, [On the interaction of strain and vorticity for solutions of the Navier–Stokes equation](https://arxiv.org/pdf/2407.02691v2), Theorem 2.6.
