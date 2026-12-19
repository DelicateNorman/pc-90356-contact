# Contact with the triangular kick in a convex plasma cavity

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Physics Commons PC-90356. 19 December 2026.

## 1. Results

Use the bounded open convex cavity $\Omega$ and continuous Dirichlet solution of [#3284](https://github.com/OpenRSI-Foundation/physics-commons/issues/3284) [1]:
$$
 -\Delta u=1,\qquad u|_{\partial\Omega}=0,\qquad
 u(0)=1/3,\quad \nabla u(0)=0,\quad D^2u(0)=-I/2 .
$$
We address the *whole radial interval* for several classes, without imposing boundary regularity. With $z=x+iy$, write
$$
 12u=4-3|z|^2+\operatorname{Re}P(z),\qquad P(z)=\sum_{n\ge3}c_n z^n,
 \qquad F(z)=\frac{P'(z)}{3z^2}.
$$
The harmonic remainder has a single-valued analytic completion on the cavity, normalized to vanish at zero. Remove the singularity of $F$ there. The residual kick magnitude at $z$ is $|P'(z)|/12=|z|^2|F(z)|/4$. Its rms on a centered circle of radius $r$ is $K(r)$.

**Theorem.** In each of the following cases,
$$
   \sum_{n\ge3} n^2|c_n|^2 \le 9,\qquad
     K(r)\le r^2/4\quad(0<r<1).                                   \tag{1}
$$
Equality in either bound requires a centered equilateral triangle of inradius one. The support refers to the positive Taylor indices with $c_n\ne0$.

1. **One nonzero residue class.** There are integers $d\ge2$ and $0<a<d$ such that every index is $a$ modulo $d$. In this case even the **pointwise** inequality $|F(z)|\le1$ holds throughout the unit disk. Examples include arbitrary odd series. The restriction is on the harmonic remainder, not rotational invariance of the cavity.
2. **A sector condition.** For some $\theta$ the numbers $c_ne^{in\theta}$ lie in one closed sector of aperture at most $\pi/2$ in the closed left half-plane. In fact it suffices that this hold for the indices $n\ge4$ and that the rotated cubic term have nonnegative real inner product with each of them.
3. **Two arbitrary harmonics.** At most two indices are present, with no condition on their sizes or phases.

For the last case, if $n<m$ are the two indices, write $A=n|c_n|$, $B=m|c_m|$, $k=m-n$. We obtain
$$
 A^2+B^2+2AB\gamma<9,\qquad
 \gamma=\begin{cases}
  1 & k\nmid n,\\
  \cos(\pi/(2q)) & n=qk .
 \end{cases}                                                     \tag{2}
$$
For $q=1$ the cross coefficient is zero, which is sufficient. A single mode also falls under case 1.


The proposal [1] proves (1) for the kick up to $r=161/200$ for *every* cavity, and $|c_3|\le1$. Neither its Hessian counterexample nor the failure of a finite matrix estimate resolves the outer annulus. Our argument uses **critical points at arbitrary nonnegative heights**, rather than extra Fourier moments. It does not cover all spectra; for example it does not give a general theorem for arbitrary phases at $3,6,9$.

## 2. Geometry of the comparison

For $|c|=1$ let $12v_c=4-3|z|^2+\operatorname{Re}(cz^3)$, with triangle $T_c$ given by rotating the positive-factor region in
$$
 4-3|z|^2+\operatorname{Re}(z^3)
    =(1+x)(2-x-\sqrt3 y)(2-x+\sqrt3 y).
$$
This solves the Dirichlet problem there. The three sides are tangent to the unit circle and all three vertices have modulus two. The triangle gives equality in (1).

Hereafter assume $\Omega$ is not such a triangle. In the convex domain $D=\Omega\cap T_c$ use the harmonic comparison
$$
                     W=12(u-v_c)=\operatorname{Re}(P-cz^3).
$$
It is continuous on $\bar D$. It cannot vanish identically: following each ray from the center to the first of the two boundaries and using positivity forces the two radial extents to agree. Its positive boundary values are precisely on $\partial T_c\cap\Omega$, hence on at most three intervals, one per straight side before joining any adjacent intervals. On each side $W=12u$.

We use the following elementary facts about a nonconstant harmonic function continuous up to the boundary of a bounded convex domain:

- Every component of $\{W>b\}$ has a boundary point of the domain in its closure with value strictly above $b$. Maximize on the closure of the component; any interior boundary points have value $b$, and the maximum cannot be interior. Conversely, each connected boundary interval with values above $b$ abuts only one such component: locally this follows by continuity and convexity of the domain intersected with a small ball. The component is locally constant along the interval.
- At a point $p$ at height $b$ of order $j$ (first nonzero homogeneous term of $W-b$), $j$ positive sectors alternate with $j$ negative sectors. This follows by locally taking a $j$-th root of the analytic difference after subtracting its value. The positive sectors belong to **different** components of $\{W>b\}$. Otherwise a simple arc through the positive set connecting two sectors, completed to $p$ through the sectors, gives a Jordan curve. At least one negative sector enters its interior at $p$, contradicting the minimum principle. Here one may use two short straight rays strictly inside the sectors, join their tips by a polygonal path in the open component and trim at the last intersection with one ray and the next intersection with the other. The curve and its interior lie inside the convex domain.

At zero $W$ has order at least three. Hence it has order exactly three, the three components of $\{W>0\}$ all meet zero in their closures, and each has exactly one positive boundary interval. In particular every side meets $\Omega$ and no vertex lies inside it. As the triangle rotates, all support values of $\Omega$ about zero are strictly above one. By continuity and compactness their minimum is above one, so the closed unit disk is interior. This recovers the needed part of [1, §3]. The order also rules out $c_3=c$ for every unit $c$.

For completeness, $|c_3|>1$ is impossible too. Use the classical concavity of $\sqrt u$ on convex domains [2, Proposition 1.1], also proved in [1, §5]. Each ray is strictly decreasing in $u$ away from the origin, with strictly negative radial derivative: this holds near zero by the Hessian and persists by concavity of the square root. For $0<s<1$ define
$$
  \Omega_s=s^{-1}\{u>(1-s^2)/3\},\qquad
  u_s(z)=s^{-2}\left[u(sz)-(1-s^2)/3\right].
$$
This is another admissible pair by convexity of the superlevel, the equation and the normalizations. Its boundary is a regular interior level, so it is not a triangle. Its cubic coefficient is $sc_3$. Taking $s=1/|c_3|$ would violate the order test just proved. Thus
$$
                   |F(0)|=|c_3|<1 .                           \tag{3}
$$


## 3. A one-sided contact rule

**Lemma.** For any nontriangle as above put
$$
 H(z)=\operatorname{Re}\{zP'(z)-3P(z)\}.
$$
Then
$$
              0<|z|\le1,\quad |F(z)|=1
                     \quad\Longrightarrow\quad H(z)>0.         \tag{4}
$$

**Positive critical values.** No component $C$ of $\{W>0\}$ in $D$ contains a critical point. If it did, at its positive height $b$ there would be at least two distinct components of $\{W>b\}$ lying in $C$. Each must reach the positive boundary interval belonging to $C$ with a value $>b$. But along that straight interval $W=12u$, so $\{W>b\}$ on it is connected by concavity of $\sqrt u$. The first component fact in §2 gives a contradiction.

**Zero critical values.** There is no second critical point $p\ne0$ of height zero. Two different positive sectors there belong to distinct positive components. Each of these also has a sector at zero. Join $p$ to zero once through each component, with arcs otherwise strictly positive. As in §2, one can choose simple arcs by attaching short segments at the two ends and trimming the interior polygonal path. The arcs only meet at their ends, forming a Jordan curve with nonnegative data. A negative sector enters its interior at zero because the two sectors used at zero are different. This again contradicts the minimum principle.

**Side contacts.** At a point on an open side inside $\Omega$, $W$ extends harmonically across that side and has positive value $b$. If critical, it is stationary along the side, hence maximal on its positive boundary interval by concavity of $\sqrt u$. Throughout the adjacent positive component $W\le b$ by the maximum principle: all its positive boundary values come from that one interval. Yet some directions into $D$ have $W>b$ arbitrarily close to the point. In fact a nonzero leading harmonic term of order $j\ge2$ has a positive direction in every open semicircle (its nonpositive arcs have length $\pi/j$). Locally all such interior points belong to the adjacent positive component by continuity. This is impossible.

Now take $c=F(z)$ at contact. The point lies in $T_c$ or on an open side because $|z|\le1$. The analytic difference has derivative $P'(z)-3cz^2=0$. The three exclusions show that $W(z)<0$, i.e. $-3W(z)=H(z)>0$, proving (4).

**Consequence.** Any continuous path from zero in the closed unit disk along which $H\le0$ satisfies $|F|<1$ all along it. This is just (3), continuity and (4). It is the sign along the path that matters; no converse at a single point is assumed.


## 4. From contacts to angular bounds

Since the closed disk is interior in the nontriangle case, all series used here converge absolutely even at radius one. Parseval gives
$$
 \frac{16K(r)^2}{r^4}
  =\frac{1}{2\pi}\int_0^{2\pi}|F(re^{it})|^2\,dt
  =\frac19\sum_{n\ge3} n^2 |c_n|^2 r^{2n-6}.                     \tag{5}
$$
Thus strictness of the coefficient bound suffices.

### One residue class

Let $\omega=e^{2\pi i/d}$. On the disk, $F(\omega^jz)=\omega^{j(a-3)}F(z)$ and
$$
 H(\omega^j z)=\operatorname{Re}\{\omega^{ja}(zP'(z)-3P(z))\}.
$$
A contact anywhere would therefore yield a whole orbit of contacts, each with strictly positive $H$. But the sum over $0\le j<d$ is zero because $\omega^a\ne1$. Thus (3) gives $|F|<1$ on the closed disk. Note why the zero residue class, including an arbitrary series in $z^3$, escapes this proof.

### Sector condition

Set $a_n=c_ne^{in\theta}$ in the given direction. Then
$$
                 H(re^{i\theta})=\sum_{n\ge4}(n-3)r^n\operatorname{Re} a_n\le0
                    \quad(0\le r\le1).
$$
Consequently $3|F(e^{i\theta})|=|\sum n a_n|<3$. Since all pairwise real inner products are nonnegative, squaring gives $\sum n^2|c_n|^2<9$. The cubic term need not satisfy the real-part condition.


### Two arbitrary harmonics

Choose $\theta_0$ for which $c_ne^{in\theta_0}$ and $c_me^{im\theta_0}$ have equal argument. There are $k=m-n$ such directions modulo $2\pi$. If $k\nmid n$, their common unit phases sum to zero by the geometric series. At least one direction puts both terms in the closed left half-plane. The sector argument there gives $A+B<3$.

If $n=qk$, write $\alpha\in(-\pi,\pi]$ for the common phase angle. If $\cos\alpha\le0$, the same argument works. Otherwise rotate $\theta_0$ through an angle $\delta$ chosen so that $n\delta$ moves $\alpha$ to its nearest endpoint of $[-\pi/2,\pi/2]$; either choice works in a tie. Then
$$
 \alpha+n\delta=\pm\pi/2,\qquad
 \alpha+m\delta=(\alpha+n\delta)+k\delta,\qquad
 |k\delta|\le\frac{\pi}{2q}.
$$
The extra rotation is outward, so both real parts are nonpositive and the angle between terms is at most $\pi/(2q)$. The ray therefore gives
$$
       9>A^2+B^2+2AB\cos(k\delta)\ \ge\
                      A^2+B^2+2AB\cos(\pi/(2q)).
$$
This includes the perpendicular endpoint $q=1$ and proves (2). The calculations in the supplementary scripts illustrate the hypotheses; the existence of the direction here does not rely on a phase grid.

### Some implications and checks

There is a small improvement for a cubic paired with another mode. If $n=3$ and $k\mid n$, the cubic does not contribute to $H$. Starting at alignment, it suffices to move the **higher** phase to the nearest point of the closed left half-circle, through at most $\pi/2$. This takes $|\delta|\le\pi/(2m)$, so (2) holds with $\cos(\pi k/(2m))$ instead. For example with modes $3,6$ we get
$$
             |c_3|^2+4|c_6|^2+2\sqrt{2}\,|c_3c_6|<1
$$
when both are present.

These classes include actual nonsymmetric cavities. For any fixed polynomial starting in degree at least three, multiply its coefficients by a sufficiently small positive scalar. The zero curve of $4-3|z|^2$ is a circle of radius $2/\sqrt3$ with nonzero normal derivative. The perturbed zero curve is a smooth radial graph converging in two derivatives to the circle, by the implicit function theorem and compactness. It has strictly positive curvature, encloses the unit disk, and bounds an admissible cavity since the perturbed potential has the stated Laplacian and center data. For instance, a cubic and quartic with generic relative phase need have no reflection symmetry, and the coprime indices rule out nontrivial rotations about zero. Any symmetry preserves the unique maximum at zero.

As a larger example, the supplementary interval check certifies the cavity for
$$
            P(z)=0.975z^3+(0.001+0.002i)z^4.
$$
Here the squared ratio in (5) at one is $1711141/1800000$. The upper bound follows analytically from the two-mode result. The numerical certificate serves only to check that this choice defines a convex cavity. In particular the old checker for a *strict violation* is not a test of the theorem.

### Limits of the argument

For a general spectrum the orbit sum need not vanish, and a direction with nonpositive $H$ need not capture the angular mean square. In particular (4) does not exclude contacts of positive $H$. A counterexample must have at least three nonzero terms, escape the sector condition, and have no common nonzero residue class. We have not resolved the outer annulus in that case.

## References

1. X. Zhang and Z. Cui, [PC-90356, proposal #3284](https://github.com/OpenRSI-Foundation/physics-commons/issues/3284) and [the supporting note](https://github.com/DelicateNorman/wake-kick-bound/blob/a7c8bcca2fb4b9cf0bb0ac77f6db3464d9d4033b/proof.md), §§2–5. The triangular comparison, normalized levels and the earlier inner radius are from that proposal.
2. A. Henrot, C. Nitsch, P. Salani and C. Trombetti, [Optimal concavity of the torsion function](https://arxiv.org/pdf/1701.05821v1), Proposition 1.1, for the classical square-root concavity theorem (Makar-Limanov in the plane).
