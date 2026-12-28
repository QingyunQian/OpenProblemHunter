# Checks on the criterion

## The two count conventions

For $`D`$ the columns are initial points, so a column of cochain coefficients $`v`$ is closed exactly if $`v^tD=0`$. The continued chain may have high-energy and reducible terms, but these pair to zero with $`v`$ by its support. One cannot simply assume $`b\ne 0`$ suffices for an arbitrary window. A nonzero $`b`$ can be a linear combination of the columns of $`D`$. Conversely, in a flat window containing only the empty and admissible minimal links, **one** odd entry suffices, even in the presence of other odd entries. These are consequences of a linear functional separating one vector from a subspace, over $`\mathbb F_2`$.

The input action uses all orbit sets, including double hyperbolic entries. Only afterwards is the list shortened for the parity test. No assumption on the sign of a Conley–Zehnder index or on dynamical convexity is used.

## Signs on the benchmark families

The equivalence gives the following predictions for the geometric counts. We use the established model calculations as checks, give a separate exclusion by linking in the negative example, and detail the oblate case since the prolate formula alone would not cover it.

* **Pinched Riemannian sphere.** Both orientations of a shortest embedded geodesic give a minimizing link, with threshold twice its length. Theorem 1.11 of [Ferreira](https://arxiv.org/pdf/2305.06257) gives equality. In particular each strictly smaller approximation passes at the original threshold, by monotonicity. In the nondegenerate case at least one degree-two minimizing link has odd parity. The bumpy-case proof in that paper uses the annular pages at the two orientations.
* **Zoll sphere.** Normalize the common simple period to $`\ell`$. The unit cotangent bundle is strictly contactomorphic to the scaled round example by [Ferreira–Ramos–Vicente (FRV), Section 3.2](https://arxiv.org/pdf/2301.08528). Each simple orbit represents class one, so the threshold is $`2\ell`$. Proposition 3.2 there and the comparison give the positive test for all the smaller approximations.
* **Spheroids.** With equatorial radius one and polar semiaxis $`c`$, the answers are positive at $`4\pi`$ for $`c\ge1`$ and twice the meridian length for $`c<1`$, as verified below. The result includes both sides of the round shape.
* **Thin dumbbell.** The repeated short positive hyperbolic orbit is inadmissible and the pair of orientations has the wrong linking and index combination. Hence the column has no allowed entry in a small window, as detailed below. This agrees with the example after Theorem 1.11 of Ferreira.

These uses of established values check the test. No such values are needed to set its boundary conditions, integrals or matrices.

## Detail for ellipsoids of revolution

Normalize the surface to $`x^2+y^2+z^2/c^2=1`$, set $`u=z/c`$, and use longitude $`\theta`$. Its metric off the poles is

```math
\frac{w(u)^2}{1-u^2}\,du^2+(1-u^2)\,d\theta^2,\qquad
w(u)=\sqrt{c^2+(1-c^2)u^2}.
```

Apart from meridians and the equator, take positive angular momentum $`j=(1-u^2)\dot\theta\in(0,1)`$ after reflection. Put $`b=\sqrt{1-j^2}`$. The length $`T`$ and turns $`q`$ per full oscillation between $`-b`$ and $`b`$ satisfy, by unit speed and $`u=b\sin t`$,

```math
T=4\int_0^{\pi/2} w(b\sin t)\,dt,\qquad
2\pi q=4j\int_0^{\pi/2}\frac{w(b\sin t)}{1-b^2\sin^2t}\,dt .
```

The substitution $`\tan s=j\tan t`$ turns the second integral, including the factor $`j`$, into the integral of $`w`$ with argument squared

```math
\frac{(1-j^2)\sin^2s}{j^2\cos^2s+\sin^2s}.
```

Consequently $`q`$ goes from $`1`$ to $`c`$ at the two limits and is strictly decreasing for $`c<1`$, strictly increasing for $`c>1`$. For $`0<j<1`$ the derivative has the same strict sign, by differentiation. Further,

```math
T-2\pi j q=4\int_0^b\frac{w(u)\sqrt{b^2-u^2}}{1-u^2}\,du>0,\qquad
(T-2\pi j q)'=-2\pi q .
```

Differentiation is legitimate by the vanishing endpoint and the integrable inverse-square-root singularity, or by first rescaling the interval. Thus $`T'=2\pi j q'`$ and $`(T/q)'=-(T-2\pi j q)q'/q^2`$. The endpoint ratios are the full meridian length $`M=T(0)`$ and $`2\pi`$.

A closed oscillating orbit with $`q=p/k`$ in lowest terms makes $`p`$ turns over $`k`$ oscillations. Its class is $`p\bmod 2`$. Indeed the tangent always has positive longitude component so can be homotoped to the longitude field, and the base loop can then be moved to the equator in the punctured sphere. An oriented equator gives the generator, as does any embedded circle with its tangent lift. This also describes the meridians separately. The orbit has length $`p T/q`$, strictly greater than $`p\min(M,2\pi)`$ for $`c\ne1`$. Hence the least nonempty class-zero action is $`2\min(M,2\pi)`$. For $`c\ge1`$ the equality now follows from FRV Proposition 1.10(b).

For $`0<c<1`$, this minimum $`2M`$ is **locally isolated from above uniformly in the parameter**. Indeed on a sufficiently small compact parameter interval the period $`T`$ per oscillation is bounded below, as is every simple period. In any bounded action range only finitely many $`p,k`$ and multiplicities can occur. An oscillating orbit approaching equality in the estimate $`pT/q>pM`$ would have to satisfy $`j\to0`$, hence $`p/k\to1`$. No fixed allowed fraction has this value, since $`q<1`$. Equatorial orbits also have a uniform excess over $`M`$. A zero-class collection other than two meridian entries either uses one of these strict inequalities or has at least one extra unit of length $`M`$. This gives the claimed local gap.

By continuity and spectrality the equality set in the oblate interval is therefore closed and open. For the latter, at an equality point a nearby selected action cannot jump across the local positive gap. Here spectrality for a degenerate form also follows by compactness of bounded-period Reeb trajectories from nondegenerate approximations, with all limiting multiplicities allowed. Contact forms are compared by radial identification of the unit cotangent bundles. Near the round metric the pinching theorem applies after a constant rescaling. The equality set is thus the whole interval. This verifies the oblate check without extrapolating the prolate capacity formula.

## Direct obstruction at a thin waist

Take a smooth reflection-symmetric sphere of revolution with metric $`ds^2+w(s)^2d\theta^2`$ having $`w(s)=\varepsilon+s^2`$ on a fixed small band about zero, and smooth caps uniformly regular away from that band. For instance interpolate to a fixed positive profile away from the center by a smooth cutoff and close by round caps, using a sufficiently short band and slopes of absolute value below one away from the poles. For small $`\varepsilon`$ the waist is the only image of a short simple periodic geodesic. Indeed geodesics reaching the outer compact pieces have a uniform lower length by uniform local normal neighborhoods there. A geodesic confined to the band satisfies $`\ddot s=w w'\dot\theta^2`$, so

```math
\frac{d^2}{dt^2}s^2=2\dot s^2+2s w w'\dot\theta^2\ge0,
```

which forces $`s=0`$ on a periodic nonconstant solution. The waist has length $`2\pi\varepsilon`$ and admits both orientations. Both lifts are class one. Each is positive hyperbolic with index zero in the global Jacobi framing, since $`K=-w''/w<0`$ is constant along it. The transverse Jacobi equation gives a positive real hyperbolic path with no return crossing after time zero and initial crossing form of signature zero.

The two lifts together bound the annulus of unit vectors based on the waist and pointing into one closed side. Orient it to have these two flow-oriented boundaries. The framing push for each boundary can be taken vertically in the fiber, with sign chosen separately to go outside the annulus. The two signs are homotopic as nonzero contact-plane sections along each orbit, so this computes the same framed linking as a fixed vertical field. The pushes miss the spanning annulus. Thus (3) gives zero for the pair. The other minimizing choices are hyperbolic repetitions. This excludes degree two.

To see this directly for the degenerate prescription, choose an upper period bound slightly above $`4\pi\varepsilon`$ and below the uniform length bound off the waist. The only relevant orbits and iterates are hyperbolic and persist uniquely. No new short ones can occur under a sufficiently small smooth perturbation, by bounded-period compactness, a common positive lower period bound, and uniqueness near these nondegenerate orbits. Consequently in every sufficiently close smaller approximation the window below $`4\pi\varepsilon`$ still has no admissible degree-two entry. The test is negative. This argument does not evaluate the first spectral value of the dumbbell.

## Surface criterion checks

* Formula (1) in the supplement is computed with **all iterates up to** each multiplicity. Formula (2) there uses only the actual ends in the positive partition. Mixing the two lists would change the inferred genus of a surface at a double elliptic entry.
* A broken building with a nonempty intermediate set after a positive-area level would exhibit a smaller null link. Admissibility of the intermediate set is unnecessary because the minimum is over all sets. Trivial-cylinder connectors are addressed separately using the Euler characteristic.
* The winding homomorphism on a boundary torus can have nonprimitive image. The meridian is a primitive generator of its kernel. The double disk example checks the factor of two. The cup cube uses the class of the lifted loops on the filled manifold, so no longitude choice enters.
* In the annulus example the two opposite boundary orientations are accounted for by independently normalizing the signs of the orbit coordinates. Changing the product longitude adds the same integer to the two turns.
* The short version requires odd indices of all actual ends, including any double end. It uses disjointness of distinct lifts up to all translations. No assertion about disjointness in higher genus is needed. Each minimizing link has its own parity. The examples with degenerate contact forms use the general limiting test as before.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
