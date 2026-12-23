# PC-4471 | A density obstruction to inequivalence in the unperturbed EA model

**Theorem.** Use only nearest-neighbor bonds with independent translation-stationary laws having no isolated support points. Allow independent random site fields with the same support hypothesis, or take zero fields and flip-invariant observables. Temperature is positive and finite. Let $A$ be any measurable invariant class of pure states as in the question, and write $p=p_A(J,\Gamma)=w_\Gamma(A_J)$.

For almost every disorder sample the law of $p$ over the metastate, restricted to $(0,1)$, is either zero or **equivalent to Lebesgue measure**, with a density essentially bounded below by a positive constant on each compact interior interval. The same conclusion holds after restriction to any translation- and local-change-invariant sector of $(J,\Gamma)$ of positive probability.

Consequently single-replica equivalence holds on the entire atomic part of the metastate, in particular for any countably supported metastate, even if its individual Gibbs states have diffuse pure decompositions. More generally, it suffices that the mass laws for rational cuts of the observable each miss a positive-Lebesgue-measure subset of $(0,1)$. We also prove equivalence for bulk energy density under integrable disorder without a support restriction on the metastate.

This leaves the case of general observables with fully diffuse interior mass laws open. The conclusion concerns the distribution **across Gibbs states**, not discreteness of pure states inside one Gibbs state. The hypotheses on the varying couplings retain the no-isolated-points condition of [Newman, Read and Stein, equations (9)–(12)](https://arxiv.org/pdf/2207.10208). No extra multi-spin couplings or limiting perturbations are used. See also [Read, single-replica equivalence](https://arxiv.org/pdf/2406.13071).

## 1. Exact stationarity in distribution along finite tilts

For each fixed $A$, all moments of $p$ under $\kappa_J$ are translation invariant as functions of $J$, hence deterministic by product ergodicity. This gives a deterministic law $\mu$ on $[0,1]$. Restricting the metastate to the stated sector and normalizing preserves covariance since the sector probability is likewise constant and the sector is carried into itself under finite changes.

Take a finite list $F$ of available interactions $b$ with spin products $s_b$ and absorb inverse temperature into a vector $t$ of increments. Define

$$
 f_{\Gamma,F}(t)=
 \frac{\int_{A_J}\Psi(\exp(\sum_{b\in F}t_b s_b))\,w_\Gamma(d\Psi)}
 {\Gamma(\exp(\sum_{b\in F}t_b s_b))}.
$$

The tilt of a pure state remains pure by invertibility of bounded local reweighting on Gibbs measures, and its mixing weight is multiplied by the corresponding normalizer before renormalization. Thus covariance and class invariance give exactly the displayed tilted mass.

For almost every $J$ and **every** $t\in\mathbb R^F$, the law of this function of $\Gamma$ under $\kappa_J$ is $\mu$. To see the simultaneous assertion, replace the couplings on $F$ by independent draws from their marginals. Fubini and covariance give every integer moment identity for almost every replacement, for a common conull set of base disorders. The integrated moments are real analytic in the replacement parameters. In a small complex neighborhood of any real vector the denominator relative to its real value stays uniformly close to one by $|s_b|\le1$, so integration preserves analyticity. A conull subset of any one marginal is dense in its support and has an accumulation point by hypothesis. Apply the one-variable identity theorem and Fubini successively in the finitely many variables. Moment determinacy on $[0,1]$ gives the assertion. Intersect over the countably many $F$.

## 2. Tilting to both ends with a tree

Fix $J,\Gamma$ with $0<p<1$. Sample a pure component first and then a spin configuration in it. Its pure label is measurable from the full spin configuration up to null sets, by the tail decomposition of a Gibbs measure (equivalently, the limits of the finite-volume conditional probabilities of a countable cylinder family identify the extremal component). The class indicator is therefore measurable from the spins. In zero field the spin-flipped configuration identifies the flipped component by covariance of the specification, so the class indicator is measurable modulo the flip. One can use the symmetrized measure to choose these versions.

Use nested finite trees exhausting the lattice and containing a common root. Their edge products determine the spins up to simultaneous reversal. In the field case include the single root spin as well. The conditional expectations of the indicator given these finite observations converge almost surely to the indicator by the martingale theorem. Therefore for each $0<a<b<1$, on a sufficiently large common finite tree there are positive-probability observations with conditional probabilities below $a$ and above $b$.

For an observation vector $u$ tilt by $t=\lambda u$. As $\lambda$ grows the unique maximizing product pattern is $u$ and its probability is positive. The ratio above tends to precisely its conditional probability of the class. Thus on some finite $F$ the function $f_{\Gamma,F}$ takes values on both sides of $[a,b]$ at finite arguments. Enlarging $F$ retains the property by setting unused increments to zero. This step uses the full finite tilt, as differentiating its mean only once would test just the available individual bonds.

## 3. Absolute continuity and its converse

Let $F_j$ be the increasing tree lists. Smooth the parameters on each list by an independent standard Gaussian. The resulting mixture over $\Gamma$ still has law $\mu$ by Section 1. For each $\Gamma$ with nonconstant $f_{\Gamma,F_j}$ its Gaussian image is absolutely continuous. Indeed at least one analytic partial derivative is not identically zero, so its zero set is null. Off this set use the local change of variables replacing that coordinate by the function. For constant functions the image is a point at $p$. For any Lebesgue-null $B\subset(0,1)$,

$$
 \mu(B)\le\kappa_J\{0<p<1,\ f_{\Gamma,F_j}\text{ constant}\}\longrightarrow0
$$

by Section 2. The cases $p=0,1$ stay fixed under every tilt.

Suppose now $\mu((0,1))>0$ and fix $[a,b]\subset(0,1)$ with $a<b$. By countability and continuity there is a common finite list and a pair of rational parameter points $u,v$ with $f(u)<a$ and $f(v)>b$ by a common positive margin on a positive-measure set of $\Gamma$. Here $|\partial_i f|\le2$ by the covariance formula for a tilted indicator and a spin product. The same strict inequalities hold for segments from $u+h$ to $v+h$ for all sufficiently small transverse displacements $h\perp(v-u)$ uniformly on that set.

On each segment, parametrized by arclength, the function is $2\sqrt{|F|}$-Lipschitz and covers $[a,b]$. For every Borel $B\subset[a,b]$ its preimage on the segment has length at least $|B|/(2\sqrt{|F|})$ by the Lipschitz image bound. Integrate over the transverse disk and use the positive minimum of the Gaussian density on this compact tube. In dimension one use the segment alone. Averaging over the chosen Gibbs states yields $\mu(B)\ge c_{a,b}|B|$, as asserted.

An atom of $\kappa_J$ with interior $p$ would create an interior atom of $\mu$. Thus on all metastate atoms the class mass is zero or one. Apply this to the countably many rational sublevel events of a given invariant real observable. The conditional law within each such Gibbs state is a point mass, exactly the desired pairwise equality. The same argument gives the stated missing-set criterion.

## 4. Bulk energy with unrestricted metastate support

Differentiating just the first moment at zero gives, for each allowed interaction $b$,

$$
 \int\kappa_J(d\Gamma)\int w_\Gamma(d\Psi)\,
 (1_{A_J}(\Psi)-p)\Psi(s_b)=0 .
$$

Multiply by the actual coupling and sum with the usual per-site allocation over growing cubes. The same equality holds for the limiting pure-state energy per site $e(J,\Psi)$ whenever defined almost surely. Indeed the absolute averages are bounded by the corresponding averages of $|J_b|$, bounded along the sequence for almost every disorder by integrability and ergodicity. Boundary terms with the usual finite-range conventions vanish in this limit. The same proof works for spatial averages with integrable disorder-dependent stationary coefficients.

Take the invariant class $A=\{e>r\}$ for rational $r$. Energy density is unchanged by finite tilts in a pure state, since correlations with any fixed local tilt tend to zero outside growing boxes by tail triviality, and the absolute coupling averages are bounded. The inner integral for $e$ is the covariance with its own threshold, nonnegative and strictly positive if $0<p<1$. Thus every rational threshold has mass zero or one almost surely, proving the energy claim. This argument does not replace $\Psi(s_b)$ by its square and does not settle arbitrary self-overlaps.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
