# Growing mean XEB for a specific single-site design on a logarithmic-depth fSim grid

Each experimental square-root gate rotates the Bloch z axis by a right angle around an equatorial axis. Its remaining z component is zero. Consequently the single-site statistic driving the mean score is identically zero, including under a no-repeat rule.

## Ensemble fixed before sampling

Take an even square grid with $n$ sites, or rectangular grids with boundary idles. A round applies independent single-qubit gates at all sites and then a prescribed matching of fSim gates. Cycle through even and odd horizontal and vertical matchings. Take $d=\lfloor\ln n\rfloor$ rounds on the all-zero input. Counting the two sublayers separately only decreases the relevant number of random layers. On $00,11$ the entangler is diagonal with phases $1,e^{-i\phi}$, and on $01,10$ its block is $\cos\theta\, I-i\sin\theta\, X$. Fix $\theta=\pi/2,\phi=\pi/6$. The finite single-site law is
$$
 U=C R_x(\pi/4) C'
$$
with independent uniform single-qubit Cliffords modulo phase at each occurrence. Each such gate is one single-site rotation, with a constant-size classical description. This is a superconducting random-circuit **type** ensemble as permitted in the question. It uses neither a specially chosen sparse entangling pattern nor the exact single-site alphabet and no-repeat prescription of a particular experimental run.

It even has the local Haar moments through order three. For completeness, in the Pauli basis the nonidentity sector transforms by a three-dimensional rotation. The Clifford rotations are the proper signed permutation matrices. Their invariant tensors of degrees one, two, three are respectively zero, the span of the metric, and the span of the alternating tensor. Indeed paired sign changes force the three index counts to have equal parity. Permutations with corrected sign then imply the stated forms. These tensors are rotation invariant, so the averages project onto the same subspaces as Haar, including the sectors with identity factors. Composition with a fixed rotation and another Clifford preserves the moments.

## Algorithm and exact expectation

Put $r(U)=\operatorname{tr}(ZUZU^\dagger)/2$, $q=\mathbb E|r|$. Record the sign $\xi$ of $r$, using an independent fair sign at zero. Start with $n$ signs $+1$. At each random layer multiply each sign by the corresponding $\xi$. At the matching swap those signs on every matched pair. Output zero for positive and one for negative. This costs $O(nd)$ time and $O(n)$ working bits in layer order. For the fixed finite law precompute a sign table.

The law is invariant under left multiplication by $X$ and $Z$. Thus $\xi$ is fair, $\mathbb E[r\mid\xi]=q\xi$, and conditioning on $\xi$ leaves the output averaged over a final $Z$ flip. On diagonal inputs the conditional mean channel therefore preserves diagonality and multiplies the spin mean by $q\xi$. The conditional channels factor over sites and rounds by independence. The specified entangler permutes computational states by a swap, up to phases. Consequently **given all the signs**, the ideal probabilities averaged over all remaining gate information are a product distribution with final spin means $q^d$ times the algorithm's signs. This is an assertion about conditional averages, with no product approximation for an actual circuit.

For the requested mean score we get exactly
$$
 \mathbb E[2^n p_C(X)-1]=(1+q^d)^n-1.
$$
The sampler even maximizes this conditional objective among samplers that see only the signs. On the fixed ensemble the two Cliffords select independent uniform signed coordinate axes. Hence $q$ is the entrywise absolute sum of the rotation matrix of $R_x(\pi/4)$ divided by nine, namely $(1+2\sqrt2)/9>1/e$. It follows that $nq^d\ge n^{1+\ln q}$ grows as a positive power, and the mean score diverges. Thus the set of positive hardness exponents in the question is empty for this ensemble. If a bounded mean is desired, use only $\lfloor q^{-d}\rfloor$ final wires and return independent fair bits elsewhere, giving limiting mean $e-1$. The same proof works for Haar single-site rotations with $q=1/2$.

## Robustness to a nonpermuting entangler

For general fixed $\theta$, follow the more likely of the two routings (identity or swap), of probability $p=\max(\cos^2\theta,\sin^2\theta)$ per gate. Then
$$
 \mathbb E[2^n p_C(X)-1]\ \ge\ (1+(pq)^d)^n-1 .
$$
To see this, the conditional gate law also has right $Z$ invariance. Thus the averaged single-site layer discards incoming coherences, and the final measurement does likewise. On diagonal probabilities each entangler is exactly a classical mixture of its two routings. Condition on all these additional independent routing coins. The ideal mean spin on each final wire is $q^d$ times the product of signs along the realized path. Multiply the conditional product probabilities by $2^n$ and expand in subsets $S$ of final wires. After averaging the signs each term has coefficient $q^{d|S|}$ times the expectation of a sign monomial formed from the realized and predicted paths. This expectation is one if all powers are even and zero otherwise. With probability at least $p^{d|S|}$ all gates traversed by the predicted paths in $S$ choose the predicted routing, which suffices. Summing gives the bound. Thus there is an open angular interval of the same conclusion, $pq>1/e$.

The result concerns the stated arithmetic mean. It gives no inference that a typical output faithfully samples the whole circuit or that a median score diverges. In particular replacing the finite design by a restricted alphabet with identically zero $r$ removes the mechanism. The distinction between $\mathbb E|r|$ and $\mathbb E r^2$ matters here: sampling from the conditional product law itself would square the polarization, whereas outputting its mode retains the first absolute moment.
