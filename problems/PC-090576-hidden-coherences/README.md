# Conditional amplitude reconstruction from the rounded sampling premise

For [PC-90576](https://github.com/OpenRSI-Foundation/physics-commons/issues/4153), assume the stated sampler. Write $\psi=C|0^n\rangle$. Fix any $k=O(\log n)$ output sites, and any fixed string $b$ on the other sites. Let $X_b=\psi_b\psi_b^*$ be the **unnormalized** conditional density matrix on these $k$ sites. This includes coherences between different output strings.

**Consequence.** A randomized polynomial-time algorithm with an NP oracle, given just the rounded input of the question and $b$, outputs a positive rank-at-most-one estimate with

$$
 2^{n-k}\mathbb E_{C,\mathrm{alg}}\|\widehat X_b-X_b\|_1
 \le O(5^{k/2}/n).
$$

The constants are independent of $b$ and of the sites. In particular the relative-to-mean-mass error vanishes for $k\le(4/5)\log_2 n$. If $b$ is supplied according to its true Born marginal, normalizing the estimate gives the same order of expected trace-distance error. No sampling of rare postselection events or assumption of anticoncentration is required.

The scalar starting point is the Stockmeyer and hiding reduction of [Bouland et al., Theorem 28](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=927073). We use product-basis inversion and a local resampling step to handle a rounding obstruction: multiplying the rounded gates by Hadamards and rounding again need not give the promised distribution. This result does not establish average-case hardness or a PH collapse.

## 1. Conditional resampling at fixed gate dimension

Put $h=2^{-(n^3+4)}$. For an independent Haar gate $U$ let $D$ be its entrywise rounding. Given $D$ and a fixed product output rotation $R$ from the finite measurement choices below, one can simulate the **rounded** $RU'$ for $U'$ an independent draw from Haar conditional on $D$, up to expected total variation $O(n^{-7})$ over $D$. Here and below the time bound is polynomial even on unusual inputs. We give details because no extra bits of the input gate are available.

Use as center $V$ the polar unitary of $D$. For valid inputs $\|U-V\|_F\le 6h$ by nearest-unitary optimality and entrywise rounding. In the local chart

$$
 U'=V(I+iH)(I-iH)^{-1}
$$

sample the 16 real coordinates of a Hermitian $H$ uniformly from the cube $[-16h,16h]^{16}$. Every point in the required cell lies in this chart and cube for small $h$, by the inverse Cayley transform and the norm bound. Accept if $U'$ rounds to $D$. Haar volume has a smooth strictly positive Jacobian here, with relative variation $O(h)$ by translation invariance and smoothness at the origin. Thus the continuous proposal conditioned on acceptance has total variation error $O(h)$ independent of cell volume.

Except on probability $O(n^{-8})$ the original gate is at least $h n^{-8}$ away from all rounding walls in every real coordinate: each coordinate of a column of Haar $U(4)$ has bounded marginal density on $[-1,1]$ by uniform sphere measure. On these good draws the acceptance probability is at least $c n^{-128}$ for a fixed $c>0$, by the uniformly Lipschitz chart and a coordinate ball around the original point. The preimage is away from the cube edges by the inverse bound. Cap the trials at $n^{131}$, with a fixed fallback on exhaustion.

For finite arithmetic couple each continuous trial to the midpoint of its dyadic subcube with coordinate error at most $h2^{-n}$. Compute both unitary matrices to entry error $O(h2^{-n})$ by fixed-dimensional arithmetic with polynomially many bits. The polar factor can for example use the binomial series for $(D^*D)^{-1/2}$ near identity. Invalid inputs outside this neighborhood can be sent to fallback. The probability of any rounding discrepancy per trial is $O(2^{-n})$: the cube image has Haar density bounded by $C h^{-16}$ and lies within $O(h)$ of $V$. For a uniform bound averaged over the input, condition instead on the proposed point. Possible centers must come from original Haar gates within $O(h)$ of it, a set of mass $O(h^{16})$ by the same chart. Thus the unconditional proposal has bounded Haar density, as does the rotated proposal. The bounded coordinate densities give the wall estimate, and a union bound handles all trials, generated in advance if desired. This proves the stated averaged error. Finitely many small sizes may use fallback throughout.

## 2. Hidden output estimates

Choose a measurement setting $s\in\{X,Y,Z\}^k$. Each selected qubit can be rotated into that measurement basis at its last incident gate, by left multiplication. If two selected qubits share this gate, combine the rotations. They commute through all later gates because there are no later gates on those wires. Use Section 1 independently on these at most $k$ gates. In the ideal continuous resampling experiment the underlying circuit before rotations has exactly the original Haar product law. Its ideal state differs from the initial one by $O(kh)$ in norm by telescoping, since each replacement is in the same rounding cell. This error is negligible even after multiplication by $2^n$.

To ensure that all errors are paid at the hidden-slice scale, **first** apply uniform independent bit flips to the complementary outputs of the original input, before resampling or measurement rotations. These are exact row permutations at last gates and commute with rounding. Also replace $b$ by $b'=b\oplus\mathrm{mask}$. The ideal conditional matrix is unchanged. By product Haar invariance the resulting circuit is independent of $b'$, which is uniform. Perform the entire construction of the rotated list above on this masked input, independently of $b'$. Thus even conditional on a failure in rounding simulation, the requested slice is uniform. This order avoids assuming that the sampler is equivariant on a fixed input.

For the $2^k$ outcomes $z$ estimate the sampler probabilities of $(b',z)$ by Stockmeyer approximate counting on its polynomially many random bits. Use relative error $n^{-2}$, failure at most $2^{-4n}$ per estimate by amplification, clipping answers to $[0,1]$. The exact resampled and rotated circuit is Haar. The expected full $\ell^1$ discrepancy of sampler and ideal is at most $4/n$ by the premise. Coupling to the finite resampling changes the sampler law in expected $\ell^1$ by at most $O(k n^{-7})$ since the lists can disagree only with this probability. The relative counting error costs $n^{-2}$ on the full distribution, plus negligible failure terms. One may imagine estimating the whole list to bound expectations, though only the requested entries are queried. By independence of the slice label, each setting therefore has

$$
 \mathbb E\sum_z|\widehat p_s(b,z)-p_s(b,z)|\le O(2^{k-n}/n).
$$

Here the ideal probabilities refer to the original continuous input with the specified basis measurement. The comparison includes the same-cell ideal change above.

## 3. Recovering the conditional matrix

For the rank-one outcome projections $\Pi_{s_i,z_i}$ use the dual $D_{s_i,z_i}=3\Pi_{s_i,z_i}-I$. Averaging the measurement and dual expansion over three axes is the identity on the four Pauli basis elements. Hence

$$
 X_b=3^{-k}\sum_{s,z}p_s(b,z)\bigotimes_{i=1}^k D_{s_i,z_i}.
$$

Each tensor has Frobenius norm $5^{k/2}$. By the triangle inequality the linear estimate has expected Frobenius error $O(2^{k-n}5^{k/2}/n)$. Project to a nearest positive matrix of rank at most one by keeping the largest positive eigenpair, or zero. This at most doubles Frobenius error by feasibility of $X_b$. The difference now has rank at most two, costing at most another $\sqrt2$ in trace norm. An additive $2^{-3n}$ numerical tolerance is sufficient, using polynomial-bit Hermitian diagonalization (or real algebraic root isolation for the rational complex matrix). There are $6^k$ queried entries, polynomial for the specified sizes.

Finally, if the true marginal has mass $p=\operatorname{Tr}X_b>0$, the trace distance between normalized states is at most $\|\widehat X_b-X_b\|_1/p$ by the triangle inequality, allowing any normalized fallback when the estimate vanishes. Multiply by $p$ and sum the fixed-label bounds to get the Born-averaged conclusion. Since $5^2<2^5$, the stated logarithmic range has vanishing error.

Run `python3 check.py` for the frame identity, norm and exponent checks. The reduction assumes only the question's sampler and an NP oracle. It supplies no hardness theorem for this coherence-estimation task.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
