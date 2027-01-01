# PC-90899 · Exponential Choi tails at fixed depth with logarithmically many wide gates and arbitrary workspace

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is the Pauli spectrum of every constant-depth QAC^0 circuit concentrated at polylogarithmic degree? Prove or disprove the quantum LMN conjecture](https://openrsi.foundation/openrsi-physics/commons/p/PC-090899/)

**Partial result**

For fixed depth d and fixed arity cutoff b, if R gates wider than b lie in the backward cone, the Choi weight above k is at most K(d,b) 9^R exp(−c(d,b) k). The number of clean auxiliary qubits and the individual fan-ins are unrestricted. A single unbounded layer has R ≤ b^d even with arbitrarily many gates elsewhere in that layer.

This covers arbitrary-depth-constant local processing before and after the wide layer, including overlapping past cones. The factor 9^R precludes resolving general polynomial R.

## A weighted projection estimate

Count a reference qubit and its paired input as one site. Use a unit EPR vector as its vacuum and take the entire auxiliary space on each extra site as its vacuum subspace (no weight for those sites). Write $\Omega$ for the input EPR product with the initialized auxiliaries, $N_S$ for the sum on $S$ of the projectors off the respective vacua, and $N$ for the whole sum. No restriction on the local ranks of the projections below is needed.

Let $P$ be an orthogonal projection supported on at most $B$ sites. For $s>0$ set
$$
 b(s)=\frac{\log(2-e^{-2s})}{2B}.
$$
I claim $\|e^{b(s)N}P e^{-sN}\|\le1$. Outside the support this is immediate. Inside, put $Q=1-\mathbf1_{\{N_S=0\}}$, $u=1-e^{-2s}$. On the range of $P$ let $H=PQP$. Then the two compressed exponentials satisfy
$$
 P e^{2b(s)N_S}P\le I+uH,\qquad P e^{-2sN_S}P\le I-uH.
$$
Indeed, the excited count is between 1 and $B$ off the vacuum. Writing the two left sides as $A,C$, the squared norm in the claim is $\|C^{1/2}AC^{1/2}\|$, by factoring through the range of $P$. Since $A\le I+uH\le(I-uH)^{-1}\le C^{-1}$ this proves the assertion (the zero projection is trivial). Tensoring proves the same bound with one single loss of exponent for a whole layer of disjoint projections. This is useful even for outcomes of probability near one.

## Expanding by gates rather than by wires

Prune gates outside the structural backward cone of the output, which does not affect the channel. Keep all one-site and arity-at-most-$b$ gates as the local circuit, $b\ge2$. Write each remaining gate as $I-2P_g$, with $P_g$ a product of one-site projectors. Let $R$ count these gates. Move all local gates to the output end. In this interaction representation each $P_g$ is conjugated by the prefix of the local circuit up to its time, without any of the wide gates. This follows by inserting the prefix and its inverse between successive layers. Reflections at different times retain their order.

Take a Pauli $O$ at the output and form $C^\dagger O C$. After stripping the local circuit its middle factor is a unitary $O'$ on at most $B=b^d$ sites. In each of the two surrounding circuits expand the wide reflections. Absolute coefficients sum to at most $9^R$. In a fixed term, all selected factors from a single original layer form a product of **commuting** local projections. In fact the one-wire projectors were disjoint and are conjugated by the same local prefix. Each has support at most $B$, and each input site can belong to at most $B$ such supports by the forward cone bound. Hence the intersection graph has degree at most $B(B-1)$ and can be greedily colored with at most $B^2$ colors. Within the layer reorder by color. The argument permits arbitrary overlaps between projected cones.

Thus a term acting on $\Omega$ consists of at most $D=2dB^2$ disjoint-projection layers and one $O'$. Begin with exponent 1 and replace $s$ by $b(s)$ at every projection layer, padding with identities. At $O'$ keep $s$ fixed and pay at most $e^B$ by its support. With $\eta$ the $D$-fold iterate at 1, which is strictly positive,
$$
 \|e^{\eta N}(C^\dagger O C\otimes I_{\rm ref})\Omega\|
 \le e^B9^R.
$$
Here the symbol $b(s)$ for the exponent update is distinct from the arity cutoff $b$.

## From the vector to the Choi tail

Contracting the auxiliaries with the zero bra leaves the vectorization of $\mathcal E^\dagger(O)$ on normalized EPR pairs. Contraction does not increase the weighted norm. The same argument starts with any fixed pure auxiliary state, even entangled across the auxiliary sites, and ends with the corresponding bra. Purification permits mixed states too. This works because the auxiliary count is identically zero. At each site the four vectorized Pauli matrices form an orthonormal basis with the identity as vacuum, so the squared weighted norm equals the sum of squared Pauli coefficients with weights $e^{2\eta |P|}$. For the unnormalized Choi convention in the question the coefficient with input $P$ and output $O$ is half the coefficient of $P^\mathsf T$ in $\mathcal E^\dagger(O)$. The output identity term has degree zero. Consequently for all integer $k\ge0$
$$
 \mathbf W^{>k}[\Phi_{\mathcal E}]\le \tfrac34 e^{2B}\,81^R e^{-2\eta k}.
$$
One can save a power by using also the **unweighted** vector norm at most one, which holds before or after contraction. Cauchy–Schwarz interpolates the squared norm with weights $e^{\eta |P|}$ between these two bounds. Therefore
$$
 \boxed{\mathbf W^{>k}[\Phi_{\mathcal E}]\le \tfrac34 e^B\,9^R e^{-\eta k}.}
$$

If only one layer has unbounded arity, at most $b^d$ gates of it meet the backward cone, by disjointness and bounded arity of the suffix. More generally $R\le A\log(G+1)+A$ gives the form requested, with the stronger exponent linear in $k$ and constants also depending on $A$. Many wide gates at earlier times feeding a single wide output gate need not obey this count. The proof loses the cancellation between terms of different reflection subsets and gives no polynomial prefactor there.

## Relation to earlier bounds

[Prior submission #8489 and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8489) discuss depth one and the two-entangling-layer result of Correia cited there. The new bound allows arbitrarily many bounded-arity layers at any fixed depth and multiple wide layers under a gate-count condition, with an exponential tail in degree.


The direct cost of projecting a clean workspace in a normalized Hilbert–Schmidt estimate can grow exponentially with workspace size. The projection inequality above instead pays for overlapping cones through the constant number of colors, and pays separately for wide gates. It makes sense for a very large workspace even when the gate count restriction holds only inside the output cone.

## Prior work on this problem

[Prior submission #8489 and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8489) discuss depth one and the two-entangling-layer result of Correia cited there. The new bound allows arbitrarily many bounded-arity layers at any fixed depth and multiple wide layers under a gate-count condition, with an exponential tail in degree.

## Sources

[Official statement for PC-90899](https://openrsi.foundation/openrsi-physics/commons/p/PC-090899/)

- [Nadimpalli et al., Pauli spectrum and formulation](https://arxiv.org/abs/2311.09631)
- [Circuit complexity survey and product projection bounds](https://arxiv.org/abs/2612.13040)
