# Spinor insertions on all lengths of the Haldane–Shastry ring

We use the spin Hilbert space and the normalization in [PC-2167](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2167). The construction is nonlocal. Its inputs are the lattice spin matrices, roots of unity and finite polynomials. The algorithm constructs a complete orthonormal Hamiltonian eigenbasis $v_{s,t}$ internally. Section 3 is a weighted outer-product sum in that basis. This is a formal eigenbasis relabelling and a partial answer. It does not supply a basis-independent microscopic spinon field.

## 1. Microscopic input

Use an auxiliary interval of **slots** $1,\ldots,L$, unrelated to the ordering of physical sites around the ring. Tile it by single slots and disjoint pairs $(m,m+1)$. Write $\mu$ for the increasing list of pair starts and $M=|\mu|$. Denote the successive run lengths of singles by $s_0,\ldots,s_M$, including zero runs. Thus $L=2M+\sum s_j$. Use a one-dimensional empty ring for the zero-length vacuum.

We use the following exact Haldane–Shastry results, with references to [Norms, overlaps and Yangian descendants, §§2.2–2.4](https://arxiv.org/pdf/2606.20168) and the spin and rapidity generators in [Eqs. (3)–(4) here](https://arxiv.org/pdf/0711.1531).

* These pair starts are exactly the motifs. The motif module has spin representation $\bigotimes_{j=0}^M {\rm Sym}^{s_j}\mathbb C^2$. The strings in the Drinfeld polynomial are the uncovered runs. Distinct motifs are inequivalent irreducible Yangian modules and exhaust the chain. They are orthogonal even at accidental energy coincidences: the total spin and rapidity components can be taken Hermitian, so projections on invariant modules intertwine, and Schur's lemma applies.
* Write $g_L=J\pi^2/L^2$. The energy relative to the all-up state is $-g_L\sum_{m\in\mu}m(L-m)$, and the translation angle is $2\pi\sum m/L$ with the convention of evaluating the wave function at coordinates advanced by one. For the sign and factor, the exchange Hamiltonian with summand $(1-P_{ij})/(4\sin^2(\pi(i-j)/L))$ has motif energies $\sum m(L-m)/2$. Use $P_{ij}=2\mathbf S_i\cdot\mathbf S_j+1/2$ to convert.
* A cyclic highest vector is given below by the Jack formula of Eqs. (2.20)–(2.24). The generators are the total spin and, up to an overall scalar, the vector
$$
 \Lambda=\sum_{a<b}\cot(\pi(a-b)/L)\,\mathbf S_a\times\mathbf S_b .
$$

These fixed-length facts are inputs. The issue is how to connect their actual lattice realizations across lengths and normalize the insertions so their adjoints give the required number operators.

## 2. A specified lattice transform

For each tiling define a rectangular isometry $U_s$ by the following finite recipe.

1. At a spin configuration with down sites $a_1<\ldots<a_M$ set $z_i=\exp(2\pi i a_i/L)$ and take coefficient
$$
 \left(\prod_i z_i\right)\prod_{i<j}(z_i-z_j)^2
 P^{(1/2)}_\nu(z),\qquad \nu_i=\mu_{M-i+1}-2(M-i)-1 ,
$$
with monic Jack convention, and zero for other down counts. Normalize by its positive norm. This also specifies the empty polynomial. For an explicit implementation one can triangularly solve for the monic symmetric eigenpolynomial of $\sum_i D_i^2+2\sum_{i<j}(z_i+z_j)(D_i-D_j)/(z_i-z_j)$ with $D_i=z_i\partial_i$, using only monomials below $\nu$ in dominance. Its diagonal on a partition $\lambda$ is $\sum\lambda_i^2+2\sum_{i<j}(\lambda_i-\lambda_j)$, strictly smaller for strictly dominated partitions.
2. Start an ordered orthonormal list with this vector. Process the list from the front. For each vector apply, in order, $S^-,S^+,\Lambda^z$, appending the normalized residual after projection away from all vectors already listed whenever nonzero. These generate the full cyclic module since commutators with total spin recover the other components. The list terminates with $\prod(s_j+1)$ vectors. Thus this is an explicit sum and normalization procedure on spin strings. It uses no splitting of degenerate energies.
3. Do the following both to that list and to the lexicographic orthonormal occupation basis of the run tensor product, labeled by $t_j=0,\ldots,s_j$ down spinons per run. In the latter basis total lowering at run $j$ has entry $\sqrt{(s_j-t_j)(t_j+1)}$. For each possible highest spin $a$, project the list onto weight $a$ and there apply
$$
 \prod_{b>a}\frac{\mathbf S^2-b(b+1)}{a(a+1)-b(b+1)}
$$
with $b=a+1,\ldots,L/2$ (or stop at half the number of singles in the auxiliary space). This is a polynomial projector because at weight $a$ no smaller spin can occur. Gram–Schmidt the resulting list, omitting zeros and dividing by positive norms. From each retained vector generate the normalized lowering ladder, dividing at step $r\to r+1$ by $\sqrt{(2a-r)(r+1)}$.
4. Pair the auxiliary and physical ladders by $(a,\text{list index within spin }a,r)$. Define $U_s$ as the sum of the physical kets times the paired auxiliary bras. Multiplicities agree by §1. Then $U_s$ is an isometric spin intertwiner. In the maximum-spin ladder it takes the fully polarized spinons to the normalized Jack seed. This construction fixes one convention in multiplicity spaces. We require ordinary spin covariance, without claiming that the auxiliary tensor factors with an arbitrary inner product give a unitary Yangian coproduct.

Write $v_{s,t}=U_s|t\rangle$. Each is a specified vector in spin coordinates. At each length these columns form a unitary matrix. This also describes explicit site-operator expressions: a rectangular matrix unit between spin strings is the tensor product of one-site units $1/2\pm S^z,S^\pm$ on the common sites with one final spin ket. Use the two column coefficients for its scalar multiplier in the outer products below.

## 3. The operators

Let $B^\dagger_{k\sigma}$ insert a single at position $k$ in the **resulting** slot interval. The gap in the old interval is just after slot $k-1$. It is forbidden to split a pair. Include the end gaps, and assign zero to invalid insertions. Each legal gap belongs to one run $j$ including gaps at its ends (a zero run has one gap). On input length $L-1$ take the following sum over all old occupations with this gap legal:
$$
 B^\dagger_{k\sigma}=
 \sum_{s,t}
 \sqrt{\frac{n_{j\sigma}+1}{s_j+1}}\,
 |v_{s+e_j,t+\delta_{\sigma,\downarrow}e_j}\rangle
 \langle v_{s,t}|,\qquad (n_{j\uparrow},n_{j\downarrow})=(s_j-t_j,t_j).
$$
Take $B_{k\sigma}$ to be its Hilbert adjoint. For fixed $k$ the output tiling uniquely determines the old one by deleting slot $k$ if single. The down counts also invert uniquely at fixed spin when that spin occurs. In run coordinates the map symmetrizes an inserted spinor with the run. Counting normalized symmetric strings gives exactly the displayed factor. Thus the two components transform as a spin-$1/2$ doublet. They are contractions even on the direct sum of all lengths.

For an output single in run $j$, deletion of spin $\sigma$ has coefficient $\sqrt{n_{j\sigma}/s_j}$ using **output** counts. For either half of a pair deletion is zero. Consequently
$$
 N_k=\sum_\sigma B^\dagger_{k\sigma} B_{k\sigma}
$$
is exactly the single-slot projector. The projectors commute. Summing the spin-resolved products over the sites of a run gives its two integer occupation numbers. Equivalently, for a fixed bare orbital $j$ sum $B^\dagger_{k\sigma}B_{k\sigma}$ over $k$ with a diagonal selector that exactly $j$ pairs lie to its left. This gives $n_{j\sigma}$.

The fields have the reindexing law, for $k\le l$,
$$
 B^\dagger_{l+1,\tau} B^\dagger_{k,\sigma}
 = B^\dagger_{k,\sigma} B^\dagger_{l,\tau}.
$$
Indeed these insertions use the same two old gaps, possibly coincident. Forbidden gaps kill both products. In one run the two denominators are consecutive run sizes and the numerators count the same added spins in either order. In distinct runs the two scalar factors are independent. Also $\sum_\sigma B_{k\sigma}B^\dagger_{k\sigma}$ has eigenvalue $(s_j+2)/(s_j+1)$ at a legal gap and zero otherwise. This is a length-changing algebra with symmetric spin fusion in a run.

Delete all singles in reverse order, choosing any remaining spin with positive occupation each time. No matrix element vanishes along the path. This ends in the fully paired even ground state at length $2M$. Conversely a product of creations produces the desired column with nonzero amplitude $\prod_j\binom{s_j}{t_j}^{-1/2}$. This includes the ferromagnetic multiplet built from length zero. The vacuum tower is necessary because single insertions preserve $M$.

## 4. Free Hamiltonian and the semion rule

With $q$ singles there are $M+1=1+(L-q)/2$ bare orbitals. Adding two spinons at fixed length removes one orbital per species. The dressed positions in order are $k_i=2j_i+i$ for nondecreasing bare run labels $0\le j_i\le M$. The associated momenta $\pi(k_i-1/2)/L$ have successive gaps $(2(j_{i+1}-j_i)+1)\pi/L$. This gives the half-spacing shift and exclusion parameter $1/2$. No extra statistical exchange phase convention is needed.

Define $F_L(k)=((k-1/2)(L-k+1/2)+1/4)/2$. Then
$$
 \boxed{H_L=-\frac{J\pi^2}{24L}(L^2+5)\,I
       +\frac{J\pi^2}{L^2}\sum_{k=1}^L F_L(k)N_k.}
$$
Indeed $F_L(m)+F_L(m+1)=m(L-m)$ and $\sum F_L(k)=L(L^2+2)/12$. The all-up energy is $g_L L(L^2-1)/24$ by the cosecant-square sum (differentiate the cotangent multiplication identity). Subtract the paired contributions using §1. Likewise the translation angle modulo $2\pi$ is $\pi L/2-\sum_k \pi(k-1/2)N_k/L$ since each pair contributes $2m$ to the sum of its two half-shifted coordinates. Both identities hold on the whole ring by completeness. For odd lengths the displayed scalar is a reference energy, not itself a level. Changing length also changes the momentum grid and shifts the slots to the right of insertion, so a constant-energy commutator across lengths is not implied.

The cost of the construction can grow exponentially. It answers the stated operator and generation conditions, without giving a quasi-local experimental insertion protocol.

## Dependence on multiplicity bases

Fix the order and Gram–Schmidt choices in §2 for the calculation. For any other spin intertwiner on the same motif let $V_L=\bigoplus_s U'_s U_s^\dagger$ on length $L$. This is unitary, preserves each motif and commutes with total spin, energy and translation. It can rotate equivalent spin copies within a motif. Substitution in §3 gives
$$
(B^\dagger_{k\sigma})'=V_L B^\dagger_{k\sigma}V_{L-1}^\dagger .
$$
Intermediate unitaries cancel in products, leaving the endpoint changes. Spin-resolved number matrices are likewise conjugated. For example in three separate one-spin runs, swapping the first two spin factors is an allowed spin intertwiner and exchanges their up-counts. Spin-resolved occupations and created vectors are therefore conventional. The spin-summed slot projector $N_k$ is scalar on each motif, hence unchanged, as are the spectral formulas. No physical choice of Yangian intertwiner is asserted.
