# How many logical constraints are necessary for a subcode?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Use [the spectral theorem's](phases.md) hypotheses on the eight-axis code, the size of the tower member and the possible gates. Let $K_{\rm log}$ be the full number of encoded qubits, $V=Z/A$ the vector space of logical basis indices over $E$ and $a=[E:\mathbf F_2]$. Here $a$ is fixed in the tower.

**Corollary.** Let $\mathcal D$ be any subspace of the code of dimension $2^k$. Suppose the support of $\mathcal D$ in the coset basis is an affine binary space of codimension $c$ in $V$. If local diagonal gates individually address all $k$ logical qubits of $\mathcal D$ by T in one common encoding, then
$$
            k\le(a-1)c,\qquad K_{\rm log}-k\ \ge\ K_{\rm log}/a .
 \tag{1}
$$
In particular this holds for every stabilizer subcode, permitting additional checks of any Pauli types or weights. The gates need only preserve the subcode. The conclusion is a necessary loss of a fixed fraction of the original logical qubits, which can still leave positive rate.

For the specific [four-point mechanism](special/README.md), if the account of the phases on the selected support extends to exponents satisfying that four-point test, the same proof gives $k\le c$ and $K_{\rm log}-k\ge K_{\rm log}/2$. No lower bound on $M$ beyond the hypotheses of that shorter test is needed for this version.

## Proof

Write the set of logical indices occurring with nonzero coefficient in some vector of $\mathcal D$ as $t+W$. Since each coset vector has a fixed nonzero amplitude on every string in its coset, a diagonal gate preserving $\mathcal D$ must be constant on each such coset. All phases on the supported cosets are eigenvalues on $\mathcal D$. Indeed expand a vector with the indicated nonzero coefficient in a basis of eigenvectors of the restriction. Some eigenvector still has a nonzero coefficient there. This applies simultaneously to the commuting gates. There must be at least $2^k$ distinct tuples of their phases on the support because the products of individual T addresses realize that many distinct joint eigenvalue tuples on the logical computational basis.

Consider any affine $E$-line included in $t+W$, with initial point represented by a cocycle $z_0$. A single address is constant along that line. To see this, translate its local functions by $z_0$ and normalize at zero. They are now constant in product on $A$, so [Sections 1–2 of the spectral proof](phases.md) apply. Translation preserves the box supports, and the denominator argument uses distance of the original code. Nonconstancy on this line would give a Boolean function on the line with the two phases differing by a primitive eighth root. [Sections 3–4](phases.md) exclude this using only the values on the line and the relations on $A$. Thus the conclusion holds even if the product fails to be constant on some unsupported cosets.

Define the largest $E$-linear subspace contained in $W$ by
$$
                  W_0=\{v\in V:E v\subseteq W\}.
$$
Using a binary basis of $E$, this is an intersection of $a$ inverse scalar images of $W$, so has binary dimension at least $K_{\rm log}-ac$. Every pair of indices in the same coset of $W_0$ lies on an affine field line within the support or is equal. Therefore the phase tuples number at most $2^{\dim W-\dim W_0}$, giving $k\le (a-1)c$. Also $k\le\dim W=K_{\rm log}-c$, because the cosets index distinct basis vectors. Eliminating $c$ gives (1). For the four-point version use the subfield of four elements throughout this count and its binary dimension two.

Finally a stabilizer subcode has the required affine support. Its computational support is the affine solution set of its diagonal Pauli stabilizers. Indeed the stabilizer projector is the group average, in which only diagonal stabilizers contribute to diagonal entries. The entry is positive exactly where every diagonal constraint is satisfied. Within the original CSS code, the support is a union of whole cosets of $A$. Taking their indices in $V$ preserves the affine description. In a computational parity extension the same statement follows by projecting the affine support onto the original bits. This proves the corollary.

This argument imposes no bounded-weight assumption on the subcode's additional stabilizers. If the support of a general subspace is not affine the field-line test still applies to every line it contains, without the dimension conclusion (1).
