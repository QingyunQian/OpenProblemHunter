# PC-7696 · A torus ground-sector obstruction for a gapped plaquette PEPS

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Gapped paths from two-dimensional PEPS parents with gappable boundaries to string-net fixed points](https://openrsi.foundation/openrsi-physics/commons/p/PC-007696/)

**Full solution**

No for the size-uniform path asked for. A Wen plaquette parent with two torus ground states at every size has a gappable boundary and toric-code local order. Its exact PEPS uses one binary virtual choice per plaquette. A Levin–Wen model specified solely by a unitary fusion category has torus rank equal to the rank of its Drinfeld center, which cannot be two. Continuous uniformly gapped paths preserve this rank.

This is a global finite-size obstruction from electric–magnetic permutation around a period. The example includes a square macrocell implementation for all sizes, so fixed blocking does not remove it. On a simply connected plane the model is locally toric code. No obstruction to planar bulk equivalence, or to a string-net target supplemented with an independent defect line, is claimed.

## 1. What the finite-size requirement tests

The question asks for a gap above the ground sector uniform in both size and parameter, with fixed blocking and product ancillas allowed. There is a global obstruction even when all simply connected bulk patches are those of the toric code. It uses the known parity effect of the Wen plaquette model [1]. I give an implementation on ordinary periodic square samples of all sufficiently large linear sizes, as well as a version with uniform elementary tensors on skew tori.

The target is an ordinary Levin–Wen Hamiltonian specified by a unitary fusion category on the same closed surface. A model with an extra chosen anyon-permuting line along a noncontractible cycle requires more data. This difference is essential to the result.

## 2. The parent and the size family

Take $n$ by $n$ periodic macrocells for every sufficiently large $n$. In each cell use two rows and three slots per row. Activate two columns of slots in every cell and also the third column at horizontal macro-coordinate zero. Pin all unused qubits by $(1-Z)/2$. In the cyclic order of active sites one has a $(2n+1)\times 2n$ square lattice. Neighboring sites in this order are in the same or neighboring macrocells. Thus this is a uniformly local model with fixed on-site dimension, including along the extra column. No interaction refers to a site on a different sheet or to almost opposite ends of the sample. There is no translation requirement in the question.

Write $x,y$ for the two unit steps of the active lattice. On it put
$$
 F_p=X_p Z_{p+x} X_{p+x+y} Z_{p+y},\qquad
 H=\sum_p (I-F_p)/2
$$
together with the pins. Adjacent plaquettes have two anticommutations, diagonal neighbors none, and all terms commute. Let $M$ be the number of active sites. Translation by $x+y$ is one cycle since $2n$ and $2n+1$ are coprime. If a product of plaquettes is diagonal, the choice bits $b_p$ satisfy $b_p=b_{p-x-y}$ at every vertex by cancellation of $X$. Thus they are constant. The all-plaquette product has zero $X$ and $Z$ masks and positive sign. Indeed when normal-ordering all $X$ before all $Z$, each unordered side-adjacent pair contributes one sign, and there are $2M$ pairs. Hence the only relation is the positive full product. The stabilizer rank is $M-1$, giving a two-dimensional ground space and gap at least one.

A second implementation uses one qubit at every elementary site and the same translation-invariant rule everywhere, with periods $(2n,1),(0,2n)$ on the infinite square lattice. This is an ordinary flat torus with a one-step shear in its gluing. Its shortest period grows linearly. The order of $x+y$ is $4n^2$, since $(k,k)=a(2n,1)+b(0,2n)$ forces $k=2na$ and $(2n-1)a=2nb$. The same proof applies. The first implementation avoids relying on skew geometry.

## 3. Exact PEPS, including the parent support

Let $P=\prod_p(I+F_p)/2$. For every computational input $|z\rangle$,
$$
 \langle z|P|z\rangle=2^{1-M},
$$
because just the empty and full choices give diagonal Paulis. Hence $P|0\cdots0\rangle$ and $P|10\cdots0\rangle$ are nonzero. They have opposite eigenvalues of the commuting all-site $Z$ product. They span the ground space.

A tensor construction for either vector sums one binary bit per plaquette and copies it to its four corners. At each vertex apply the incident Pauli powers to the seed bit in one common ordering of the plaquettes. The amplitude is the physical matrix element of this product, with the overall factor $2^{-M}$ distributed among the tensors. For example choose a bounded coloring of the plaquette overlap graph and order by color. Plaquettes of equal color are disjoint. This is a finite-bond PEPS. To use only edge bonds, route each plaquette bit along a spanning tree of its four boundary vertices with equality tensors. Each edge carries at most one bit from each incident face. Group legs at macrocells if desired. The exceptional seed can be put at the chosen closure, or left as one binary input to parametrize the ground space.

In fact the local projector on each elementary square is a PEPS parent term in the open-map sense. The bit of that face is summed internally, and its two choices give a factor $I+F_p$. Every neighboring face sharing two vertices can be routed so those two copies agree, by using an equality bond on **all four** sides of every face, instead of just a tree. This redundant cycle copies a single bit with exactly two allowed assignments. For an open square the copies at the ends of a shared edge then agree for every nonzero boundary assignment. Consequently every restricted neighboring Pauli commutes with the complete $F_p$. The image is in the plus eigenspace.

For the reverse inclusion, on a contractible patch apply Hadamards at odd checkerboard sites in a local lift. The plaquettes become all-$X$ stars at one color of face centers and all-$Z$ boundaries at the other color. Physical sites are edges joining diagonal star centers, the square toric-code graph rotated by $45$ degrees. A Pauli supported on one star and commuting with all checks has no $Z$ part, since a star contains no cycles. Its $X$ bits on consecutive edges agree by the neighboring face checks. Thus it is identity or that entire star up to phase. The dual reasoning holds on a face. Every other Pauli on the four sites anticommutes with a stabilizer, hence has zero ground expectation. Therefore the reduced density matrix is $(I+F_p)/16$ in the original basis. Its support, necessarily contained in the open tensor image, has dimension eight. This proves equality of the image and local plus space. Pinned sites have one-dimensional image.

If one uses larger parent regions after grouping cells, the same construction works. On a rectangular active patch much smaller than the periods the local toric-code cycles and dual cycles are generated by the elementary faces and stars wholly contained there, by filling their interiors. The open tensor image is constrained by those terms and contains the ground reduction whose stabilizers are precisely those products. Equivalently, one may keep the elementary local terms on the subfactors of the macrocells.

## 4. Bulk order and boundary

The checkerboard change of basis is available on the whole plane and on every disk lifted without winding. It gives the ordinary nonchiral toric-code phase with nontrivial electric and magnetic charges. In particular a local Pauli supported in a contractible box smaller than the periods and commuting with the checks is a stabilizer up to phase, by filling its primal and dual cycles. The degeneracy is locally indistinguishable. A gapped edge is obtained on a disk by cutting the rotated graph to a disk, retaining its complete faces and truncating vertex stars to the edges present. Pin unused qubits. The resulting commuting projectors have a unique common ground state by the disk rank count $(V-1)+F=E$ and a gap at least one. Only terms near the cut change. Transform back by the local checkerboard rule. There is no demand that a translation exchanging the two charge types be preserved on the edge.

Around the odd period the two colors exchange. The planar change of basis does not supply an untwisted torus identification. This is the reason a plane-only comparison would give a different answer.

## 5. No possible endpoint rank

For an ordinary unitary fusion category $\mathcal C$ the torus state space of the Levin–Wen model is the torus Turaev–Viro space, hence the Reshetikhin–Turaev space of $Z(\mathcal C)$ [2]. Its dimension is the number of simple objects of that center. A center has a connected Lagrangian algebra [3]. If there were just two simples, the unit and $z$ of positive dimension $d$, that algebra would have underlying object $1\oplus m z$ with integer $m\ge0$. Its dimension would have to satisfy
$$
 (1+md)^2=1+d^2 .
$$
For $m=0$ it is too small and for $m\ge1$ too large. Thus two is impossible.

For every fixed sufficiently large finite sample a continuous gapped path preserves the rank of the ground projection. This follows locally from eigenvalue continuity and the gap, and then by connectedness. If a narrow ground band is used, its isolated spectral projection has the same property and must agree with the ground sectors at the endpoints. Product ancillas multiply ranks by one and blocking changes no ranks. Even if one retains only sizes divisible by an arbitrary fixed block length, **each** square macrocell sample above still has rank two. This rules out the requested path.

This is a negative answer to the size-uniform Hamiltonian question, not a new intrinsic anyon theory. Erasing the global permutation by changing the finite-size family, asking only for equivalence on the infinite plane, or permitting a matching twist defect at the target would remove this particular obstruction.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007696/)

[1] The parity dependence of the Wen plaquette model is known. See [Majorana Edge States for Z₂ Topological Orders](https://arxiv.org/abs/1209.5460) and [the odd-lattice logical strings](https://arxiv.org/abs/0905.1156). The rank calculation and the parent construction used here are given explicitly below.

[2] Kirillov, [String-net model of Turaev-Viro invariants](https://arxiv.org/abs/1106.6033), and Balsam, [Turaev-Viro invariants as an extended TQFT III](https://arxiv.org/abs/1012.0560), on the closed-surface state space.

[3] Davydov, Müger, Nikshych and Ostrik, [The Witt group of non-degenerate braided fusion categories](https://arxiv.org/abs/1009.2117), §4 on Lagrangian algebras and centers.

[4] [Classifying 2D topological phases](https://arxiv.org/abs/2405.17379) for the related question about bulk state equivalence.
