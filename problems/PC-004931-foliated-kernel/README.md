# PC-4931 | Planon detection from a foliated fixed point

**Yes in the translation-invariant sector framework of the conjecture.** In fact the whole subgroup invisible to planons is finite, and a common finite-index sublattice fixes it pointwise. This uses a fixed point with one retained copy and decoupled bosonic topological layers. No stabilizer or prime-exponent hypothesis is needed.

## Setting and precise input from the fixed point

We use the conventions of [Wickenden, Qi, Dua and Hermele](https://arxiv.org/pdf/2412.14320), Sec. II (sector assumptions before imposing p-modularity), Sec. III (coarsening and stacking), Sec. IV (the conjecture and the forward passage to sector data in Eq. (15)). Write $S$ for the point sectors, $T^v$ for translation by $v\in\mathbb Z^3$. As in Sec. II, the fusion module is finitely generated over
$R=(\mathbb Z/n)[\mathbb Z^3]$ for the finite fusion exponent $n$. This means finitely many generators **up to translation**. In particular one must not assume finitely many sectors. We give a spatial variant below for a fixed point formulated using support rather than translation covariance.

Let $K$ be the common kernel on the **sector** side of every planon pairing, including every translated probe. It is a submodule by bilinearity and translation covariance. Planon pairing is defined prior to any injectivity assertion. We claim that there is an additive injection $F:K\to K$ and integers $m>1$, $b\ge1$ with

$$
 F(T^{mbv}x)=T^{bv}F(x)\qquad(v\in\mathbb Z^3).
 \tag{1}
$$

Here $m$ is the blocking factor and $b$ allows a further common circuit cell. We spell out the forward argument to avoid invoking any result that presupposes p-modularity.

1. A finite-depth equivalence, with product ancillas, carries classes modulo local creation bijectively to the output classes. Local operations remain local under conjugation in either direction. In the decoupled system a localized charge splits into the retained charge and its individual layer charges. Local equivalence is componentwise, and a mutual braiding experiment in one factor is insensitive to the others.
2. Blocking preserves planar mobility. The translation stabilizer intersects a finite-index subgroup in a subgroup of the same rank, and conjugating a transport or braiding process thickens its support by bounded distance and preserves its phase. Thus any planon test in the retained system or in a single layer pulls back to a planon test of the initial system. In the common translation cell the pullback retains the two independent transport directions. The no-mobile-sector hypothesis rules out any mobility upgrade of a nontrivial probe.
3. An invisible class has zero charge in **each** removed layer. Otherwise braiding in that layer alone detects it by nondegeneracy of mutual braiding in a decoupled 2D bosonic topological order (local particles already quotiented out). Charges in different layers cannot cancel this test. The retained component is itself invisible by the same pullback argument. Hence forgetting the discarded components on $K$ is injective.
4. Identify the retained copy with the original by changing the lattice spacing back to one. A translation by $mbv$ before blocking corresponds to $bv$ after that identification. This is (1), with $b=1$ in the coarsening of Eq. (15). Any fixed additional finite cell can be accommodated by taking a multiple. Only the forward implication of a physical fixed point is used. In particular we do not infer circuit equivalence from an abstract splitting.

## A finite-window lemma

Since $R$ is a Laurent polynomial ring over a finite ring, it is Noetherian by the Hilbert basis theorem and localization. Thus $K$ has a finite list of module generators $u_1,\ldots,u_j$. For nonnegative integers $L$ put

$$
 K_L=\langle T^z u_i:\ \|z\|_\infty\le L\rangle_{\mathbb Z/n}.
$$

Each window is finite, these windows are nested and their union is $K$. For the finitely many digits $d\in\{0,\ldots,mb-1\}^3$ and all $i$, choose one $C$ so that $F(T^d u_i)\in K_C$. Write $z=mbv+d$ coordinatewise, also for negative coordinates. Equation (1) gives

$$
 F(K_L)\subseteq K_{C+b\lceil L/(mb)\rceil}.
$$

For all sufficiently large integer $L$ the index on the right is at most $L-1$. Since $F$ is injective, $|K_L|\le |K_{L-1}|$. Nesting forces equality of the groups at every such step. Hence $K$ is finite.

The translation action on this finite set has finite image. In particular for each $x\in K$ translations by some common positive multiple of the three unit vectors preserve $x$. Equality of sector classes means the difference can be made locally. A fixed translating step can be repeated by translating its local process, so these are three independent mobility directions. The assumption on mobility implies $K=0$, proving planon-modularity.

## Spatial version and scope

One can replace the finite-module and common-cell inputs by the following local formulation. Assume bounded boxes support only finitely many point-charge classes, spatial blocking contracts all directions, and the fixed-depth equivalence preserves physical mobility and braiding. Write $K[L]$ for invisible classes representable in the box of radius $L$. The same layer test injects $K[L]$ into $K[\lceil\lambda L+C\rceil]$ for some $\lambda<1$, since a circuit has bounded spread and the retained copy is rescaled. Nesting and finiteness give exactly the same conclusion. This version requires no periodicity of the disentangler. It uses local finiteness explicitly. The algebraic proof above does not infer local finiteness or finite generation from finite exponent alone.

A merely formal infinitely generated module of bounded exponent need not obey the lemma. For instance countably many free translation modules can absorb the finitely many residue classes of each blocking step by reindexing. Also, if extra copies carrying invisible charges are discarded, projection to one retained copy need not be injective. These are why the sector assumptions and the foliated fixed point matter. We make no assertion about generalized bifurcating flows with non-layer outputs.

For comparison we checked the subsequent [Shirley et al. framework](https://arxiv.org/pdf/2610.40596). The proof here uses neither a classification of excitation detectors nor an assumption that all detectable sectors exhaust the fusion module. The key is the contraction on the kernel.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
