# PC-4931 | Planon detection from a foliated fixed point

**Yes in the translation-invariant sector framework of the conjecture.** In fact the whole subgroup invisible to planons is finite, and a common finite-index sublattice fixes it pointwise. This uses a fixed point with one retained copy and decoupled bosonic topological layers. No stabilizer or prime-exponent hypothesis is needed.

## Setting and precise input from the fixed point

We use the conventions of [Wickenden, Qi, Dua and Hermele](https://arxiv.org/pdf/2412.14320), Sec. II (sector assumptions before imposing p-modularity), Sec. III (coarsening and stacking), Sec. IV (the conjecture and the forward passage to sector data in Eq. (15)). Write $S$ for the point sectors, $T^v$ for translation by $v\in\mathbb Z^3$. As in Sec. II, the fusion module is finitely generated over
$`R=(\mathbb Z/n)[\mathbb Z^3]`$ for the finite fusion exponent $n$. This means finitely many generators **up to translation**. In particular one must not assume finitely many sectors. We give a spatial variant below for a fixed point formulated using support rather than translation covariance.

Let $K$ be the common kernel on the **sector** side of every planon pairing, including every translated probe. It is a submodule by bilinearity and translation covariance. Planon pairing is defined prior to any injectivity assertion. We claim that for an **isotropic** coarsening factor $`m>1`$ (i.e., $m\ge 2$ scaling all three spatial directions simultaneously, matching the subgroup $`T^{(m)}=\{h^m:h\in T\}=(m\mathbb Z)^3`$ of Eq. (12) and the rescaled copy $`P_A^{(m)}`$ of Eq. (15) in [arXiv:2412.14320](https://arxiv.org/pdf/2412.14320)), there is an additive injection $F:K\to K$ and an integer $b\ge1$ with

$$
 F(T^{mbv}x)=T^{bv}F(x)\qquad(v\in\mathbb Z^3).
 \tag{1}
$$

Here $`m>1`$ is the isotropic spatial blocking factor along **all three** lattice axes and $b\ge 1$ allows a further common finite circuit cell. Crucially, the scaling factor must exceed $1$ in every spatial direction: unidirectional or anisotropic blocking with a unit scaling factor ($`m_i=1`$) along some axis does **not** satisfy Eq. (1) and fails the finiteness conclusion below (the generator window along an unscaled axis does not contract; algebraically, an infinite module such as $`K=(\mathbb Z/n)[T_1^{\pm 1}]`$ with $`T_2,T_3`$ acting trivially has no fully mobile excitations yet admits $`F=\mathrm{id}_K`$ under anisotropic scaling $`(m_1,m_2,m_3)=(1,m,m)`$). We spell out the forward argument to avoid invoking any result that presupposes p-modularity.

1. A finite-depth equivalence, with product ancillas, carries classes modulo local creation bijectively to the output classes. Local operations remain local under conjugation in either direction. In the decoupled system a localized charge splits into the retained charge and its individual layer charges. Local equivalence is componentwise, and a mutual braiding experiment in one factor is insensitive to the others.
2. Blocking preserves planar mobility, and every nontrivial decoupled 2D layer in the translation-invariant stack carries planon probes in the coarse-grained translation lattice. First, each nontrivial decoupled 2D layer $L$ must lie along a **rational lattice plane** (a plane $`p_0+V`$ whose direction subspace $V\subset\mathbb R^3$ intersects the coarse-grained lattice $`\Lambda'=\eta(T')\cong\mathbb Z^3`$ in a rank-2 sublattice $`\Lambda'\cap V\cong\mathbb Z^2`$). Indeed, if $\hat n$ is the unit normal to $V$ and $`\operatorname{rank}(\Lambda'\cap V)\le 1`$, then the normal offsets $\{\hat n\cdot v:v\in\Lambda'\}$ form a non-discrete, dense additive subgroup of $\mathbb R$, so infinitely many distinct parallel translates $L+v$ of the nontrivial layer accumulate inside a single bounded unit cell; because each nontrivial topologically ordered layer contributes independent local degrees of freedom (and local excitation sectors), this contradicts the finite-dimensional local Hilbert space per unit cell. Second, since only finitely many decoupled layers can share the same plane $`p_0+V`$ (again by finite local Hilbert space per cell), the in-plane lattice $\Lambda'\cap V\cong\mathbb Z^2$ permutes this finite set of layers, so the stabilizer $`\Lambda_L=\{v\in\Lambda'\cap V: L+v=L\}`$ has finite index in $\Lambda'\cap V$ and hence still has rank $2$. Furthermore, every $`v\in\Lambda_L`$ acts by a permutation on the set $`\mathcal A_L`$ of anyon types of the gapped 2D bosonic topological order on $L$; because a gapped 2D bosonic topological order has **finitely many anyon types** ($`|\mathcal A_L|<\infty`$), the kernel of $`\Lambda_L\to\operatorname{Sym}(\mathcal A_L)`$ is a **finite-index subgroup** $`\Lambda_L^{(0)}\le\Lambda_L`$ (still of rank $2$, $`\Lambda_L^{(0)}\cong\mathbb Z^2`$) that fixes the layer $L$ and fixes **every** anyon type in $`\mathcal A_L`$. Every nontrivial anyon in $L$ is therefore invariant under two linearly independent lattice translations and is a genuine planon. Because intersecting with a finite-index subgroup preserves stabilizer rank, and conjugating a transport or braiding process by a finite-depth unitary thickens its support by bounded distance while preserving its braiding phase, any planon test in the retained system or in a single decoupled layer $L$ pulls back to a planon test of the initial system (retaining two independent transport directions in the common translation cell, with the no-fully-mobile-sector hypothesis ruling out any mobility upgrade to rank $`3`$).
3. An invisible class $x\in K$ has zero charge in **each** removed layer $L$. Indeed, by Step 2 each nontrivial decoupled layer $L$ lies on a rational lattice plane and has a rank-2 finite-index sublattice $`\Lambda_L^{(0)}`$ fixing $L$ and every anyon type in $`\mathcal A_L`$. If the $`L`$-component of $x$ were a nontrivial anyon $`a\in\mathcal A_L`$, then by nondegeneracy (modularity) of mutual braiding in a decoupled gapped 2D bosonic topological order (local particles already quotiented out), there exists an anyon $`b\in\mathcal A_L`$ having nontrivial mutual braiding with $a$. Since $b$ is fixed by $`\Lambda_L^{(0)}`$, its in-layer braiding process pulls back via Step 2 to a planon braiding test in the initial system that detects $x$ (charges in other decoupled layers cannot cancel a braiding experiment confined to $`L`$), contradicting $x\in K$. The retained component of $x$ is itself invisible to all planons by the same pullback argument. Hence forgetting the discarded layer components on $K$ is injective.
4. Identify the retained copy with the original by changing the lattice spacing isotropically by $`m>1`$ in all three spatial directions back to unit spacing. A translation by $mbv$ before blocking corresponds to $bv$ after that identification for every $v\in\mathbb Z^3$. This yields Eq. (1) with isotropic factor $`m>1`$ (with $b=1$ in the isotropic coarsening $`T^{(m)}=(m\mathbb Z)^3`$ of Eqs. (12) and (15) of [arXiv:2412.14320](https://arxiv.org/pdf/2412.14320); any fixed additional finite circuit cell can be accommodated by taking a common multiple $`b\ge 1`$). As noted above, Eq. (1) requires $`m>1`$ along all three axes and fails for unidirectional or anisotropic blocking with a unit scaling factor along any direction. Only the forward implication of a physical fixed point is used; in particular we do not infer circuit equivalence from an abstract splitting.

## A finite-window lemma

Since $R$ is a Laurent polynomial ring over a finite ring, it is Noetherian by the Hilbert basis theorem and localization. Thus $K$ has a finite list of module generators $`u_1,\ldots,u_j`$. For nonnegative integers $L$ put

$$
 K_L=\langle T^z u_i:\ \|z\|_\infty\le L\rangle_{\mathbb Z/n}.
$$

Each window is finite, these windows are nested and their union is $K$. For the finitely many digits $d\in\{0,\ldots,mb-1\}^3$ and all $i$, choose one $C$ so that $`F(T^d u_i)\in K_C`$. Write $z=mbv+d$ coordinatewise, also for negative coordinates. Equation (1) gives

$$
 F(K_L)\subseteq K_{C+b\lceil L/(mb)\rceil}.
$$

For all sufficiently large integer $L$ the index on the right is at most $L-1$. Since $F$ is injective, $`|K_L|\le |K_{L-1}|`$. Nesting forces equality of the groups at every such step. Hence $K$ is finite.

The translation action on this finite set has finite image. In particular for each $x\in K$ translations by some common positive multiple of the three unit vectors preserve $x$. Equality of sector classes means the difference can be made locally. A fixed translating step can be repeated by translating its local process, so these are three independent mobility directions. The assumption on mobility implies $K=0$, proving planon-modularity.

## Spatial version and scope

One can replace the finite-module and common-cell inputs by the following local formulation. Assume bounded boxes support only finitely many point-charge classes, spatial blocking contracts all directions, and the fixed-depth equivalence preserves physical mobility and braiding. Write $`K[L]`$ for invisible classes representable in the box of radius $L$. The same layer test injects $`K[L]`$ into $`K[\lceil\lambda L+C\rceil]`$ for some $`\lambda<1`$, since a circuit has bounded spread and the retained copy is rescaled. Nesting and finiteness give exactly the same conclusion. This version requires no periodicity of the disentangler. It uses local finiteness explicitly. The algebraic proof above does not infer local finiteness or finite generation from finite exponent alone.

A merely formal infinitely generated module of bounded exponent need not obey the lemma. For instance countably many free translation modules can absorb the finitely many residue classes of each blocking step by reindexing. Also, if extra copies carrying invisible charges are discarded, projection to one retained copy need not be injective. These are why the sector assumptions and the foliated fixed point matter. We make no assertion about generalized bifurcating flows with non-layer outputs.

For comparison we checked the subsequent [Shirley et al. framework](https://arxiv.org/pdf/2610.40596). The proof here uses neither a classification of excitation detectors nor an assumption that all detectable sectors exhaust the fusion module. The key is the contraction on the kernel.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. See the [redacted Codex session trajectory](trace/session_trajectory_redacted.jsonl) (and the earlier remote-command extract [trace/events.jsonl](trace/events.jsonl)).
