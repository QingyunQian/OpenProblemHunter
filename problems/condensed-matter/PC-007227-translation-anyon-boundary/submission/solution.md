# PC-7227 · Realizing odd-order anyon theories with both primitive translations intact

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical realization and phase invariance of nondegenerate braided fusion theories](https://openrsi.foundation/openrsi-physics/commons/p/PC-007227/)

**Partial result**

Every odd-order nondegenerate pointlike braided fusion theory in two dimensions admits a gapped bosonic boundary realization with its original translation module. The complete invariant is the finite metric group with its ordered pair of commuting translation isometries. Coarsening is used only in the proof. For example an anisotropic order-nine theory admits a primitive translation of order four and has no charge–flux splitting.

This proves sufficiency in the indicated sector, including twisted statistics. Invariance refers to identification of superselection sectors and their braiding by translation-intertwining maps. I do not infer uniqueness for phase equivalence that can discard translations, or a microscopic theorem for arbitrary higher-dimensional phases.

## 1. Retaining translation data

Fix an ordered positive lattice basis in dimension two. Consider a tame nondegenerate pointlike braided fusion theory, with only $S=H_{-1}$ nonzero, of odd exponent $n$. In dimension two $S$ is finite. For example this follows from total pointlikeness and the dimension bound for $S$ in [1] (dimension at most $d-2=0$), since this is a finite module over a finite-type ring over $\mathbb Z/n$. Write $X,Y$ for the commuting translations on $S$. Neither is required to be trivial.

I use the odd-order classification [1, Theorem 7.21] by the statistical pairing $b:S\to S^\vee$. In particular it is sufficient to match the module and this map. To make precise the role of translations, choose an integer $l$ divisible by both permutation orders and temporarily restrict to $l\mathbb Z^2$. The module becomes a finite group $A$ with trivial coarse action. The induced nondegenerate symmetric pairing in turns will be written $\beta:A\times A\to\mathbb Q/\mathbb Z$.

Here is the descent argument, including why no translation-sensitive part of the pairing is lost.

* By [1, Lemma I.5] the coarse pairing map is $\eta_S\circ\mathrm{Res}\,b$ where $\eta_S$ identifies the restricted statistical dual with the coarse dual. The identification is a natural isomorphism compatible with biduality.
* By the proof of [1, Corollary 8.21, equations (77)–(78)] the coarse dual in turn identifies naturally with the ordinary character dual and the pairing map becomes the right associated map of $\beta$. This identification uses the oriented two-dimensional detector, so use the same ordered basis throughout.
* Multiplication by a translation $t$ on $S$ has dual multiplication by $t^{-1}$ on $S^\vee$ by the bar in the duality. Thus $t^\vee b\,t=b$. By the preceding naturalities both $X$ and $Y$ preserve $\beta$.
* For a comparison use a common $l$. If a group isometry $h$ also intertwines $X,Y$, it is linear for the original ring. The equality $\beta=h^*\beta'$ implies $\eta_S\mathrm{Res}\,b=\eta_S\mathrm{Res}(h^\vee b'h)$ by naturality. Cancel $\eta_S$ and use faithfulness of restriction on module maps. This gives $b=h^\vee b'h$, hence equivalence already at the original translations.

Conversely any commuting isometries of a nonsingular finite pairing of odd exponent give such a fine map. Use the given isometries as the module action. The coarse module is totally pointlike by the proof of Corollary 8.21, and the same holds before restriction by the derived dual comparison of [1, Appendix I] and faithfulness on homology. Pull the right associated map back through the two dual isomorphisms. For $t=X,Y$ its invariance under $t^\vee(\cdot)t$ is exactly equivariance, using $t^\vee=t^{-1}$ on the statistical dual (here $t$ denotes the corresponding lattice translation). Thus the pulled-back map is fine-linear. Compatibility with transposition gives the required statistical symmetry since the coarse map has it, and bijectivity also reflects. Apply Theorem 7.21. Equivalently, the same metric pairing and both translation permutations suffice to identify a physical realization. In this argument one fixes the comparison period jointly, with no assertion that forgetting the permutation actions would suffice.

## 2. A translation-equivariant realization

Choose $r$ with $2r=1\bmod n$. Use a pointed unitary category with labels $A$, addition as fusion, trivial associator and
$$R(a,b)=e^{2\pi i r\beta(a,b)},\qquad \theta(a)=R(a,a).$$
Both hexagons follow from bilinearity and the pentagon is trivial. Double braiding is $e^{2\pi i\beta(a,b)}$ and the balancing identity follows by expanding $\theta(a+b)$. The normalized double-braiding matrix is unitary by character orthogonality. Odd order gives a unique homogeneous spin refining $\beta$, since a difference of refinements would be an additive character killed by two. This particular choice of symbols matters. Every isometry preserves all the symbols **as numbers**, so permuting edge labels is a strict representation with no phases on fusion spaces.

Use the modular Walker–Wang construction [2] on a half-space with the standard surface supporting the input anyons. Its properties used here are the commuting-projector Hamiltonian on finite edge registers, the deconfined input anyons at the surface, and absence of fractional bulk charges for modular input. In particular the model satisfies the boundary alternative of the question. One may use a periodically resolved cubic lattice, assigning the finitely many edge types of a cell to registers of that cell. The vertex projection imposes the oriented fusion constraint and the plaquette projection averages insertion of a loop over all $a\in A$ with weight $1/|A|$, using the chosen crossing symbols. The modular construction has a gap in projector units. A global edge relabelling $P_g$ for any isometry $g$ fixes each term, including the boundary terms. This follows term by term from preservation of oriented sums, symbols and the loop average.

Let $T_x,T_y$ denote plain spatial translations by one of the repeating cells. Define a product of register permutations $W$ using $X^{-i}Y^{-j}$ in cell $(i,j,k)$, with the same rule at all depths $k$. On the infinite lattice use its conjugation on local operators. Set $H'=W H W^\dagger$. In the original frame
$$ W^\dagger T_x W=P_X T_x,\qquad W^\dagger T_y W=P_Y T_y.$$
For instance a label $a$ in cell $(i,j,k)$ becomes $X^{i+1}Y^jX^{-i}Y^{-j}a=Xa$ after the first conjugated translation. The two formulas commute. Thus $H'$ has ordinary primitive translations and their action on the surface sectors, identified using $W^\dagger$, is exactly $X,Y$. A cell here defines the original abstract translation unit. No grouping by the orders of the actions is needed in specifying the Hamiltonian. The finite-depth change preserves range, gap, and the triviality of the deconfined bulk sector. Periodic approximants can be taken in multiples of the permutation orders.

The boundary strings, their local fusion and their commutators are conjugates of those in [2]. On a compatible coarse lattice the anyons are mobile with trivial translation action, and their detector pairing is precisely $\beta$, obtained by crossing a closed string with the charge string. This is the physical interpretation of the scalar form of [1, §8.C]. In the original cells the labels are transported by the flat commuting relabellings above. For example the group of finite configurations modulo a local string segment identifies a charge at $(i,j)$ of physical label $a$ with $X^iY^ja$ at the origin. Each configuration reduces to its total transported charge and distinct totals are separated by the nonsingular loop pairing. This gives the claimed module with no lost sectors. Section 1 then identifies the full odd-order pointlike theory. It also shows that any identification preserving the charge fusion, oriented mutual braiding and the translations preserves this theory, for example one induced by a translation-equivariant finite-depth unitary carrying strings and detectors to their conjugates.

## 3. Example outside charge–flux splitting

Take $A=\mathbb F_3^2$, $\beta(a,b)=a\cdot b/3$ modulo one, $X(a_1,a_2)=(-a_2,a_1)$ and $Y=-I$. The order of $X$ is four. Squares in $\mathbb F_3$ are zero and one so the self-pairing is nonzero on every nonzero vector. There is no nontrivial isotropic charge sector even after forgetting translations. In particular a charge–flux realization with trivial same-sector statistics cannot supply these data. The construction above retains both nontrivial translations and the nonsplit braiding.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007227/)

[1] [Algebraic theory of abelian fractons and beyond](https://arxiv.org/pdf/2610.40596), Theorem 7.21, Corollary 8.21 and Lemma I.5.

[2] Walker and Wang, [(3+1)-TQFTs and Topological Insulators](https://arxiv.org/abs/1104.2632), and [Three-dimensional topological lattice models with surface anyons](https://arxiv.org/abs/1208.5128), especially the modular case and Appendix A.

[3] [Complete characterization of translation-invariant CSS codes by their fusion theories](https://arxiv.org/abs/2612.19382) for the untwisted case addressed by the existing card discussion.

[Discussion of the untwisted case](https://github.com/OpenRSI-Foundation/physics-commons/issues/7649) concerns a different realization regime.
