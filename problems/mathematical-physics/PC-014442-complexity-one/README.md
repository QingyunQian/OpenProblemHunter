# PC-14442 · Reduction of complexity-one symplectic classification to orbit-space data and abelian cohomology (Partial result)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014442/) · **Partial result** · [Proof](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Research record](log.md)

## Summary and scope

**What is shown here (partial result — reduction to the reduced orbit space):**
- **Orbit-space and abelian-cohomology reduction:** For nondegenerate complexity-one Hamiltonian integrable systems $(M, \omega, \mathbb{T}^{n-1}, \Phi, f)$ (including hyperbolic singularities, disconnected joint fibers, and both point and surface reductions), equivariant symplectic classification up to leaf-preserving symplectomorphisms (allowing integral-affine changes on $\mathfrak{t}^*$) is reduced to compatible isomorphism classes of marked reduced orbit-space data $(X, \mu, \mathcal{P})$ equipped with a Marle–Guillemin–Sternberg slice atlas, together with an explicitly computed abelian coefficient sheaf $\mathcal{A}$ on $X$, a secondary gluing obstruction $\mathfrak{o}(X) \in \check{H}^2(X, \mathcal{A})$, and (when $\mathfrak{o}(X) = 0$) a point of an $\check{H}^1(X, \mathcal{A})$-torsor acted on affinely by compatible orbit-space isomorphisms.
- **Exact computation of $\mathcal{A}$ across isotropy strata:** Section 4 proves that equivariant symplectic automorphisms covering $\mathrm{id}_X$ on every slice model (including disconnected stabilizers) are precisely translations by $\mathcal{A}(U)$.
- **Marked continuous-parameter example:** Section 6 gives an explicit family $\omega_\lambda$ on $T^d \times (\mathbb{R}^d \times T^2)$ with Morse saddle reductions whose equivalence over the identity marking holds precisely for $\lambda - \lambda' \in \mathbb{Z}$, verified by exact rational arithmetic in [verify.py](verify.py) (output in [check.txt](check.txt)).

**What remains open (not resolved here):**
- **No explicit parametrization of orbit-space equivalence:** The reduced invariant still retains the full marked orbit space $(X, \mu)$ with its slice atlas and leaf partition $\mathcal{P}$ up to all compatible isomorphisms; nothing here decides that equivalence or extracts explicit finite-dimensional, combinatorial, or analytic invariants (such as the 4D semitoric Taylor series, polygon, height, and twisting-index invariants for focus-focus singularities, or analogous explicit invariants for hyperbolic singularities, disconnected fibers, and higher dimensions $n \ge 3$).
- **No intrinsic realization (range) criterion on $(X, \mu, \mathcal{P})$ alone:** Admissibility of $\mathcal{P}$ in Section 2 is defined extrinsically by assuming the existence of smooth lifted witness functions $u_i$ realizing $\mathcal{P}$ and passing the rank and Williamson tests, which largely restates that the local models carry an integrable system of the required kind. Determining intrinsically which abstract spaces and partitions $(X, \mu, \mathcal{P})$ arise—without positing the functions $u_i$—is **not** resolved beyond that witness-based characterization.

Run `python3 -B verify.py` (Python 3 standard library only) to reproduce [check.txt](check.txt).

## Sources

- [Palmer (arXiv:2510.05337)](https://arxiv.org/abs/2510.05337) for the survey of toric, semitoric, hypersemitoric, and complexity-one integrable systems (Section 7.4).
- [Sepe and Tolman (arXiv:2402.05814)](https://arxiv.org/abs/2402.05814) for fiber connectedness and the role of hyperbolic blocks in complexity-one integrable systems.
- [Karshon and Tolman (arXiv:math/0202167)](https://arxiv.org/abs/math/0202167) and [Karshon and Tolman (arXiv:1109.6873)](https://arxiv.org/abs/1109.6873) for complete invariants and classification of underlying tall complexity-one Hamiltonian torus actions.
- [Vũ Ngọc (arXiv:math/0208245)](https://arxiv.org/abs/math/0208245), [Pelayo and Vũ Ngọc (arXiv:0806.1946)](https://arxiv.org/abs/0806.1946), [Pelayo and Vũ Ngọc (arXiv:0903.3376)](https://arxiv.org/abs/0903.3376), and [Palmer, Pelayo, and Tang (arXiv:1909.03501)](https://arxiv.org/abs/1909.03501) for the 4D semitoric classification via focus-focus Taylor series, marked polygon, height, and twisting-index invariants discussed in Section 7 of [proof.md](proof.md).

Text and data CC BY 4.0. Code Apache-2.0.
