# PC-12425 · Partial result: Formal real-momentum Hamiltonian quantization framework retaining both crossed four-body cuts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012425/) · [Proof and ansatz](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Research record](log.md)

**Claim status: Partial result (formal Hamiltonian construction).** Keep the real relative pair momentum on both sides and eliminate the retained four-body block ($N\pi\pi\pi$ and $NN\bar N\pi$) only after box discretization. This yields a formal finite-volume quantization condition $\det_C[E - D - U_L(E)] = 0$ (equivalently $\det_C[1 - U_L(E)G_{0,L}(E)] = 0$ away from free poles) and a continuum scattering map via $T = U + U G_0 T$ and Haag–Ruelle wave-packet reduction, recovering the exact $N\pi$ upper branch point $s_2 = M^2 + 2m^2$. For the maximal-isospin $N\pi\pi$ ($I = 5/2$) test, `proof.md` specifies a minimal low-order finite-parameter ansatz for the $3\to 3$, $3\to 4$, and $4\to 4$ blocks of $U_L$ (couplings, UV counterterms, and a four-stage finite-volume-to-continuum workflow). Carrying out a numerical lattice-QCD $N\pi\pi$ fit and solving the coupled spin-$1/2$ continuum Faddeev/AGS integral equation numerically have **not** been performed here and remain open.

In the minimal truncation the four-body block uses physical masses and $U_{44,L}=0$. The bare $\Delta$ in $P_{33}$ carries the pair momentum. The additional shifted-block test exercises the algebra only and is separate from this truncation.

Run `python3 -B verify.py` using Python 3 with NumPy and SymPy. The script verifies the symbolic branch points, scalar and Dirac time-ordered propagator decompositions, the 6+55-state collinear scalar box section inside the left-hand cut ($s_2 = 17.25$), and a toy nonzero-$(U_{33}, U_{34}, U_{44})$ finite-parameter coupling-recovery and $T = U + U G_0 T$ check.

## Sources and scope

* [Hansen, Romero-López and Sharpe, Finite-volume formalism for Nππ at maximal isospin](https://arxiv.org/abs/2509.24778), especially Section 4, Figure 2 and Appendix B, identify the cut and restrict the on-shell projection.
* [Three-particle scattering amplitudes from lattice QCD](https://arxiv.org/abs/2601.04147), Section 3.4, discusses the obstruction. [Coupled two- and three-particle formalism](https://arxiv.org/abs/1701.07465) gives background on treating open lower channels.
* [On the equivalence of left-hand-cut and three-body formalisms](https://arxiv.org/abs/2609.02840) addresses the distinct particle–bound-state version.
* [Unitary transformations in quantum field theory and bound states](https://arxiv.org/abs/nucl-th/0102037) and [Haag–Ruelle scattering theory in Dybalski and Gérard](https://arxiv.org/abs/1308.5187) give background on standard tools used in the construction.
* The finite-block identities are exact at fixed regulator. Replacing omitted-channel loop sums uses the stated massive EFT assumptions order by order. No convergent strong-coupling expansion for QCD is assumed, and no numerical $N\pi\pi$ lattice extraction is performed here.

Text and data CC BY 4.0. Code Apache-2.0.
