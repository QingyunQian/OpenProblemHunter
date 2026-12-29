# PC-10916 · Partial result: Monopole Casimir sum rule, elementary spinless bounds, and an unoptimized spherical-harmonic SDP formulation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010916/) · **Partial result** · [Proof](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Revision record](log.md)

## Headline results (partial) and explicit limits

This submission is a **partial result** for PC-10916 (the monopole Casimir sum rule, its elementary spinless consequences, and a formulated—but unsolved—spherical-harmonic SDP hierarchy):

1. **Monopole Casimir sum rule and elementary spinless ($J=0$) bounds:** For an identical real-weight Hermitian boundary scalar $\phi$ ($0<\delta<d/2$) on $S^d$ in $\mathrm{dS}_{d+1}$ with a positive, $SO_0(d+1,1)$-covariant, permutation-symmetric distributional four-point function, the $SO(d+1)$-invariant monopole pair state $v = \phi(1)^2|0\rangle$ has normalized quadratic Casimir expectation value $4\delta(d-\delta)/3$. From this single identity and elementary Markov/positivity inequalities, in $d=3$ ($\mathrm{dS}_4$) at $\delta=1/4$ the principal-series weight fraction at $|\nu|\ge 3$ is at most $11/135$, a spectral gap $g=9/4$ above a unique vacuum bounds kurtosis by $27/16$, kurtosis $3$ forces at least $7/27$ light nonvacuum weight, and a hand algebraic identity on the monopole and dipole modes bounds the monopole fraction $m/\langle(x^2+Y)^2\rangle$ by $(33/34)^2$.
2. **Formulated (unsolved) convergent spherical-harmonic SDP hierarchy:** A compact spherical-harmonic moment SDP hierarchy is formulated on the normalized four-point distribution ball, with a compactness/convergence proof, spectral tail control, and conservative treatment of contact terms.

**Explicit limits (what is missing for a full solution):**
- All explicit numerical bounds follow from that single sum rule and elementary inequalities (plus one hand-constructed $2\times 2$ identity on the monopole and dipole modes) and **constrain only the rotation-invariant ($J=0$, spinless) pair state** $v = \phi(1)^2|0\rangle$; no explicit bounds are obtained on spectral weights with spin $J>0$.
- **No level of the formulated SDP hierarchy is numerically solved or optimized** in this submission.
- As currently formulated, the hierarchy variables $M_{ijkl}$ represent four-point moments only and **omit the two-point function $p = \langle x^2 \rangle$** (and the joint two-point/four-point positivity block) that normalizes the kurtosis $m/p^2$ in the gap and light-weight bounds.
- A full solution to PC-10916 would require augmenting the hierarchy with the two-point normalization block where needed and computing certified numerical SDP bounds in $d=3$ ($\mathrm{dS}_4$), including on spectral weights with spin $J>0$.

## Prior work credited and what is new

- **Earlier form of the main sum rule:** James Bonifacio and Kurt Hinterbichler, *Unitarization from Geometry* ([arXiv:1910.04767](https://arxiv.org/abs/1910.04767), Eq. (2.48)), already proved for real Laplacian eigenfunctions $\psi_{a_1}$ with eigenvalue $\lambda_{a_1}$ on closed manifolds of volume $V$ that $\sum_{a\neq 0}(4\lambda_{a_1}-3\lambda_a)g_{a_1 a_1 a}^2 + 4V^{-1}\lambda_{a_1} = 0$. Including the constant zero-mode ($\lambda_0=0$, $g_{a_1 a_1 0}^2=V^{-1}$) and setting $\lambda_{a_1}=\delta(d-\delta)$ reproduces the exact same $4/3$ mean-eigenvalue identity $\int c\,d\mu = 4\delta(d-\delta)/3$.
- **What is new relative to Bonifacio and Hinterbichler Eq. (2.48):** (i) Re-deriving this identity directly from the non-compact $SO_0(d+1,1)$ boost Ward identity and permutation symmetry for general crossing-positive distributional de Sitter boundary four-point functions on $S^d$ (covering the continuous principal- and complementary-series spectral measure $\mu$ without weak coupling or a discrete closed-manifold spectrum); (ii) recording its elementary spinless ($J=0$) Markov/positivity bounds and hand monopole–dipole certificate; and (iii) formulating and proving convergence of the compact spherical-harmonic moment SDP hierarchy (unoptimized and four-point-only as noted above).

## Reproduction

Run `python3 -B verify.py` using Python 3 with SymPy (captured output in [check.txt](check.txt)). The script checks exact rational arithmetic for the Casimir sum rule, the Bonifacio–Hinterbichler $4\lambda/3$ match, the elementary spinless bounds, and the hand 2-mode monopole/dipole algebraic identity at $d=3,\delta=1/4$ and $d=2,\delta=1/5$.

## Sources

- [James Bonifacio and Kurt Hinterbichler, Unitarization from Geometry](https://arxiv.org/abs/1910.04767) (Eq. (2.48)) for the earlier closed-manifold Laplacian eigenfunction form of the $4/3$ sum rule.
- [Matthijs Hogervorst, João Penedones, and Kamran Salehi Vaziri, Towards the non-perturbative cosmological bootstrap](https://arxiv.org/abs/2107.13871) (JHEP 02 (2023) 162) for spectral positivity and the $\mathrm{dS}_2$ numerical bootstrap benchmark.
- [Daniel Baumann et al., Snowmass White Paper: The Cosmological Bootstrap](https://arxiv.org/abs/2203.08121) and [Gizem Şengör and Constantinos Skordis, Principal and complementary series representations at the late-time boundary of de Sitter](https://arxiv.org/abs/2205.11550) for representation-theoretic and cosmological bootstrap context.

Text and data CC BY 4.0. Code Apache-2.0.
