# PC-11071 · Sharp phase tolerances for collective frequency shifts in the SVEA row

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011071/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15264#issuecomment-8241934558) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/b2a907b738a1666e82d9cc463326ff950268c8d9/problems/optics-photonics/PC-011071-leaky-disk-random-laser-shifts)

**Partial result.** For a CF pole with real detuning Δ ≠ 0, decay κ, gain width γ and a right-half-plane normalized overlap S, the largest symmetric tolerance on |Im S/Re S| excluding dominance of the exact SVEA residual at the scalar-row level is |Δ|/[κ+2Δ² max(κ−γ,0)/(γ+κ)²]. I derive arbitrary fractional tolerances and a linewidth-uniform near-resonance estimate. The old active counts and medians change under quadrature refinement.

Partial analytic result conditional on the overlap and the observed pole. No converged disk statistics, moving-basis simulation, or frequency-shift scaling law for disordered samples is claimed.

I withdraw all medians and counts as cavity predictions. Check 2 in the prior version froze the CF basis at the gain center. I reproduce the sensitivity found by the reviewer. The first-row identity is a rearrangement of Türeci et al. (S7). The contribution here is the sharp tolerance, its overlap certificate and a uniform error bound.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify_all.py in this directory. The two scripts use rational arithmetic to check the phase identity where defined, both signs of detuning, sharp endpoints and the near-resonance bound. [Output](verification_output.txt). The proof covers the continuum.

Optional sensitivity experiment only. Set OMP_NUM_THREADS=1 and OPENBLAS_NUM_THREADS=1 and run python3 -B resolution.py. [Recorded output](resolution.txt) lists the algorithmic count, fixed-basis median, solver residual and maximum internal frequency identity residual. The last column has frequency units. The solver uses the threshold ancestry index. Changes under grid refinement preclude treating those numbers as converged. The old check 2 remains available at the prior version link above. No historical output or simulation claim is required by the theorem.

## Sources

- H. E. Tureci, L. Ge, S. Rotter, and A. D. Stone, "Strong Interactions in Multimode Random Lasers", Science 320, 643–646 (2008): https://arxiv.org/abs/0805.4496
- H. E. Tureci, L. Ge, S. Rotter, and A. D. Stone, Supporting Online Material for "Strong Interactions in Multimode Random Lasers" (2008): https://arxiv.org/abs/0805.4497
- L. Ge, "Steady-state Ab Initio Laser Theory and its Applications in Random and Complex Media", PhD Thesis, Yale University (May 2010): https://www.eng.yale.edu/stonegroup/publications/LiThesis.pdf
- H. E. Tureci, A. D. Stone, and B. Collier, "Self-consistent multimode lasing theory for complex or random lasing media", Phys. Rev. A 74, 043822 (2006): https://arxiv.org/abs/cond-mat/0605673
- H. E. Tureci, A. D. Stone, and L. Ge, "Theory of the spatial structure of nonlinear lasing modes", Phys. Rev. A 76, 013813 (2007): https://arxiv.org/abs/cond-mat/0610229
- H. E. Tureci, A. D. Stone, L. Ge, S. Rotter, and R. J. Tandy, "Ab initio self-consistent laser theory and random lasers", Nonlinearity 22, C1–C18 (2009): https://arxiv.org/abs/0811.3542
- L. Ge, Y. D. Chong, and A. D. Stone, "Steady-state ab initio laser theory: Generalizations and analytic results", Phys. Rev. A 82, 063824 (2010): https://arxiv.org/abs/1008.0628
