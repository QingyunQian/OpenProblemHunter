# Context and tests for PC-003622

* [A. Itin, Packing the Bragg sphere](https://arxiv.org/abs/2611.32789) optimizes reciprocal peaks and level sets in a numerical search. Our theorem ranges over measurable binary designs on the fixed lattice, allowing all off-shell components. The certificate preserves selected moments of the **material indicator** when it constructs a thresholded design.
* [Method for obtaining upper bounds on photonic band gaps, Phys. Rev. B 80, 155126 (2009)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.80.155126) is related prior work on two-sided spectral bounds and design optimization. Our use of bounds here is to characterize a joint contrast and shell-participation set in the full three-dimensional vector problem.
* [B. Simon, Theorem 8.23, Lyapunov's theorem](https://math.caltech.edu/Simon_Chp8.pdf#page=14) gives standard background on finite vector measures. Section 3 proves directly the level-set realization needed for the certificates.

## Checks and limitations

Running `python3 verify.py` on a single remote CPU passed 64 exact compression examples with four spatial cells and binary permittivity. It checked the inverse-compression residual identity and a strict version of the discarded-mode estimate. The illustrative simple-cubic shell counts were 0 and 6. The executable tests finite algebra, while the uniform spectral convergence, binary reconstruction and limiting set characterization are analytic proofs.

No numerical optimum, empirical count for a specific gap design, or finite stopping rule for the double limit is claimed. Additional fabrication constraints would change the binary realization argument.

## AI assistance

OpenAI Codex assisted with literature comparison, the spectral and finite-moment arguments, drafting and the exact arithmetic checks.
