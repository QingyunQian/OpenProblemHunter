# PC-6242 · Partial result: Flat electrostatic initial-data copy and nondegenerate chiral curvature-square rewriting

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006242/) · **Partial result** · [Proof](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Revision record](log.md)

## Headline results and explicit limits

This submission is a **partial result** for PC-6242 (not a general solution of the classical double-copy problem). It presents two limited constructions and states their exact scope:

1. **Flat electrostatic initial-data copy (Sections 1–2):** Flat electrostatic Maxwell fields $A = 4(\Phi - 1)\,dt$ ($\Delta\Phi = 0$, $\Phi > 0$) on a marked slice $\mathbb R \times U$ correspond to time-symmetric ($K_{ij}=0$), conformally flat ($h_{ij}=\Phi^4\delta_{ij}$) vacuum initial data and their maximal Cauchy developments. For finite point-charge (Brill–Lindquist) superpositions $\Phi = 1 + \sum_\alpha c_\alpha/|x-a_\alpha|$, equation (1) expresses the initial electric Weyl tensor quadratically in terms of the flat Coulomb field strengths and harmonic scalar data, recovering Schwarzschild and yielding an explicit three-centre Petrov type I example with no local spacetime Killing field near the test point.
   - **Limits:** Covers **only time-symmetric, conformally flat vacuum initial data**; formula (1) applies **only to finite point-charge superpositions**; the additive **normalization of $\Phi$** is required as extra data beyond $F=dA$; and there is **no flat-space gauge-theory description away from the initial slice**.
2. **Curved-space chiral curvature-square rewriting (Section 3):** On the physical conformal geometry of a vacuum metric where the chiral curvature block is invertible ($\det\Psi \neq 0$), equation (2) packages the known spin-connection Yang–Mills formulation and Capovilla–Dell–Jacobson (CDJ) inversion into $C^+ = \sum_{ij} M_{ij} F^i \otimes F^j$ with $M = (X - \frac{1}{2}\operatorname{tr}(X)I)/s$ determined from the curvature $F^i$, a volume form $\Omega$, and a branch choice $s = \det\Psi$, accompanied by explicit inverse compatibility tests.
   - **Limits:** Takes the **gravitational solution's own spin connection and physical conformal geometry** (plus $\Omega$ and branch sign) **as input** (not a flat-background copy and not invertible on arbitrary Yang–Mills fields), and requires an **invertible chiral curvature block** ($\det\Psi \neq 0$), so it **excludes Petrov types N, III, and O** as well as degenerate Petrov I loci with a vanishing eigenvalue.

## Prior work and what is added

- **Section 3 prior work:** Cheung and Mangan ([arXiv:2108.02276](https://arxiv.org/abs/2108.02276), Section 4.4.3) already recast any vacuum solution's spin connection and curvature as a Yang–Mills solution on that gravitational background. The inversion $\Sigma = \Psi^{-1}F$ expressing the self-dual two-forms through $\Psi^{-1}$ and $F$, together with the $3\times 3$ Cayley–Hamilton elimination of $\Psi^{-1}$, already appears in the Capovilla–Dell–Jacobson pure-connection formalism (reviewed in Peldán, [arXiv:gr-qc/9305011](https://arxiv.org/abs/gr-qc/9305011), Section 2.8, equations (2.196)–(2.197) and following; see also Krasnov, [arXiv:gr-qc/0703002](https://arxiv.org/abs/gr-qc/0703002)). **No priority is claimed for either ingredient.**
- **What this submission adds:** (i) The multi-centre quadratic Weyl formula (1) on time-symmetric conformally flat initial data; (ii) the symbolically verified three-centre Petrov type I initial-data example with an analytic no-Killing proof via the KID equations and vanishing Cotton tensor; and (iii) in Section 3, a self-contained packaging of the Cheung–Mangan and CDJ relations into the volume-and-branch-normalized bilinear curvature-square formula (2) with explicit inverse compatibility tests and a check that invertibility holds on the Section 2 example (while failing for Petrov types N and III).

## Reproduction

Run `python3 -B verify.py` using Python 3 with SymPy. The script verifies exact identities for the three-centre Petrov I tensor, the zero Euclidean centre-stabilizer dimension, the Schwarzschild one-centre eigenvalues, the symbolic $3\times 3$ traceless Cayley–Hamilton inversion identity, and the vanishing determinant of degenerate Petrov N, III, and zero-eigenvalue type I blocks.

## Sources

- [Kent and Zimmerman, New framework for classical double copies](https://arxiv.org/abs/2505.03887) and [Alawadhi, Berman, and Spence, Weyl doubling](https://arxiv.org/abs/2007.03264) (JHEP 09 (2020) 127) for classical double-copy context.
- [Ortaggio, Pravda, and Pravdová, Higher dimensional Kerr–Schild spacetimes](https://arxiv.org/abs/0808.2165) for the vacuum Kerr–Schild algebraic restriction.
- [Cheung and Mangan, Covariant Color-Kinematics Duality](https://arxiv.org/abs/2108.02276) (Section 4.4.3) for recasting any vacuum spin connection and curvature as a curved-background Yang–Mills solution.
- [Peldán, Actions for Gravity, with Generalizations: A Review](https://arxiv.org/abs/gr-qc/9305011) (Sections 2.7–2.8, equations (2.196)–(2.197)) for the Capovilla–Dell–Jacobson connection formalism and $\Sigma = \Psi^{-1}F$ inversion, and [Krasnov, Non-Metric Gravity I](https://arxiv.org/abs/gr-qc/0703002) for chiral Plebański variables.
- [Giulini, time-symmetric conformally flat data lecture notes](https://saalburg.aei.mpg.de/wp-content/uploads/sites/25/2017/03/giulini.pdf), [Cook, Initial Data for Numerical Relativity](https://arxiv.org/abs/gr-qc/0007085) (Living Rev. Rel. 3 (2000) 5), and [Sbierski, On the Existence of a Maximal Cauchy Development for the Einstein Equations](https://arxiv.org/abs/1309.7591) for standard vacuum initial data and Cauchy development theorems.

Text and data CC BY 4.0. Code Apache-2.0.
