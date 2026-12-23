# PC-003385 · A conditional higher-point obstruction for two infinite spin towers

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3385) · [Submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/1689) · [Proof and assumptions](proof.md) · [Revision notes](log.md)

The mixed five-point tree fixes a nonzero overlapping residue by factorization at the massless pole. An explicit complex on-shell path in §5.1 shows that the associated angular pole survives for generic energies, including in $d=3$. The hypotheses require a positive physical channel, a meromorphic tree with the indicated massless product, and a perturbative state sum containing the mass-$`m`$ tower. For $su$ a formal ordering alone does not supply positivity.

For the residue coefficients $`c_{J,\lambda}`$, effective coupling norm $`G_J`$ and production norm $`M_J`$, the relevant bound is

$$
\sum_J M_J^2\ge\sum_{J:G_J>0}\frac{\sum_\lambda |c_{J,\lambda}|^2}{G_J^2},
\qquad G_J^2\le K(3-\sqrt8)^J .
$$

A finite right side forces holomorphic convergence on every great circle for $`|\operatorname{Im}\theta|<\log(1+\sqrt2)`$. At generic $`s>(2\sqrt2-1)m^2`$ the pole at $`\cos\theta=(3m^2-s)/(s-m^2)`$ lies inside that strip for an open set of two-body angles. This contradicts a finite inclusive optical-theorem cut. Below $2m^2$ the pole is off the real sphere, and at $2m^2$ a simple pole in the cosine is locally square integrable for $d\ge7$. The weighted argument covers this endpoint if a nonremovable angular pole survives. Isolated cancellations and the equality case at the lower threshold are outside the claim.

For an isolated state carrying the pole, the four-dimensional identical-scalar width bound at leading order and fixed even $J$ is

$$
m_J\Gamma_J\ge\frac{a_J}{32\pi(2J+1)}
=\frac{cm^2}{24\pi}Q_J(3),
$$

where $`a_J`$ multiplies $`P_J`$ in the residue. The elastic term scales as $`J^{-1/2}(3-\sqrt8)^J`$. For a distinguishable diagonal $su$ channel with forward cosine $1+2u/s$, the corresponding term is $`cm^2 Q_J(3)/(8\pi)`$. For degenerate states these contributions determine a trace. The bounds alone do not force shrinking total widths or pole accumulation.

## Reproduction

Run `python3 -IS verify_all.py` in this directory with assertions enabled. Only the standard library is needed. [Six checks](verification_output.txt) cover spin projections, rational examples, complex kinematics and the weighted threshold, elastic normalization, a parameter integral and pairwise momentum thresholds. The last two are auxiliary diagnostics. The proof is an analytic argument for expert review.

The obstruction applies to a completion admitting the stated perturbative expansion. The previous independent exclusion of a particular nonlocal model and claims of a universal spin cutoff, an unconditional instability or a necessary spectral splitting are withdrawn. The [original trajectory](trace/session_trajectory_redacted.jsonl) is historical.
