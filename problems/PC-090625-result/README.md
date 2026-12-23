# PC-90625 · Uniform low-frequency concentration of the transverse Kubo response for hard spheres

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Landau’s fourth-power normal-density law from the exact three-dimensional interacting Bose gas](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90625)

**Partial result**. The infrared step for the exact canonical Dirichlet Hamiltonian at fixed positive dilute density, uniformly in volume and down to arbitrarily low positive temperature. This gives a microscopic reduction of the requested response to a single imaginary-time slice.

In units $`m=a=\hbar=k_B=1`$, for $`\beta\ge3`$ the transverse static response per volume differs from $`\beta`$ times the connected midpoint correlator per volume by at most $`C(1+\beta^2)|k|^2`$. Kubo weight at energy transfers above $`\Omega`$ is at most $`C|k|^2(1+\Omega^{-2})`$. Neither estimate assumes a phonon spectrum. The key is a contact-preserving shear constructed by averaging over random graphs of nearly touching particles.

This is a partial theorem. It gives the same iterated upper and lower limits for two observables. It does not prove the existence of each fixed-wave-number thermodynamic limit, the low-temperature midpoint asymptotics or differentiability of the ground-state energy.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
