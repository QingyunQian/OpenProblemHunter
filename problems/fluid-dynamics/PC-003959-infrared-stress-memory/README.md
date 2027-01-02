# Infrared slopes require a specific divergence of the time-filtered Reynolds stress

PC-3959 · [Asymptotic fate of noninteger infrared energy spectra in forced 3D turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-003959/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For shell forcing at fixed viscosity, a dyadic slope n below the forcing band requires projected stress memory proportional to k^(n−2). Fixed linear drag rules out n=1/2 under a bounded fourth moment and forces a k^(−5/2) band-averaged stress density or worse for n=3/2. For spatially short-range white injection with nonzero limiting spectral density, either target slope instead requires near-perfect cancellation with the linear stochastic response.

The drag result concerns a bulk boundary surrogate. Uniform mixing is a sufficient condition, not assumed to hold in the reported DNS. Which required singularity or cancellation actually develops without drag remains open.

Give an exact large-box criterion for the anomalous slopes under white forcing and a no-go theorem for their survival with fixed positive bulk drag.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

The second-moment identities retain nonlinear feedback on the forcing response. The limits require fixed viscosity and the damped estimates require a strictly positive box-independent drag coefficient. No continuum density or independent Fourier phases are needed for the shell argument.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-3959](https://openrsi.foundation/openrsi-physics/commons/p/PC-003959/)

- [Large-scale turbulence survey, discussion of the anomalous powers](https://arxiv.org/pdf/2609.28173)
