# PC-1806 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 18:35 UTC, read the official PC-1806 record and reviewed the context at [2203.04231](https://arxiv.org/abs/2203.04231) and [2506.17149](https://arxiv.org/abs/2506.17149). The separate DOI page listed by the question did not open and is not used. Searched for local curved-spacetime probe measurements, relativistic dynamical reduction and the Hadamard condition. Read [Fewster–Verch](https://arxiv.org/abs/1810.06512) and [Juárez-Aubry–Kay–Sudarsky](https://arxiv.org/abs/1708.09371).
- By 18:40, specified a sign-controlled, smooth mass perturbation. Two limitations of simpler variants were identified. A fixed Poisson density leaves jumps, and a scattering automorphism alone leaves an unspecified relative phase for coherent readout. The model includes slow densification and an independent vacuum phase calibration. The two-branch sum was checked analytically before the numerical tests.
- At 18:40:35–36, ran the archived Python script on one remote CPU. At mass difference 1.7 and strength 0.37 the static coherence for rates 4, 40, 400 and 4000 was 0.59283143, 0.58657191, 0.58594409, 0.58588129, with limit 0.58587431. For a single mode at frequency 1.3, a compact pulse changing squared frequency and adding a source gave predicted mean 0.00219534 and variance 0.40528784. Direct evolution from 4096 sampled phase points with seed 1806 gave 0.39995426 for the empirical second moment about the predicted mean.
- By 18:45, checked [Verch, Theorem 3.6(f)](https://arxiv.org/pdf/funct-an/9609004) for regular diamond duality with a pure quasifree Hadamard state, and [Benavides Navarro–Minguzzi](https://arxiv.org/abs/1108.5120) for cone widening. The proof separates the geometric spacing rule from the physical propagation cone. For scalar cosmological perturbations consulted [Gordon et al.](https://arxiv.org/pdf/astro-ph/0009131). Wrote out the simultaneous time translation estimate on the ordered integration domain and the control norm argument that avoids summing an exponential number of conditional errors.
- The checks are algebraic and numerical model checks only. The metric is prescribed and the probe medium is additional physical data. The proposed spectrum is a prediction conditional on model parameters and initial data.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14108#issuecomment-8209459555) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/c20b70eb4146f4f0c7fd10965f62dfb06ab86ca0/problems/quantum-physics/PC-001806-causal-mass-pulses). Building on the cited causal measurement literature, I make the calibration dependence explicit and restrict the field and parameter claims.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
