# Sources and checks for PC-006939

* [Fluctuation-induced symmetry breaking in high harmonic generation for bicircular quantum light](https://arxiv.org/pdf/2603.24377#page=4), Eqs. (11)–(13), Fig. 3 and conclusion. We use the authors' helicity convention and distinguish their intensity statistics from a joint-state calculation. Our charge balance permits signed net occupations and extends to amplitudes with a fixed residual record.
* [Rivera-Dean et al., Emergence of Gaussian entanglement and non-Gaussianity in high-harmonic generation driven by bright squeezed light](https://arxiv.org/pdf/2606.22714), Secs. II–III. Their geometry motivates retaining overlaps and calculating the multimode state. Our specific additional results are a helicity-resolved Gaussian dilation and a finite-interaction conditional-count obstruction to Gaussianity in a second, explicitly defined conversion channel.

## Verification

A single remote CPU process ran `python3 verify.py` with exact arithmetic and no third-party packages. All five listed energy and angular-momentum assignments passed, together with 17³ tests of the charge identity. A rational symplectic example checked preservation of canonical commutators and nonzero cross covariances of each output pair. The program checked the first 50 coefficients of the number generating functions and the strict rational comparison 16/31 < 1125/2048. The analytic generating functions establish the infinite-series identity.

These checks concern the specified effective models. They supply no fitted atomic response or measurement of a real gas. The finite-gain and nonlinear examples illustrate distinct admissible couplings, and a quantitative crossover in a given medium requires further information.

## AI assistance

OpenAI Codex assisted with literature comparison, deriving the helicity bookkeeping, constructing the effective channels and photon-count witness, drafting the argument and implementing and running the exact checks.
