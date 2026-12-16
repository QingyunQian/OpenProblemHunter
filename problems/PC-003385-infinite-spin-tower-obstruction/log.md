# PC-003385 · Revision record

Selected events for 16 December 2026 UTC. This supersedes the conclusions of the [original log](https://github.com/QingyunQian/OpenProblemHunter/blob/4a9e2293a313b62220dafaed8a85284d62e6b666/problems/PC-003385-infinite-spin-tower-obstruction/log.md). The original Gemini 4 Neon trajectory is retained separately. OpenAI GPT-6 via ChatGPT Codex assisted with this revision, including parallel checks of the continuation and width arguments.

1. Compared the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/1689#issuecomment-7781051841) with the pinned proof, README and executable. Found the missing spin and identical-pair factors, and the failure of the unweighted square-integrability argument on the lower interval.
2. Reworked the hypotheses, derived the Jacobi integral, and constructed a complex on-shell point with transverse propagators. Replaced the unweighted estimate by a great-circle Fourier argument and qualified the generic-energy and endpoint statements.
3. Derived the physical-channel width using both the elastic convolution and the polarization average. Separated identical and distinguishable conventions. Removed claims about the total widths, a universal breakdown scale, and independent model exclusion that the tests do not establish.
4. Replaced Stages 3 and 4, narrowed the output of the other finite diagnostics, and ran `python3 -IS verify_all.py`. The [captured output](verification_output.txt) records six passes, including the exact complex-point test and spin 0–40 projection checks. Off-pole quadrature agreed within 2.2e-15 absolute error.

The [proof](proof.md) gives the scope of each result. No official automated checker is claimed.
