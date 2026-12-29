# PC-14722 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 22:37–22:38 UTC. Read the question and the isotropic comparison in Pucci et al. Checked its restricted rigidity range.
* 2026-12-29 22:42–22:44 UTC. Rechecked the question and looked up anisotropic transport including Xu and Yan. Assembled the angular streaming and rotation matrices and tested both layer orientations with Fourier and angular refinement. The first kinetic run returned secant exponent differences 1.20512 and 0.01631 at guide fraction 0.4.
* 2026-12-29 22:44:16–22:44:33 UTC. Reran the single-thread kinetic solver after adding assertions for the residual bounds. The 16 main comparisons passed. Checked the decreasing branch independently at three larger scattering ratios.
* 2026-12-29 22:45 UTC. Retrieved the Verscharen et al. review. Recorded the Galerkin setup and separated the analytical bounds from the observed discretization changes.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.
