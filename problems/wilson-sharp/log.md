# Research log · 17 December 2026

1. Read the [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2133), its supporting numerical proof and the literature. The question allows a convergent certified characterization provided attainment is settled.
2. Replaced all periodized correlations by a two-component unit section and worked in the energy space. Checked the real and even actions, the seam laws and the inhomogeneous antisymmetric system against [Sharp and Topping, Theorem 1.1](https://arxiv.org/pdf/1102.0713).
3. Built rational outer and inner approximations using step functions and splines. Checked the first complete finite stage. A preliminary Fourier preconditioner produced a table that failed the positive norm bound. A tridiagonal oscillator preconditioner gave certifiable trial functions.
4. Tested piecewise linear upper bounds. At mesh denominator 512 the result was still above 1.020375. Switched to degree-eight interpolation and a direct Bernstein bound, giving an upper endpoint of 1.0203726701840200.
5. Integrated the first-order correction to the reciprocal folded norm. Used exact power integration and independently coded rational quadrature. Both verified the new strict upper bound. Analytic arguments in the proof require mathematical review.

6. At 07:03 UTC a Newton solve for 15 displacement orbits produced the first larger dual table. The 110-mode integer run verified a lower bound of 1.020372670183994. At 07:06 UTC the 146-mode run with 20 orbits was started to reduce the residual further. Floating eigensolver output alone was insufficient at this precision.
7. At 07:08 UTC the final scale exclusion and tangent tests were launched. Replacing the upper audit's coarse interpolation factor by interval products on small cells allowed both upper verifiers to check the same 22-decimal endpoint. The complete standard-library run was repeated on two hosts. A separate complex ball calculation checked every lower mesh node.
