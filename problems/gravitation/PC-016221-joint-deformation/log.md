# PC-16221 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 06:47, reviewed the question, the [joint sine constraints](https://arxiv.org/pdf/1307.5238) and the [generalized holonomy work](https://arxiv.org/abs/2409.06441). Set up ADM perturbation columns and the quadratic Hessian. The shift equation fixes the mean-curvature and scalar coefficients jointly.
- By 06:50, integrated the centered branch and checked [the LQC review](https://arxiv.org/abs/2301.10215) for scope. Subsequent searches included [extended counterterm dependence](https://arxiv.org/abs/2506.14308).
- 06:51:23–25, the first remote symbolic run stopped at the gradient equation because rational cancellation expanded formally identical substituted derivative arguments differently. A separate simplify call returned zero. The verifier now replaces the jets evaluated at the common argument by symbols before rational expansion, checking that the arguments match.
- 06:52:17–06:54:01, one remote low-priority CPU ran Python with SymPy 1.14.0. All 16 reported rows passed, including the independent H stress check. Identically absent mixed coefficients need no symbolic test.
- By 06:58, completed the analytic derivation and a nonsinusoidal pair of examples with the same bounce and opposite signs. All statements are within effective perturbation theory.

## Revision · 2026-12-30

After the reviewer raised the tensor equation, restricted the Hessian to transverse traceless perturbations, differentiated the tuning on the bounce orbit and tested the sign polynomial. The extra interval argument uses monotonicity of the weighted counterterm.
