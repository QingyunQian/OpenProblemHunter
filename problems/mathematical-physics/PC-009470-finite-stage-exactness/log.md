# PC-9470 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 19:27, read the official [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009470/) and compared the ordinary and tamed ADC hypotheses in [Zhou, §§3 and 8](https://arxiv.org/pdf/1907.09510), including Remarks 8.15–16. Recorded that the boundary image of the connecting map alone cannot detect an interior class restricting to zero.
- By 19:29, checked the length filtration, full finite-slope comparison and action-window maps in Zhou, Propositions 8.2–3 and 8.7–10. Checked the finite-slope product and its compatibility in [Ritter, §2](https://arxiv.org/pdf/1106.3975).
- By 19:30, formulated the transfer test for a kernel killed by a larger stage. In the truncated model p(x,y)=T^a x, the nonzero x=T^(J−a) for a>0 is invisible at precision J. Added an explicit precision loss and a separate denominator for a primitive in the target.
- 19:31:30–19:31:31, single-threaded remote CPU check with Python 3. The script tested 28,800 truncated kernel vectors over binary polynomials modulo T^J for J=5 to 8 and shifts 0 to 3. It also checked 1,368 rational rank diagrams with binary entries satisfying the stated hypotheses. All assertions passed.
- By 19:36, reviewed the proof against the length and action filtrations and the exactness conclusion. The finite comparison needs one embedded ADC graph and arbitrarily long stretches for growing Novikov precision. The result does not require a fixed neck length for all precision levels.
