# PC-4492 · Method and checks

Read the experimental methods including contrast and finite-time fitting. Solved standing cells first at fixed wave number and then at fixed contrast. Tested both relative phases of the interaction. Derived a periodic-cell action and checked the two derivative roots against direct perturbation propagation. Compared idealized stroboscopic responses across time windows, including explorations at fixed imprint wave number. Retained both the scale set from transverse sound and a nominal chemical-potential control. Increased harmonic cutoff, tightened ODE tolerances and halved response difference steps. The instability and deviations from single-frequency fits are part of the result.

The [original calculation](https://github.com/QingyunQian/OpenProblemHunter/tree/e1884c0c59407d24415a068e466d4d422b59ac90/problems/PC-004492-solution) used a first harmonic for contrast. Rechecked the definition near Fig. 4 against the sine fit described in Fig. S2 and identified the interaction minimum as the experimental strobe. Repeated the shooting calculations with a peak-to-trough constraint and carried all coefficients from each original solution. Compared polynomial extrema with a spatial grid. Added a second displacement readout using linear shifts of the maxima and minima, then repeated the nominal-scale controls at higher cutoff. Tested a second high-contrast solution separately. Its coarse wave-number check failed, so the final comparison includes smaller wave numbers, derivative steps and integration tolerances at two higher cutoffs. Early attempts in the record are exploratory. The last nominal-scale rows were tested separately and appended to the same reproducer.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/e75cdc4935b7388de56d3005b0b88a31c6016c3f/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

## Revision

I put the 300 Hz, peak-to-trough calibrated extremum readout first and withdrew the claimed experimental agreement. The article now separates short fits from the long-wave poles and leaves other GPE branches open. I repeated the nominal computation, omitted each wave number in turn, varied peak and trough weights and computed the effect of Gaussian image blur on the displacement readout.

[Review response](revision.md)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9863#issuecomment-8118811714). This bounds what can be inferred from the tested readouts and branches. It leaves the physical origin of softening open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
