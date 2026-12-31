# PC-2014 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 13:05 reviewed [the gluonic proposal](https://arxiv.org/pdf/hep-ph/0602251), [a meson-current alternative](https://arxiv.org/pdf/hep-ph/0603257) and [the neutral screening calculation](https://arxiv.org/pdf/hep-ph/0506080), including the negative 1,2 pair and possible additional negative modes.
- At 13:09:04 an initial fourth-order stabilization passed finite momentum tests for quadratic reference potentials. Its free quartic response left a matching ambiguity. The final construction instead fixes the full homogeneous response through fourth order and moves the model choice to degree six, with the gap and neutrality feedback retained.
- At 13:12:50–13:12:51 and again at 13:15:47 the revised NumPy check on a single low-priority remote CPU returned the following minimum Fourier eigenvalues. The rerun output is included verbatim.

```
Tue Dec 29 13:15:47 UTC 2026
(1.0, 0.1, 4.0) [-0.0, 0.00024964, 0.03990043, 0.37088463, 2.35196472, 83.7838702]
(2.0, 0.2, 20.0) [-0.0, 0.00024964, 0.03993757, 0.37381419, 2.45281408, 85.8099869]
(0.1, 0.03, 0.03) [-0.0, 0.00024945, 0.03618467, 0.26802775, 2.00943009, 83.00774051]
PASS SU(3), curvature, 24-component Fourier Hessian and three rotation zeros
Tue Dec 29 13:15:47 UTC 2026
```

- By 13:16 completed the arbitrary matched-vertex small-amplitude argument and the momentum-linear bound. The three numeric parameter sets test algebra only.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13761#issuecomment-8206591897) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/5acb45afed8ab6c843c6cab5e6b743c42dc98842/problems/nuclear/PC-002014-noncommuting-cfl). The freely adjusted sixth-order completion is withdrawn as evidence for dense QCD. The new obstruction uses the same untruncated potential on the neutral and spatial directions. It does not assign Wilson coefficients after choosing a condensate.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13761#issuecomment-8233764226) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/80571a7c380d3924a29d6ae0509dd5d4c611e468/problems/nuclear/PC-002014-noncommuting-cfl). The previous continuity test lacked a solved point and numerical radius. This revision solves the gap and neutrality equations, includes the quadratic subtraction, tests color susceptibility, cross-checks the spatial Hessian by direct free-energy differences and bounds motion of the neutral point.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
