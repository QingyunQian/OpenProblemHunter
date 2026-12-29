# Research log for PC-91229

## Public research excerpts

The official target fixes correlation order M and asks for a uniform linear per-slot angular cutoff. A single reference frame can place quadratic degree in its two slots. I instead checked characteristic polynomials of the individual inner-product rows and used a product over the complement of a selected class. The selected directions can be aligned by overlapping frames. A closest-pair count limits how many orientations of the selected set need to be excluded. Cycling through these frames distributes the degree of the remaining tests. The rational verification program evaluates the tuple tests with repeated choices allowed, on a handed tetrahedron, three axial directions at distinct radii, and two squares plus a pole. The last example requires all eight candidate frame images. The degree count and correctness proof cover arbitrary M.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The constant is conservative and the readout may be large. The previous quadratic total-degree bounds are compatible with this result. The verification script evaluates the construction on rational configurations including an eight-image extension test. The general theorem is analytic.


## Revision of 29 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12075#issuecomment-8176734879) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/6514eabe20139127af9e2720a1c9ea196b0ed993/problems/mathematical-physics/PC-091229-linear-angular-cutoff). The linked task-level export includes the original prompt, assistant updates, construction record, program and proof writing calls, and outputs with UTC timestamps. It starts the mathematical narrative at the first recorded description of the construction. Other tasks and private metadata are excluded. No fuller step-by-step discovery dialogue is available. The theorem, proof and claim are unchanged.

Revised with OpenAI Codex (GPT-6 with GPT-6.3 Astra, xhigh, for collaborative revisions). The prior session material is historical.
