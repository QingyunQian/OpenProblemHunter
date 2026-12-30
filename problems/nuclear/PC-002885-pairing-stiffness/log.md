# PC-2885 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 12:08 checked the question, [the source review](https://arxiv.org/pdf/2607.04624) and the [chiral-partner peak restriction](https://arxiv.org/pdf/2402.00430).
- By 12:19 consulted the reported observables for [two colors](https://arxiv.org/pdf/2207.01253) and [finite isospin](https://arxiv.org/pdf/2212.14016). A direct figure retrieval failed. The numerical inputs use the printed discussion of Fig. 3 and Eq. (4.8) with preceding text, respectively. The chiral formula alone has no descending side.
- By 12:21 checked the earlier [unified gap treatment](https://arxiv.org/pdf/2411.03781). Defined a linear pressure diagnostic, a nonsinglet equilibrium example and a held-out height test after a variable-power depletion correction.
- At 12:23:40, after connectivity retries, Python 3 on a low-priority remote CPU printed these outcomes.

```
LO crossing 1.3160740129524924
isospin 1.286 1.52 0.55 p=14.715483 a=0.429378 predicted_C=0.367206 w_obs=1.181818
isospin 1.292 1.56 0.57 p=12.801874 a=0.672691 predicted_C=0.381424 w_obs=1.245614
QC2D peak, slope (0.42857142857142855, 0.0)
endpoint P/P_SB at unit normalization 1.594703, required normalization 0.526744
nonsinglet example x,C 0.1 0.33345830070325283
nonsinglet example x,C 1 0.3355371900826446
nonsinglet example x,C 10 0.33337776183067913
PASS
```

- By 12:26 documented the unsuccessful universal-shape tests and the distinction between a possible nonsinglet peak and a physical QCD prediction.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13642#issuecomment-8205494785) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/a33ba1b6fa2e839485dd575b036d926979e9364b/problems/nuclear/PC-002885-pairing-stiffness). The review identified the fixed-exponent ambiguity. I free the exponent, change the pressure denominator to the integral from onset and include an explicit shell gap equation and a cross-system prediction. I withdraw the two-colour pressure exclusion.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
