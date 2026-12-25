## Research record

I take the detector-off and single-level rates, current, tunnel splitting and resonator frequency from Haldar et al. (2406.11383). I keep the reported 250 MHz contribution fixed and solve for the extra channel with its nonsecular poles, together with a bound on a count-only interpretation. I found no earlier solution on the card.

This is a sufficiency and nonuniqueness result. The additional parameter is inferred from the residual, not independently measured. A joint fit of the raw complex response, population lifetime and calibrated conditional currents could reject both examples.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

## Revision 2026-12-25T12:36:05+00:00

[Reviewer request](https://github.com/OpenRSI-Foundation/physics-commons/issues/6995#issuecomment-8056980270)

Recomputed the baseline, charge and energy rates using the factor of two in the measured linewidth. The new conditional currents give an explicit counterexample to the earlier exclusion.

The original export describes the submitted version. The changes above were developed with Codex (GPT-6). The current proof and check supersede the corresponding files in that export. See the [earlier files](https://github.com/QingyunQian/OpenProblemHunter/tree/70b1977a5cb01d323bfb5e2acb78395c5934d68c/problems/PC-011541-result).


## Revision following [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6995#issuecomment-8069138375)

I withdraw the mean-only feasibility claim. Figures 1(d) and 2(c) refer to the same detector setting. The revision uses the measured contrast, optimizes over occupation weights, checks the factor of two in the poles and supplies the frequency shift predicted by an optional phase-bearing jump.

This tests the identification of the reported interdot step with the two conditional currents at (c). A detector calibration differing between that step and the microwave measurement would have to be measured separately. The background model and alternative fitted rates are additional assumptions. The data do not select a unique microscopic explanation.

[Revision notes and checks](trace/revision-6995.jsonl). Earlier entries reflect the versions at the time of writing. See the current proof for the revised conclusions.
