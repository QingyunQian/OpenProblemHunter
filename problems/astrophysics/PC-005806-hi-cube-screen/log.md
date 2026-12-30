# PC-5806 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 06:58 UTC. Checked the cube-calibration and visual-comparison requirements.
* 07:09–07:13 UTC. Reviewed the source visual criteria and disequilibrium study. Specified the six snapshot modes, ring estimator, score and disk-level split.
* 07:13:54 UTC. Generated the two label-free map sheets on one remote CPU thread without printing scores or truth. Inspected the maps for disk regularity and centered major-axis rotation.
* 07:15:32 UTC. Recorded the binary visual list before running the scoring stage. The 07:15:56 UTC remote run reported threshold 0.314 and matched visual versus quantitative errors.
* 07:18:50 UTC. Repeated the fixed computation with a whole-galaxy bootstrap. Counts reproduced. All 3000 bootstrap draws had both outcome classes.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.

## Revision · 2026-12-30

Kept the threshold and the blinded comparison fixed. Separated nominal offsets from angles relative to the line of nodes. Repeated the random-phase and aligned tests with disk identities 24–95 on a remote CPU. Added mode-specific rates and AUC including a severe failure for the projected streaming mode.
