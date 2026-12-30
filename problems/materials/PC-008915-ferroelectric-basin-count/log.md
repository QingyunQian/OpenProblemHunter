# PC-8915 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 17:36–17:38 UTC. Read the current question, its fixed-space condition and prior numerical examples. The official new-problem table was empty.
* 17:39–17:43 UTC. Looked up Oganov’s prediction and the BaTiO₃ coefficient tables. Checked the ordered sums and polarization convention in Eq. 22, including the mixed eighth-order terms. The supplementary MgSiO₃ PDF was unavailable through the web reader and was not used for any numeric input.
* 17:44:19 UTC. First remote SymPy run exposed a Boolean-to-integer conversion error while printing the central count. Converted the comparison explicitly to a Python Boolean.
* 17:44:48 UTC. The corrected single-thread run checked angular polynomial identities, signs over the entire temperature range and rational root isolation for both potentials. The two folds were 394.97799 and 401.85284 K. The table in check.txt retains the sampled polarization magnitudes and counts.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14040#issuecomment-8208940860) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/0fc2e300045d23f3468b9a744f9c63ba40209ba0/problems/materials/PC-008915-ferroelectric-basin-count). Liebsch and Sobolev already report coexistence for the Li potential. The increment is the off-axis exclusion for both fits, a sharp approximation obstruction and an explicit extra condition for extinction.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
