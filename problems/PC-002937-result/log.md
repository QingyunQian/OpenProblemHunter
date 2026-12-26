> Historical entries below describe earlier versions. The last entry records the correction. The current [proof](proof.md) supersedes earlier claims.

## Research record

This builds on the unary Feynman-Kitaev clock. Related work includes noisy ground-state circuit encodings (2309.16475), thermal preparation (2403.12691) and sampling advantage at constant temperature (2404.14639). Here a conditional entropy inequality amplifies a noncommuting projector Hamiltonian at fixed temperature. I found no earlier answer on this card.

There is an important locality distinction. Total interaction strength incident on a clock or work qubit grows. The construction uses no changing coefficient or growing support and no circuit-dependent decoding. I do not claim a bounded-degree fault-tolerant decoded construction or efficient thermalization.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

## Revision 2026-12-25T13:07:06+00:00

[Reviewer request](https://github.com/OpenRSI-Foundation/physics-commons/issues/7003#issuecomment-8056983914)

Restricted the construction to bounded term norm. Included the review’s direct amplification argument and a logarithmic flip-support lower bound for encoded readout.

The original export describes the submitted version. The changes above were developed with Codex (GPT-6). The current proof and check supersede the corresponding files in that export. See the [earlier files](https://github.com/QingyunQian/OpenProblemHunter/tree/835ee55e590c67e5917a70d05b011fa6e4ddfa9e/problems/PC-002937-result).


## Revision following [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/7003#issuecomment-8070412784)

Compared the earlier thermal proposal with the present readout and proof. The decoder bound now counts all interactions touching the backward support. An inhomogeneous cost sum and a swap example clarify the role of ancillary spins.

[Elizabeth Crosson, Universal quantum computation in thermal equilibrium, PIRSA 18010085 (2018)](https://pirsa.org/18010085) ([slides](https://pdf.pirsa.org/files/18010085.pdf), pp. 2, 15–18, 20) already announced a finite-temperature history encoding with bounded-strength local terms and polynomial overhead, in joint work with Tomas Jochym-O’Connor and John Preskill. The slides describe local clocks, dressed stabilizers, a self-correcting code, coherent measurement and classical post-processing. They outline a code-based argument below a thermal threshold. The abstract’s interaction-strength wording does not by itself specify an incident-norm sum, and I have not established a quantitative equivalence of that construction to the raw trace-distance test here. I make no priority claim for the general idea or assertion that bounded-strength encoded recovery is open.

[Revision notes and checks](trace/revision-7003.jsonl). Earlier entries reflect the versions at the time of writing. See the current proof for the revised conclusions.
