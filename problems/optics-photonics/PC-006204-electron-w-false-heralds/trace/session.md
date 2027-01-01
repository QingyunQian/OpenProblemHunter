# Research session excerpts for PC-6204

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The conditional state was computed before normalizing over stochastic arms. The false-ground factor was then minimized at fixed misclassification level and the fidelity test checked without discarding out-of-sector events.

## Contributing session

2027-01-01 01:29:51 UTC | Read the source protocol in the Commons entry and screened the archive and all issue states. No earlier answer located. The subproblem is to determine how much herald imperfection, emitter imbalance and phase noise can be tolerated, and to give a direct electron witness.
2027-01-01 01:31:41 UTC | Inspected the weighted-state and detuned sections of Ran et al. The iid-arm calculation reduces the entire herald-weighted state to one normalized overlap of transition and spectator amplitudes. Misidentified emitter outcomes have a separate characteristic-function budget because every excited emitter lowers total electron energy by one quantum.
2027-01-01 01:32:23 UTC | Finished the exact herald formula, the optimum in the variable p/(1-p), the asymptotic false-positive thresholds and an unbiased witness on accepted trials. Checked the witness normalization on one single excitation and the orthogonality of every nonzero residual-emitter sector to the target.

## Recorded events in the coordinating session

**2027-01-01 01:32:52 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/310.json and the proposed manuscript.

**2027-01-01 01:32:54 UTC** · Prior submissions

    GitHub issue search in all states for PC-6204 and PC-006204. Results by number: none.

**2027-01-01 01:32:54 UTC** · Literature search

    ground state false positives fidelity W state heralding retrieval entanglement probability scaling

**2027-01-01 01:38:06 UTC** · Manuscript review

    Final emitter patterns have orthogonal electron strings for different initial sites. The generating function at f=0 recovers the true yield. The logarithmic derivative gives a unique positive optimum. In the pair estimator, half the trials times the reciprocal pair count times N−1 gives the required coefficient 1/N for each exchange observable.
