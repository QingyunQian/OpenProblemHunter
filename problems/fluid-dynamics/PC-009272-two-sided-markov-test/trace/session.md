# Research session excerpts for PC-9272

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

Using an unsmoothed reference would introduce a trace error. Smoothing both paths at one scale eliminates it and gives a deterministic comparison on the subsequence of scales. Disintegrating on the full present field then gives the positive-conditional-mass criterion.

## Contributing session

2027-01-01 UTC
00:10  Read the expert PC-009272 statement and searched all issue states under both forms of the ID. No matching solution found.
00:12  Checked the earlier PC-9270 selection proof, the archive and the thermal Euler source.
00:13  Read Eyink and Peng Remark 4 and the discrete multiscale reference. Distinguished weak path convergence from conditional independence.
00:14  Searched Euler uniqueness criteria and Markov limit literature. Examined state-dependent comparison in the forward and backward time directions.
00:15  Checked the symmetric-gradient weak-strong reference and the status of the initial weak trace in a one-sided comparison.
00:16  Prepared a comparison using an energy assumption and one smoothed reference.
00:17  Revised to smooth both paths identically. The shared trace then cancels exactly. Checked the stress and Gronwall exponents and wrote the conditional-law argument, including the separate stress-gap variant.

## Earlier working manuscript

## Initial comparison estimate

One possible test starts from the difference of one smoothed and one unsmoothed velocity. If the common joining trace only has weak continuity, the initial smoothed energy error would require a separate estimate. In an energy-equality class the defect for a path $U$ is bounded from a regular time by the integrated mollified stress contracted with $\nabla U_j$, plus the filtered force-work error and the initial error there. This still introduces extra assumptions at low regularity. The final proof instead works with $v_j-U_j$ whose initial value vanishes identically, so no trace approximation rate is needed.


## Recorded events in the coordinating session

**2027-01-01 00:18:37 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/463.json and the proposed manuscript.

**2027-01-01 00:18:38 UTC** · Prior submissions

    GitHub issue search in all states for PC-9272 and PC-009272. Results by number: none.

**2027-01-01 00:18:38 UTC** · Literature search

    Euler stochastic spontaneous stochasticity Markov properties weak hydrodynamic limit pathlines strain uniqueness

**2027-01-01 00:20:08 UTC** · Manuscript review

    The same spatial mollifier gives exactly zero initial difference at every common weak trace. The stress times gradient error has exponent 3σ−1, and Gronwall costs twice the integrated symmetric strain. The absolute derivative estimate also permits backward comparison. In each conditional fiber a Dirac law on either side suffices for the factorization, even if the chosen side differs between states.
