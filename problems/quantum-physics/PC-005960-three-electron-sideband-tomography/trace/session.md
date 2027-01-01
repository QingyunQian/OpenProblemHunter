# Research session excerpts for PC-5960

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The four-bin score was kept bounded even when population reaches unused sidebands. The error was first propagated to all coefficients, then to both trace norms, and the conditioning in a separate multiplicity control was kept distinct from the partial trace.

## Contributing session

2027-01-01 01:29:50 UTC | Consulted the original two-electron proposal, the single-electron tomography references, earlier archives and all-state issues. No matching submission found. Selected a finite sideband model and a protocol that avoids extrapolation beyond a finite set of coincidence bins.
2027-01-01 01:30:31 UTC | Derived three signed-energy settings in the two-sideband subspace. The sign partition at the central energy boundary adds all adjacent Bessel products with the same sign. A weighted difference of the two negativities gives a finite-sample report and an independent two-electron control.
2027-01-01 01:31:16 UTC | Completed the manuscript with finite-bin contrast from the Bessel recurrence, all 63 Pauli coefficients, separate 15-coefficient control and analytic count benchmark. Checked that the two negativity errors use the same simultaneous confidence event. No count sample is represented as measured.

## Recorded events in the coordinating session

**2027-01-01 01:32:02 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/298.json and the proposed manuscript.

**2027-01-01 01:32:04 UTC** · Prior submissions

    GitHub issue search in all states for PC-5960 and PC-005960. Results by number: none.

**2027-01-01 01:32:04 UTC** · Literature search

    energy bins free electron sideband coherent spin precession Bell Pauli tomography contrast PINEM electron entanglement

**2027-01-01 01:38:06 UTC** · Manuscript review

    The phase bit cancels diagonal terms. Bessel symmetry and recurrence yield the factor 4 J₁²/z. Counting the 63 full and 15 comparison coefficients gives the two union bounds. In the noisy GHZ example the partial transpose has just one potentially negative eigenvalue. Twice the stated radius is smaller than 3/8, as needed for the positive lower endpoint on the simultaneous good event.
