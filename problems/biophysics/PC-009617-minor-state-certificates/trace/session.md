# Research session excerpts for PC-9617

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The target was first a certificate for a required minor basin. The proof uses separation in observable space and a minimal-face test for full uniqueness. Opposite parities were then used to check what could be lost by observing each pair separately, even with exchange timing.

## Earlier working manuscript

Let a compact set of allowed structures carry a vector of predicted averages. For an open target basin remove the basin, take the closed convex hull of the remaining predictions and separate it from the measurement region. A bound on the target mass follows from the gap divided by the gain if target points are admitted. Tightness should follow by separating at every mass budget.

For three signed coordinates try two ensembles using opposite parities. They have identical pair marginals. A Poisson refresh to the whole distribution at each jump keeps all separate pair traces indistinguishable. The missing triple character completes the Walsh basis and quantifies stability.

## Recorded events in the coordinating session

**2027-01-01 01:19:32 UTC** · Initial screening

    Checked both problem ID forms against Physics Commons submissions including open and closed issues. Search hits by issue number: none.

**2027-01-01 01:19:35 UTC** · Official source

    Read the statement and cited results from 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/480.json. Target Separating exchange-averaged NMR data into distinct protein conformations and populations.

**2027-01-01 01:20:25 UTC** · Literature check

    NMR identifiability conformational populations ensemble sparse nonuniqueness maximum occurrence exact average convex hull inverse problem minor state probability bounds · https://www.nature.com/articles/s41592-026-03084-z https://arxiv.org/abs/2605.24895

**2027-01-01 01:20:55 UTC** · Literature check

    maximum occurrence lower bounds minimum population NMR non-unique exchange conformers joint assignment · https://pmc.ncbi.nlm.nih.gov/articles/PMC4782772/

**2027-01-01 01:21:26 UTC** · Remote CPU check

    Ran populations.py with Python 3. Output
    nonzero states 4 target 0 triple -1
    nonzero states 5 target 1/20 triple -3/5
    mixed moments 1 -4/5 -4/5 4/5 -4/5 4/5 4/5 -17/25
    corners 128 bounds 73/2000 87/2000


**2027-01-01 01:21:40 UTC** · Working manuscript

    Developed the population separator and the refresh-process example. Verified the complete uncertainty box on three signed coordinates.

**2027-01-01 01:24:27 UTC** · Manuscript review

    The support-function interpolation uses the maximum over all structures for the free fraction. On a supporting face equality of an expectation forces almost-sure equality. The two refresh models project to the same clock and mark law for each pair. All 128 error corners invert to nonnegative distributions with extreme target populations 73/2000 and 87/2000.
