# Research session excerpts for PC-1359

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I compared the prior spectral and zipper examples with the proposed finite-energy lattice, then checked passage concentration, the four-matching estimate on stale marks and the strict order at the three starts. The script checks the rational inequalities, while the uniform volume estimate is analytic.

## Contributing session

2027-01-01 UTC
01:58 Reviewed the statement, all three prior contributions, both issue spellings and personal archive status.
01:59 Checked the review, exact square-lattice Ising threshold and decorated-spin methods. Drafted the passage and two-copy comparison.
02:00 Wrote the finite-energy tables, phase-transition argument, concentration and full-state bounds.
02:01 Checked the probability brackets, uniform ordering and the conditioning of stale marks.

## Earlier working manuscript

# A two-sublattice heat bath with a genuine first-order thermal transition

Decorate a square Ising ferromagnet with finite local energy tables. After tracing the marks, demand a uniform coupling large when the two sign-changing fields vanish, small and strictly positive at all three starts, and zero at the common final bath. Unit-rate updates of a single spin together with its incident marks then refresh that spin independently.

The fraction of plus spins crosses one half according to the average displacement from equilibrium, whereas the late logarithm of one plus chi-square per site is controlled by the mean squared standardized displacement. Two sublattices can reverse the two orders. To control even high-order terms, delete bonds touching a chosen set of spin insertions and restore them by expanding every Ising factor in nonnegative monomials of the minus-oriented spins. Two copies of the refresh history reduce the mark correction to double survival of neighboring sites or of a site and a second mark clock. Both cost fourth order in the decay parameter per site.


## Recorded events in the coordinating session

**2027-01-01 02:01:24 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/67.json and the proposed manuscript.

**2027-01-01 02:01:26 UTC** · Prior submissions

    GitHub issue search in all states for PC-1359 and PC-001359. Results by number: 13631, 13690, 2523, 2529, 2749, 2572, 2571, 13640, 3906, 13576.

**2027-01-01 02:01:26 UTC** · Literature search

    Mpemba phase transition crossing times spin Ising decorated Gibbs heat bath distance reversal ordering relaxation thermal

**2027-01-01 02:07:04 UTC** · Remote CPU check

    Ran check_decorations.py with Python 3. Output
    q = 2 probabilities 0.459714008 0.016258282
    q = 4 probabilities 0.222923777 0.218516604
    q = 6 probabilities 0.249857644 0.249851578
    q = 16 probabilities 0.779453659 0.779453659
    q = 2 mean b, mean d 0.237986145 1.991501201
    q = 4 mean b, mean d 0.220720190 1.816042343
    q = 6 mean b, mean d 0.249854611 1.631564447
    All brackets and strict margins verified in rational arithmetic.


**2027-01-01 02:07:54 UTC** · Manuscript review

    I checked the temperature-independent energy tables at q=1, the two phases at q=8, and the conditioning of edge marks in the squared-density calculation. A stale edge survives both histories only when both endpoints are untouched in both. The auxiliary rational test checks the four preparation and bath brackets, the coupling upper bounds and the two strict comparison margins separately.
