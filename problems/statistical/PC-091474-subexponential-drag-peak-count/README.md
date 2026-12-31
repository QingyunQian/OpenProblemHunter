# PC-91474 · A subexponential upper bound for blackbody drag peaks without frequency separation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can n sharp resonances produce more than n speed peaks in blackbody drag?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091474/)

**Partial result**

For arbitrary positive strengths and frequencies, the number of stationary points is at most $\exp(C\sqrt n)$ with an absolute constant. If every unit interval in log frequency contains at most $d$ lines, the bound improves to $C n\exp(Cd)$. For any fixed frequency ratio span the count is bounded independently of the number of lines. More locally, many zeros in a short rapidity interval require quadratically many lines in a preceding logarithmic frequency window.

This is a partial result. The constants are existential, and the sharp upper bound of $n$ strict maxima remains open. The result applies to the exact sharp-line drag with no bath cutoff, separation assumption or control on strength ratios. The global bound improves the exponential growth order in the proposal.

## Reproduction

The [proof](submission/solution.md) uses estimates uniform in all line parameters. Run python3 verify.py in submission/ with the standard library to check the endpoint transformation, polynomial-exponential derivative signs at sample parameters and exact Chebyshev moment witnesses. No sampling is used for the general bound.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091474/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14348)

[Zhang and Cui, proposal #14348, §§1 and 9](https://github.com/DelicateNorman/thermal-drag-peaks/blob/e5f832ed9c5c94be7616df75cebc18bbe01536fe/proof.md) for the Doppler endpoints and the exponential count based on Wronskians. [#15470](https://github.com/OpenRSI-Foundation/physics-commons/issues/15470) and [#15622](https://github.com/OpenRSI-Foundation/physics-commons/issues/15622) give sharp band results under separation hypotheses. I use their stated scopes for comparison. The physical setting is discussed by [Guo et al., Energetics of quantum vacuum friction II](https://arxiv.org/abs/2204.10886).
