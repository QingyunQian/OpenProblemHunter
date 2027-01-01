# Research session excerpts for PC-15047

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The test was built from frequency-dependent coercivity, then expressed through cumulative low-pass work before taking absolute bounds. I checked that the time subsequence can realize the prescribed limsup and the top plate transform leaves the sign convention unchanged.

## Contributing session

2027-01-01 UTC
01:30  Read the full question, its finite-energy requirement and references. Searched both spellings across all issue states.
01:31  Checked absence of a matching local archive folder.
01:33  Reviewed the fourth-moment method of Ding et al. and the subsequent preprint abstract. Examined horizontal wavenumber and depth weights.
01:34  Recorded a low-pass criterion. Integrated the frequency derivative of the multiplier in depth to use entire-layer averages.
01:35  Checked the low-frequency estimate for arbitrary periods, trace control, endpoint sign and time-subsequence passage.

## Earlier working manuscript

## Wall transport requires a cumulative reverse flux

Use in each horizontal Stokes mode of frequency k the depth weight k/(1+c k z). This multiplier is coercive because its first and second derivatives are small relative to k and k² times the weight. It controls the trace of w/z from the wall throughout the layer. At fixed depth the weights increase with k and are bounded by 1/(cz). Summation by parts bounds the weighted work by total heat flux plus the largest negative cumulative low-pass convective flux at that depth. Integrating the total flux costs only Nu log Ra using the sign of the temperature defect at the hot plate. Thus any larger power than 1/3 forces a quantified backward contribution at some horizontal cutoff. Individual Fourier modes need not have definite sign.


## Recorded events in the coordinating session

**2027-01-01 01:37:43 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/752.json and the proposed manuscript.

**2027-01-01 01:37:45 UTC** · Prior submissions

    GitHub issue search in all states for PC-15047 and PC-015047. Results by number: none.

**2027-01-01 01:37:45 UTC** · Literature search

    infinite Prandtl Nusselt upper bound 1/3 heat flux method log Rayleigh convection recent

**2027-01-01 01:39:29 UTC** · Literature check

    2612.05155 stress free Rayleigh Benard upper bound Nu 2/5 new · https://hexagonmath.org/pdf/2612.05155v1 https://arxiv.org/abs/2612.05155

**2027-01-01 01:40:07 UTC** · Manuscript review

    The stress-free boundary conditions kill both boundary terms in the weighted fourth-order identity. The k≤1 trace uses mean-zero v′. For k>1 both short-interval estimates have constants independent of horizontal period. The K integral of the differentiated weight is 1/(cz²), giving the logarithm only above the small-layer cutoff. The choice l=2/N then gives the fourth-power condition.
