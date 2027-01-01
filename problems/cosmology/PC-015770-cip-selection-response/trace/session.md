# Research session excerpts for PC-15770

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The halo-abundance and conditional selection terms were kept separate. The cancellation cost was derived with possible redundant constraints. The four-sample calculation checks conditioning without attributing a measured response to any bin.

## Contributing session

2027-01-01 UTC.
01:33 Read PC-15770, checked the archive and both spellings in the all-state search, including the normalization challenge.
01:43 Checked BOSS Eqs. (2.5) and (2.8), the low-concentration response convention and the relative-density conversion. Saved the selection-response manuscript.
01:44 Derived the least-norm joint uncertainty set and checked the zero-crossing criterion against the four BOSS bias priors.
01:44 Saved the English solution, scope, references and claim.

01:45 Reproduced all four rounded bias priors, exact linear response centers and zero crossings by running 15770_check.py on the remote CPU. Saved the captured standard output.

## Earlier working manuscript

# A selection-response ellipsoid for compensated isocurvature

At fixed halo history, differentiate the law of the galaxy catalogue marks as the compensated mode changes. Project that score on the actual target weights and any independently calibrated selection responses. A conditional covariance matrix determines the smallest missing response consistent with zero CIP bias, including correlations among overlapping samples. Test the conditioning of the published BOSS conversion and derive the criterion for a finite product-to-amplitude bound.


## Recorded events in the coordinating session

**2027-01-01 01:45:09 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/788.json and the proposed manuscript.

**2027-01-01 01:45:10 UTC** · Prior submissions

    GitHub issue search in all states for PC-15770 and PC-015770. Results by number: 11369.

**2027-01-01 01:45:10 UTC** · Literature search

    selection response cosmological BOSS redshift DR12 bias Fisher norm calibration

**2027-01-01 01:52:47 UTC** · Literature check

     ·

**2027-01-01 01:53:51 UTC** · Remote CPU verification

    Checked the contributed Python program and its captured output.
    NGC z3: center=0.11160, sigma=0.08250, includes_zero=False
    SGC z3: center=0.02305, sigma=0.07975, includes_zero=True
    NGC z1: center=0.17540, sigma=0.07150, includes_zero=False
    SGC z1: center=0.15505, sigma=0.07700, includes_zero=False

**2027-01-01 01:53:51 UTC** · Manuscript review

    The conditional scores have zero mean at fixed halo. Orthogonal projection gives both the minimum score for a requested response and the remaining Gram matrix after calibration. The four numbers agree with Eq. (2.8) propagated through the stated halo line. Only SGC z3 crosses zero at one prior standard deviation.
