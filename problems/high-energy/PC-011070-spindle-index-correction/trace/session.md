# Research session excerpts for PC-11070

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The top-degree polynomial was integrated before separating the stabilizer traces. Review corrected the two powers in the mixed and rotation coefficients. The direct cyclic sums give a separate test of the sign of the tangent and spin weights.

## Contributing session

2027-01-01 UTC.
01:20–01:22 Compared PC-11070 and PC-11069 in the official shard, checked published paths and searched both spellings across all issue states.
01:22 Reviewed the anomaly polynomial and equivariant localization papers, checked the anti-twist lifting issue, and saved a first anomaly manuscript.
01:23 Expanded the identity contribution, evaluated the acyclic projection, and checked central-charge normalization and the assumptions on the mixing block.
01:24 Saved the English solution, scope, references and claim.

## Earlier working manuscript

# Anomaly separation for a spindle

With a fixed lift of the azimuthal circle the anti-twist R weights can be taken as half the reciprocal orbifold orders at both poles. Reduce the full four-dimensional anomaly including the vertical tangent Pontryagin class. Compare to the identity and nonidentity parts of the orbifold index, and use the cohomology of negative-weight line bundles on the spindle to test the correction in the free-field UV. Finally check whether pole sectors invisible to these data can change the subleading central charges.


## Recorded events in the coordinating session

**2027-01-01 01:24:13 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/553.json and the proposed manuscript.

**2027-01-01 01:24:15 UTC** · Prior submissions

    GitHub issue search in all states for PC-11070 and PC-011070. Results by number: none.

**2027-01-01 01:24:15 UTC** · Literature search

    finite N spindle orbifold anomaly integration fixed points Pontryagin anti-twist N4 SCFT localisation

**2027-01-01 01:27:43 UTC** · Literature check

    Kawasaki The Riemann Roch theorem for complex V manifolds Osaka 1979 cite 151 | spindle D3 anomalies finite N integration orbifold index fixed points localized Kawasaki ·

**2027-01-01 01:28:23 UTC** · Remote CPU check

    Ran anomalies.py with Python 3. Output
    bulk coefficients and cubic extremum: exact
    charge-resolved cancellation tests 144 maximum absolute residual 4.6271966002906966e-15


**2027-01-01 01:28:47 UTC** · Manuscript review

    The first expansion in the archived input had the B terms one power too low. In the final formula x z² j² and z³ j³/2 are each divided by j, hence the powers of z are two and three. Independent rational substitution checks both coefficients and the pure cubic extremum. Character sums at both poles cancel the identity part separately for each charge in the acyclic examples.
