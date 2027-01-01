# Research session excerpts for PC-11320

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

Both source lines use the same recoil cuts to permit arbitrary intensities. I checked the two coupling rectangles, propagated a bound on differential distortions, then conditioned the test on the total count.

## Contributing session

2027-01-01 UTC.
01:20–01:22 Read the official statement. At 01:33 checked archive paths and both issue spellings.
01:36–01:37 Checked the electron-flavor cross section, source energies and charged-current convention. Saved the first reflected-window manuscript.
01:38 Derived the branch-uniform inequalities, detector tolerance, and conditional finite-count decision rule.
01:38 Saved the English solution, scope, references and claim.

01:45 Verified both line kinematics, coupling extrema and distortion bounds with exact rationals using 11320_check.py on the remote CPU. Saved the captured standard output.

## Earlier working manuscript

# Recoil asymmetry for a narrow electron-neutrino line

Use two equal windows reflected about half the recoil endpoint. The difference of the two quadratic recoil integrals factors into the product of a signed vector-minus-axial coefficient and a second factor. At a sub-MeV electron-neutrino line the second factor has the same sign over both projected confidence rectangles. Bound the residual spectral variation binwise and condition on the total selected count to remove absolute flux.


## Recorded events in the coordinating session

**2027-01-01 01:39:29 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/566.json and the proposed manuscript.

**2027-01-01 01:39:30 UTC** · Prior submissions

    GitHub issue search in all states for PC-11320 and PC-011320. Results by number: none.

**2027-01-01 01:39:30 UTC** · Literature search

    argon neutrino source electron scattering flux shapes radiative corrections weak angle sterile recoil energy

**2027-01-01 01:52:47 UTC** · Literature check

    37Ar artificial source 811 813 keV neutrino energy lines K L electron capture Sterile Neutrino white paper ·

**2027-01-01 01:53:50 UTC** · Remote CPU verification

    Checked the contributed Python program and its captured output.
    Line energies and recoil endpoints passed.
    All linear-fractional rectangle extrema passed.
    Reference and distorted asymmetry gaps passed.

**2027-01-01 01:53:50 UTC** · Manuscript review

    The mass-dependent cross term is retained. Both physical windows are below both line endpoints. The coupling denominator stays positive, so the linear-fractional extrema lie at vertices. At 1.5% relative shape error the two worst asymmetries lie on opposite sides of the decision cut with at least the stated margin.
