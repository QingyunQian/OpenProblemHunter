# Research session excerpts for PC-8572

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The cosmology fixes an interpolation law, a source screen and initial fluctuations. The one-dimensional mass coordinate determines the nonlinear three-dimensional plane-symmetric solution. Its ensemble has a uniform axis and a uniform phase. The harmonic and Hessian projections provide independent descriptions of the same shear variance.

## Contributing session

2027-01-01 UTC.
00:19–00:20 Read the expert prompt in shard 428, checked the all-state issue feed and found no matching submission. Consulted Milgrom's QUMOND field equations and the galaxy-lensing, nonlinear simulation and Milgromian review references. Chose a statistically isotropic plane ensemble for which mass conservation closes the nonlinear evolution on each Lagrangian sheet.
00:20–00:21 Saved a two-scale sheet design, the retarded light-cone projection and the complete analytic prediction. Checked the point of maximum compression, crossing of the MOND interpolation branch, both Fourier signs, factor of two from opposite harmonics, spin-two normalization and convergence via the tidal bound. Added the direct variance test.

## Earlier working manuscript

# Cosmic shear benchmark

Use a random phase and isotropic random axis for a two-scale set of pressureless sheets. The periodically integrated QUMOND equation acts on the total acceleration and admits a pointwise displacement equation up to crossing. Bound its gradient by a constant-response comparison. Project the evolved potential on the light cone before squaring, extracting a full-sky E-mode spectrum and a separate same-angle variance. A low-acceleration floor controls the sheet evolution near exact force zeros.


## Recorded events in the coordinating session

**2027-01-01 00:22:43 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/428.json and the proposed manuscript.

**2027-01-01 00:22:45 UTC** · Prior submissions

    GitHub issue search in all states for PC-8572 and PC-008572. Results by number: 16415.

**2027-01-01 00:22:45 UTC** · Literature search

    QUMOND exact cosmic weak lensing shear E B power spectra analytic external field cosmic shear cosmological simulations two plane

**2027-01-01 00:31:28 UTC** · Manuscript review

    The comparison exponent solves s²+s/2=30. The gradient bound leaves the Jacobian at least 0.1 today. Parity removes the force integration constant. The signed Fourier modes contribute a factor two after the phase average, the direction average gives 1/(4π), and the two spin derivatives give a factorial ratio. The independent zero-angle variance is positive by the sign of the first harmonic.

## Revision · 2027-01-01 06:45:09 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17377#issuecomment-8271568003)

Integrated the sheets and evaluated the full angular projection, with harmonic-tail estimates from two Parseval identities. Reported three resolutions, the sampled acceleration range, cap and absence of the solenoidal correction.

Partial result for a plane-symmetric toy cosmology. The cold component supplies the critical density. The Newtonian branch and the three-dimensional QUMOND curl correction are absent.
