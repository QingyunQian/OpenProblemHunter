# Research session excerpts for PC-2460

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

A rotation charge can be evaluated in three directions even without knowing the axis. Horizon regularity and the affine buffer data remove the stationary harmonic ambiguity. The outer field then transports the axes, allowing a coefficient comparison against the two-body spin Hamiltonian over fixed numbers of orbits.

## Contributing session

2027-01-01 UTC.
00:00 Read the complete expert problem in shard 123. Searched all issue states using both ID formats. No matching proposal was found.
00:01 Compared 1708.07325, 2608.12211, 1502.01747 and the matched precessing metric in 1608.01033. Examined the regular Cook–Scheel chart and Kidder's leading spin equations. Wrote a first construction for a horizon rotation charge and independent spin transport in the buffer.
00:01–00:03 Extended the first construction into a matched comparison. Resolved the decaying harmonic-coordinate freedom by a horizon-flux argument. Compared the surface and buffer charges and the two leading spin transport equations. Checked the sign of the moving potential term, the test-body limit 3/2, the spin-squared norm, the transverse twice-orbital harmonic, and the error accumulated on bounded numbers of orbits. Saved the manuscript. The test is analytic throughout.

## Earlier working manuscript

# Horizon diagnostic for the overlap region

Use horizon-regular rest-frame harmonic Cartesian coordinates on the inner Kerr metric, calibrated by the leading affine data from the PN mass centre and a nonrotating triad. Map the horizon to the unit sphere by $n=X/|X|$. Lift $e_A\times n$ back to the cut. The axial charge coincides with Kerr angular momentum, the transverse two vanish by covariance. A subsequent boost and rescaling convert the vector to PN coordinate spin. Over an orbit the external-curvature torque scales as $v^3$ in spin units, whereas the frame holonomy scales as $v^2$. The test should compare the full orbital phase dependence separately from the net drift. To make the orientation unambiguous, boundary conditions have to remove the stationary decaying solutions of the harmonic map and free gauge waves.


## Recorded events in the coordinating session

**2027-01-01 00:03:58 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/123.json and the proposed manuscript.

**2027-01-01 00:03:59 UTC** · Prior submissions

    GitHub issue search in all states for PC-2460 and PC-002460. Results by number: 6903.

**2027-01-01 00:03:59 UTC** · Literature search

    post Newtonian spin precession coordinate rotation extraction field numerical relativity spin binaries

**2027-01-01 00:04:51 UTC** · Manuscript review

    The axial field is exactly the rotational Killing field of the frozen cut. Integration of the momentum constraint fixes the normalization, while axial covariance eliminates the other charges. The antisymmetric connection contribution gives the moving-source coefficient −2 in the relative orbital formula. Transforming the norm cancels both boost terms and the scalar potential. A spin along the initial separation has a transverse residual proportional to sin(2f) before correcting the boost. This tests instantaneous direction independently of accumulated rotation.

## Revision · 2027-01-01 06:22:49 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17264#issuecomment-8271255385)

Made the chart, slicing and triad input assumptions explicit and identified the common-metric comparison as an internal check.

Conditional analytic coordinate map for horizon data already supplied in the matched comoving harmonic chart. Reconstruction from a simulation gauge and an independent numerical test remain open.
