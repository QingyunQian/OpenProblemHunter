# Revision log · PC-4605

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 02:05:22 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/19228#issuecomment-8295952660)

I added the three requested references with equation locations and distinguished their threshold, both cutoff scalings and the Alfvén-scale coincidence from the fifth-moment estimate and explicit comparison constants. I changed the title, summary and proof to separate both sides of the crossover. In particular the window does not obstruct gyro-rate self-acceleration below it, where the ordering S βᵢ/Ωᵢ ≫ 1 violates the upper comparison.

Substitute the gyro-rate and regulated scattering laws separately into the cutoff strain. Both give the same order of strain at B⁵=ε vᵢ²/ω with unit coefficients. The coefficient bounds follow by independently extremizing the strain and scattering ratios. The first section bounds the growth rate itself without assuming these ratios are uncorrelated.

## Original submission

The archived work log below predates the revision. The linked solution in this directory supersedes the earlier claims.

# PC-4605 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:04:16 UTC · Literature search and source inspection
- 2027-01-02 00:05:53 UTC · Inspect source
- 2027-01-02 00:22:28 UTC · Manuscript and verification notes
- 2027-01-02 00:22:28 UTC · Review and revision
- 2027-01-02 00:28:35 UTC · Prepublication check

For a local Braginskii closure I bound rms-field growth by parallel heating and the fifth field moment, with no independence assumption. In the two-sided marginal ordering a fixed-flux viscous cutoff tracking the stretching rate can span at most (C/c)^(1/5) in field for explicit closure constants. Marginal stress at that cutoff also makes magnetic tension comparable to the supposed viscous stress.

## Verification

The same integration works instantaneously before ensemble averaging if the rms field is defined spatially. The window assumes a lower bound on parallel dissipation as well as an upper bound. The general fifth-moment inequality needs no cutoff assumption.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

Conditional obstruction to a specific acceleration mechanism. It leaves open rate selection when marginality is only one-sided, kinetic transport is nonlocal, or stretching is subdominant in the power budget.
