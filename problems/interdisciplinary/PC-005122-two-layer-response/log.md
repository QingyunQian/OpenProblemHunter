# PC-5122 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 08:07–08:23 UTC. Read recent indicator and energy-budget sources, inspected the pinned annual forcing and temperature series and the dated ocean inventory rows. Converted the two inventory increments to global-area fluxes.
* 2026-12-29 08:47–08:49 UTC. Ran a preliminary midpoint-temperature screen on a remote CPU. Its finer grid admitted 872 histories. Replaced midpoint temperatures by exact annual integrals to match the requested averaging.
* 2026-12-29 08:54–08:55 UTC. Reran the two resolutions and endpoint matrix-exponential checks with exact window integration. The final finer grid admitted 867 histories and yielded the 1.1466–2.2860 K central-forcing envelope.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.

## Revision · 2026-12-30

Checked the published 2016–2025 interval in the IGCC 2025 article. Replaced the narrow screen with a wider sensitivity budget and repeated both historical grids on a remote CPU. Checked extrema against an independent matrix exponential at six pattern budgets for each forcing model. The original 867-history screen remains only for comparison. A ±0.225 K historical temperature budget covering the IGCC 2016–2025 range plus an internal-variability allowance retains 3,023 two-layer histories against three temperature and two heat-uptake constraints. At central doubled forcing, TCR spans 1.13–2.46 K with fixed damping, 1.04–3.01 K for |d| ≤ 0.30 and 0.99–3.54 K for |d| ≤ 0.50 W m⁻² K⁻¹. A comparison principle gives the envelope for any intermediate pattern budget. With |d| ≤ 0.30, co-moving forcing ranks give 1.17–2.74 K and independent forcing uncertainty gives 0.92–3.37 K.
