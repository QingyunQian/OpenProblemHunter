# PC-5720 · Rate-window sensitivity and transient branch separation in tilted dysprosium ramps

**Partial result.** I withdraw the nonzero zero-rate plateau, persistent hold separation, Arrhenius barrier and linear-stability claims. The samples do not classify the transition order at zero rate.

The new audit exposes sensitivity to the rate window and exponent and distinguishes the production hold durations from the shorter tests.

## Rate dependence

Using the earlier four rounded widths at rates 0.03, 0.06, 0.12 and 0.25 in Bohr radii per ms, fit \(b+c r^p\) by ordinary least squares. For each angle the columns give b for three rates with p = 2/3, 1/2, then four rates in the same order.

|angle|three|three|four|four|
|---|---|---|---|---|
|0|0.202|−0.137|−0.101|−0.675|
|50|−0.812|−1.200|−0.741|−1.226|
|80|1.103|0.899|0.959|0.626|

At zero tilt a log fit through zero predicts 0.804, 1.193 and 1.770 with exponent 0.5695 for data 0.791, 1.231, 1.742. At 80 degrees even a zero-intercept power 0.236 describes the slow points closely. The negative fitted intercept at 50 degrees cautions against interpreting an extrapolated width. These model contrasts supply no sampling errors or rate-law selection.

## Holds

The [historical commands](trace/session_trajectory_redacted.jsonl) specify 160 ms for both zero-tilt production holds at 92.85 and 92.55, and 140 ms for the 50-degree hold at 95.8 and the 80-degree hold at 96.8. The separate verifier uses 100 ms (quick mode 60 ms) on its selected cases. At 92.85 the two groups of six have mean modulation 0.154 versus 0.414 at 20 ms, and only about 0.02 separation at 80 ms. The bimodality statistic drops from around 0.996 through 0.933, 0.80 and 0.79 to about 0.55 in the run record as flagged in review. The early contrast is not a plateau.

At 92.55 the rounded lifetimes 33.3, 26.4, 15.0 ms correspond to 30, 60, 100 nK. Neighboring differences of log lifetime divided by differences of reciprocal temperature give the two slopes reported above. The pooled 30.3 nK corresponds to just 1.01, 0.505 and 0.303 in units of temperature. Both thermal seeding and noise are changed. At zero noise both are switched off, so four nominal repetitions have one deterministic history. Persistence for that preparation is not a linearized stability test. A single dominant activated process is not identified.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005720/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14217#issuecomment-8210781245) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/96fe6bb09eef3e8fb6d1f6412d7e7aba522449c9/problems/atomic-molecular/PC-005720-tilted-dipolar-supersolid-hysteresis) · [Sources and checks](README.md)
