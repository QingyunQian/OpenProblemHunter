# PC-5720 · Rate-window sensitivity and transient branch separation in tilted dysprosium ramps

**Partial result.** I withdraw the nonzero zero-rate plateau, persistent hold separation, Arrhenius barrier and linear-stability claims. The samples do not classify the transition order at zero rate.

I distinguish requested and observed comparison windows and give the recorded endpoints by noise level and angle.

## Rate dependence

Using the earlier four rounded widths at rates 0.03, 0.06, 0.12 and 0.25 in Bohr radii per ms, fit \(b+c r^p\) by ordinary least squares. For each angle the columns give b for three rates with p = 2/3, 1/2, then four rates in the same order.

|angle|three|three|four|four|
|---|---|---|---|---|
|0|0.202|−0.137|−0.101|−0.675|
|50|−0.812|−1.200|−0.741|−1.226|
|80|1.103|0.899|0.959|0.626|

At zero tilt a log fit through zero predicts 0.804, 1.193 and 1.770 with exponent 0.5695 for data 0.791, 1.231, 1.742. At 80 degrees even a zero-intercept power 0.236 describes the slow points closely. The negative fitted intercept at 50 degrees cautions against interpreting an extrapolated width. These model contrasts supply no sampling errors or rate-law selection.

## Holds

The [production record](trace/session_trajectory_redacted.jsonl) distinguishes commanded durations from the endpoints actually available for comparison. The latter are common recorded windows or the reported analysis maxima. They need not equal the last time reached by each individual trajectory.

|angle|scattering length in Bohr radii|noise in nK|command (ms)|reported endpoint (ms)|
|---:|---:|---:|---:|---:|
|0°|92.85|paired groups|160|100|
|0°|92.55|0|160|160|
|0°|92.55|30|160|98|
|0°|92.55|60|160|42|
|0°|92.55|100|160|130|
|50°|95.8|paired groups|140|140|
|80°|96.8|paired groups|140|102|

Search for the paired IN/OUT line at 100.0 ms, the Tnoise rows with Tmax, and the two t_max entries for 95.8 and 96.8 respectively. The distinct verifier settings 100 ms and 60 ms in quick mode do not supply any missing part of these runs. At 92.85 the six-versus-six modulation means differ by about 0.26 at 20 ms and 0.021 at 80 ms. At 100 ms the printed means 0.333 and 0.406 give a difference of about 0.073. The separation is time dependent. No extrapolation to 160 ms, equilibrium bimodality or common censoring time follows.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005720/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14217#issuecomment-8230729746) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7b4735c2dc2566685e170e80701dafe1134d5867/problems/atomic-molecular/PC-005720-tilted-dipolar-supersolid-hysteresis) · [Sources and checks](README.md)
