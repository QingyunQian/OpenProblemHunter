# When an offset jet can power broad lines and why approaching the gas can suppress the response

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-12810](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12810) · full solution

I derive a covering criterion, a delayed response and an exterior upper bound for the jet-powered increment in a hydrogen recombination line. In the specified flare, 5% polar weight gives about 29.6% line contribution at Z/R=0.8 in linear response. A finite capacity of three disk fluxes in excess reduces it to 0.95%.

A near-side cap intercepts a brighter but narrower beam as the emitter approaches. The leading distance factors cancel in linear response. Saturation breaks the cancellation. Beyond 1.2 shell radii the excess ratio is below 1.58 × 10⁻⁶ for any covering distribution in the example.

A conditional physical prediction with prescribed ionizing spectrum, geometry and recombination response. It does not infer individual blazar parameters or model metal-line emissivities.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
