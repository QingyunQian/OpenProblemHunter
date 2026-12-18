# PC-8330 · Local commutators and spectral correlations

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

A calibrated finite-window test, a three-probe recovery of the return probability and a uniform obstruction for uncalibrated early curves. The same flat-row readout detects a circular-unitary spectral ramp from almost linear raw growth. The error analysis includes the spectral gain, saddle contamination and finite averaging. The examples permit long-range hopping within a single-excitation sector.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The checker independently takes constant terms of the circular ensemble density, verifies exact commutator inversion in 256 cases and tests several compression ranks. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
