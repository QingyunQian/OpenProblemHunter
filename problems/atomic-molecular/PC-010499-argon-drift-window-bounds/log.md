# PC-10499 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:04:25 UTC · Literature search and source inspection
- 2027-01-02 00:43:21 UTC · Literature search and source inspection
- 2027-01-02 00:43:30 UTC · Remote CPU check · thresholds.py
- 2027-01-02 00:43:39 UTC · Output · python3 thresholds.py
- 2027-01-02 00:53:44 UTC · Inspect source
- 2027-01-02 00:53:45 UTC · Inspect source
- 2027-01-02 00:54:23 UTC · Check effective range parameterization
- 2027-01-02 00:54:40 UTC · Remote CPU check · thresholds.py
- 2027-01-02 00:54:50 UTC · Output · python3 thresholds.py
- 2027-01-02 00:55:41 UTC · Manuscript and verification notes
- 2027-01-02 01:01:21 UTC · Prepublication check

If the two reported constants represent traversal times in cold-target drift, the central values require a 2.05–3.90 eV harmonic mean below 0.945 Å². Even the most favorable one-error endpoints require below 1.930 Å². Holding just the three published low partial waves fixed gives a lower bound of 7.50 Å² for that same mean regardless of the higher waves. The sharp required maximum log-decline is 2.686 at central values.

## Verification

Run python3 thresholds.py with SciPy. The search solves the monotone scalar equations and checks back-substitution. Independent integrations in E and inverse square root of E check the transport averages. The phase is evaluated modulo π to avoid an arctangent branch error.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 thresholds.py`.

Conditional incompatibility for a specified drift observable. The published Doppler fits use time-dependent or time-averaged line information. Their quoted energy ranges need not be traversal windows. There is no joint raw-spectrum fit here and no attribution of experimental fault.
