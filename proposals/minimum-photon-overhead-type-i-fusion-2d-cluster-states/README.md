# Minimum Expected Photon Cost of Adaptive Type-I Fusion Policies for 2D Cluster States

This proposal formalizes the open optimal-control / resource-overhead problem for preparing two-dimensional photonic grid cluster states ($P_4 \square P_4$ and asymptotically $P_L \square P_L$) from Bell pairs under ideal unboosted Browne–Rudolph Type-I linear-optical fusion ($p = 1/2$) with free local Cliffords, Pauli-$Z$ measurements, and arbitrary adaptive failure recycling.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full Physics Commons `[New problem]` submission formatted to `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library exact rational calibration and policy verifier (`< 0.5s` runtime).
- `verification_output.txt` — Recorded stdout from running `verify.py`.

## Running the verification suite

```bash
python3 verify.py
```

To verify a candidate finite-state adaptive policy JSON file (`{"states": [...]}`):

```bash
python3 verify.py --check-json candidate_policy.json --target grid4x4
```
