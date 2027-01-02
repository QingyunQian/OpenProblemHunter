# PC-91728 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:14:29 UTC · Literature search and source inspection
- 2027-01-02 00:16:02 UTC · Inspect source
- 2027-01-02 00:16:56 UTC · Remote CPU check · certificate.py
- 2027-01-02 00:18:12 UTC · Output · python3 certificate.py
- 2027-01-02 00:20:21 UTC · Comparison with the open submission
- 2027-01-02 00:20:21 UTC · Manuscript and verification notes
- 2027-01-02 00:20:30 UTC · Review and revision
- 2027-01-02 00:21:30 UTC · Prepublication check

For M=4 and 1/4 ≤ σ² ≤ 3 the multiplier is positive for every k≥1. Moreover the unnormalized numerators increase strictly from rank 48 on. This bridges down to 1/4 from the existing all-rank strong-noise range starting at 3. The verification uses only Python integers and a tail estimate.

## Verification

The 56 closed cells run from 1/4 to 3. The program checks 4,370 distinct (q,s) rows including the origin. Its floating expression is confined to failure diagnostics. The output records the four completed groups.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 certificate.py`.

Partial. In particular this does not close the interval (1/512,1/4) at four modes. Run certificate.py with assertions enabled. The finite check is part of the proof.
