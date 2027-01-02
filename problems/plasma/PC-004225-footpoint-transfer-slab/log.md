# PC-4225 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:44:25 UTC · Literature search and source inspection
- 2027-01-02 00:48:47 UTC · Inspect source
- 2027-01-02 00:49:32 UTC · Literature search and source inspection
- 2027-01-02 00:50:44 UTC · Remote CPU check · echo.py
- 2027-01-02 00:50:53 UTC · Output · python3 echo.py
- 2027-01-02 00:51:41 UTC · Manuscript and verification notes
- 2027-01-02 00:53:50 UTC · Prepublication check

The length is set by a first crossing of the transmitted temporal covariance in travel-time coordinates. A closed multiple-reflection law predicts both shortening and lengthening. For a 60 s footpoint time and 100 s round trip, signed returns of −0.6, zero and +0.6 give 37.29, 60 and 214.50 s respectively. The same crossing predicts a spatial length and spacecraft lag farther out, with an explicit correction for outward wave propagation.

## Verification

Run python3 echo.py with SciPy. A piecewise search with geometric tail summation and an interior extremum check is compared with a direct 1001-term sum for seven cases. A separate 2048-point scan checks for earlier dips. The no-return case gives the driver time exactly.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 echo.py`.

Model prediction for an isolated outward slab and independently specified atmospheric transfer, with numerical examples, not a fit to a solar encounter. The quasi-2D part must be separated. Evolution by cascade or new reflected power in the wind can falsify the passive-transport prediction.
