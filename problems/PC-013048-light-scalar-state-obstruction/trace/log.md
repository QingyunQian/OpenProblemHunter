# PC-13048 · Research log

Selected public records of tool requests, returned excerpts and proof drafts. UTC on 22 December 2026. The timestamps before the first draft describe approximate windows. Unrelated queries, credentials and machine paths omitted. This file is not a full session export.

## 11:53–11:56 UTC | Separate two questions

Official contributions and a successful retry of the all-state issue search showed no matching PC-13048 answer. Read the light-field switch-off test in arXiv:2309.07092 and the correlator renormalization work 2312.17316. Searched “de Sitter S-matrix particle decay probability divergence large comoving momenta complementary series” and related work on decay. The specific issue is the validity of an interpretation as particle transitions after a local future subtraction.

Test case. Fix one incoming packet and scale the relative outgoing momenta together. Use the slowest Bessel asymptotic of the incoming leg. Select the field with largest decay dimension as incoming to make all the other fast terms integrable at the leading soft order. For a potential, Schwinger parameters separate one gamma function from a finite positive average. Check a convergent, power-divergent and resonant cubic with remote quadrature.

## 2026-12-22 12:00:08 UTC

Remote single-thread mpmath check, 50 decimal digits with a cutoff at 10^(-16). File check.py. Returned

```
nu 0.37 finite part 3.5488687457 error 3.405e-18
nu 0.8 finite part -3.3983466574 error 3.011e-11
nu 0.5 finite part -1.9954812913 error 3.142e-16
```

Checked that α+2ν_j is strictly positive for each outgoing leg, and separated joint homogeneity from hard degree to handle cancellations between different local counterterms. The result concerns first-order state vectors and regular probability expansions.
