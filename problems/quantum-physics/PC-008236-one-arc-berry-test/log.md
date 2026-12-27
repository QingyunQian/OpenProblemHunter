# Work log for PC-8236

I used the nonsingular Dirichlet disk to resolve the restriction ambiguity, and averaged the global sign only after passing to a limiting Helmholtz law. Extremality then applies to a mixture of mode laws. A translation estimate controls pixel replacement without any fourth-moment assumption.

Run `python3 verify.py`. Six exact determinants check finite angular intensity interpolation. Fifty-seven comparisons use a Bessel series, plane-wave angular averages and a separate two-dimensional Gaussian integration. These are consistency tests and do not supply dynamical evidence for a particular billiard.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
