# PC-12425 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 04:16–04:18 UTC. Read the official statement and searched for three-particle finite-volume conditions, crossed nucleon exchange and left-hand-cut approaches. Checked Section 4 and Appendix B of Hansen, Romero-López and Sharpe. Their Figure 2 identifies the required four-body intermediate state. Distinguished it from a cut in particle–bound-state scattering.
* 04:18–04:20 UTC. Examined the time-ordered cut decomposition, vacuum dressing and the massive scattering limit. Obtained the two crossed denominators and selected a real box mode giving pair invariant 17.25, between the angular branch points.
* 04:20:56 UTC. Ran the verifier with SymPy and NumPy on a remote CPU. The direct cubic transition calculation gave -0.0005260333729. The symbolic endpoints, determinant, reduced roots, projected inverse and transition equation passed.
* 04:21–04:22 UTC. Wrote the inverse and energy-filtered scattering map, including the higher-threshold condition for replacing kernel sums and the need for explicit lower channels. The finite check is a collinear section, without a physical spectrum fit.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.
