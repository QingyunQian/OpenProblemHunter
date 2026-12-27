# Sources and reproducibility for PC-010279

## Scope and comparisons

* [Designolle et al., Phys. Rev. Research 5, 043059, corrected version, Appendix E.4](https://arxiv.org/pdf/2302.04721#page=16). Their 61-direction polyhedron construction certifies 0.463679 for the full projective distribution. The present result increases that lower bound to 0.475 using responses directly on the sphere.
* [Designolle, Vértesi and Pokutta, Phys. Rev. A 109, 022205, Table III](https://arxiv.org/pdf/2310.20677#page=7) give the 22-setting equatorial obstruction. [Physics Commons challenge #10815](https://github.com/OpenRSI-Foundation/physics-commons/issues/10815) highlighted this in the record, with an upper bound below 0.491428. Our work changes the lower side only.
* [Martinevski, P04 research summary, three-party planar section](https://math.a-martinevski.com/achievements.html?lang=en) reports a narrower planar interval using a square-wave model and a separate computer-assisted Bell witness. An equatorial upper bound also bounds the unrestricted threshold from above. An equatorial local model supplies no unrestricted lower bound on its own. We use neither numerical endpoint as a premise.
* [Branciard and Gisin, Phys. Rev. Lett. 107, 020401](https://arxiv.org/abs/1102.0330) is related background on harmonic simulation of equatorial GHZ correlations with communication. Here shared phases and local coin flips suffice for the stated noisy model. The harmonic cancellation argument is given in full.
* [Pullagurla, Zenodo, abstract item 3](https://doi.org/10.5281/zenodo.24885517) gives a lower bound for W and compares it to a GHZ upper bound. These are different sides of the two visibility problems.

## Exact check

A single remote CPU process running `python3 verify.py` printed

```
intervals 4096 upper bounds (ceilings in millionths) 998968 937566
mass upper (ceiling in millionths) 999202
pair, triple lower (floors in millionths) 475154 475274
PASS
```

The code bounds π by alternating sums in Machin's formula, then certifies the domain inequalities and total probability with rational interval estimates. Its interval bounds cover the continuum. The Fourier identity, countable mixture and marginal reconstruction are analytical arguments in the proof.

## AI assistance

OpenAI Codex assisted with literature comparison, design of the two biased branches, selection of the rational parameters, proof drafting, and development and execution of the interval verifier. No third-party numerical data or external computer-assisted theorem enters this lower bound.
