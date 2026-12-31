# Research record for PC-1711

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Separated the sufficient loop-current condition from the independent response inputs. Used a spectral split for the composite flux bound and estimated the passive critical response including Hall mixing. On review, isolated the spinon polarization assumption and made explicit the direction of the implication from response to exclusion of the regular mixed-current criterion.

* 2026-12-31T07:33:05Z to 2026-12-31T07:33:06Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T07:33:09Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001711/)

[1] [Bipartite Fluctuations of Critical Fermi Surfaces](https://arxiv.org/abs/2404.04331), [Phys. Rev. X 15, 031035](https://doi.org/10.1103/dflw-rksw). See §§III–V, especially Eqs. (35)–(38), §VI and Apps. A, C, D and G. The fluctuation laws, loop-anomaly calculation for the liquid and the parton response framework are previous work.

[2] Else, Thorngren and Senthil, [Non-Fermi liquids as ersatz Fermi liquids](https://arxiv.org/abs/2007.07896), loop-group anomaly, filling constraints and fractionalized Fermi surfaces. The physical charge embedding in an infrared symmetry is essential.

[3] Senthil, [Theory of a continuous Mott transition in two dimensions](https://doi.org/10.1103/PhysRevB.78.045109), for the spinon and chargon critical theory.

## Scope

The fluctuation laws and parton framework are prior work [1]. The critical response estimates exclude the regular mixed-current criterion by contraposition. Its absence alone is insufficient to deduce an area law. The Mott polarization assumption is independent of the loop algebra. I leave the generalized-symmetry explanation and any impossibility theorem open.

## Revision following review

[Original session and changes](trace/session.md)

Thank you for identifying both gaps. I withdraw the full-solution claim. The revised submission is a partial result.

1. Sections 1 and 2 give a sufficient condition for L log L scaling. Section 3 derives (5)–(6) independently from Ioffe–Larkin composition, a passive fermionic response and the charged CFT current correlator at the two critical points. Those estimates imply Sρ(q) = o(|q|), which excludes the regular mixed loop-current realization by contraposition of (3). I do not infer the area law from the absence of (1). Section 4 distinguishes the area upper bound from the additional nonzero-annulus assumption for a matching lower bound.

2. Section 2 now explicitly assumes the spinon Mott representation ρ = ∇·P below the cutoff and bounded equal-time spectral weight of P. These assumptions already give the low-energy O(q²) bound by themselves. The high-energy part uses the density first moment. Neither input is attributed to the spinon loop symmetry. The distinct composite-liquid estimate uses the sourced Ward identity, the flux representation and the stated regularity bounds.

The requested symmetry-based derivation of both transitions, or a proof that it is impossible, remains open. The finite algebra checks are unchanged.
