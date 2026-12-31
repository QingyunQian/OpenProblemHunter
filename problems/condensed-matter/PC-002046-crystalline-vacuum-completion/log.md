# Research record for PC-2046

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Compared the fixed-point exception with the known relative generalized-homology formulation. Established product-vacuum corrections, a relative gap bound and interior decay using local resets. Checked finite projection identities and an allowed fixed-point character. Restricted the claim to the state-to-Hamiltonian reduction.

* 2026-12-31T07:29:23Z to 2026-12-31T07:29:23Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T07:29:39Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002046/)

[1] Thorngren and Else, [Gauging Spatial Symmetries and the Classification of Topological Crystalline Phases](https://arxiv.org/abs/1612.00846), §IX, on the boundary question and the fixed-point obstruction to an overly simple criterion.

[2] Shiozaki, Xiong and Gomi, [Generalized homology and Atiyah-Hirzebruch spectral sequence in crystalline symmetry protected topological phenomena](https://arxiv.org/abs/1810.00801), §3.1.1. Their connecting homomorphism already gives the criterion within generalized homology. See also [Crystalline Equivalence Principle for Anomalies](https://arxiv.org/abs/2611.15857).

[3] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic Equivalence within Gapped Phases of Quantum Lattice Systems](https://arxiv.org/abs/1102.0842), especially §5. This supplies the locality and restriction estimates for ordinary smooth gapped spectral flows.

## Scope

Assume uniformly local preparation after forgetting the protecting symmetry and allow rapidly decaying interactions. Exact bounded-depth data with exact agreement outside a boundary collar give finite-range terms. The result does not decide whether the required state exists for a given crystalline phase and boundary geometry.

## Revision following review

[Original session and changes](trace/session.md)

Thank you for pointing out the distinction between state existence and an evaluable bulk criterion. I withdraw the full-solution claim. With ψ = U V o, (1) assumes the existence of a symmetric SRE state agreeing with the interior. Sections 1–2 now name that assumption explicitly. The partial result in §§3–5 is the construction of a uniformly gapped symmetric boundary parent from a witness, together with the interior estimate for arbitrary boundary modifications of the canonical positive bulk representative. Section 6 retains only an allowed fixed-point character example. No case of obstruction and no decision test from the bulk and geometry are claimed.
