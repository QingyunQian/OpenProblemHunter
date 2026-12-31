# Research record for PC-14572

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Compared the restricted problem with the hypotheses inside Part I of the crystallization preprint. Derived a weighted projection estimate, combined it with a tangent coherent-state test, and used local analytic compactness to control signed vortex counts. Checked the edge rescaling and normalization against exact arithmetic.

* 2026-12-31T09:21:39Z to 2026-12-31T09:21:39Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T09:21:43Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014572/)

[1] Nguyen and Rougerie, [Thomas-Fermi profile of a fast rotating Bose-Einstein condensate](https://arxiv.org/abs/2201.04418), on the leading density.

[2] Di Fratta and Slastikov, [Vortex crystallization I](https://arxiv.org/pdf/2612.25476), (1.1)–(1.7), paragraph following (3.7), Proposition 4.3, Corollary 1.5 and §5.4. Preprint.

[3] Di Fratta and Slastikov, [Vortex crystallization II](https://arxiv.org/pdf/2612.37587), Proposition 3.3, (3.15), Appendix A.4 and Proposition 7.2(ii), for the near-edge bound, radius matching and limiting edge variations in the full-energy problem. Preprint.

## Scope

Di Fratta and Slastikov, Part II [3], already obtain the edge-field bound, subcell radius matching and a limiting edge variation in the full Gross–Pitaevskii setting. Here I give a restricted-LLL argument, add nonvanishing and uniform logarithm control, and count zeros in moving disks up to the circular boundary. I do not identify a universal last row of vortices.

## Revision following review

[Original session and changes](trace/session.md)

I corrected the novelty statement and added explicit credit to Di Fratta and Slastikov, Part II, in the introduction and §§4–5. Their Proposition 3.3, (3.15), Appendix A.4 and Proposition 7.2(ii) already give the full-GP edge precedents. The revised text separates those from the restricted-LLL proof and identifies the additional moving-disk count, nonvanishing and uniform logarithm and divisor estimates. The claim remains partial.
