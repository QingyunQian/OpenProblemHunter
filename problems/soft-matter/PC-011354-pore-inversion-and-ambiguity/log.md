# Research record for PC-11354

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

I checked the statement and the prior literature on confinement and thermodynamic path dependence. I distinguished the size of a region that must fit from the probability that a given molecule participates. A pilot integrated the two bulk covariance profiles at their common alpha time. I then derived a second transform for the missing weight, and replaced numerical integration in the example by polynomial integration with an exponential remainder bound.

* 2026-12-31T09:13:57Z to 2026-12-31T09:13:57Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T09:13:59Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011354/)

C. Alba-Simionesco, [Organic Glass-Forming Liquids and the Concept of Fragility](https://comptes-rendus.academie-sciences.fr/physique/item/10.5802/crphys.148.pdf), for the dependence on thermodynamic path and the indirect character of dynamical lengths. [Dynamics of small-molecule glass formers confined in nanopores](https://pubmed.ncbi.nlm.nih.gov/21428631/) illustrates changes in the relaxation spectrum and its dependence on the probe. The identifiability construction and the paired pore transforms below are proposed here.

[3] M. Arndt et al., [Length Scale of Cooperativity in the Dynamic Glass Transition](https://doi.org/10.1103/PhysRevLett.79.2077), Phys. Rev. Lett. 79, 2077 (1997), for the faster relaxation in lubricated nanopores.

## Scope

The checks in §5 are proposed diagnostics. I do not establish an attribution rule for real liquids, a wall correction or a thermodynamic-state correction. The model cannot explain faster-than-bulk measurements such as those on salol in lubricated pores.

## Revision following review

[Original session and changes](trace/session.md)

I withdraw the full-solution claim and now state the model restrictions at the start, including in the archive. Section 4 derives the integrated short-lag covariance formula, explains the simultaneous two-probe observation it requires, and states why one-point spectroscopy does not provide it. Sections 2 and 5 give the hazard bound and the salol limitation. The wall and state checks in §5 are proposed diagnostics without a sufficiency claim.
