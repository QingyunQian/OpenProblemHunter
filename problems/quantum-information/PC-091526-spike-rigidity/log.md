# Research record for PC-91526

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

2026-12-30 UTC. The 23:46 status sample showed no solution. At 23:55–23:56 I searched for “four qubit spike state stabilizer fourth moment lower bound E28 Hessian local” and checked both Ye manuscripts. The equal-modulus curve supplied the candidate. I checked a dense tangent matrix, then replaced it with a two-by-two polynomial calculation using permutation symmetry. The first estimate for the cubic remainder rounded the norm product up to 23 and failed the proposed check. Removing the identity, whose linear coefficient vanishes, gave the certified bound 22. See the exploratory and exact scripts and their outputs below. On 2026-12-31 around 00:00 UTC the GitHub search for both ID spellings returned proposal #15290.

* 2026-12-30T23:56:50Z to 2026-12-30T23:56:51Z UTC · [trial](trajectory/trial.txt)
* 2026-12-30T23:57:31Z to 2026-12-30T23:57:33Z UTC · [derive](trajectory/derive.txt)
* 2026-12-31T00:00:54Z to 2026-12-31T00:00:56Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T00:07:12Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091526/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15290)

[Ye, spike-family calculation](https://github.com/LingyeNBird/multi-qubit-mub-nonexistence/blob/main/paper/main.tex) · [Ye, unrestricted bound and open gap](https://github.com/LingyeNBird/four-qubit-contextuality-magic/blob/main/paper/main.tex) · [E28](https://openquantumproblems.com/p/E28)

## Scope

Any strict counterexample must have stabilizer rank at least three and squared fidelity below 2500/2501 with every minimizing spike in the indicated orbits. The global inequality on that remaining region is open.
