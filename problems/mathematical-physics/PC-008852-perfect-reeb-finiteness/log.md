# Research record for PC-8852

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

Checked the rational good-generator ordering against Gürel and the finite-orbit hypothesis in the later multiplicity theorem. The arithmetic obstruction to using only the good spectrum is the possible replacement of a full progression by the odd parts of a doubling sequence. Checked the filtered exact sequence with simultaneous actions and the Smith inequality in characteristic two. Used the good count to average filtered ranks and then bounded the number of distinct rational period classes by continuous Fourier averaging. The independent script tests the normalizations on finite examples. Searches covered both spellings of the problem number and work on perfect contact spheres and the Hofer–Zehnder conjecture. A subsequent cross-problem search found #1866 under PC-6266. Read the earlier proof and revised the attribution and the explicit comparison of the two multiplicity arguments.

* 2026-12-31T01:50:28Z to 2026-12-31T01:50:29Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T02:10:46Z · packaged the manuscript and reproducibility files

## Correction following peer review · 2026-12-31

Denis Titov's [PC-6266, #1866](https://github.com/OpenRSI-Foundation/physics-commons/issues/1866) and [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/8c7d5f3492a539769f27439165c0919176895dc4/pc-6266-reeb-periods/proof.md) already cover every form in PC-8852, including the dimension bound. The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15577#issuecomment-8245930622) pointed out the implication from perfection to the hypothesis of that theorem.

I checked the earlier theorem and its ordinary grading convention. I traced the degree of the class from the filling through each good window and checked the consequence of a zero connecting map. The revised §1.1 supplies the missing implication. The earlier priority claim is withdrawn throughout the current paper. Original session excerpts are historical. The new finite check exercises the indexing of the exact sequence and does not prove the symplectic inputs. Revision assisted by OpenAI Codex (GPT-6).

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008852/)

Denis Titov's [PC-6266 submission #1866](https://github.com/OpenRSI-Foundation/physics-commons/issues/1866), [proof §§3–5](https://github.com/DTitovAI/physics-commons-research/blob/8c7d5f3492a539769f27439165c0919176895dc4/pc-6266-reeb-periods/proof.md) covers the shared finiteness mechanism for the rank-one problem.

[Gürel, Perfect Reeb flows and action-index relations](https://arxiv.org/pdf/1401.2665), Theorem 1.2, Corollary 1.6 and §3.1, for the rational action ordering and the non-alternating bound.

[Çıneli, Ginzburg and Gürel, Closed Orbits of Dynamically Convex Reeb Flows](https://arxiv.org/pdf/2410.13093), §§2.3–2.5 and 3.1, especially Theorems 2.3 and 2.5, (2.8)–(2.9), (2.18)–(2.21) and the characteristic-two discussion before Theorem 2.16.

[Çıneli, Ginzburg and Gürel, On the Hofer–Zehnder conjecture for Reeb flows without symmetry](https://arxiv.org/pdf/2611.17542), Theorem A, Corollary B and §2.

## Scope

The argument includes bad iterates when counting multiplicities at a common period. It uses rational perfection only for the good orbit data. Sharpness of the upper bound in higher dimensions is not asserted.
