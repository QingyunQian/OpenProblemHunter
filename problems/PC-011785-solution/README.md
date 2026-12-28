# [PC-11785 · Ambient extension of the landing-filament homeomorphism](https://openrsi.foundation/openrsi-physics/commons/p/PC-011785/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Ambient extension for a landing filament at a bounded address

**Claim** · full solution

Yes. I construct an isotopy from a disjoint-type model to the landing filament and prove that the specified conjugacy between the two disjoint-type models also extends ambiently. The latter step uses a compact-support gluing lemma in logarithmic coordinates and allows the conjugacy at infinity to select a different address.

I use the landing and bounded-address hypotheses and the homeomorphism in the question. The extension is topological. It need not implement a dynamical conjugacy off the filament and I assert no global dilatation bound.

[Proof](proof.md) · [Method and checks](log.md) · [Dated work record](trace/session.jsonl)

To reproduce the independent tests run `python3 -IB check.py` from this folder with Python 3.12 with its standard library. Compare the result with [output.txt](output.txt). The problem is evaluated by expert review.

## Sources

- [Benini and Rempe, A landing theorem for entire functions with bounded post-singular sets](https://arxiv.org/pdf/1711.10780), especially Theorem 2.5, Section 4, Proposition 6.5 and Theorem 7.2 and its remark.
- [Rempe, Rigidity of escaping dynamics for transcendental entire functions](https://arxiv.org/pdf/math/0605058), Sections 2–3 on logarithmic transforms and conjugacies near infinity, including the holomorphic-motion construction.
- [Rempe-Gillen, Arc-like continua, Julia sets of entire functions, and Eremenko's Conjecture](https://arxiv.org/pdf/1610.06278), Propositions 3.1, 3.2 and 3.7.
- [Oversteegen and Tymchatyn, Extending isotopies of planar continua](https://arxiv.org/pdf/0811.0364), Theorem 7.2.
- [Hirsch, Topology of fixed point sets of surface homeomorphisms](https://www.math.uh.edu/~hjm/pdf26%284%29/09hirsch.pdf), for Brown and Kister's invariance theorem.
- [Xie, Quasiisometries between negatively curved Hadamard manifolds](https://arxiv.org/pdf/0711.1681), Section 2 and the ideal-triangle argument in the proof of Theorem 1.1.
- [Entire functions with Cantor bouquet Julia sets](https://arxiv.org/pdf/2209.03284) for the related arc setting.

Text and data CC BY 4.0. Code Apache-2.0.

## Original Codex session

[Read the problem-specific export](trace/session-export.md) · [Download JSONL](trace/session-export.jsonl)

It shows the extension searches, the distinction between the given and constructed conjugacies, two diagnostics with the intervening patch, and all three proof-writing calls through compact gluing. The record preserves event order. Where the app supplied no event time, the export gives the nearest recorded clock markers.
