# Work log for PC-11810

I compared the monomial requirement with the stronger group condition. I decomposed the reference diagonal by orbit projectors, checked integrality by Parseval, and used least common multiples because orbit sizes need not be assumed equal. The remaining cyclic case led to a relative phase test.

* A one-block class has weight one, and the identity is its sole element fixing every coordinate in permutation. A coordinate class has weight $d$ on every singleton. Both agree with Parseval.
* For $d=10$ the alternative of orbit denominators dividing two in one class and five in another contributes at most $1+4=5$ diagonal dimensions. Nine are required.
* Squarefreeness matters. At $d=4$ two weights equal to two from different classes can have integral intersection one, invalidating the coprimality step.
* In the phase test a product of fields can have zero divisors. Componentwise Frobenius is what makes the deduction valid. For $p=7$ the powers of two cycle through $1,2,4$, so the extra test makes no claim there.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10738#issuecomment-8138234374). The orbit and Parseval argument gives a structural equivalence without a global group law. The dimension-ten corollary uses an external computer-assisted theorem. General nonsquarefree dimensions remain open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
