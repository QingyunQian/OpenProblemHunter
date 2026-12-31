# Research record for PC-14887

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

Compared the fixed-test result to the common-set quantifier. Derived the unit-period spectral filter, checked the momenta and displacement Jacobians, and used the two angular sheets independently. The final steps control the absolute tails before taking the diagonal set.

* 2026-12-31T06:55:56Z to 2026-12-31T06:56:05Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T07:09:53Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014887/)

[Humphries and Thorner, Theorem 2.4 and §5](https://arxiv.org/pdf/2403.14591) give the fixed smooth test context for Hecke forms. The estimates here are derived independently for joint Laplace eigenfunctions.

[Lindenstrauss and Venkatesh](https://arxiv.org/pdf/math/0503724) provide the spectral filtering motivation. [Kelmer](https://arxiv.org/pdf/0708.0296) gives background on joint quantum ergodicity in products of hyperbolic planes. The proof above uses the classical Moore ergodicity theorem and supplies its own microlocal domination and restriction argument.

[Hyperbolic spherical transform, §2.4](https://pure.manchester.ac.uk/ws/portalfiles/portal/60707267/qe_hyperbolic.pdf) · [Hilbert modular surfaces and cusps](https://people.clas.ufl.edu/jeremybooher/files/hilbert_modular_surfaces.pdf) · [Nonnenmacher, Sjöstrand and Zworski on semiclassical Fourier integral operators](https://math.berkeley.edu/~zworski/nsz1f.pdf).

## Scope

No Hecke assumption. The conclusion is simultaneous weak convergence of the signed or complex restrictions. No convergence in total variation is claimed. The symbolic checks concern auxiliary identities only. The analytical argument requires expert review.
