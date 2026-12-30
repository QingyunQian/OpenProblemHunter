# PC-14441 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29, 05:44–05:46 UTC. Reviewed the distinction between an ordinary cusp and the precise symplectic model, and compared the local action literature with the global equivalence clause.
- Derived the weighted isotopy and the relative divergence equation. Used the earlier quotient descent method with the oriented partition and split the phase obstruction using angular logarithms.
- The initial symbolic zero test used syntactic equality. Expanding the polynomial before comparison resolved it. The completed checks cover local identities. Global descent and the smooth germ argument are proved separately.
- Tue Dec 29 05:46:45 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

A marked quotient, oriented partition and phase class reduce the comparison problem to isomorphism of that marked data. The gluing argument assumes a smooth scalar u inducing the partition and suitable local changes g at cusps. I have no independent test for the existence of u and g, or decision invariants for the remaining equivalence problem at focus-focus, hyperbolic, flap and pleat pieces. The general realization and classification questions remain open.
