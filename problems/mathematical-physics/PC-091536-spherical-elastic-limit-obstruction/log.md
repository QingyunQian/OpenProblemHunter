# Research record for PC-91536

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

The searches located the twist-knot energy window and the available strong compactness theorem. The geometry file records the radial variation and the issue of a possible accumulation of switches. The proof uses a closed set of common first jets in a two-graph chart to resolve that issue. It then reassembles circular arcs by tangent and curvature. The small symbolic checks test the signs at joints and the strict gap used in the contradiction.

* 2026-12-31T05:37:07Z to 2026-12-31T05:37:07Z UTC · [geometry](trajectory/geometry.txt)
* 2026-12-31T05:37:58Z to 2026-12-31T05:38:00Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T05:41:14Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091536/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15271)

[1] H. Gerlach, P. Reiter and H. von der Mosel, [The elastic trefoil is the twice covered circle](https://arxiv.org/pdf/1510.06171), Conjecture 1.3, existence and Theorem 6.3.

[2] T. Miura, [The elastic figure-eight knot is not planar](https://arxiv.org/pdf/2610.32320v2), Theorems 1.2–1.4, Appendix A, Theorem B.2. This is the December revision.

[3] P. Reiter and H. von der Mosel, [Elastic knots: compactness, contact, and variational structure](https://arxiv.org/pdf/2610.26823), Theorem 1.1 and the related planar Theorem 12.1.

[4] T. Miura, [Li–Yau type inequality for curves in any codimension](https://arxiv.org/pdf/2102.06597), Theorem 1.1.

[5] [Figure Eight Knot, MathWorld](https://mathworld.wolfram.com/FigureEightKnot.html), prime knot notation. The twist-knot convention and the class $4_1$ are also described in [2, §1.2].

## Scope

I use the energy comparison and nonplanarity from Miura and the strong compactness theorem of Reiter and von der Mosel. The proof treats actual limits of global penalized minimizers. It does not assume isolated contacts or determine the spatial shape.
