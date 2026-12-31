# Research record for PC-5822

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Screened the free expert problems and read PC-5822. Looked up Jaming’s width estimate and Kovrizhkin’s polynomial version of Turán’s lemma. A common bounding box loses a distortion factor. Separating the narrow variables led to the interpolation residual in Section 3 and a union bound over a linear number of exceptional slices. Balanced the resulting two estimates.

* 2026-12-31T08:23:43Z to 2026-12-31T08:23:44Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T08:24:21Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005822/)

P. Jaming, [Nazarov’s uncertainty principles in higher dimension](https://arxiv.org/abs/math/0612367), for the volume-product and width bounds and the convex case. O. Kovrizhkin, [Some results related to the Logvinenko–Sereda theorem](https://arxiv.org/pdf/math/0012186), Lemma 3 and its proof, for the exponential polynomial inequality based on Nazarov’s Turán estimate. The multiple-band estimate for translates of comparable boxes is standard. The crossed-coordinate argument below is the proposed advance.

## Scope

For two equal-area perpendicular rectangles in two dimensions the sharp-power regime includes aspect ratios larger than a dimensional constant times $\sqrt V$. The uniform power is $2/3$. The argument treats cancellation between the two bands.
