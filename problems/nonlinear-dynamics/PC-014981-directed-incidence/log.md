# PC-14981 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29, 05:58–06:01 UTC. Checked the original moderate equivalence definition and the recent numerical invariants for the tears configuration.
- Developed the basis and local passage tests. Checked the role of interior at marked points in both directions, including the need for joint neighborhoods whenever a marked point belongs to a label.
- Used finite directed cycles to check that windows preserve direction when global positive reachability becomes constant. The infinite reconstruction is proved in the accompanying text.
- Tue Dec 29 06:01:39 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).
