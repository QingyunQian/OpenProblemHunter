# PC-11398 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 18:20 UTC, read the archived official PC-11398 statement and the suggested crossing test. Consulted [Meiss](https://arxiv.org/pdf/1501.04364), [Firmbach et al., Sec. II and Sec. V](https://arxiv.org/pdf/2210.09863), and the [coupled rotor example](https://arxiv.org/pdf/2308.01162). Searched for resonance junctions, turnstile partitions and almost-invariant sets. The main comparison is with the nearly parallel channels in Sec. V.
- By 18:23, set up the finite-window bit tests and the coupled rotor check. The strictly infinite-time version has invariant labels when increments are bounded, hence cannot give the requested exchanges. The analytic uncoupled double-change benchmark was `(2a/pi)^2`. An initial remote run timed out at connection, before a numerical result.
- 18:25:46–47, ran `python3 verify.py` on a remote CPU with single-thread settings. Midpoint rule on 256² angles gave a direct arm transfer 4.079915711e-7 at T=1, within the analytic bounds 1.95284734569e-7 and 6.15284734569e-7. At T=12 seed 11398 located all 16 transitions after 21,097 draws. The interval recheck passed with 32 decimal working digits for each decimal center enlarged by 1e-7 per coordinate. Example for 1 → 2 in q1,q2,p1,p2 order: (0.890840985, 0.549246851, 0.047952179, 0.054079981).
- The upper bounds select widths by averaging over admissible choices. They concern total changes of resonance membership. The numerical example uses prescribed widths and tests geometry and transport, independently of this selection guarantee.

## Revision · 2026-12-30

Repeated the numerical checks on remote CPU. A joint finite-window partition counts ordered transfers at a resonance junction and supplies all sixteen coupled-map label pairs by interval checks. The small exchange estimate is kinematic. In the reviewer's uncoupled example the same orbit changes sides 20,000 times in 200,000 steps for each of T = 12, 110 and 510. Persistent dynamical barriers remain open.
