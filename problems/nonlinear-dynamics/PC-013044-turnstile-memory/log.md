# PC-13044 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 around 08:43–08:52 UTC. Checked local flux and finite-window frequency conventions. Used the smooth boundary-flat chaotic disk theorem to realize two distinct return histories with the same longitudinal dynamics. Verified their gate counts and passage distributions by finite enumeration.
- Tue Dec 29 08:52:28 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

The examples are conjugate to a direct product. The second action is invariant in product coordinates and the apparent coupling is removable. The sets A and B are chosen unions of disks, without invariant-manifold partial barriers. The construction leaves genuine longitudinal chaotic transport, irreducible coupling and resonance-channel turnstiles open.
