# Work log for PC-10477

A fourth moment for sign columns imposes both an integrality test on the dual and strong restrictions at short weights. I combined a polynomial bound on ternary subcodes with MacWilliams elimination. The decisive count uses five columns aligned on a fixed projection. The squared norm of the sum of their remaining 108 signs would be at least 108 by parity and at most 60 by unbiasedness. This supersedes the preliminary multiplicity bounds.

Run `python3 verify.py`. Rational elimination, a seven-degree Krawtchouk certificate, two projection-size checks, the 1,776-column cap and all 16 four-sign patterns passed on two independent CPU hosts. The checks verify finite arithmetic within the proof.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
