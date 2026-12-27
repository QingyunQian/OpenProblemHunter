# Work log for PC-15262

After locating the first traceless site I retained only the part that can remain on the diagonal block. That loss is local even for entangled operator inputs. The reverse sweep gives a second endpoint test. Equality on a two-register swap operator checks sharpness.

Run `python3 verify.py`. Tests use exact rational arithmetic for five gates, widths one to three, interval order, the partial-swap eigenvalue and 100 block positivity comparisons. The measure-zero exception and every-width result follow analytically.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
