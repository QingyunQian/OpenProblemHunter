# Work log for PC-6940

Starting from the kernel-vector constraint, I used equality in Parseval at t=1 to restrict the signed support and the derivative to bound its first moment. Separate finite and analytic estimates certify a supporting line.

Run `python3 verify.py` without -O. All 15,438 nonreference frequencies for n=2 through 249 pass with exact integer and rational inequalities. Section 4 treats every n≥250 analytically.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
