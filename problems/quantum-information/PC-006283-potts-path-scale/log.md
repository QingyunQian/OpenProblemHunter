# Work log for PC-6283

Check the normalization by the ribbon Euler formula. An entrywise-positive sampler in the original basis would miss physical negative couplings. Instead compare the moments of closed blocks, use the star with q leaves, and implement the two-direction sampler using rational upper bounds on local norms and positive resolvents.

Run `python3 verify.py` with NumPy. Examples at q=3,4,5 compare full block singular norms, sampling means and direct contractions. The trace argument and bit-complexity bounds in the proof cover arbitrary sizes.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
