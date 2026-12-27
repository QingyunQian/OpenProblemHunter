# Work log for PC-7697

The calculation uses the corrected star penalty. Local parity forbids the leading single-flip errors. A comparison on overlapping supports then converts the Gram estimate into a uniform lower spectral bound.

Run `python3 verify.py`. The exact enumeration covers 4,096 masks, including 64 allowed by the triangle parities, and checks the triangle flips and rational estimates. The lower estimate at 0.99 exceeds 0.829804. The proof supplies the transfer to arbitrary compatible sizes.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
