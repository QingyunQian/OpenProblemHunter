# Work log for PC-2105

Converting depolarizing noise to T-basis odds turns the extended enumerator into a probability polynomial. Its logarithmic derivative determines improvement. In the small-root regime the correction to a positive sum is bounded by the system size times the squared odds.

`python3 verify.py` uses rational arithmetic. The first crossing is in (0.34534, 0.34536) for p=5 and (0.24188, 0.24192) for p=29. The Bernstein signs verify the full intervals from zero to the lower endpoints. Both reproduce published thresholds.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
