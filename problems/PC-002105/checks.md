# Independent checks and limitations

`python3 verify.py` uses rational arithmetic. The first crossing is in (0.34534, 0.34536) for p=5 and (0.24188, 0.24192) for p=29. The Bernstein signs verify the full intervals from zero to the lower endpoints. Both reproduce published thresholds.

The unconditional guarantee decays exponentially. I do not establish the existence of an infinite subsequence with a uniform floor or monotone thresholds.
