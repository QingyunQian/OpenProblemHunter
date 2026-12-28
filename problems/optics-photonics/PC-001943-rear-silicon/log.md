# Research log for PC-1943

## Design and verification record

2026-12-28 UTC

- 10:31–10:35. Read the fixed-pitch target, the preprint assumptions and the indexed optical table. Specified a delayed nonlocal lossless termination retaining the first reciprocal star. Used the same surface kernel for the whole band. At 10:35:11 the first coating sweep returned 0.612591 absorption without a coating, failing the target. A 1.70 coating returned 0.8533989 and 1.89 gave 0.8625298. Used 1.70 for a finite return amplitude near the center and easy pole identification.
- 10:35:40. Added outgoing pole extraction with the correct evanescent branch off the real axis. Newton roots matched the numerical contour count. At 10:36:15 added an eightfold denser wavelength grid and a zero-extinction test.
- 10:36:40. Final single-thread remote NumPy run exited 0 with a fixed convention for phases near zero and a rear power check. Run `python3 verify.py`. Selected output follows.

      pole counts 1.7 0 [(8, 8), (7, 7), (7, 7), (8, 8), (7, 7), (8, 8), (8, 8)] width/spacing [0.61455941 0.71026176 0.76379093]
      lossless residual 4.161948101838222e-14
      lossless residual 2.3778735958223657e-14
      avg 11200 1.7 0.8517355 0.855062 0.8533988 0.7337726 1.163029

The check is for the specified Maxwell surface model. No claim of a fabricated sample or a local dielectric-only implementation is made.

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The target is met for a spatially dispersive ideal boundary. I have not established a local etched profile realizing it. The solar weighting and pole convention are explicit.
