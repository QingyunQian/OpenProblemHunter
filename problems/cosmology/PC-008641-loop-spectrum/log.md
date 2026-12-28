# Research log for PC-8641

## Public research excerpts

The question asks for an accuracy test over the fitted probability interval. I held the tension and the gauge reference fixed, varied the velocity and production rate together, and isolated the loop-size assumption in a second calculation. I compared independent heavy species with an encounter-loss model. The nearly constant F ratio suggested checking the latest birth time. Changing the harmonic cutoff exposed a few-percent sensitivity in the heavier populations. I then bounded the remaining harmonic sum by two power tails and repeated the shape test on a refined time grid.

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The leading small-p F-loop scaling and the relevance of heavy strings are established results. The contribution is the shape and accuracy test with controlled harmonic tails. The time and ODE integrations are numerical. Radiation scaling, the expansion history and the encounter law are assumptions. This is a model comparison without a PTA refit or calibration of microscopic junction rates.
