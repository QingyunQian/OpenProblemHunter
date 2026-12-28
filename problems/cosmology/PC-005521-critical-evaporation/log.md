# Research log for PC-5521

## Public research excerpts

Read the asteroid-window problem and related critical-collapse, stochastic and evaporation literature. Separated the rare-amplitude distribution from the horizon-entry width. Evaluated the normal survival functions in log form to avoid subtracting two numbers near one. The remote script checks normalization and the independent analytic first moment before computing the shifted evaporation and lensing responses, including width and critical-exponent variations.

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

A model calculation under stated observational assumptions, including an illustrative top-hat null lens survey. It is not a reanalysis of observed surveys. The known cubic evaporation tail is credited.
