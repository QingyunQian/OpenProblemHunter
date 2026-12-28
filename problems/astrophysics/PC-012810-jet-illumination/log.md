# Research log for PC-12810

## Public research excerpts

Reviewed jet and broad-line variability examples. Defined the fraction relative to disk-only light before introducing finite capacity. An early grid comparison failed at Z/R=0.8 where the beam is narrow. Repeated with 20,000 and 160,000 nodes and checked the centered exact integral. See the numerical output for the capacity sweep, delay and threshold tests.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

A conditional physical prediction with prescribed ionizing spectrum, geometry and recombination response. It does not infer individual blazar parameters or model metal-line emissivities.
