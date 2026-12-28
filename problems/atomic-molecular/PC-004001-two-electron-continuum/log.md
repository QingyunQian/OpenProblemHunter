# Research log for PC-4001

## Public research excerpts

Reviewed the helium prototype and the ionic energy table. The draft radial implementation was developed with Astra before the independent review. I checked the angular projection signs, factor of two from the exchanged dipole channel and pulse normalization. Re-ran all five meshes or controls with one remote NumPy process. Keeping the middle-sharing bin and the independent radius gates exposes a larger finite-time uncertainty than the change in the total projected yield alone.

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The demonstration is a two-active-electron, truncated angular model. The molecular extension is formulated but untested. Finite-time breakup projections have residual uncertainty.
