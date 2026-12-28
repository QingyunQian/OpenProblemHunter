# Research log for PC-14989

## Public research excerpts

Checked the distinction between disconnected complement and a hidden boundary. The initial polygon script tests orientations and repeated indices only. I used properness, forward hull inclusion, and an interior Julia point to force escape, then bounded the winding of iterated finite-contact loops. The added access-graph reduction handles self-intersections. The remotely checked examples illustrate the topology. They cannot test transcendental dynamics.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The general non-locally-connected case remains open. The polygon examples illustrate winding conventions. The argument is analytic.
