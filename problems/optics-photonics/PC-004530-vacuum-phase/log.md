# Research log for PC-4530

## Public research record

2026-12-28 UTC

- 10:27–10:29. Read PC-004530, the indexed forward scattering results and the Green-function phase convention. A collection of independent dipolar scatterers would leave the accumulated multiple-scattering error uncontrolled. Switched to explicit annuli with transverse response and an adjoint work bound.
- 10:29:09. Standard-library remote single-thread Python 3 run exited 0. Excerpts from `python3 verify.py` follow.

      annuli each side 199 sampled majorant 2.53119516
      K integral 0.9252765113614658 exact 0.9252754126021273
      delta 0.001 phase coefficient 0.926156918 loss/delta 1.01696292
      delta 0.0001 phase coefficient 0.925364202 loss/delta 1.01154287
      inverse loss weight integral 4.442882938158366

- Checked positive-real response samples, geometric majorants and a radial slice of the first-term integral. The script does not simulate a huge array or replace the analytic bound on the exact scattered field. Consulted the boundary uniqueness statement for the zero-loss endpoint.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

Only axial length is bounded by the question. Transverse size, static susceptibility and response time grow without bound in the sequence. The phase is unwrapped.
