# Selected redacted development record

16 December 2026, UTC. Commands are given with private paths removed.

| UTC | Step | Evidence |
|---|---|---|
| 16:51–16:55 | Read the [accepted proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1634) and searched its number and title. Compared the pointwise positivity available from finite-sector connectivity with the desired uniform normalization. | [Problem statement](https://github.com/Csusheu/bose-hubbard-revivals/blob/e74a05d8ac6a1680f7f08cfc2ab24877ac6eeb14/PROBLEM.md) |
| 16:55–16:58 | Bounded the occupied fraction using the uniform-orbital trial state and a nonvacuum penalty. Passed from occupied pairs to the measured exchange through parity-restricted local moves. | [Proof, sections 1–4](../proof.md) |
| 16:58–17:01 | Reduced the dynamical test to a finite mesh with a low and high energy-difference cutoff. Kept complete eigenspace projectors. | [Proof, section 5](../proof.md) |
| 17:01–17:03 | Wrote and ran `python3 -IS verify_all.py` and `python3 -OIS verify_all.py` on separate CPUs. | [Audit program](../verify_all.py) and [output](../verification_output.txt) |

This is a selected development record. The asymptotic sign remains open.
