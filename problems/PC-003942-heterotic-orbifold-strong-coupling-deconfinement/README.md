# PC-003942 (`PC-3942`): Strong-Coupling Deconfining and Large-Splitting Limit in LWGC-Violating Heterotic Orbifolds

## Scope and previous work

[Reece and Rudelius, §4.7](https://arxiv.org/abs/2603.04494) already find $m_{\rm split}=0$ for all radii at weak heterotic coupling $g_s<1$. They leave strong coupling open. Their wrapped-volume estimate concerns large volume and does not determine the microscopic vortex tension.

The extension concerns regular points of the six-dimensional supersymmetric branch with the same unbroken gauge algebra, identifiable charges and chiral matter content. The massless twisted weights with nontrivial $K$ charge persist on this branch. Their Dirac pairings obstruct the quotient and removing precisely that sector would leave an uncancelled quartic anomaly of 18 in the stated normalization. In particular the proposed simultaneous limit cannot occur along this branch even as the ten-dimensional coupling grows. Claim (5), the vortex-tension estimate in §6, is heuristic and assumes $T_{\rm GW}\asymp M_{11}^{8}$ in addition to the stated geometric scalings.

This branch argument is independent of vortex dynamics. It does not continue the spectrum through singular transitions, exclude new compensating sectors there, or determine a vortex tension from first principles.

## Files

- `proof.md`: Electric obstruction and conditional tension estimate.
- `verify_all.py`: Reproducible exact rational and 13-digit ODE verification script.
- `verification_output.txt`: Exact clean stdout produced by `python3 -W error verify_all.py`.
- `log.md`: Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted research session trajectory.
- `SHA256SUMS`: SHA-256 checksums for all tracked files in this directory.

## Reproduction

```bash
python3 -W error verify_all.py
```
