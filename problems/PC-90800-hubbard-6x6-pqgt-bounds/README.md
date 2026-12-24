# PC-90800: Complete Certified Resolution of the Doped 6×6 $`t`$-$`t'`$ Hubbard PQGT Bounds

This self-contained package completely resolves **all three questions (A, B, and C)** of Physics Commons problem **PC-90800** (issue `#4416`) for the periodic $6 \times 6$ Hubbard torus ($`M=36`$, $N=32$, $U=8$, $`t=1`$) at both $t' = 0$ and $t' = -1/5$.

## Certified Summary (Energies per Site)

| Quantity | $t' = 0$ | $t' = -1/5$ |
|---|---|---|
| $`p^*_{\mathrm{PQG}}/36`$ (unmodified baseline) | $`[-0.974950657,\; -0.974948482]`$ | $`[-0.959801153,\; -0.959799501]`$ |
| **A**: $`p^*_{\mathrm{PQGT}}/36`$ (unmodified `check.py`) | $`[-0.790319335,\; -0.790304445]`$ (width $`1.489\times 10^{-5}`$) | $`[-0.790903256,\; -0.790892489]`$ (width $`1.077\times 10^{-5}`$) |
| **B**: $`b \ge E_0/36`$ (dual-certified MPS) | $-0.695115981207448$ ($`D = 1536`$, width $`4.752\times 10^{-10}`$) | $-0.691755038667863$ ($`D = 3200`$, width $`1.840\times 10^{-9}`$) |
| **B**: $`b - a_{\mathrm{PQGT}} \le 0.10`$? | **$`0.095203354 \le 0.10`$ (Yes)** | **$`0.099148217 \le 0.10`$ (Yes)** |
| **C**: $`G(t') = (p^*_{\mathrm{PQGT}} - p^*_{\mathrm{PQG}})/36`$ | $`[+0.184629147,\; +0.184646212]`$ | $`[+0.168896245,\; +0.168908664]`$ |

Conclusion for **C**: **$`G(-1/5) < G(0)`$** proved rigorously (separation $`\ge 0.015720483`$).

## Reproducing All Checks

```bash
python3 -W error -B verify_all.py [--workers N]
```

This single script:
0. Verifies exact SHA-256 digests of the unmodified proposer baseline files (`sdp.py`, `check.py`, `check_upper.py`, `test_maps.py`, and both 6×6 PQG `.npz` certificates from `wjw12/openrsi-hubbard-2rdm-sdp-bounds@ce0de61f4802b8a126476f9f86c2db2a4699b95f`).
1. Runs proposer `test_maps.py`.
2. Runs `test_check_mps.py` (14 exact Fock-space, Slater cross-check, and adversarial rejection tests).
3. Compiles standalone BLAS-free `check_mps_interval.c` (`gcc -O2 -frounding-math -fno-fast-math -fopenmp`).
4. Unpacks both PQGT certificates, verifies canonical SHA-256 digests, and runs **unmodified** `check.py` on all four 6×6 SDP certificates.
5. Unpacks both stored 32-electron MPS wavefunctions (`t' = 0`: $D=1536$; `t' = -1/5`: $`D=3200`$), verifies SHA-256 digests, and certifies both with **both** `check_mps_upper.py` (pure Python + NumPy Higham `Fraction` bounds) and `check_mps_interval.c` (IEEE-754 hardware directed rounding + exact `__int128` Gershgorin certificate), asserting exact interval overlap.
6. Verifies Questions A, B, and C in exact `Fraction` arithmetic.

## File Map
- `proof.md` — Complete mathematical proof, including the Left-Canonical Spectral-Norm Contraction Theorem.
- `verify_all.py` — Master end-to-end verification script.
- `verification_output.txt` — Captured clean replay output.
- `log.md` — Chronological solve and verification log.
- `sdp.py`, `check.py`, `check_upper.py`, `test_maps.py` — Unmodified proposer files.
- `solve_fast.py`, `pack_pqgt_certs.py`, `unpack_pqgt_certs.py` — Accelerated SDP solver and compact lossless certificate packer/unpacker.
- `dmrg_u1u1.cpp`, `requant_umps.py` — Self-contained $`U(1)_\uparrow \times U(1)_\downarrow`$ 2-site DMRG generator and `.umps` re-quantizer.
- `check_mps_upper.py`, `check_mps_interval.c`, `test_check_mps.py` — Two independent certified MPS upper-bound checkers and test suite.
- `certificates/` — All PQG, packed PQGT, and compressed/chunked MPS certificates plus `packed_manifest.json` (every file `< 40 MB`).
- `trace/session_trajectory_redacted.jsonl` — Timestamped redacted AI session trajectory.
- `SHA256SUMS` — Integrity digests of all files in this directory.
