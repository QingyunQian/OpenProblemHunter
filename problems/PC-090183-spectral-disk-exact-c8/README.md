# PC-90183: Exact Spectral-Disk Coefficient $c_8 = 9/4$, Improved Bounds for $n \in \{3,\dots,7\}$, and Single-Entry Contraction Barriers

Unconditional solution of dimension $n = 8$ ($c_8 = 9/4$ exact, settling $c_n = 4(n-2)^2/n^2$ for all $n \ge 8$), strict improvements over accepted submission `#2243` across dimensions $n = 4, 5, 6, 7, 8$, and an exact structural barrier proof that the single-entry contraction supremum strictly exceeds the diagonal lower bound $L_n$ for every $n \in \{3, 4, 5, 6, 7\}$.

## Files
- `proof.md`: Complete, self-contained mathematical proof of Theorems 1, 2, and 3.
- `verify_all.py`: Standalone Python verification suite (SymPy, NumPy, SciPy, exact `Fraction` arithmetic, and zero-floating-point outward-rounded integer-interval certification at $B = 2^{30}$).
- `verification_output.txt`: Full captured stdout of `python3 -I verify_all.py`.
- `log.md`: Chronological research log documenting discoveries, dead ends, and self-caught errors.
- `sources.md`: Verified primary sources directly opened during the investigation.
- `trace/session_trajectory_redacted.jsonl`: Redacted AI solver trajectory.
- `SHA256SUMS`: SHA-256 checksums of all package files.

## Reproduction
```bash
python3 -I verify_all.py
shasum -a 256 -c SHA256SUMS
```
