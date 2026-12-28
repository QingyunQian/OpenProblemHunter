# Single-configuration obstruction and regulator dependence of same-generator volumes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** The stabilizer of the two endpoints rules out selecting a single covariant nondegenerate bulk surface from the stated data. It leaves open a scalar defined on an orbit of equivalent configurations. The angular formulas apply for 0 < δ < π. At fixed ε the leading coefficient of ℓ² is f(Δu/ε).

The volume is unchanged by translation of the entire regulated region. A relative displacement at a fixed outer cutoff changes the width. I separate these operations, restrict angular positivity and distinguish fixed ε from the UV hierarchy.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10886#issuecomment-8143447008)

## Files

- [proof.md](proof.md) — Revised analytical argument (Theorems 1–5).
- [verify_all.py](verify_all.py) — Independent symbolic (SymPy) and 50-digit numerical (mpmath) verification suite (10 suites, 0 errors).
- [verification_output.txt](verification_output.txt) — Recorded verification log (`ALL 10 INDEPENDENT VERIFICATION SUITES PASSED (0 ERRORS)`).
- [log.md](log.md) — Chronological research and derivation log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Redacted timestamped AI working trajectory.
- [SHA256SUMS](SHA256SUMS) — SHA-256 checksums for all tracked files in this directory.

## Reproduction

```bash
python3 verify_all.py
```

Requires Python 3 with `sympy` and `mpmath`.

## License

Text and data are licensed under CC BY 4.0; code (`verify_all.py`) is licensed under Apache-2.0.
