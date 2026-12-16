# PC-002370 • Photon–graviton positivity in a reflecting strip

Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2370) · [Solution and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/1342) · [Proof](proof.md)

The single-mode construction gives a crossing-compatible positive kernel and leading tree-level coefficients in the gapped strip. The bounds in (4a), (4b) and (5) retain additive residuals. They concern a projected moment at the matching scale. A numerical sign constraint on isolated Wilson coefficients requires additional EFT and boundary data.

| Single-mode packet at wall tolerance $10^{-6}$ | $Y_0\Lambda$ | Retained gravitational coefficient |
|---|---:|---:|
| Electric or dual magnetic | 40.1 | 39.23782 to 39.32029 |
| Dyonic | 375 | 97.41955 to 97.45349 |

These coefficients multiply $\Lambda^2/M_{\rm Pl}^2$. See §2.4 for the absolute heavy tensor-pole estimate and other residuals. Optimization is over the specified finite families. The separate two-mode candidates have numerical grid checks only.

## Reproduction

Run these two commands from this directory with Python 3 and assertions enabled.

```sh
python3 -IS verify_all.py
python3 -IS kk_bound.py
```

Compare [six-stage output](verification_output.txt) and [KK bounds](kk_output.txt). Stages 5A–5B use 160-bit interval arithmetic with the corrected IBP scaling on 2,194 and 8,397 compact boxes. Stage 5C is a finite floating-point Cholesky check. The KK script uses rational inequalities and rounds upper bounds up. Timing and the last digits of floating-point diagnostics can vary.

The [work log](log.md) and [original redacted trajectory](trace/session_trajectory_redacted.jsonl) document the history. See the final log entry for the revision.
