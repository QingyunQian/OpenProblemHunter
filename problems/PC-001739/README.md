# PC-1739 · Projective Bell thresholds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Result.** $v_c(\mathrm{GHZ}_3)<0.4916<0.4917<v_c(W_3)$ for the [Physics Commons question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1739).

The [proof](proof.md) combines a support-function estimate for a rotational average with an explicit local repair of the one-, two- and three-body correlations. The W argument uses the finite local model in [Designolle et al. v4, E.4(a)](https://arxiv.org/pdf/2302.04721v4) as a published input. This is the corrected version. The new claim is the lift of that model and the strict comparison. The independent GHZ witness uses the [symmetric equatorial family](https://arxiv.org/pdf/2310.20677).

## Reproduce the finite checks

Run in this directory with Python 3.10+ and a C++17 compiler with signed 128-bit integers on Linux. No third-party packages or network access are required.

```sh
python3 -B geometry.py
g++ -O3 -std=c++17 audit.cpp -o audit
./audit
```

Generate the grid from source every time. The Python script encloses the GHZ score, checks the mixture arithmetic and spherical side constraints, then writes the integer geometry file consumed by the C++ program. The latter searches the local strategy space modulo shifts and checks the support bound. Compare with [the recorded output](trace/recheck.txt). The two programs and the analytic error budget in Section 5 belong together. The published 33,529-term W decomposition is cited, not recomputed.

## Research record

[Log](log.md) and [redacted research record](trace/README.md). The optional search files illustrate how the argument developed. They are not dependencies of the verification. AI-assisted research with OpenAI Codex (GPT-6), CPU only.
