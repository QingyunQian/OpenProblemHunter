# PC-90420: Regularized Robustness of Magic of the Hadamard Magic State

Solution package for Physics Commons problem **PC-90420** (`OpenRSI-Foundation/physics-commons#3509`):
*"What is the exact regularized robustness of magic of the Hadamard magic state?"*

## Main Results

We tighten the rigorous asymptotic bracket on $`\mathcal{R}_{\mathrm{reg}}(H) = \lim_{n\to\infty} \mathcal{R}(H^{\otimes n})^{1/n}`$ on **both** ends, closing **$`90.51\%`$** of the prior 2017–2026 gap ($`10.53\times`$ reduction):

| Quantity | Prior Best (2017–2026) | This Work (Rigorous) |
|---|---|---|
| Universal lower bound on $`\mathcal{R}_{\mathrm{reg}}(H)`$ | $\frac{1+\sqrt{2}}{2} \approx 1.20710678$ (HC17) | **$`\frac{1+2\sqrt{2}}{3} \approx 1.2761423749`$** (Theorem 1) |
| Upper bound on $`\mathcal{R}_{\mathrm{reg}}(H)`$ | $`(r_{24}^H)^{1/24} \approx 1.28608558`$ (HG19) | **$`\alpha^* \approx 1.2836407269`$** (Theorem 2, exact limit of $`Q_n^H`$) |
| Rigorous bracket width | $0.078979$ | **$`0.007498`$** ($`10.53\times`$ narrower) |
| Exact $`k`$-body subpolytope limits ($`k = 2..8`$) | Empirical fit $1.2829 \pm 0.0017$ ($`k=2`$) | **$`\lim_{n\to\infty} (r_n^{(k)})^{1/n} = \alpha^*`$** (Theorems 2 & 3) |
| Exact $`\mathcal{R}(H^{\otimes 5}), \mathcal{R}(H^{\otimes 6})`$ | 5-digit floats (`3.68705`, `4.73894`) | **$`\frac{1075+1701\sqrt{2}}{944}`$**, **$`\frac{21804+26107\sqrt{2}}{12392}`$** (Theorem 4) |

Here $`\alpha^* = \sqrt{\frac{1 + 2a^* + 2(a^*)^2}{1 + \sqrt{2}\,a^* + (a^*)^2}} = 1.283640726946197978102576\dots`$, where $`a^* \approx 1.90348751082097361057`$ is the unique positive root of $9 a^6 - 32 a^4 - 8 = 0$ (Cardano radical $`(a^*)^2 = \frac{1}{27}(32 + \sqrt[3]{41516 + 756\sqrt{1137}} + \sqrt[3]{41516 - 756\sqrt{1137}})`$), and $`u = (\alpha^*)^2`$ satisfies $9 u^6 - 30 u^5 + 535 u^4 - 1156 u^3 + 535 u^2 - 30 u + 9 = 0$.

## Package Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proofs of Theorems 1–4.
- [`verify_all.py`](verify_all.py): Deterministic, zero-dependency Python 3 verification suite (exact arithmetic over $\mathbb{Q}$, $`\mathbb{Q}(\sqrt{2})`$, $`\mathbb{Q}(a^*)`$, and outward-rounded rational intervals; ~5 s).
- [Graph enumeration](cpp/graph.cpp) and [integer enclosures](graph_verify.py) certify all block sizes through eight. The previous seven-site floating-point screen is superseded. Its butterfly rounding estimate was incomplete. No floating-point assumption enters the replacement.
- [Exact data](data/certificates_data.json) for the Bell cost and the five- and six-site linear programs.
- [Algebraic checks](verification_output.txt), [graph checks](graph_output.txt), [original research log](log.md), [original trajectory](trace/session_trajectory_redacted.jsonl) and [revision checks](trace/revision.jsonl).

## Reproduction

Run both commands from this directory with Python 3 and a C++17 compiler supporting signed 128-bit integers (GCC on x86-64). The shell script uses bash and g++.

```bash
python3 -B -IS -W error verify_all.py
bash run_graph.sh
```

The first program covers the original algebraic checks. The second enumerates graph representatives, computes signed coefficients with exact butterflies and encloses the squared ratios using integers. Its last line for each size gives the size, number of distinct coefficient vectors, equality count, upward-rounded bound on the largest remaining squared ratio in billionths and a maximizing vector for the computed upper bounds.

The general theorem now concerns projected dictionary costs. It recovers physical costs for the full symmetric block families and takes the supremum over the affine chart, equivalently a maximum on the projective line. See [§4 of the proof](proof.md).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver
