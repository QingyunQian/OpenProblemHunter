# One-hole Curie increments on the 18- and 20-site tori

At $\beta t=5$, the physical 20-site system reaches the free-spin increment at an exchange between **0.316840 and 0.316939** in units of the hopping. On 18 sites, the physical and reversed-hopping increments coincide between **0.3652587890625 and 0.36529541015625**. Each crossing is unique on the requested interval under the numerical assumptions below.

## Answer to [PC-90347](https://github.com/OpenRSI-Foundation/physics-commons/issues/3236)

We cover all three required items. We use the physical and half-filled 18-site traces of [Yu and Qian, #3620](https://github.com/OpenRSI-Foundation/physics-commons/issues/3620). We compute the missing 18-site reversed-hopping grid, the 20-site physical and half-filled traces, both sign intervals and continuous uniqueness tests. The optional 20-site reversed model and 26-site torus are outside this submission.

| Observable | Grid sign changes | Sign bracket in $J$ | Value at left and right, in units of $10^{-6}$ |
|---|---:|---|---|
| $\Delta_{18}-1/4$ | 0 | Negative on $[0.30,1.00]$ by #3620 | — |
| $\Delta_{20}-1/4$ | 1 | $[0.316840,0.316939]$ | $28.187439\pm0.262$, $-5.325996\pm0.262$ |
| $K_{18}=\Delta_{18}-\Delta^{\rm mod}_{18}$ | 1 | $[0.3652587890625,0.36529541015625]$ | $8.595187\pm3.90941$, $-6.996029\pm3.90907$ |

The size dependence is nonmonotone on these tori. The physical crossing falls from about 0.453513 at 16 sites ([proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3236)) to between 0.2646960 and 0.2646985 at 18 sites (#3620), then rises at 20 sites. The sign reversal of $K$ moves down from the 16-site bracket $(0.5,0.6)$ to below 0.37 at 18 sites. These comparisons are for the specified finite clusters only.

## Numerical evidence

We use all energy levels in the relevant symmetry sectors. [The derivation](derivation.md) propagates eigenpair residuals and loss of orthogonality to errors in the thermal ratios under explicit assumptions on floating-point arithmetic and library kernels. This is the residual-based option in the question. We do not claim validation of every individual rounding operation.

For the 18-site crossing we use positive moment bounds on the individual sector weights. For the 20-site crossing we directly compute both endpoints. To prove uniqueness on the continuous interval, we combine signs of products of positive traces with a derivative bound in the remaining 38 small intervals at 20 sites. The argument uses [Stahl's proof of the BMV conjecture](https://arxiv.org/abs/1107.4875). The exact rational tests take the numerical weight bounds as inputs.

We reproduce the 12 supplied small-system values within $10^{-9}$. Six separate checks using integer walks in real space agree with high-spin trace ratios to relative error below $1.1\times10^{-14}$. The independent checks cover selected sectors only.

## Grid at hopping amplitude 1

Each entry gives the central value and its absolute error. The maximum grid error is below $3\times10^{-7}$. The sign test for $K$ uses the sum of the two grid errors.

| $J$ | $\Delta_{18}$ | $\Delta^{\rm mod}_{18}$ | $\Delta_{20}$ |
|---:|---:|---:|---:|
| 0.30 | 0.232699697533 ± 0.000000257 | 0.198838415864 ± 0.000000192 | 0.255863533881 ± 0.000000294 |
| 0.35 | 0.217800669383 ± 0.000000238 | 0.210936071703 ± 0.000000168 | 0.238748027168 ± 0.000000245 |
| 0.40 | 0.204879075728 ± 0.000000216 | 0.217783895880 ± 0.000000147 | 0.220873938502 ± 0.000000225 |
| 0.45 | 0.192985410783 ± 0.000000194 | 0.218254477749 ± 0.000000130 | 0.203597368180 ± 0.000000205 |
| 0.50 | 0.183075786891 ± 0.000000173 | 0.214726452576 ± 0.000000115 | 0.188959788804 ± 0.000000185 |
| 0.55 | 0.175618712627 ± 0.000000153 | 0.209428970817 ± 0.000000102 | 0.177701484572 ± 0.000000167 |
| 0.60 | 0.170559061129 ± 0.000000136 | 0.203825900253 ± 0.000000091 | 0.169683135914 ± 0.000000150 |
| 0.65 | 0.167602341717 ± 0.000000121 | 0.198757610595 ± 0.000000081 | 0.164430761471 ± 0.000000135 |
| 0.70 | 0.166396783078 ± 0.000000107 | 0.194654269858 ± 0.000000073 | 0.161422700859 ± 0.000000122 |
| 0.75 | 0.166612248484 ± 0.000000095 | 0.191691995551 ± 0.000000065 | 0.160198287080 ± 0.000000110 |
| 0.80 | 0.167963601567 ± 0.000000084 | 0.189892946607 ± 0.000000058 | 0.160382057420 ± 0.000000099 |
| 0.85 | 0.170210613008 ± 0.000000074 | 0.189188119255 ± 0.000000052 | 0.161675552533 ± 0.000000090 |
| 0.90 | 0.173150672166 ± 0.000000066 | 0.189457404180 ± 0.000000046 | 0.163840564625 ± 0.000000081 |
| 0.95 | 0.176611214493 ± 0.000000058 | 0.190555770757 ± 0.000000041 | 0.166683350957 ± 0.000000073 |
| 1.00 | 0.180444054485 ± 0.000000051 | 0.192330613601 ± 0.000000037 | 0.170042694415 ± 0.000000066 |

## How to verify

The archived sector sums are in [logs](logs). In the solution directory on a compute host, Python 3.10+ with just its standard library can check the recorded data.

```sh
python3 -BS verify.py
```

This checks dimensions and residual records, budgets for spectral and thermal errors, the inherited inputs, all 12 baselines, the deliberately corrupted control, independent real-space walks, interval certificates and the final JSON. It trusts the recorded numerical diagnostics. The first-principles spectral computation can be reproduced separately.

```sh
bash recompute.sh
```

This is expensive. Use a fresh directory and a compute node with C++17, OpenMP, Intel oneMKL, CUDA 12.1, cuSolver and cuBLAS. The tested setup used GNU C++ 11.4, Python 3.10.12 and NVIDIA A800 80 GB. Adjust the installation paths in env.sh and make one suitable GPU visible for the sequential replay. The two original GPU jobs worked on disjoint sectors. The scratch cache takes about 33 GiB. Compare the resulting fresh/submission.json within the published error intervals. Scheduling, hardware, libraries and last digits may vary. Rebuilding the inherited 18-site physical spectra additionally requires the environment described in [#3620](https://github.com/OpenRSI-Foundation/physics-commons/issues/3620).

To run [Jiewen Wang's pinned checker](https://github.com/wjw12/openrsi-tj-curie-sizes/tree/6b5f6c4db0f3e17fc62750c62e404434a3df9abf), use the following command. It downloads five pinned files if missing, checks SHA-256 digests after stripping surrounding whitespace, and invokes check.py. A local checkout path may also be given as the first argument.

```sh
python3 -BS official.py
```

The official verdict covers formatting, baseline agreement, consistency of the grid and endpoint signs. Independent reproduction of the large spectra or peer review is still needed for external confirmation.

## Data and implementation

| File or group | Purpose |
|---|---|
| [derivation.md](derivation.md) | Symmetry reduction, numerical error assumptions, off-grid bounds and checks |
| [submission.json](submission.json) | Machine-readable results with individual error bounds |
| [verdict.txt](verdict.txt) and [verification.txt](verification.txt) | Checker and offline replay outputs |
| [prior.py](prior.py) | Earlier verifier, archived physical and parent values at 18 sites, source input to the port |
| port.py, parent.py, gpu.py, cache.py, cuda.inc, cache.inc | Source transformations, GPU residual checks, cached momentum pairs and real spin projections |
| logs/b*, p20, phys20f04, g20f*, r18f05, r18f68 under logs | Baselines, 20-site parent, low and high spin-index physical sectors, reversed 18-site sectors |
| errors.py, sums.py, walks.py, curve.py, tight.py, slope.py, verify.py | Exact budgets, aggregation, independent checks and interval logic |
| spectrum.py, ends.py, logs/ep*, edge_trace.txt | Direct endpoint calculations and half-filled spectrum cross-check. The raw spectra are regenerated by recompute.sh. The archived endpoint partition sums suffice for the offline test. |
| [trace](trace) | Research record with UTC tool invocations, failed attempts, corrections and outputs |

The pinned [earlier implementation by Yu and Qian](https://github.com/hmyuuu/OP/blob/81fbaec32948b2f9b5310444bb5d28aa6f9b5eee/problems/PC-090347-tj-hole-18site-curie-crossing/verify_all.py) is included as prior.py (only end-of-file whitespace may differ) under the [source license](https://github.com/hmyuuu/OP/blob/81fbaec32948b2f9b5310444bb5d28aa6f9b5eee/README.md). Our modifications here add the 20-site lattice, generalize spin coupling, extend the reversed sectors, port linear algebra to Linux, split inner products for error control, add caching, test eigenpairs on CPUs and GPUs, and extend the interpolation and independent checks.

## Contributors and licensing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and code under [Apache-2.0](LICENSE). This work used OpenAI Codex for research, implementation, computational checks and writing.

