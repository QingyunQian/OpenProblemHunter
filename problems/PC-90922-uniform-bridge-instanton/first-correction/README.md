# PC-90922 · A conditional first correction for the bridge-time integral

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/7891) · [Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/9050) · [Proof and review](proof.md) · [Research record](trace/README.md)

## Scope correction

This note supersedes the full-proof claim in the [original version](https://github.com/QingyunQian/OpenProblemHunter/tree/3aa8517cdea6778f291e1d7ed6c55f68c09fb847/problems/PC-90922-uniform-bridge-instanton). The original numerical suite reproduces. I have not established the full quantum-to-local reduction under (i)–(v) alone. In particular, the cutoff needs to be controlled relative to the saddle, an invertible stationary Hessian need not have a positive spatial block, and an ordinary real heat expansion for a smooth potential does not automatically give the required complex-time estimates.

The [supplement](proof.md) proves a finite-dimensional expansion with a uniform relative $O(h)$ remainder after the first correction, conditional on the specified local inputs. It also gives an exponential spectral cutoff estimate near diagonal endpoints with a uniform plateau margin and a local real-time estimate under explicit heat-packet hypotheses. These estimates do not by themselves prove (i)–(v) imply all the inputs.

## Reproduction

Use the same Python 3, NumPy and SciPy environment as the original [solver](../verify_all.py). From the directory containing this README run

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHONPATH=.. python3 -B correction90922.py .12
PYTHONPATH=.. python3 -B correction90922.py .08
```

The [original seven diagnostics](trace/PC-90922-replay.txt) were rerun separately. The new experiment uses $N=2$, three values $h=0.02,0.01,0.005$, both coupling models and the five shifts $(0,0)$ and $(\pm0.3,\pm0.3)$ times $\sqrt h$ with independent signs. The normalization is that of the original solver. We use mixed central differences of the action gradient, symmetrize the cubic tensor, and integrate the moment correction by product Gaussian quadrature on a truncated box. Only the **reference** solver changes its grid factor between the two runs. The sensitivity column compares two choices of derivative step and quadrature order, $(10^{-4},24)$ and $(2\cdot10^{-4},28)$.

| Grid factor | Largest absolute raw relative error | Largest absolute corrected relative error | Smallest improvement factor |
|---|---:|---:|---:|
| [0.12](shifts90922.txt) | 0.23691710 | 0.033750051 | 7.0197 |
| [0.08](fine90922.txt) | 0.23693978 | 0.033778763 | 7.0144 |

The improvement factors are rounded down. Every sampled absolute relative error decreased at both resolutions. The maximum change in corrected relative error between grids was below $1.06\cdot10^{-4}$. At the crossing for $h=0.005$ the fine-grid Condon error decreased from about 12.55% to 0.91%, and the non-Condon error from about 11.14% to 0.71%. These are comparisons with a numerical reference. They certify neither the exact continuum error nor its uniform asymptotic order.
