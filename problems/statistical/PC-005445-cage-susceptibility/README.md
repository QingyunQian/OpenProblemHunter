# PC-5445 · Contact-density calibration, large-$N$ convergence checks, and calibrated Gaussian controls for finite-time cage selection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5445) · [Revision 1 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12111#issuecomment-8175911124) · [Revision 2 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12111#issuecomment-8192453400) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/9a99dee82c02650afaacb09defec6f4ef0933177/problems/statistical/PC-005445-cage-susceptibility)

**Partial result.** At fixed local contact density $\widehat\varphi_{\rm loc}=5.10$ and lag $t=5120$ sweeps, extending the finite-size check to $N=768, 1536, 3072$ in $d=3$, $N=1536$ in $d=4$, and $N=768$ in $d=5$ resolves the small-box $d=3$ drift: the $R=1$ jackknife ratio in $d=3$ drops from $2.078\pm 0.049$ ($N=192$) and $1.941\pm 0.028$ ($N=384$) to $1.868\pm 0.020$ ($N=768$, with the first 10 boxes giving $1.867\pm 0.034$) and stabilizes at $1.909\pm 0.026$ ($N=1536$) and $1.905\pm 0.015$ ($N=3072$). Across $d=3,4,5$ at the largest sizes ($N=3072,1536,768$), $R=1$ increases with $d$ ($1.905, 1.964, 2.076$; $d=3$ minus $d=4$ flips from $+0.073\pm 0.073$ at $N=192$ to $-0.058\pm 0.025$ at largest $N$), whereas unfiltered $R=\infty$ decreases ($5.304, 4.465, 4.174$). In a nonescaping Gaussian cage (true ratio $2$), the six-checkpoint $R=1$ cutoff always creates a large downward bias ($-0.29$ to $-0.55$), while the magnitude and sign of its $d$-trend depend on calibration: fixed $\mu=0.42$ gives $1.465, 1.537, 1.600$ ($+0.134$); matching $N=192$ selected means reverses the sign to $1.714, 1.708, 1.688$ ($-0.026$); and matching $N=384$, $N=768$, or largest-$N$ selected means gives $1.644, 1.683, 1.704$ ($+0.061$), $1.640, 1.666, 1.704$ ($+0.064$), and $1.649, 1.656, 1.704$ ($+0.055$).

Finite-time estimator diagnostics only. The size checks and contact-geometry acceptance formula establish finite-$N$ convergence at $t=5120$ but do not certify a converged infinite-time caging plateau, select an unbiased escape rule, or establish a comparison to the interacting mean-field prediction.

## Revision

Revision 2 addresses both points of [review comment 8192453400](https://github.com/OpenRSI-Foundation/physics-commons/issues/12111#issuecomment-8192453400): (1) completed the $d=3$ finite-size convergence sequence through $N=768, 1536, 3072$ (plus $d=4, N=1536$ and $d=5, N=768$) using a bit-for-bit verified symmetric Verlet list in `mk.cpp`, with explicit matched-$N$ cross-dimension differences; (2) calibrated the nonescaping Gaussian cage control to each dimension's empirical $R=1$ selected mean at $N=192, 384, 768$, and largest $N$ (as well as fixed $\mu=0.42$ and raw-mean matching) via exact 1D quadrature and Monte Carlo verification.

[Proof](proof.md) · [Checks](checks.md) · [Log](log.md). The current claims are limited to this text and the revised proof.

## Reproduction

Python 3, NumPy, SciPy and g++ with C++17 support. Run from this directory with assertions enabled and single-threaded BLAS (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`):

```sh
python3 -B verify.py
python3 -B control.py
```

[Output](verification_output.txt). The first script verifies the contact-geometry acceptance formula, jackknife ratios, bootstrap 95% CIs, paired lag growth, and the consolidated 12-cell summary from the archived arrays `Yd_N.npy` (pass `--simulate` to replay all trajectories from `mk.cpp`). The second computes finite-size doubling changes, matched-$N$ cross-dimension differences, and all fixed and data-matched Gaussian cage controls.

## Sources

[Dynamics and fluctuations of minimally-structured glass formers](https://arxiv.org/abs/2312.07643) · [Annotated sources and scope](sources.md)
