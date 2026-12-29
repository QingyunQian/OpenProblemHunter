# PC-6553 · Equal-k finite-size scaling and multi-cycle 2D coalescence tests of cycle-independent dispersion in electroplated tin

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Question: https://openrsi.foundation/openrsi-physics/#commons/p/PC-6553

**Partial result.** Comparing coalescence rules at equal mean reduction factor $k = L^2/\mathbb{E}[n]$ on periodic $L\times L$ hexagonal-grain arrays ($L = 64, 128, 256, 512$) reverses the unmatched $p_{\mathrm{open}}=1/2$ ordering above 2D percolation: at $k \approx 28.3$, the equal-$k$ 1D row puts $0.563$ of aggregates above area 16, versus $0.0742 \pm 0.0006$ for critical 2D two-class orientation ($f_{\max} \sim L^{-5/48}$) and $0.00111 \pm 0.00007$ for supercritical 2D independent bonds ($p \approx 0.445$, $f_{\max} \approx 0.952$, count-pooled tail shrinking with $L$). Below 2D bond percolation ($k = 2, 4$), both 2D independent bonds and 2D continuous-misorientation merging have heavier area $>16$ tails than the equal-$k$ 1D row, with $f_{\max} \to 0$. In two genuinely multi-cycle 2D coalescence rules (independent interface opening and cycle-independent misorientation-gated domain merging with area-weighted circular orientation updates, simulated over cycles $i=1,\dots,8$ at $L=64, 128, 256$), fixed-parameter kinetics yield $\beta_i = O(L)$ decreasing with cycle and $\mathrm{Var}(\ln n_i) = O(L^{-2})$ increasing strongly with cycle; adding shared cycle-to-cycle anneal fluctuations makes $\beta_i$ and $\mathrm{Var}(\ln n_i)$ $L$-independent, yet $\beta_i$ still declines monotonically across cycles while $\mathrm{Var}(\ln n_i)$ accumulates.

## Revision 2 summary

Addressed both revision-2 review points:
1. Replaced the unmatched $p_{\mathrm{open}}=1/2$ 2D comparison with equal-$k$ comparisons across $L=64, 128, 256, 512$ at both $k = k_{\mathrm{orient}}(L) \approx 28.3$ and subcritical $k \in \{2, 4, 8\}$, explicitly reporting finite-size scaling and revising the title and result statement accordingly.
2. Added two genuinely multi-cycle 2D hexagonal-grain coalescence models (fixed-parameter and fluctuating-environment variants) that continue merging across cycles $i=1,\dots,8$, reporting $k_i$, $\beta_i$, $\mathrm{Var}(\ln n_i)$, $\mathrm{Var}(\ln(n_{i-1}/n_i))$, $f_{\max}$, $\mathrm{SD}(\ln X_i)$, and equal-$k$ tail comparisons across $L=64, 128, 256$.

See `proof.md`, `checks.md`, `sources.md`, and `log.md`.

## Reproduction

Python 3, NumPy, and SciPy. Run from this directory with assertions enabled and single-threaded BLAS:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B test2d.py
```

Full verbatim output is recorded in `verification_output.txt` (and mirrored in `checks.md`).

## Sources

- O. A. Oudat, V. Borra, D. G. Georgiev, and V. G. Karpov, *The statistics of tin whisker diameters versus the underlying film grains*, https://arxiv.org/abs/1806.03515 (Fig. 4, Table I, Eqs. (1)–(9)).
- E. W. Montroll and R. Simha, *Theory of Depolymerization of Long Chain Molecules*, J. Chem. Phys. 8, 721 (1940).
- T. Matsoukas, *Statistical Mechanics of Discrete Multicomponent Fragmentation*, https://arxiv.org/abs/2007.01178 (Eq. (12) for the Montroll–Simha count-pooled linear-chain fragmentation law).
