# PC-90397 · A midpoint exclusion for crack shielding

Qingyun Qian and Huai-Ming Yu

**Correction and partial theorem.** We withdraw the previous global optimality and uniqueness claims. After reflection put $`d=1-|p(2)|`$. For every admissible path with $d\ge1/64$ we certify $`D(p)<0.09080000<D(P)`$, improving the unrestricted localization from $`|p(2)|>17/24`$ in #3573 to $`|p(2)|>63/64`$. This uses the reference bound from #3654. All 261 refined leaves use exact kink locations, the full physical trace, integer cell sums and outward interval bounds. The first original box now gives a containing wall $1000/1024$ above the admissible value $999/1024$ at the reviewer's point.

For $`0<d<1/64`$ a new weighted energy transport estimate $`D(p)-D(q)\le2.4\pi\|p-q\|_\infty`$ for ordered nearby paths gives strict comparison whenever $`\|Q_d-p\|_\infty\le d^{4/3}/200`$ using #3716. It allows changes over the entire path. The old upper corner coverage was insufficient. Both earlier small-deficit budgets are withdrawn, leaving an open range outside this tube.

Read [proof.md](proof.md) and [sources.md](sources.md). Run with Python 3.10 or later, mpmath, NumPy and SciPy, assertions enabled.

    python3 -B controls.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify_all.py

The solver only proposes a trial. Last digits may differ across libraries. All 261 checks must pass. The original log and trajectory document an earlier unsuccessful attempt. The earlier corner argument and the original 238-leaf energy values are superseded.
