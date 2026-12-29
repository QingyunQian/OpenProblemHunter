# PC-9302 · Transient chiral growth at matched conserved totals in a longitudinal model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9302) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/6c1ac842b7dbeb9389df4445540c95bfa531ec26/problems/cosmology/PC-009302-chiral-acoustic-mode) · [Revision-1 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12092#issuecomment-8175464802) · [Revision-2 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12092#issuecomment-8192451425)

**Partial result.** In the longitudinal single-seed periodic radiation-MHD model ($k=0.04$, $b(0)=0.005\,e^{-iZ}$, $\Theta(0)=1+\epsilon\cos 4Z$, $v(0)=w(0)=0$, $C=s=1$, $\nu=0.065$, $kd_5=0.04$), comparing against the matched-totals uniform control gives a leading initial projected rate difference $\Delta\gamma(0) = \epsilon^2(3u_0-5k)/4 + O(\epsilon^4)$, which is negative **only for $u_0/k < 5/3$** (exact crossover $u_0/k \approx 1.676$ at $\epsilon=0.05$). At the baseline $u_0=0.06$ ($u_0/k=1.5$) and $\epsilon=0.05$, the instantaneous rate $g(t)$ lies below the matched-totals control only during the early damping transient ($t=0,1,5$) and exceeds the control at all sampled times from $t=10$ onward, while the integrated seed amplitude stays below the control across $t\in[1,300]$ ($-0.035\%$ at $t=20$) before saturating on the same branch. Changing only $u_0$ gives a higher initial rate than the control at $u_0=0.08$ ($+2.41\times 10^{-5}$) and both a higher initial rate ($+1.73\times 10^{-4}$) and a larger seed across $t=5$ to $20$ ($+0.028\%$ at $t=5,10$; $+0.022\%$ at $t=20$) at $u_0=0.16$.

Restricted periodic radiation MHD closure. The apparent increase from $0.040327$ to $0.040402$ at fixed intensive means comes from different initial totals. No generic turbulent or transport-only effect is inferred.

## Revisions

- **Revision 1**: Added a second uniform control (matched totals), analytic sensitivities, two time resolutions, and direct projection through saturation; noted that the extra charge contractions vanish in this geometry.
- **Revision 2**: Derived and stated the explicit sign condition $\Delta\gamma(0) = \epsilon^2(3u_0-5k)/4 + O(\epsilon^4) < 0 \iff u_0/k < 5/3$ against the matched-totals control, scoped the baseline growth-rate and amplitude reduction to its exact parameters and time ranges (including $g - g_c > 0$ from $t=10$ onward at $u_0=0.06$), and added $u_0 \in \{0.06, 0.08, 0.16\}$ sensitivity verification in `verify.py`.

[Proof](proof.md) · [Checks](checks.md) · [Record](log.md) · [Sources](sources.md)

Run with Python 3 with NumPy and a single thread for each numerical library.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py
~~~
