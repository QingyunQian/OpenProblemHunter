# Research & Verification Log — PC-005004

## 1. Primary Source Lock-Down
- Retrieved and inspected the LaTeX sources of both primary references:
  - P. Creminelli, O. Janssen, and L. Senatore, *Positivity bounds on effective field theories with spontaneously broken Lorentz invariance*, `arXiv:2207.14224` (Eqs. (34), (39)–(41), (66)–(78), and Appendices A–B).
  - N. A. Dondi and G. Sberveglieri, *NLO in the large charge sector of the critical $O(N)$ model at large $N$*, `arXiv:2409.06781` (Eqs. (1.2), (2.1), (2.18), (2.21), (3.11)–(3.17), (3.24), and Appendix B).
- Established the exact convention dictionary between Lorentzian CJS and Euclidean DS bases: $c_1 = 6\,c_1^{\text{DS}}$, $c_2 = c_2^{\text{DS}}$, and on $S^2\times\mathbb{R}$, $c_4 + \frac{1}{2} c_5 = -c_4^{\text{DS}}$.

## 2. Leading-Order $O(N)$ Matching
- Proved via exact 3d Weyl rescaling $\hat g_{\mu\nu} = |\nabla\chi|^2 g_{\mu\nu}$, $\rho = |\nabla\chi|^{1/2}\hat\rho$, $\vec\eta = |\nabla\chi|^{1/2}\hat{\vec\eta}$, $\sigma = |\nabla\chi|^2\hat\sigma$ that the entire $O(N)$ effective action is a purely geometric functional $S_E^{(N)}[\hat g]$, immediately implying $c_3^{(N)} = b^{(N)} = d^{(N)} = c_6^{(N)} = 0$.
- Evaluated the Seeley–DeWitt heat-kernel expansion ($a_0, a_1, a_2$) and eliminated $\hat\rho, \hat\sigma$ on shell ($\hat\rho_0^2 = \frac{N}{8\pi}$, $\delta\hat\sigma_{(2)} = -\frac{1}{8}\hat R$, cancelling the conformal coupling at $O(\partial^2)$) to obtain $c_1^{(N)} = \frac{N}{2\pi}$, $c_2^{(N)} = \frac{N}{48\pi}$, $c_4^{(N)} = \frac{N}{1920\pi}$, $c_5^{(N)} = \frac{N}{960\pi}$.
- Independently cross-checked all eight $O(N)$ coefficients using flat-space 1-loop $\langle JJ\rangle$ and $\langle TT\rangle$ Feynman bubbles ($h_{12}(\tau)$, $h_{02}(x_1)$, $h_{22}(x_1)$), round-sphere $S^2\times\mathbb{R}$ Euler–Maclaurin coefficients $(-\frac{1}{3}, \frac{1}{24}, -\frac{7}{1920})$, and exact continuum-cut dispersive sum rules for $\langle JJ\rangle$ ($|\text{diff}| < 10^{-30}$) and $\langle TT\rangle$ (exact symbolic zero).

## 3. Order-$N^0$ Current-Response Matching ($c_1^{(0)}, b^{(0)}, d^{(0)}, c_2^{(0)}, c_3^{(0)}$)
- Reproduced $v^{(0)} = -0.0353034605214955\dots$ and $c_1^{(0)} = +0.0168561607507368\dots$ to 20+ digits.
- Extracted $b^{(0)} = +0.0068502646185898\dots$ and $d^{(0)} = +0.0007409663025555\dots$ from the transverse spatial current correlator $\Pi_{22}^{(0)}(k_0, k_1)$ via exact analytic angular integration in ${}_2F_1$, independently verified by direct no-IBP finite differences and calibrated against the free massive complex scalar ($b_{\mathrm{free}} = \frac{1}{24\pi}$, $d_{\mathrm{free}} = 0$).
- Introduced the background-unitary two-component gauge configuration $A_0^{\text{E}} = -i(1+\epsilon\cos(k\cdot x))$, $A_1^{\text{E}} = -i\beta(r, k_1)\epsilon\cos(k\cdot x)$ with $k = (r k_1, k_1, 0)$ and $\beta(r, k_1) = -2r + \frac{r(r^2+1)}{3} k_1^2$ so that $\bar\phi_{2,*} \equiv 0$ identically, avoiding $1/k$ background singularities.
- Derived closed-form rational $O(k^2)$ expansions for the 3d 1-loop $\vec\eta$-triangle $V_\triangle(q; k)$ and $\vec\eta$-boxes $I_{\square A}(q, k), I_{\square B}(q, k)$ via exact algebraic recurrence.
- Discovered and resolved the hard-cutoff shift anomaly in the quadratically/logarithmically cancelling traces of $\frac{1}{2}\operatorname{Tr}\log\mathcal{M}_3$: introducing the local shift- and gauge-invariant UV regulator $\Pi_{\mathrm{reg}}(q) = \Pi(q) + q^p/L^{p+1}$ proved symbolically that the $O(L^0)$ UV crossover integral is an exact total derivative yielding the regulator-independent universal boundary term $\Delta w_2^{\mathrm{UV}}(r) = -\frac{7(r^2+1)}{192\pi^3}$.
- At $r = 0$, extracted $c_2^{(0)} = -0.00121579636562199\dots$, matching Dondi and Sberveglieri's independent round-sphere cylinder computation $-0.001215796(3)$ to all 7 published significant figures.
- Across $r \in \{1/\sqrt{2}, 1, \sqrt{2}\}$, extracted $c_3^{(0)} = -0.00439001351428208\dots$ with spread $3.29\times 10^{-18}$ across all three kinematic ratios and $< 5\times 10^{-17}$ verification of $w_0(r) = -\frac{c_1^{(0)}}{4}(2r^2+1)$, plus direct finite-$L$ regulator confirmation.

## 4. Final Verification
- Ran `verify_all.py` end-to-end; all 7 verification stages passed with zero errors (`verification_output.txt`).
- Tested all 7 dispersive positivity bounds of `arXiv:2207.14224` Eqs. (72)–(78) at all controlled orders ($O(N)$ and $O(N^0)$).

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10956#issuecomment-8144957344). Whole problem: exact leading-order O(N) matching of all independent parity-even current and stress-tensor response coefficients (c1, c2, c3, b, d, c4, c5, c6) in the basis of arXiv:2207.14224 Eqs. (34) and (66), explicit specification of the source contact-term subtraction convention, exact determination of the order-N^0 term c3^(0) (along with c1^(0), c2^(0), b^(0), d^(0)), and complete verification of all dispersive positivity inequalities at every controlled order.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
