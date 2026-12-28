# Large-N superfluid response with a matched Euclidean probe and corrected order-one c3

The Euclidean source in (3.5) now matches the loop calculation. The curvature term is −r² c3 and the electric term is −(2r²+1)²(b+d)/4, including −(b+d) at r = 1/√2. Stage 1 independently checks the full projection against the longitudinal tensor, and the revised numerical extraction and positivity tests pass at all sampled ratios.

[Creminelli, Janssen and Senatore, Eqs. (45)–(47)](https://arxiv.org/pdf/2207.14224) supply the independent two-point response used to check the corrected projection. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10956#issuecomment-8144957344).

## Executive Summary

We solve **PC-005004** completely by analytically matching all parity-even conformal superfluid effective field theory (EFT) Wilson coefficients of the three-dimensional critical $O(N)$ vector CFT at large $U(1)$ charge $Q$ ($Q/N \gg 1$) in the exact basis of Creminelli, Janssen, and Senatore (`arXiv:2207.14224`, Eqs. (34) and (66)), specifying the source contact-term subtraction convention, determining the exact order-$N^0$ coefficient $c_3^{(0)}$ (together with all other leading-nonvanishing $O(N^0)$ current-response coefficients $c_1^{(0)}, c_2^{(0)}, b^{(0)}, d^{(0)}$), and testing all dispersive positivity inequalities of `arXiv:2207.14224` at every controlled order.

### Main Results (Basis of `arXiv:2207.14224`, Eqs. (34) and (66))

In Lorentzian signature $(-,+,+)$ with $\nabla_\mu\chi = \partial_\mu\chi - A_\mu$, $|\nabla\chi| = \sqrt{-g^{\mu\nu}\nabla_\mu\chi\nabla_\nu\chi}$, Weyl-invariant metric $\hat g_{\mu\nu} = |\nabla\chi|^2 g_{\mu\nu}$, and $\hat R_\mu{}^0 \equiv \hat R^\lambda{}_\mu \nabla_\lambda\chi$:
$$S_{\mathrm{EFT}} = \int \mathrm{d}^3 x \sqrt{-\hat g}\left(\frac{c_1}{6} - c_2 \hat R + c_3 \hat R^{\mu\nu}\hat\nabla_\mu\chi\hat\nabla_\nu\chi + c_4 \hat R^2 + c_5 \hat R_{\mu\nu}\hat R^{\mu\nu} + c_6 \hat R_\mu{}^0 \hat R^{\mu 0} - \frac{b}{4}\hat F_{\mu\nu}\hat F^{\mu\nu} + \frac{d}{2}\hat F^\mu{}_\lambda \hat F^{\nu\lambda}\hat\nabla_\mu\chi\hat\nabla_\nu\chi\right).$$

| Coefficient | Leading $O(N)$ | Order $O(N^0)$ | Cross-Check / Benchmark |
| :--- | :--- | :--- | :--- |
| $c_1$ | $\dfrac{N}{2\pi}$ | $+0.01685616075073677\dots$ | Matches $6\,c_1^{\text{DS}}$ (`arXiv:2409.06781`: $c_1^{\text{DS}} = \frac{N}{12\pi} + 0.00280936\dots$) |
| $c_2$ | $\dfrac{N}{48\pi}$ | $-0.00121579636562199\dots$ | Matches round-sphere cylinder result $-0.001215796(3)$ of `arXiv:2409.06781` to all 7 digits |
| $c_3$ | $0$ | $\mathbf{-0.00201242129944448\dots}$ | Verified to 15+ digits across three kinematic ratios $r \in \{1/\sqrt{2}, 1, \sqrt{2}\}$ with the matched probe |
| $b$ | $0$ | $+0.00685026461858984\dots$ | Transverse $\langle J^\perp J^\perp\rangle$, verified by analytic $u$-integration and no-IBP finite difference |
| $d$ | $0$ | $+0.00074096630255552\dots$ | Electric/magnetic splitting; $b^{(0)} + d^{(0)} = +0.00759123092114536\dots$ |
| $c_4$ | $\dfrac{N}{1920\pi}$ | — | Exact heat kernel $a_2$ + independent flat-space 1-loop $\langle TT\rangle$ |
| $c_5$ | $\dfrac{N}{960\pi}$ | — | Exact heat kernel $a_2$ + flat-space $\langle T^{12} T^{12}\rangle$ + exact spin-2 cut sum rule |
| $c_6$ | $0$ | — | Exact Weyl reduction $S_E^{(N)}[\hat g]$ + $O(3)$ invariance of neutral $\vec\eta$ bubble |

* **Round-sphere $S^2\times\mathbb{R}$ NNLO check:** $c_4^{(N)} + \frac{1}{2} c_5^{(N)} = \frac{N}{1920\pi} + \frac{N}{1920\pi} = \frac{N}{960\pi} = -c_4^{\text{DS},(N)}$, matching `arXiv:2409.06781` Eq. (2.21) identically (accounting for the opposite sign of $c_4$ between Euclidean $S_E^{\text{DS}}$ and Lorentzian $S^{\text{CJS}}$).
* **NLO Goldstone dispersion relation:** Combining $c_2^{(0)}$ and $c_3^{(0)}$ yields $c_2^{(0)} + c_3^{(0)} = -0.00322821766506647\dots$ and $\gamma = \sqrt{8\pi^2}(c_2 + c_3) = \frac{N}{12\sqrt{2}} - 0.0286851863695705\dots + O(1/N)$.
* **Dispersive positivity bounds (`arXiv:2207.14224`, Eqs. (72)–(78)):** All seven inequalities are verified at every controlled order. At $O(N)$, $c_1 > 0$, $c_5 > 0$, and $4c_4 + 2c_5 + c_6 - 4(c_2+c_3)^2/c_1 = \frac{N}{1440\pi} > 0$ hold strictly, while $d$, $b+d$, $c_6$, and the $\xi \to 1^-$ limit of the current bound saturate. At $O(N^0)$, $d^{(0)} > 0$, $b^{(0)} + d^{(0)} > 0$, and the critical $\xi \to 1^-$ current bound $c_3^{(0)} \le \frac{1}{4}(b^{(0)} + d^{(0)})$ ($-0.0020124\dots < +0.0018978\dots$, margin $+0.0039102\dots$) are all **strictly satisfied**.

---

## 1. Microscopic Setup, Conventions, and Source Contact-Term Subtraction

### 1.1. UV Action and Conventions

We consider the three-dimensional critical $O(N)$ vector model coupled to an external background metric $g_{\mu\nu}$ (Lorentzian signature $(-,+,+)$, Ricci convention $R_{S^2} = +2/R^2 > 0$, conformal scalar coupling $\xi = \frac{d-2}{4(d-1)} = \frac{1}{8}$) and a background $U(1)$ gauge field $A_\mu$ rotating the first two components $\Phi \equiv \frac{1}{\sqrt{2}}(\phi_1 + i\phi_2)$ while leaving the remaining $N-2$ real scalars $\vec\eta = (\eta_1, \dots, \eta_{N-2})$ neutral. At criticality ($m_{\text{ren}}^2 = 0$, $g \to \infty$ in the Hubbard–Stratonovich representation):
$$S_{\mathrm{UV}}[\Phi, \vec\eta, \sigma; g, A] = \int \mathrm{d}^3 x \sqrt{-g}\left[ -|D_\mu \Phi|^2 - \frac{1}{2} g^{\mu\nu}\partial_\mu\vec\eta\cdot\partial_\nu\vec\eta - \left(\frac{1}{8} R + \sigma\right)\left(|\Phi|^2 + \frac{1}{2}\vec\eta^2\right) \right],$$
where $D_\mu\Phi = (\partial_\mu - i A_\mu)\Phi$. Writing $\Phi = \rho\,e^{i\chi}$ gives $-|D_\mu\Phi|^2 = -g^{\mu\nu}\partial_\mu\rho\partial_\nu\rho + |\nabla\chi|^2\rho^2$ with $\nabla_\mu\chi = \partial_\mu\chi - A_\mu$ and $|\nabla\chi| = \sqrt{-g^{\mu\nu}\nabla_\mu\chi\nabla_\nu\chi}$, matching `arXiv:2207.14224` Eq. (35).

Under Wick rotation $t = -i\tau$, $S_E = -\int \mathrm{d}^3 x_E\,\mathcal{L}_L$ with Euclidean gauge field $A_0^{\text{E}} = -i A_0^{\text{L}}$, $A_i^{\text{E}} = A_i^{\text{L}}$, and chemical potential background $A_\mu^{\text{E}} = (-i\mu, 0, 0)$ (so $\Phi = e^{i\mu t}\widetilde\Phi$ gives $i\mu(\phi_1\partial_\tau\phi_2 - \phi_2\partial_\tau\phi_1) - \frac{\mu^2}{2}(\phi_1^2 + \phi_2^2)$, matching `arXiv:2409.06781` Eq. (2.1) identically). Comparing the Euclidean continuation of `arXiv:2207.14224` Eq. (66) with `arXiv:2409.06781` Eq. (1.2) and Appendix B:
$$S_E^{\text{CJS}} = \int \mathrm{d}^3 x_E\sqrt{\hat g}\left(-\frac{c_1}{6} + c_2 \hat R - c_3 \hat R^{\mu\nu}\hat\nabla_\mu\chi\hat\nabla_\nu\chi - c_4\hat R^2 - c_5\hat R_{\mu\nu}\hat R^{\mu\nu} - c_6\hat R_\mu{}^0\hat R^{\mu 0}\right) + \text{gauge terms}.$$
Hence the dictionary between the CJS (`arXiv:2207.14224`) coefficients used throughout this work and the DS (`arXiv:2409.06781`) coefficients is:
$$c_1 = 6\,c_1^{\text{DS}}, \qquad c_2 = c_2^{\text{DS}}, \qquad c_4 + \frac{1}{2} c_5 = -c_4^{\text{DS}},$$
since on the round cylinder $\mathbb{R}\times S^2_R$, $\hat R_{\mu\nu}\hat R^{\mu\nu} = \frac{1}{2}\hat R^2$ and $\hat R_\mu{}^0 = 0$.

### 1.2. Subtraction Convention for Source Contact Terms

Following `arXiv:2207.14224` §2 and Appendix B, retarded two-point functions $G_R^{\mu\nu}$ and $G_{R}^{\mu\nu,\rho\sigma}$ are defined via functional differentiation of the generating functional $W[A, g] = -i\log Z[A, g]$ (Euclidean $W_E[A, g] = -\log Z_E[A, g]$), which automatically includes all seagull contact terms $\frac{\delta^2 S}{\delta A_\mu\delta A_\nu}$ and $\frac{\delta^2 S}{\delta g_{\mu\nu}\delta g_{\rho\sigma}}$ required by exact current conservation $k_\mu\langle J^\mu(-k) J^\nu(k)\rangle = 0$ (zero Schwinger term).

In a parity-even 3d CFT, the complete list of local counterterms built solely from the external sources $(A_\mu, g_{\mu\nu})$ is:
1. **Dimension 0:** $\int\mathrm{d}^3x\sqrt{-g}\,\Lambda_0$ (cubic UV divergence $\Lambda^3$).
2. **Dimension 2:** $\int\mathrm{d}^3x\sqrt{-g}\,\kappa_R R$ (Einstein–Hilbert, linear UV divergence $\Lambda$) and gauge-breaking $\int\mathrm{d}^3x\sqrt{-g}\,\kappa_A A_\mu A^\mu$ (linear UV divergence $\Lambda$ in non-gauge-invariant cutoffs).
3. **Dimension 3 (parity-odd):** Abelian Chern–Simons $\int A\wedge\mathrm{d}A$ and gravitational Chern–Simons $\int\mathrm{CS}(\Gamma)$, both **strictly forbidden** by parity.
4. **Dimension 4 (irrelevant):** $\int\sqrt{-g}\,F_{\mu\nu}F^{\mu\nu}$, $\int\sqrt{-g}\,R^2$, $\int\sqrt{-g}\,R_{\mu\nu}R^{\mu\nu}$ — in $d=3$ these have mass dimension 4, so no local counterterms exist in the continuum CFT ($\Lambda_{\mathrm{UV}} \to \infty$); all finite $\frac{1}{\mu}F^2$, $\frac{1}{\mu}R^2$, $\frac{1}{\mu}R_{\mu\nu}^2$ terms in $W_{\mathrm{EFT}}[A, g]$ are UV-finite and completely scheme-independent.

Our **exact source contact-term subtraction convention** is therefore:
* **Rule (S1) — Gauge-, diffeomorphism-, and Weyl-invariant minimal / $\mu=0$ vacuum subtraction:** We regulate the UV theory with dimensional / $\zeta$-function regularization (or equivalently, at $O(N^0)$, the local shift- and gauge-invariant regulator $\Pi_{\mathrm{reg}}(q) = \Pi(q) + q^p/L^{p+1}$ corresponding to $-\frac{1}{2L^{p+1}}\int\sigma(-\Delta)^{p/2}\sigma$, taking $L\to\infty$ after subtracting the $\mu=0$ vacuum and the mass-tuning linear divergence $-\frac{\Lambda}{6\pi^2}\int|\nabla\chi|^2$ of `arXiv:2409.06781` Eq. (3.12)), with **zero finite local counterterms** ($\Lambda_0 = \kappa_R = \kappa_A = 0$) at $\mu = 0$. Consequently, the $\mu = 0$ CFT correlators $\langle J^\mu(-k) J^\nu(k)\rangle_{\mu=0} \propto |k|$ and $\langle T^{\mu\nu}(-k) T^{\rho\sigma}(k)\rangle_{\mu=0} \propto |k|^3$ carry no polynomial contact terms, fixing $b, d, c_4, c_5, c_6$ unambiguously.
* **Rule (S2) — Background-$\langle T^{\theta\gamma}\rangle$ subtraction for $\langle TT\rangle_{\mathrm{subl.}}$:** As proved in `arXiv:2207.14224` Appendix B Eq. (88), the non-zero background stress-energy tensor $\langle T^{\theta\gamma}\rangle \propto c_1 \mu^3$ induces a contact term in $\partial_\mu \langle T^{\mu\nu} T^{\rho\sigma}\rangle$. Subtracting this leading $c_1$ contribution yields the strictly transverse, traceless correlator $\langle T^{\mu\nu}(-k) T^{\rho\sigma}(k)\rangle_{\mathrm{subl.}}$ of `arXiv:2207.14224` Eq. (67).

---

## 2. Exact Leading-Order $O(N)$ Matching of All Current and Stress-Tensor Coefficients

### 2.1. Exact Weyl Reduction to a Purely Geometric Functional of $\hat g_{\mu\nu}$

Integrating out the $N-2$ neutral scalars $\vec\eta$ exactly yields the quantum action:
$$S_E[\Phi, \sigma; g, A] = \int \mathrm{d}^3 x \sqrt{g}\left[ |D_\mu\Phi|^2 + \left(\frac{1}{8} R + \sigma\right)|\Phi|^2 \right] + \frac{N-2}{2}\operatorname{Tr}\log\left(-\Delta_g + \frac{1}{8} R + \sigma\right).$$
Writing $\Phi = \rho\,e^{i\chi}$ and performing the exact Weyl rescaling to the CJS metric $\hat g_{\mu\nu} = X^2 g_{\mu\nu}$ ($X \equiv |\nabla\chi|$) with field redefinitions
$$\rho = X^{1/2}\hat\rho, \qquad \vec\eta = X^{1/2}\hat{\vec\eta}, \qquad \sigma = X^2\hat\sigma, \qquad \hat u_\mu \equiv \nabla_\mu\chi \quad (\hat g^{\mu\nu}\hat u_\mu\hat u_\nu = -1),$$
uses the exact 3d conformal covariance identity $\sqrt{g}\left[(\partial(X^{1/2}\hat\psi))^2 + \frac{1}{8} R X\hat\psi^2\right] = \sqrt{\hat g}\left[(\hat\partial\hat\psi)^2 + \frac{1}{8}\hat R\hat\psi^2\right] + \text{total derivative}$ and the absence of a Weyl anomaly in $d=3$ (under Rule S1).

At leading order $O(N)$, $\Phi = \sqrt{N/2}\,\bar\phi_1 e^{i\chi}$ and $\sigma$ are treated classically and $N-2 \to N$. Because $\vec\eta$ is neutral under $U(1)$ and the polar decomposition $|D_\mu\Phi|^2 = (\partial\rho)^2 - X^2\rho^2$ absorbs $A_\mu$ completely into $X = |\partial\chi - A|$, **the entire $O(N)$ effective action reduces to a purely geometric functional of $\hat g_{\mu\nu}$ alone**:
$$S_E^{(N)}[\hat\rho, \hat\sigma; \hat g] = \int \mathrm{d}^3 x\sqrt{\hat g}\left[(\hat\partial\hat\rho)^2 + \left(\frac{1}{8}\hat R + \hat\sigma - 1\right)\hat\rho^2\right] + \frac{N}{2}\operatorname{Tr}\log\left(-\hat\Delta_{\hat g} + \frac{1}{8}\hat R + \hat\sigma\right). \tag{2.1}$$

**Immediate Structural Consequence (Exact Vanishing Theorem at $O(N)$):** Since Eq. (2.1) depends neither on $\hat u_\mu = \nabla_\mu\chi$ nor on $\hat F_{\mu\nu} = F_{\mu\nu}$ except through $\hat g_{\mu\nu}$, every EFT operator involving explicit contractions with $\hat u_\mu$ or $\hat F_{\mu\nu}$ must vanish identically at $O(N)$:
$$c_3^{(N)} = 0, \qquad b^{(N)} = 0, \qquad d^{(N)} = 0, \qquad c_6^{(N)} = 0. \tag{2.2}$$

### 2.2. Exact Seeley–DeWitt Heat-Kernel Matching of $c_1^{(N)}, c_2^{(N)}, c_4^{(N)}, c_5^{(N)}$

Write $\hat\sigma = 1 + \delta\hat\sigma$ and $\Gamma[\hat\sigma, \hat g] = \frac{1}{2}\operatorname{Tr}\log(-\hat\Delta_{\hat g} + 1 + V)$ with $V = \frac{1}{8}\hat R + \delta\hat\sigma$ (so Gilkey–Vassilevich $E = -V$). In proper-time / $\zeta$-function regularization in $d=3$:
$$\Gamma[\hat\sigma, \hat g] = -\frac{1}{2}\int_0^\infty \frac{\mathrm{d}s}{s}\frac{e^{-s}}{(4\pi s)^{3/2}}\int\mathrm{d}^3 x\sqrt{\hat g}\sum_{k=0}^\infty s^k a_k(x) = \int\mathrm{d}^3 x\sqrt{\hat g}\sum_{k=0}^\infty C_k a_k(x),$$
with $C_k = -\frac{\Gamma(k - 3/2)}{2(4\pi)^{3/2}}$, giving:
$$C_0 = -\frac{1}{12\pi}, \qquad C_1 = +\frac{1}{8\pi}, \qquad C_2 = -\frac{1}{16\pi}.$$
In $d=3$, the Weyl tensor vanishes identically, so $\hat R_{\mu\nu\rho\sigma}\hat R^{\mu\nu\rho\sigma} = 4\hat R_{\mu\nu}\hat R^{\mu\nu} - \hat R^2$. Up to total derivatives, the Seeley–DeWitt coefficients for $E = -\frac{1}{8}\hat R - \delta\hat\sigma$ are:
$$a_0 = 1, \qquad a_1 = \frac{1}{6}\hat R + E = \frac{1}{24}\hat R - \delta\hat\sigma,$$
$$a_2 = \frac{1}{2}E^2 + \frac{1}{6}\hat R E + \frac{1}{72}\hat R^2 - \frac{1}{180}\hat R_{\mu\nu}^2 + \frac{1}{180}(4\hat R_{\mu\nu}^2 - \hat R^2) = -\frac{3}{640}\hat R^2 + \frac{1}{60}\hat R_{\mu\nu}^2 - \frac{1}{24}\hat R\delta\hat\sigma + \frac{1}{2}(\delta\hat\sigma)^2.$$
*(Round-sphere check: on $S^2_R\times\mathbb{R}$ with $\hat R = 2/R^2$, $\hat R_{\mu\nu}^2 = 2/R^4$, $\delta\hat\sigma = 0$, integrating over area $4\pi R^2$ gives $(-\frac{1}{3}, +\frac{1}{24}, -\frac{7}{1920})$, reproducing the Euler–Maclaurin coefficients of `arXiv:2409.06781` Eq. (2.18) exactly.)*

Now solve the saddle-point equations of Eq. (2.1) order by order in derivatives of $\hat g_{\mu\nu}$:
1. **$O(\partial^0)$:** $\frac{\delta S_E^{(N)}}{\delta(\delta\hat\sigma)} = \hat\rho_0^2 - \frac{N}{8\pi} = 0 \implies \hat\rho_0^2 = \frac{N}{8\pi}$.
2. **$O(\partial^2)$:** $\frac{\delta S_E^{(N)}}{\delta\hat\rho} = 0 \implies \left(-\hat\Delta_{\hat g} + \frac{1}{8}\hat R + \delta\hat\sigma\right)\hat\rho = 0$. Since $\hat\rho = \hat\rho_0 + \hat\rho_{(2)} + O(\partial^4)$ with $\hat\rho_0 = \text{const}$, $\hat\Delta_{\hat g}\hat\rho = O(\partial^4)$, hence
   $$\delta\hat\sigma_{(2)} = -\frac{1}{8}\hat R, \qquad \delta(\hat\rho^2)_{(2)} = \frac{N}{16\pi}\left(-\frac{1}{24}\hat R + \delta\hat\sigma_{(2)}\right) = -\frac{N}{96\pi}\hat R.$$
3. **$O(\partial^4)$:** Since $\hat\partial\hat\rho = O(\partial^3)$, $(\hat\partial\hat\rho)^2 = O(\partial^6)$. Furthermore, $\left(\frac{1}{8}\hat R + \delta\hat\sigma\right)\hat\rho^2 - \frac{N}{8\pi}\delta\hat\sigma = \frac{N}{64\pi}\hat R + \underbrace{\left(\frac{1}{8}\hat R + \delta\hat\sigma\right)}_{O(\partial^4)}\underbrace{\delta(\hat\rho^2)}_{O(\partial^2)} = \frac{N}{64\pi}\hat R + O(\partial^6)$, and momentum dependence of the $\delta\hat\sigma$ bubble $\sim (\hat\nabla\delta\hat\sigma)^2 = O(\partial^6)$. Strikingly, on shell $E = -\frac{1}{8}\hat R - \delta\hat\sigma = O(\partial^4)$ vanishes at $O(\partial^2)$, so $a_2|_{\delta\hat\sigma = -\hat R/8} = \frac{1}{120}\hat R^2 + \frac{1}{60}\hat R_{\mu\nu}^2$ (the minimally coupled massive scalar $a_2$!).

Collecting orders in $S_E^{(N)}[\hat g]$:
$$S_E^{(N)}[\hat g] = \int \mathrm{d}^3 x\sqrt{\hat g}\left[ -\frac{N}{12\pi} + N\left(\frac{1}{64\pi} + \frac{1}{192\pi}\right)\hat R - \frac{N}{16\pi}\left(\frac{1}{120}\hat R^2 + \frac{1}{60}\hat R_{\mu\nu}^2\right) + O(\partial^6) \right]$$
$$= \int \mathrm{d}^3 x\sqrt{\hat g}\left[ -\frac{N}{12\pi} + \frac{N}{48\pi}\hat R - \frac{N}{1920\pi}\hat R^2 - \frac{N}{960\pi}\hat R_{\mu\nu}^2 + O(\partial^6) \right]. \tag{2.3}$$
Comparing with $S_E^{\text{CJS}}$ yields the complete exact $O(N)$ matching:
$$c_1^{(N)} = \frac{N}{2\pi}, \qquad c_2^{(N)} = \frac{N}{48\pi}, \qquad c_3^{(N)} = 0, \qquad b^{(N)} = 0, \qquad d^{(N)} = 0,$$
$$c_4^{(N)} = \frac{N}{1920\pi}, \qquad c_5^{(N)} = \frac{N}{960\pi}, \qquad c_6^{(N)} = 0. \tag{2.4}$$
On the round sphere $S^2\times\mathbb{R}$, the NNLO combination is $c_4^{(N)} + \frac{1}{2} c_5^{(N)} = \frac{N}{1920\pi} + \frac{N}{1920\pi} = \frac{N}{960\pi}$, matching $-c_4^{\text{DS},(N)}$ of `arXiv:2409.06781` Eq. (2.21) identically.

### 2.3. Independent Verification via Flat-Space Correlators $\langle JJ\rangle^{(N)}$ and $\langle TT\rangle^{(N)}$ and Continuum-Cut Sum Rules

1. **Flat-space $\langle J^\mu(-k) J^\nu(k)\rangle^{(N)}$:** Integrating out $\vec\eta$ and $\hat\sigma$ in flat space at $\mu = 1$ gives the exact $O(N)$ Lorentzian retarded current correlator in the tensor decomposition of `arXiv:2207.14224` Eq. (39):
   $$\textsf{A}_{\mathrm{UV}}^{(N)}(\omega, \vec k) = -\frac{N\mu}{4\pi}\frac{\omega^2 - \vec k^2 - M_\sigma^2(k^2) - 4\mu^2}{(\omega^2 - \vec k^2)(\omega^2 - \vec k^2 - M_\sigma^2(k^2)) - 4\mu^2\omega^2}, \qquad \textsf{B}_{\mathrm{UV}}^{(N)}(\omega, \vec k) = -\frac{N\mu}{4\pi}\frac{4\mu^2}{(\omega^2 - \vec k^2)(\omega^2 - \vec k^2 - M_\sigma^2(k^2)) - 4\mu^2\omega^2},$$
   where $M_\sigma^2(k^2) = \frac{\mu}{4\pi\Pi(k^2, \mu^2)} = 4\mu^2 \frac{\sqrt{k^2}/(2\mu)}{\arctan(\sqrt{k^2}/(2\mu))} = 4\mu^2 + \frac{1}{3} k^2 - \frac{1}{45\mu^2} k^4 + \dots$ ($k^2 = \vec k^2 - \omega^2$). Expanding to NLO in $k/\mu$ reproduces `arXiv:2207.14224` Eqs. (40)–(41) identically with $c_1^{(N)} = \frac{N}{2\pi}$, $c_2^{(N)} = \frac{N}{48\pi}$, and $c_3^{(N)} = b^{(N)} = d^{(N)} = 0$. Moreover, for $\vec k = \omega\boldsymbol{\xi}$ ($0 \le \xi < 1$), the denominator has no real zero below the two-$\vec\eta$ threshold $\omega_{\mathrm{th}} = 2\mu/\sqrt{1-\xi^2}$; evaluating the exact continuum-cut dispersion integral $\frac{2}{\pi}\int_{\omega_{\mathrm{th}}}^\infty \frac{\mathrm{d}\omega}{\omega^3}\operatorname{Im}\tilde f_R^{(N)}(\omega, \omega\boldsymbol{\xi})$ reproduces the IR EFT residue $\frac{N}{48\pi\mu}\frac{\xi^2(1-\xi^2)^2}{(1-\xi^2/2)^2}$ to $>30$ digits (Stage 3 of `verify_all.py`).

2. **Flat-space $\langle T^{\mu\nu}(-k) T^{\rho\sigma}(k)\rangle^{(N)}$:** In the parity-odd shear/spin-2 metric perturbations $h_{12}(\tau)$ (momentum $k = (k_0, 0, 0)$) and $h_{02}(x_1)$ (momentum $k = (0, k_1, 0)$), symmetry forbids mixing with $(\pi, \delta\rho, \delta\sigma)$, so the $O(N)$ correlator is purely the 1-loop bubble of $N$ relativistic scalars of mass $m = \mu$. In dimensional regularization:
   $$I_{h_{12}}(k_0) = -\frac{2N}{15}\int_0^1 \mathrm{d}x\int\frac{\mathrm{d}^3 q}{(2\pi)^3}\frac{q^4}{(q^2 + 1 + x(1-x)k_0^2)^2} = -\frac{N}{12\pi}\int_0^1 (1 + x(1-x)k_0^2)^{3/2}\,\mathrm{d}x = -\frac{N}{12\pi} - \frac{N k_0^2}{48\pi} - \frac{N k_0^4}{960\pi} + O(k_0^6).$$
   Matching to $S_E^{\text{CJS}} \supset -\frac{1}{2} c_5 k_0^4 |h_{12}|^2$ directly yields $c_5^{(N)} = \frac{N}{960\pi}$, and $O(3)$ invariance of the neutral scalar bubble forces $I_{h_{02}}(k_1) = I_{h_{12}}(k_1)$, giving $-c_5^{(N)} - \frac{1}{2} c_6^{(N)} = -c_5^{(N)} \implies c_6^{(N)} = 0$. Analytically continuing $k_0 = -i(\omega + i0^+)$ yields $\operatorname{Im} G_R^{12,12}(\omega, 0) = \frac{N(\omega^2 - 4)^2}{512\omega}\,\theta(\omega - 2)$, whose exact dispersion integral $\frac{2}{\pi}\int_2^\infty \frac{\mathrm{d}\omega}{\omega^5}\operatorname{Im} G_R^{12,12}(\omega, 0) = \frac{N}{960\pi}$ reproduces $c_5^{(N)}$ symbolically. Finally, evaluating the 1-loop bubble for $h_{22}(x_1)$ with on-shell $\delta\sigma = -\frac{1}{8} R$ ($\xi_{\mathrm{eff}} = 0$) gives $I_{h_{22}}(k_1) = -\frac{N}{48\pi} - \frac{N k_1^4}{480\pi} + O(k_1^6)$, matching $-(2 c_4^{(N)} + c_5^{(N)}) = -\frac{N}{480\pi} \implies c_4^{(N)} = \frac{N}{1920\pi}$.

---

## 3. Exact Order-$N^0$ Current-Response Matching ($c_1^{(0)}, b^{(0)}, d^{(0)}, c_2^{(0)}, c_3^{(0)}$)

### 3.1. Exact Saddle-Point Expansion to $O(N^0)$

After integrating out the $N-2$ neutral fields $\vec\eta$ exactly, the generating functional in any background $(A_\mu, g_{\mu\nu})$ is
$$Z_E[A, g] = \int \mathcal{D}\bar\phi_1\,\mathcal{D}\bar\phi_2\,\mathcal{D}\sigma\,\exp\!\left(-N\mathcal{S}_0[\bar\phi_1, \bar\phi_2, \sigma; A, g] + \operatorname{Tr}\log\left(-\Delta_g + \frac{1}{8} R + \sigma\right)\right),$$
where $\Phi = \sqrt{\frac{N}{2}}(\bar\phi_1 + i\bar\phi_2)$. Expanding $(\bar\phi_1, \bar\phi_2, \sigma)$ around the exact leading-order saddle $(\bar\phi_{1,*}, \bar\phi_{2,*}, \sigma_*)$ of $\mathcal{S}_0$ by $\frac{1}{\sqrt{N}}(\delta\phi_1, \delta\phi_2, \delta\sigma)$ gives the exact $O(N^0)$ generating functional (no 2-loop omission: all $\vec\eta$-resummations, triangles, and boxes are generated automatically by differentiating $\Pi[\sigma_*[A]]$ inside the $3\times 3$ Hessian $\mathcal{M}_3$):
$$W_E^{(0)}[A, g] = \frac{1}{2}\operatorname{Tr}\log \mathcal{M}_3[\bar\phi_{1,*}, \bar\phi_{2,*}, \sigma_*; A, g] - \operatorname{Tr}\log\left(-\Delta_g + \frac{1}{8} R + \sigma_*[A, g]\right). \tag{3.1}$$
In flat Euclidean space at $\mu = 1$, the homogeneous saddle has $\sigma_* = 1$, $\bar\phi_{1,*} = \overline\Phi \equiv \frac{1}{\sqrt{4\pi}}$ (matching $\rho_0^2 = \frac{N}{2}\overline\Phi^2 = \frac{N}{8\pi}$), $\bar\phi_{2,*} = 0$, $\Pi(q^2, 1) = \frac{\arctan(q/2)}{8\pi q}$, and (after the basis transformation $\delta\phi_2 \to i\delta\tilde\phi_2$ taking the Hermitian off-diagonal $\pm 2 i q_0$ into real antisymmetric $\mp 2 q_0$):
$$\mathcal{M}_3^{(0)}(q) = \begin{pmatrix} -\Pi(q^2, 1) & \overline\Phi & 0 \\ \overline\Phi & q^2 & -2 q_0 \\ 0 & 2 q_0 & q^2 \end{pmatrix}, \qquad D(q) \equiv -\det\mathcal{M}_3^{(0)}(q) = \Pi(q^2, 1)(q^4 + 4 q_0^2) + \overline\Phi^2 q^2 > 0.$$
Subtracting the $\mu = 0$ vacuum and the mass-tuning linear divergence $-\frac{\Lambda}{6\pi^2}\mu^2$ reproduces `arXiv:2409.06781` Eq. (3.12):
$$V^{(0)}(1) = -\frac{c_1^{(0)}}{6} = -0.00280936012512279493\dots, \qquad c_1^{(0)} = +0.01685616075073676955\dots \tag{3.2}$$

### 3.2. Exact Order-$N^0$ Gauge Contact Terms $b^{(0)}$ and $d^{(0)}$

Consider a purely transverse spatial background gauge field $A_\mu^{\text{E}} = (-i, 0, A_2(\tau, x_1))$ carrying Euclidean momentum $k = (k_0, k_1, 0)$ (so $k_2 = 0$). In the CJS basis, the Goldstone pole cancels identically from the transverse correlator:
$$S_{E,\mathrm{EFT}}[A_2] = \frac{1}{2}\int\frac{\mathrm{d}^3 k}{(2\pi)^3}\left[\frac{c_1}{2} + (b + d) k_0^2 + b k_1^2 + O(k^4)\right]|A_2(k)|^2.$$
Because $A_2$ enters the LO saddle only quadratically ($X^2 = 1 - A_2^2$), $\delta^{(1)}\bar\Phi_* = \delta^{(1)}\sigma_* = 0$; the $2k$-momentum part of $\delta^{(2)}(\bar\Phi_*, \sigma_*)$ has vanishing trace against translation-invariant $G_3(q)$, while the zero-momentum part is $k$-independent and affects only $c_1^{(0)}$. Hence the $O(k^2)$ terms $b^{(0)}$ and $d^{(0)}$ receive contributions purely from the 1-loop bubble of the $(\hat\phi_1, \hat\phi_2)$ lower-right $2\times 2$ block $g(q) = \begin{pmatrix} a & -b_g \\ b_g & c \end{pmatrix}$ of $G_3(q) = [\mathcal{M}_3^{(0)}(q)]^{-1}$, where
$$a(q) = \frac{q^2\Pi(q^2,1)}{D(q)}, \qquad b_g(q) = -\frac{2 q_0 \Pi(q^2,1)}{D(q)}, \qquad c(q) = \frac{\overline\Phi^2 + q^2\Pi(q^2,1)}{D(q)}.$$
With symmetric routing $q \pm k/2$ and integration by parts (boundary terms vanish at both $q \to 0$ and $q \to \infty$), the exact UV- and IR-finite integral representations are:
$$b^{(0)} + d^{(0)} = 2\int\frac{\mathrm{d}^3 q}{(2\pi)^3}\,q_2^2\left[(\partial_{q_0} a)(\partial_{q_0} c) - (\partial_{q_0} b_g)^2\right], \qquad b^{(0)} = 2\int\frac{\mathrm{d}^3 q}{(2\pi)^3}\,q_2^2\left[(\partial_{q_1} a)(\partial_{q_1} c) - (\partial_{q_1} b_g)^2\right]. \tag{3.3}$$
In spherical coordinates $q_0 = q u$, $D(q, u) = A(q) + B(q) u^2$ is linear in $u^2$, so the angular integrals reduce analytically to ${}_2F_1(4, m+\frac{1}{2}; m+\frac{3}{2}; -B/A)$. High-precision evaluation (cross-checked against direct finite-difference evaluation without integration by parts, and benchmarked on a free complex scalar where Eq. (3.3) gives $b_{\mathrm{free}} = \frac{1}{24\pi}$, $d_{\mathrm{free}} = 0$) yields:
$$b^{(0)} + d^{(0)} = +0.00759123092114536113\dots, \qquad b^{(0)} = +0.00685026461858983637\dots, \qquad d^{(0)} = +0.00074096630255552475\dots \tag{3.4}$$

### 3.3. Background-Unitary Gauge Method and Exact Determination of $c_2^{(0)}$ and $c_3^{(0)}$

To determine $c_2^{(0)}$ and $c_3^{(0)}$ cleanly without $1/k$ Goldstone-pole singularities in the LO background, we introduce the two-component Euclidean background gauge field with momentum $k = (r k_1, k_1, 0)$ (ratio $r \equiv k_0/k_1 \ge 0$):
$$A_0^{\text{E}}(x) = -i\bigl(1 + \epsilon\cos(k\cdot x)\bigr), \qquad A_1^{\text{E}}(x) = -i\,\beta(r, k_1)\,\epsilon\cos(k\cdot x), \qquad A_2^{\text{E}} = 0,$$
and tune $\beta(r, k_1)$ so that the LO Goldstone background vanishes identically ($\bar\phi_{2,*}(x) \equiv 0$, equivalently $\hat\nabla_\mu\hat u^\mu = 0$ on shell). Solving the exact LO saddle equations $\mathcal{M}_3(k)(\sigma_+, \phi_{1,+}, 0)^T = (0, 2\overline\Phi, -(k_0 + \beta k_1)\overline\Phi)^T$ gives to $O(k_1^2)$:
$$\sigma_+ = 2 - \frac{r^2 + 1}{2} k_1^2, \qquad \phi_{1,+} = \overline\Phi\left(\frac{1}{2} - \frac{r^2 + 1}{6} k_1^2\right), \qquad \beta(r, k_1) = -2 r + \frac{r(r^2 + 1)}{3} k_1^2,$$
with zero-momentum $O(\epsilon^2)$ saddle shifts
$$\sigma_0^{(2)} = \frac{4 r^2 + 1}{2} - \frac{(r^2 + 1)(16 r^2 - 3)}{24} k_1^2, \qquad \phi_{1,0}^{(2)} = \overline\Phi\left(\frac{8 r^2 - 1}{16} - \frac{(r^2 - 1)(r^2 + 1)}{6} k_1^2\right).$$
Because $\bar\phi_{2,*} \equiv 0$ solves the LO Goldstone equation of motion, stationarity of $N\mathcal{S}_0$ implies that any $O(1/N)$ shift of the Goldstone background enters $W_E$ only at $O(1/N)$. Evaluating `arXiv:2207.14224` Eq. (66) (verified directly from the Ricci curvature of $\hat g_{\mu\nu}$ in Stage 1 of `verify_all.py`) gives the exact $O(\epsilon^2)$ Euclidean action density $w(r, k_1) = w_0(r) + w_2(r) k_1^2 + O(k_1^4)$:
$$w_0^{\mathrm{EFT}}(r) = -\frac{c_1}{4}(2 r^2 + 1), \qquad w_2^{\mathrm{EFT}}(r) = \frac{r^2(r^2 + 1)}{6} c_1 + (r^2 + 1) c_2 - r^2 c_3 - \frac{(2 r^2 + 1)^2}{4}(b + d). \tag{3.5}$$
At $r=0$ this gives $w_2=c_2-(b+d)/4$. At $r=1/\sqrt2$ it gives $w_2=c_1/8+3c_2/2-c_3/2-(b+d)$. Indeed the electric amplitude is proportional to $r\beta-1=-(1+2r^2)+O(k_1^2)$, so this point is electrically active.

**Longitudinal response check.** Stage 1 writes the Lorentzian covector entering the curvature terms as $(1+\epsilon\cos,-A_1\epsilon\cos,0)$, with phase $wt+k_1x$. Continuing $t=-i\tau$, $w=i r k_1$, $A_1=i\beta$ gives Euclidean components $-i(1+\epsilon\cos,\beta\epsilon\cos,0)$, as in the loop calculation. The averaged Lorentzian $c_3$ term is $c_3(w^2+A_1k_1w)$ before the overall Euclidean minus sign. It yields $c_3(r^2+\beta r)k_1^2$.

Independently, write $D=1+2r^2$. In (45) of Creminelli, Janssen and Senatore the spatial transverse tensor multiplying (47) annihilates this source, while (46) at $\mu=1,\omega^2=-r^2 k_1^2$ reads
$$
 A=\frac{c_1}{Dk_1^2}+\frac{4[r^2c_3-(1+r^2)c_2]}{D^2}+b+d
$$
through its constant term. The quadratic action from the longitudinal tensor is $-k_1^2(1-r\beta)^2 A/4$ with a half from the quadratic action and a half from averaging the cosine. Expanding the tuned $\beta$ gives (3.5), including its $c_1 k_1^2$ contribution. This independent check runs symbolically for general r. The corrected extraction at $r>0$ is
$$
 c_3=\left[r^2(1+r^2)c_1/6+(1+r^2)c_2-D^2(b+d)/4-w_2\right]/r^2 .
$$


Expanding Eq. (3.1) to $O(\epsilon^2)$ with symmetric momentum routing $q \pm k/2$ yields
$$w^{(0)}(r, k_1) = \int\frac{\mathrm{d}^3 q}{(2\pi)^3}\left[\frac{1}{2}\operatorname{Tr}\bigl(G_3(q) M_{2,0}(q; k)\bigr) - \frac{1}{8}\operatorname{Tr}\bigl(G_3(q - k/2) M_1(q; k) G_3(q + k/2) M_1(q; -k)\bigr) + \mathcal{I}_{\text{sub}}(q; k)\right], \tag{3.6}$$
where the $\vec\eta$-triangle and $\vec\eta$-box entries of $M_1[0,0] = \sigma_+ V_\triangle(q; k)$ and $M_{2,0}[0,0] = \sigma_0^{(2)} V_\triangle(q; 0) - \frac{1}{2}\sigma_+^2\bigl(I_{\square A}^{\text{even}}(q, k) + \frac{1}{2} I_{\square B}(q, k)\bigr)$ evaluate in closed rational form to $O(k^2)$ (Stage 5 of `verify_all.py`):
$$V_\triangle(q; k) = \frac{1}{8\pi(q^2 + 4)} + \frac{4(q\cdot k)^2 - (q^4 + 13 q^2 + 36)k^2}{96\pi(q^2 + 4)^3} + O(k^4),$$
$$I_{\square A}^{\text{even}}(q, k) + \frac{1}{2} I_{\square B}(q, k) = \frac{q^2 + 12}{32\pi(q^2 + 4)^2} + \frac{(8 q^2 + 224)(q\cdot k)^2 - (3 q^6 + 52 q^4 + 400 q^2 + 960)k^2}{384\pi(q^2 + 4)^4} + O(k^4).$$

### 3.4. Exact Local Shift-Invariant UV Regulator and Universal Boundary Term

Because individual traces in Eq. (3.6) contain cancelling quadratic ($\pm q/(12\pi^3)$) and logarithmic ($\pm \frac{61}{72\pi^3 q}$) UV divergences at $O(k^2)$, a naive hard spherical cutoff $|q| < \Lambda$ breaks momentum-shift invariance (introducing a routing-dependent surface term $-\frac{\alpha^2}{48\pi^3}$ under $q \to q + \alpha k$ and an $\alpha=0$ shift anomaly). We enforce exact gauge, shift, and Weyl invariance by adding a local UV regulator $-\frac{1}{2 L^{p+1}}\int\sigma(-\Delta)^{p/2}\sigma$ ($p \ge 2$) to the UV action, which shifts $\Pi(q^2, 1) \to \Pi_{\mathrm{reg}}(q) = \Pi(q^2, 1) + q^p/L^{p+1}$ without altering any LO saddle parameter at $O(k^2)$.

Rescaling $q = L x$ in the UV crossover region ($L \to \infty$) with $\Pi_{\mathrm{reg}}(L x) = L^{-1} f(x)$ and $g(x) \equiv 1/f(x)$ ($g(x) \to 16 x$ as $x \to 0^+$, $g(x) \to 0$ as $x \to \infty$), an exact symbolic asymptotic expansion (Stage 5 of `verify_all.py`) establishes:
1. The $O(L^2)$ quadratic divergence vanishes identically.
2. The $O(L^1)$ linear divergence is $+\frac{r^2(r^2+1)}{9\pi^2} L$ (at $O(k_1^2)$) and $-\frac{4 r^2+1}{12\pi^2} L$ (at $O(k_1^0)$), matching $-\frac{L}{6\pi^2}\langle |\nabla\chi|^2\rangle$ identically and subtracted by the mass counterterm of Rule (S1).
3. The $O(L^0)$ UV crossover contribution is an **exact total derivative** for every smooth regulator $f(x)$:
   $$\mathcal{I}_{\mathrm{UV}}^{(0)}(x; r) = (r^2 + 1)\,\frac{\mathrm{d}}{\mathrm{d}x}\left[\frac{g'(x)}{3072\pi^3} + \frac{g(x)}{512\pi^3 x}\right] \implies \Delta w_2^{\mathrm{UV}}(r) = \int_0^\infty \mathcal{I}_{\mathrm{UV}}^{(0)}(x; r)\,\mathrm{d}x = -\frac{7(r^2 + 1)}{192\pi^3}. \tag{3.7}$$
Thus $w_2^{(0),\mathrm{exact}}(r) = w_2^{(0),\mathrm{hard}}(r) - \frac{7(r^2 + 1)}{192\pi^3}$ is completely independent of the regulator profile $f(x)$.

### 3.5. Exact Numerical Results and High-Precision Benchmarks

Evaluating Eq. (3.6) + Eq. (3.7) with 35-digit `mpmath` arithmetic across four kinematic ratios $r \in \{0, 1/\sqrt{2}, 1, \sqrt{2}\}$ (Stage 6 of `verify_all.py`) gives:

| Ratio $r$ | $w_0^{(0)}(r)$ vs $-\frac{c_1^{(0)}}{4}(2r^2+1)$ | Extracted Coefficient |
| :--- | :--- | :--- |
| $r = 0$ | $\lvert\Delta w_0\rvert = 1.004\times 10^{-17}$ | $c_2^{(0)} = -0.001215796365621992\dots$ |
| $r = 1/\sqrt{2}$ | $\lvert\Delta w_0\rvert = 1.991\times 10^{-17}$ | $c_3^{(0)} = -0.002012421299444478\dots$ |
| $r = 1$ | $\lvert\Delta w_0\rvert = 2.979\times 10^{-17}$ | $c_3^{(0)} = -0.002012421299444475\dots$ |
| $r = \sqrt{2}$ | $\lvert\Delta w_0\rvert = 4.954\times 10^{-17}$ | $c_3^{(0)} = -0.002012421299444468\dots$ |

The static value agrees within the quoted cylinder uncertainty of Dondi and Sberveglieri (3.24). The three nonstatic projections give $c_3^{(0)}\simeq -0.00201242129944448$ with spread $9.87\times10^{-18}$. The spread checks internal consistency, not an absolute quadrature error bound. I withdraw the earlier finite-$L$ comparison for the mismatched projection.

---

## 4. Test of All Dispersive Positivity Inequalities (`arXiv:2207.14224`, Eqs. (72)–(78))

We test all seven dispersive positivity bounds summarized in `arXiv:2207.14224` §3.4 (Eqs. (72)–(78)) at every order controlled by our calculation:

1. **Healthy Goldstone kinetic term ($c_1 > 0$, Eq. (72)):**
   $$c_1 = \frac{N}{2\pi} + 0.01685616075073677\dots + O(N^{-1}) > 0.$$
   **Strictly satisfied** at $O(N)$ (and reinforced by the positive $O(N^0)$ shift).

2. **Electric–magnetic splitting ($d \ge 0$, Eq. (74)):**
   $$d = 0\cdot N + 0.00074096630255552\dots + O(N^{-1}) > 0.$$
   Saturated at $O(N)$; **strictly satisfied** at its leading non-vanishing order $O(N^0)$.

3. **Electric susceptibility ($b + d \ge 0$, Eq. (75)):**
   $$b + d = 0\cdot N + 0.00759123092114536\dots + O(N^{-1}) > 0 \qquad \bigl(b^{(0)} = +0.00685026461858984\dots > 0\bigr).$$
   Saturated at $O(N)$; **strictly satisfied** at its leading non-vanishing order $O(N^0)$.

4. **Current dispersion curve ($\frac{c_2}{b+d}(1-\xi^2) - \frac{c_3}{b+d} \ge -\frac{(1-\xi^2/2)^2}{\xi^2}$ for all $\xi \in [0, 1)$, Eq. (73)):**
   Written equivalently as $c_2(1 - \xi^2) - c_3 + (b+d)\frac{(1-\xi^2/2)^2}{\xi^2} \ge 0$:
   * **At $O(N)$:** Reduces to $\frac{N}{48\pi}(1-\xi^2) \ge 0$, which holds strictly for all $\xi \in [0, 1)$ and **saturates as $\xi \to 1^-$**.
   * **At $O(N^0)$ in the critical saturation limit $\xi \to 1^-$:** The $O(N)$ term vanishes, exposing the sharp NLO positivity inequality
     $$c_3^{(0)} \le \frac{b^{(0)} + d^{(0)}}{4} \iff \tilde c_3^{(0)} \equiv \frac{c_3^{(0)}}{b^{(0)} + d^{(0)}} \le \frac{1}{4}.$$
     Our exact matched values give
     $$c_3^{(0)} = -0.00201242129944448\dots < +0.00189780773028634\dots = \frac{b^{(0)} + d^{(0)}}{4}, \qquad \tilde c_3^{(0)} = -0.2650981534\dots < +\frac{1}{4},$$
     **strictly satisfied** with positive margin $+0.00391022902973082\dots$. Since $\tilde c_2 = \frac{c_2}{b+d} \approx 0.87357\,N \gg -\frac{3}{4}$ at large $N$, the bound holds strictly for all $\xi \in [0, 1)$.

5. **Spin-2 stress-tensor positivity ($c_5 \ge 0$, Eq. (77)):**
   $$c_5 = \frac{N}{960\pi} + O(N^0) > 0.$$
   **Strictly satisfied** at $O(N)$ (and explicitly saturated by the positive neutral-pair continuum cut $\operatorname{Im} G_R^{12,12} > 0$).

6. **Vector-shear stress-tensor positivity ($c_6 \ge 0$, Eq. (78)):**
   $$c_6 = 0\cdot N + O(N^0) \ge 0.$$
   **Saturated** at $O(N)$; testing $c_6^{(0)} \ge 0$ lies at subleading $O(N^0)$ stress-response order, beyond the leading-$O(N)$ stress matching.

7. **Scalar–tensor stress positivity ($4 c_4 + 2 c_5 + c_6 \ge 4\frac{(c_2 + c_3)^2}{c_1}$, Eq. (76)):**
   At leading order $O(N)$:
   $$4 c_4^{(N)} + 2 c_5^{(N)} + c_6^{(N)} = 4\left(\frac{N}{1920\pi}\right) + 2\left(\frac{N}{960\pi}\right) + 0 = \frac{N}{240\pi}, \qquad 4\frac{(c_2^{(N)} + c_3^{(N)})^2}{c_1^{(N)}} = 4\frac{(N/(48\pi))^2}{N/(2\pi)} = \frac{N}{288\pi}.$$
   The positive excess is
   $$\left(4 c_4^{(N)} + 2 c_5^{(N)} + c_6^{(N)}\right) - 4\frac{(c_2^{(N)} + c_3^{(N)})^2}{c_1^{(N)}} = \frac{N}{1440\pi} > 0.$$
   In contrast to the tree-level single-scalar $\lambda|\phi|^6$ UV completion in `arXiv:2207.14224` §4 (which saturates Eq. (76) as $\xi \to 1^-$), the strongly coupled large-$N$ critical $O(N)$ superfluid **strictly satisfies** Eq. (76) at $O(N)$ with excess $\frac{N}{1440\pi}$, driven by the neutral $\vec\eta\vec\eta$ continuum cut.

---

## 5. Verification Summary

All symbolic identities, flat-space Feynman diagrams, continuum-cut dispersive sum rules, universal UV boundary terms, high-precision numerical integrals, and dispersive positivity inequalities are verified programmatically in [verify_all.py](verify_all.py) with archived output in [verification_output.txt](verification_output.txt).
