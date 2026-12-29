# PC-14096 · Positive-frequency QNM features and near-horizon excitation rebounds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14096) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11902#issuecomment-8172320503) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/d0a9b893b68350649fb6c88f17f4ba315f22a06a/problems/PC-014096-schwarzschild-unruh-qnm-resonances)

## 1. Problem Setup, Conventions, and Regge–Wheeler Scattering Framework

Consider a massless, minimally coupled real scalar field $\phi(x)$ on the fixed four-dimensional asymptotically flat Schwarzschild exterior ($r > 2M$, in geometric-quantum units $G = c = \hbar = 1$):
$$ds^2 = -f(r)\,dt^2 + f(r)^{-1}\,dr^2 + r^2\left(d\theta^2 + \sin^2\theta\,d\varphi^2\right), \qquad f(r) = 1 - \frac{2M}{r}.$$
The tortoise coordinate
$$r_*(r) = r + 2M\ln\!\left(\frac{r}{2M} - 1\right), \qquad \frac{dr_*}{dr} = \frac{1}{f(r)},$$
maps $(2M, \infty)$ onto $(-\infty, +\infty)$, with the photon sphere at $r = 3M$ ($f(3M) = 1/3$, $r_*(3M) = (3 - 2\ln 2)M \approx 1.613706\,M$). The surface gravity, Hawking temperature, and inverse Hawking temperature are
$$\kappa = \frac{1}{4M}, \qquad T_H = \frac{\kappa}{2\pi} = \frac{1}{8\pi M}, \qquad \beta_H = \frac{1}{T_H} = 8\pi M.$$
The photon-sphere orbital frequency and Lyapunov exponent coincide in Schwarzschild:
$$\Omega_{\mathrm{ph}} = \lambda_{\mathrm{ph}} = \frac{1}{3\sqrt{3}\,M} \approx \frac{0.19245009}{M}, \qquad T_{\mathrm{ph}} = \frac{2\pi}{\Omega_{\mathrm{ph}}} = 6\pi\sqrt{3}\,M \approx 32.648389\,M.$$

### 1.1 Regge–Wheeler Radial Equation and Jost Solutions

Separating variables via $\phi_{\omega\ell m}(t,r,\theta,\varphi) = (4\pi\omega)^{-1/2} r^{-1}\psi_{\omega\ell}(r)\, Y_{\ell m}(\theta,\varphi) e^{-i\omega t}$ ($\omega > 0$) reduces $\Box\phi = 0$ to the one-dimensional Regge–Wheeler equation
$$\left[\frac{d^2}{dr_*^2} + \omega^2 - V_\ell(r)\right]\psi_{\omega\ell}(r) = 0, \qquad V_\ell(r) = f(r)\left(\frac{\ell(\ell+1)}{r^2} + \frac{2M}{r^3}\right). \tag{1.1}$$
Because $V_\ell(r) > 0$ everywhere for $r > 2M$ with a single maximum ($r_{\max,0} = \frac{8}{3}M$, $V_0^{\max} = \frac{27}{1024 M^2}$; $r_{\max,\ell} \to 3M^-$ as $\ell\to\infty$), $V_\ell(r)$ is a **single repulsive barrier** rather than a two-wall cavity.

We introduce the two canonical **Jost solutions** $h_\ell(\omega, r)$ (horizon-ingoing) and $g_\ell(\omega, r)$ (infinity-outgoing) defined by
$$h_\ell(\omega, r) \sim e^{-i\omega r_*} \quad (r_* \to -\infty), \qquad g_\ell(\omega, r) \sim e^{+i\omega r_*} \quad (r_* \to +\infty). \tag{1.2}$$
For real $\omega \neq 0$, their opposite-end asymptotics define the Jost scattering coefficients $A_{\mathrm{in},\ell}, A_{\mathrm{out},\ell}, B_{\mathrm{out},\ell}, B_{\mathrm{in},\ell}$:
$$h_\ell(\omega, r) \sim A_{\mathrm{in},\ell}(\omega) e^{-i\omega r_*} + A_{\mathrm{out},\ell}(\omega) e^{+i\omega r_*} \quad (r_* \to +\infty), \tag{1.3a}$$
$$g_\ell(\omega, r) \sim B_{\mathrm{out},\ell}(\omega) e^{+i\omega r_*} + B_{\mathrm{in},\ell}(\omega) e^{-i\omega r_*} \quad (r_* \to -\infty). \tag{1.3b}$$

Evaluating the constant Wronskian $W[u, v] \equiv u\,\partial_{r_*} v - v\,\partial_{r_*} u$ at $r_* \to \pm\infty$ yields the exact identities (analytically continued throughout overlapping domains of holomorphy in $\mathbb{C}$):
$$W_\ell(\omega) \equiv W[h_\ell(\omega), g_\ell(\omega)] = 2i\omega\, A_{\mathrm{in},\ell}(\omega) = 2i\omega\, B_{\mathrm{out},\ell}(\omega) \implies A_{\mathrm{in},\ell}(\omega) = B_{\mathrm{out},\ell}(\omega), \tag{1.4}$$
$$W[h_\ell(\omega), g_\ell(-\omega)] = -2i\omega\, A_{\mathrm{out},\ell}(\omega) = +2i\omega\, B_{\mathrm{in},\ell}(-\omega) \implies B_{\mathrm{in},\ell}(\omega) = -A_{\mathrm{out},\ell}(-\omega), \tag{1.5}$$
$$W[h_\ell(\omega), h_\ell(-\omega)] = 2i\omega \implies A_{\mathrm{in},\ell}(\omega) A_{\mathrm{in},\ell}(-\omega) - A_{\mathrm{out},\ell}(\omega) A_{\mathrm{out},\ell}(-\omega) = 1. \tag{1.6}$$
Because $V_\ell(r)$ is real for $r > 2M$, Schwarz reflection gives
$$h_\ell(\omega, r)^* = h_\ell(-\omega^*, r), \qquad g_\ell(\omega, r)^* = g_\ell(-\omega^*, r), \qquad A_{\mathrm{in/out},\ell}(\omega)^* = A_{\mathrm{in/out},\ell}(-\omega^*). \tag{1.7}$$
In particular, on the real axis $\omega \in \mathbb{R}\setminus\{0\}$, $h_\ell(\omega, r)^* = h_\ell(-\omega, r)$, $g_\ell(\omega, r)^* = g_\ell(-\omega, r)$, and $|A_{\mathrm{in},\ell}(\omega)|^2 - |A_{\mathrm{out},\ell}(\omega)|^2 = 1$.

The transmission and reflection amplitudes are
$$T_\ell(\omega) \equiv \frac{1}{A_{\mathrm{in},\ell}(\omega)} = \frac{2i\omega}{W_\ell(\omega)}, \qquad R_\ell^{\mathrm{in}}(\omega) \equiv \frac{A_{\mathrm{out},\ell}(\omega)}{A_{\mathrm{in},\ell}(\omega)}, \qquad R_\ell^{\mathrm{up}}(\omega) \equiv \frac{B_{\mathrm{in},\ell}(\omega)}{A_{\mathrm{in},\ell}(\omega)} = -\frac{A_{\mathrm{out},\ell}(-\omega)}{A_{\mathrm{in},\ell}(\omega)}, \tag{1.8}$$
satisfying exact unitarity $|T_\ell(\omega)|^2 + |R_\ell^{\mathrm{in}}(\omega)|^2 = |T_\ell(\omega)|^2 + |R_\ell^{\mathrm{up}}(\omega)|^2 = 1$ for real $\omega \neq 0$, and analytic unitarity
$$T_\ell(\omega) T_\ell(-\omega) + R_\ell^{\mathrm{up}}(\omega) R_\ell^{\mathrm{up}}(-\omega) = 1. \tag{1.9}$$
The Schrödinger-normalized ($\int_{-\infty}^\infty dr_*\,\psi_{\omega_1\ell}\psi_{\omega_2\ell}^* = 2\pi\delta(\omega_1 - \omega_2)$) `in` and `up` radial modes are (matching Hodgkinson–Louko–Ottewill 2014, with $\Phi_{\omega\ell}^{\mathrm{in,up}}(r) = \psi_\ell^{\mathrm{in,up}}(\omega, r)/r$):
$$\psi_\ell^{\mathrm{in}}(\omega, r) \equiv T_\ell(\omega)\, h_\ell(\omega, r) = \frac{h_\ell(\omega, r)}{A_{\mathrm{in},\ell}(\omega)}, \qquad \psi_\ell^{\mathrm{up}}(\omega, r) \equiv T_\ell(\omega)\, g_\ell(\omega, r) = \frac{g_\ell(\omega, r)}{A_{\mathrm{in},\ell}(\omega)}. \tag{1.10}$$
By direct Wronskian decomposition of $g_\ell(\omega, r)$ in the basis $\{h_\ell(\omega, r), h_\ell(-\omega, r)\}$, we obtain the **exact global connection identities** valid for all $r > 2M$ and frequencies in the common analytic domain:
$$g_\ell(\omega, r) = A_{\mathrm{in},\ell}(\omega)\, h_\ell(-\omega, r) + B_{\mathrm{in},\ell}(\omega)\, h_\ell(\omega, r) \iff \psi_\ell^{\mathrm{up}}(\omega, r) = h_\ell(-\omega, r) + R_\ell^{\mathrm{up}}(\omega)\, h_\ell(\omega, r), \tag{1.11a}$$
$$h_\ell(\omega, r) = A_{\mathrm{in},\ell}(\omega)\, g_\ell(-\omega, r) + A_{\mathrm{out},\ell}(\omega)\, g_\ell(\omega, r) \iff \psi_\ell^{\mathrm{in}}(\omega, r) = g_\ell(-\omega, r) + R_\ell^{\mathrm{in}}(\omega)\, g_\ell(\omega, r). \tag{1.11b}$$

### 1.2 Wightman Functions and Sign Conventions for $S_\ell(\omega; r, r')$

Expanding the Wightman function $G^+(x, x') = \langle\phi(x)\phi(x')\rangle$ in spherical harmonics with $\tau \equiv t - t'$ (regulated by $\tau \to \tau - i0^+$) and angular separation $\gamma$ via $\sum_{m=-\ell}^\ell Y_{\ell m}(\Omega) Y_{\ell m}^*(\Omega') = \frac{2\ell+1}{4\pi} P_\ell(\cos\gamma)$,
$$G^+(x, x') = \sum_{\ell=0}^\infty \frac{2\ell+1}{4\pi}\, P_\ell(\cos\gamma)\, G_\ell^+(\tau; r, r'), \tag{1.12}$$
the Unruh-state partial-wave Wightman function (`up` modes thermally populated at $T_H = \beta_H^{-1}$, `in` modes in Boulware vacuum [Hodgkinson et al.](https://arxiv.org/abs/1401.2667)) is
$$G_{U,\ell}^+(\tau; r, r') = \int_0^\infty \frac{d\omega'}{4\pi\omega' r r'} \left[ \frac{e^{-i\omega'\tau}}{1 - e^{-\beta_H\omega'}} \psi_\ell^{\mathrm{up}}(\omega', r)\psi_\ell^{\mathrm{up}*}(\omega', r') + \frac{e^{+i\omega'\tau}}{e^{\beta_H\omega'} - 1} \psi_\ell^{\mathrm{up}*}(\omega', r)\psi_\ell^{\mathrm{up}}(\omega', r') + e^{-i\omega'\tau} \psi_\ell^{\mathrm{in}}(\omega', r)\psi_\ell^{\mathrm{in}*}(\omega', r') \right]. \tag{1.13}$$
We define the real-frequency spectral kernel by
$$S_\ell^U(\omega; r, r') \equiv \int_{-\infty}^\infty d\tau\, e^{+i\omega\tau}\, G_{U,\ell}^+(\tau; r, r'), \qquad G_{U,\ell}^+(\tau; r, r') = \int_{-\infty}^\infty \frac{d\omega}{2\pi}\, e^{-i\omega\tau}\, S_\ell^U(\omega; r, r'). \tag{1.14}$$

> **Explicit sign-convention dictionary (zero ambiguity):**
> - With $\tau = t - t'$ and $S_\ell(\omega) = \int d\tau\, e^{+i\omega\tau} G_\ell^+(\tau)$:
>   - **$\omega < 0$** ($\omega = -\Omega$, $\Omega > 0$) selects the $e^{+i\Omega\tau}$ Bose–Einstein emission term $\propto (e^{\beta_H\Omega} - 1)^{-1}$, corresponding to **absorption of real Hawking quanta / Unruh–DeWitt detector excitation** at proper energy gap $E = +\Omega/\sqrt{f(r)} > 0$.
>   - **$\omega > 0$** selects the $e^{-i\omega\tau}$ terms, corresponding to **spontaneous + stimulated emission / detector de-excitation** at proper energy gap $E = -\omega/\sqrt{f(r)} < 0$.
> - Under the opposite convention $\tilde\tau = t' - t = -\tau$ (equivalently $\tilde S_\ell(\omega) = \int d\tau\, e^{-i\omega\tau} G_\ell^+(\tau) = S_\ell(-\omega)$), the sign of $\omega$ simply flips: $\tilde S_\ell^U(\omega; r, r') = S_\ell^U(-\omega; r, r')$, so $\omega > 0$ becomes Hawking excitation and $\omega < 0$ becomes de-excitation. All physical results below are stated explicitly for both signs and for the static UDW transition rate $\dot{\mathcal{F}}_U(E; r) = \sqrt{f(r)}\, S^U(-\sqrt{f(r)} E; r, r)$ (where $E > 0$ is unambiguously excitation and $E < 0$ is de-excitation).

---

## 2. Exact Mode-Product Identities and State Decomposition

Define the analytically continued mode products
$$\mathcal{P}_\ell^{\mathrm{up}}(\omega; r, r') \equiv \psi_\ell^{\mathrm{up}}(\omega, r)\,\psi_\ell^{\mathrm{up}}(-\omega, r') = \frac{g_\ell(\omega, r)\, g_\ell(-\omega, r')}{A_{\mathrm{in},\ell}(\omega)\, A_{\mathrm{in},\ell}(-\omega)}, \tag{2.1a}$$
$$\mathcal{P}_\ell^{\mathrm{in}}(\omega; r, r') \equiv \psi_\ell^{\mathrm{in}}(\omega, r)\,\psi_\ell^{\mathrm{in}}(-\omega, r') = \frac{h_\ell(\omega, r)\, h_\ell(-\omega, r')}{A_{\mathrm{in},\ell}(\omega)\, A_{\mathrm{in},\ell}(-\omega)}. \tag{2.1b}$$
For $\Omega>0$ Fourier transformation of (1.13) gives
$$
 S_\ell^U(-\Omega;r,r')=\frac{{\cal P}^{\rm up}_\ell(-\Omega;r,r')}{2\Omega rr'(e^{\beta_H\Omega}-1)},\quad
 S_\ell^U(+\Omega;r,r')=\frac{{\cal P}^{\rm up}_\ell(\Omega;r,r')+{\cal P}^{\rm in}_\ell(\Omega;r,r')}{2\Omega rr'}+S_\ell^U(-\Omega;r',r).
$$
The first term on the right of the second formula survives in the Boulware state. The local excess is identical at opposite signs. Its small fraction near the positive maxima is a statement about origin, separate from peak identification.

## Pole diagnostic

Continue the two expressions separately from the corresponding real half-axes. At a simple positive-real-part QNM zero $z$ of $A_{\rm in}$, the residues of the two products on the diagonal are respectively $g(z)g(-z)/[A'_{\rm in}(z) A_{\rm in}(-z)]$ and the same with $h$. This follows by division at a simple zero. Multiply by the analytic thermal and kinematic factors above before taking the imaginary part. For the negative branch the mirror pole is $-z^*$, with product residues minus the conjugates. For a local conjugate pair $R/(\omega-z)+R^*/(\omega-z^*)$ the signed value at the center is $2\operatorname{Im}R/|\operatorname{Im}z|$. Dividing this by the actual spectrum gives a diagnostic of the pole contribution, which can have either sign or exceed one because the remainder interferes. No global pole expansion across a cut is required.

## Near-horizon oscillations

In fact monotonicity must fail sufficiently close to the horizon on any compact positive frequency interval of nonzero length where $|R^{\rm up}|\ge\eta>0$. Fix $\ell$ and put $x=r_*$. As $x\to-\infty$, (1.11a) gives
$$
 2\Omega r^2(e^{\beta_H\Omega}-1) S_\ell^U(-\Omega;r,r)
 =1+|R^{\rm up}|^2+2\operatorname{Re}(R^{\rm up}e^{-2i\Omega x})+o(1).
$$
The error is uniform there. The incoming Jost Volterra integral from $-\infty$ has kernel bounded by $1/\min\Omega$, hence the plane-wave error is at most $\exp(\int_{-\infty}^x |V|/\min\Omega)-1$. Unitarity bounds $R$ and the Jost integrals from either end imply continuity on positive compact intervals. Sample consecutive phases of the exponential alternating parallel and antiparallel to the reflection coefficient at a fixed interior frequency. For any prescribed finite number of such samples they can all be placed within $O(1/|x|)$ of that frequency. The prefactor and $R$ tend to common values across the samples and the rescaled contrast tends to $4|R|$. Thus the raw spectrum has arbitrarily many alternating extrema there as the horizon is approached. Their moving spacing $\pi/|x|$ between like phases is a scattering effect that does not locate a QNM.

## Measured scope and conclusion

Set $M=1$. Only coincident radii were tested. The grid uses $\Omega=0.05,0.055,\ldots,0.70$, $\ell=1,2$, $r=2.0002,2.05,2.20,2.50,2.80,2.95,3.00$ (the last a boundary check). The fundamental centers are computed by a continued fraction with a separate complex Taylor integration for the Jost data. The independent real solver checks the central spectral values. At $r=2.5$ the positive maxima near $0.32,0.51$ lie within one damping width of the respective centers. At $r=2.20,2.50,2.80,2.95,3.00$ the positive pole-pair term accounts for over half of the central values and its negative-frequency counterpart is signed negative. The excitation values decrease on that grid at these five radii. At $r=2.0002$, $\ell=1$, excitation instead rises by over a factor of 500 from $\Omega=0.20$ to $0.25$. Thus these positive peaks count as identifiable broad QNM features, with less than one part per thousand local thermal excess at the two $r=2.5$ peak samples. There is no analogous excitation peak on the stated five-radius grid. No universal monotonicity, separated-point exclusion or detector-sum visibility claim follows.


## Scope of the conclusion

Stationary local spectra for a minimally coupled massless scalar in Schwarzschild, Fourier factor exp(+iω(t−t′)). Numerical statements use only the listed diagonal samples. Separated points, all multipoles, detector sums and continuum peak exclusions remain open.

[Sources and reproduction](README.md)
