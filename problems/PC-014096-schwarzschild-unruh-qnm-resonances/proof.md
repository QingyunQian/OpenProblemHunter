# Complete Analytical and Numerical Solution to PC-014096: Stationary Scalar-Field Quasinormal Resonances in a Schwarzschild Unruh State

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
The Schrödinger-normalized ($\int_{-\infty}^\infty dr_*\,\psi_{\omega_1\ell}\psi_{\omega_2\ell}^* = 2\pi\delta(\omega_1 - \omega_2)$) `in` and `up` radial modes are (matching Hodgkinson–Louko–Ottewill 2014 [3], with $\Phi_{\omega\ell}^{\mathrm{in,up}}(r) = \psi_\ell^{\mathrm{in,up}}(\omega, r)/r$):
$$\psi_\ell^{\mathrm{in}}(\omega, r) \equiv T_\ell(\omega)\, h_\ell(\omega, r) = \frac{h_\ell(\omega, r)}{A_{\mathrm{in},\ell}(\omega)}, \qquad \psi_\ell^{\mathrm{up}}(\omega, r) \equiv T_\ell(\omega)\, g_\ell(\omega, r) = \frac{g_\ell(\omega, r)}{A_{\mathrm{in},\ell}(\omega)}. \tag{1.10}$$
By direct Wronskian decomposition of $g_\ell(\omega, r)$ in the basis $\{h_\ell(\omega, r), h_\ell(-\omega, r)\}$, we obtain the **exact global connection identities** valid for all $r > 2M$ and $\omega \in \mathbb{C}$:
$$g_\ell(\omega, r) = A_{\mathrm{in},\ell}(\omega)\, h_\ell(-\omega, r) + B_{\mathrm{in},\ell}(\omega)\, h_\ell(\omega, r) \iff \psi_\ell^{\mathrm{up}}(\omega, r) = h_\ell(-\omega, r) + R_\ell^{\mathrm{up}}(\omega)\, h_\ell(\omega, r), \tag{1.11a}$$
$$h_\ell(\omega, r) = A_{\mathrm{in},\ell}(\omega)\, g_\ell(-\omega, r) + A_{\mathrm{out},\ell}(\omega)\, g_\ell(\omega, r) \iff \psi_\ell^{\mathrm{in}}(\omega, r) = g_\ell(-\omega, r) + R_\ell^{\mathrm{in}}(\omega)\, g_\ell(\omega, r). \tag{1.11b}$$

### 1.2 Wightman Functions and Sign Conventions for $S_\ell(\omega; r, r')$

Expanding the Wightman function $G^+(x, x') = \langle\phi(x)\phi(x')\rangle$ in spherical harmonics with $\tau \equiv t - t'$ (regulated by $\tau \to \tau - i0^+$) and angular separation $\gamma$ via $\sum_{m=-\ell}^\ell Y_{\ell m}(\Omega) Y_{\ell m}^*(\Omega') = \frac{2\ell+1}{4\pi} P_\ell(\cos\gamma)$,
$$G^+(x, x') = \sum_{\ell=0}^\infty \frac{2\ell+1}{4\pi}\, P_\ell(\cos\gamma)\, G_\ell^+(\tau; r, r'), \tag{1.12}$$
the Unruh-state partial-wave Wightman function (`up` modes thermally populated at $T_H = \beta_H^{-1}$, `in` modes in Boulware vacuum [3, 5]) is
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
Because $\psi_\ell^{\mathrm{up,in}}(-\omega, r') = \psi_\ell^{\mathrm{up,in}*}(\omega, r')$ for real $\omega$, and because for $\omega = -\Omega < 0$ we have $\frac{1}{2(-\Omega)(1 - e^{+\beta_H\Omega})} = \frac{1}{2\Omega(e^{\beta_H\Omega}-1)}$, the `up`-sector thermal Fourier transform collapses into a **single globally meromorphic expression** for both $\omega > 0$ and $\omega < 0$.

### Theorem 1 (Exact Spectral, Wronskian–Green's Function, and Near-Horizon Scattering Identities)

1. **Exact state comparison:** Define
   $$K_\ell^{\mathrm{up}}(\omega; r, r') \equiv \frac{\mathcal{P}_\ell^{\mathrm{up}}(\omega; r, r')}{2\omega\left(1 - e^{-\beta_H\omega}\right) r r'}, \qquad K_\ell^{\mathrm{in}}(\omega; r, r') \equiv \frac{\mathcal{P}_\ell^{\mathrm{in}}(\omega; r, r')}{2\omega r r'}. \tag{2.2}$$
   Then on the real frequency axis $\omega \in \mathbb{R}\setminus\{0\}$, the Unruh ($U$), Hartle–Hawking ($H$), and Boulware ($B$) spectral kernels are:
   $$S_\ell^U(\omega; r, r') = K_\ell^{\mathrm{up}}(\omega; r, r') + \Theta(\omega)\, K_\ell^{\mathrm{in}}(\omega; r, r'), \tag{2.3a}$$
   $$S_\ell^H(\omega; r, r') = \frac{\mathcal{P}_\ell^{\mathrm{up}}(\omega; r, r') + \mathcal{P}_\ell^{\mathrm{in}}(\omega; r, r')}{2\omega\left(1 - e^{-\beta_H\omega}\right) r r'}, \qquad S_\ell^B(\omega; r, r') = \Theta(\omega)\,\frac{\mathcal{P}_\ell^{\mathrm{up}}(\omega; r, r') + \mathcal{P}_\ell^{\mathrm{in}}(\omega; r, r')}{2\omega r r'}. \tag{2.3b}$$
   In particular, for every $\Omega > 0$:
   $$S_\ell^U(+\Omega; r, r') = S_\ell^B(+\Omega; r, r') + S_\ell^U(-\Omega; r', r), \qquad S_\ell^H(\pm\Omega; r, r') - S_\ell^U(\pm\Omega; r, r') = \frac{\mathcal{P}_\ell^{\mathrm{in}}(\pm\Omega; r, r')}{2\Omega\left(e^{\beta_H\Omega} - 1\right) r r'}. \tag{2.4}$$
   Thus the Hartle–Hawking state obeys the KMS condition $S_\ell^H(-\omega; r', r) = e^{-\beta_H\omega} S_\ell^H(\omega; r, r')$, whereas the Unruh state breaks KMS precisely by the missing incoming thermal `in`-sector bath from $\mathscr{I}^-$.

2. **Exact Wronskian–Retarded Green's Function Identity:** Let $g_{R,\ell}(\omega; r, r') = -\frac{h_\ell(\omega, r_<) g_\ell(\omega, r_>)}{2i\omega A_{\mathrm{in},\ell}(\omega)}$ be the retarded radial Green's function solving $[\partial_{r_*}^2 + \omega^2 - V_\ell(r)] g_{R,\ell} = -\delta(r_* - r_*')$ ($r_< = \min(r,r')$, $r_> = \max(r,r')$). Then identically as analytic functions of $\omega$ and for all $r, r' > 2M$:
   $$\mathcal{P}_\ell^{\mathrm{up}}(\omega; r, r') + \mathcal{P}_\ell^{\mathrm{in}}(\omega; r, r') = \frac{h_\ell(\omega, r_<)\, g_\ell(\omega, r_>)}{A_{\mathrm{in},\ell}(\omega)} + \frac{h_\ell(-\omega, r_<)\, g_\ell(-\omega, r_>)}{A_{\mathrm{in},\ell}(-\omega)} = -2i\omega\left[g_{R,\ell}(\omega; r, r') - g_{R,\ell}(-\omega; r, r')\right]. \tag{2.5}$$
   On the real axis $\omega \in \mathbb{R}$, the state-independent spectral density (commutator spectrum) is therefore
   $$\rho_\ell(\omega; r, r') \equiv S_\ell(\omega; r, r') - S_\ell(-\omega; r', r) = \frac{1}{i r r'}\left[g_{R,\ell}(\omega; r, r') - g_{R,\ell}(-\omega; r, r')\right], \qquad \rho_\ell(\omega; r, r) = \frac{2}{r^2}\operatorname{Im} g_{R,\ell}(\omega; r, r). \tag{2.6}$$

3. **Exact Global Near-Horizon Scattering Decomposition:** For all $r, r' > 2M$ and $\omega \in \mathbb{C}$,
   $$\mathcal{P}_\ell^{\mathrm{up}}(\omega; r, r') + \mathcal{P}_\ell^{\mathrm{in}}(\omega; r, r') = h_\ell(-\omega, r) h_\ell(\omega, r') + h_\ell(\omega, r) h_\ell(-\omega, r') + R_\ell^{\mathrm{up}}(\omega)\, h_\ell(\omega, r) h_\ell(\omega, r') + R_\ell^{\mathrm{up}}(-\omega)\, h_\ell(-\omega, r) h_\ell(-\omega, r'), \tag{2.7a}$$
   $$\mathcal{P}_\ell^{\mathrm{up}}(\omega; r, r') = h_\ell(-\omega, r) h_\ell(\omega, r') + \left[1 - T_\ell(\omega) T_\ell(-\omega)\right] h_\ell(\omega, r) h_\ell(-\omega, r') + R_\ell^{\mathrm{up}}(\omega)\, h_\ell(\omega, r) h_\ell(\omega, r') + R_\ell^{\mathrm{up}}(-\omega)\, h_\ell(-\omega, r) h_\ell(-\omega, r'). \tag{2.7b}$$
   At coincident points $r = r'$ and real $\omega \in \mathbb{R}$, these simplify to
   $$|\psi_\ell^{\mathrm{up}}(\omega, r)|^2 + |\psi_\ell^{\mathrm{in}}(\omega, r)|^2 = 2|h_\ell(\omega, r)|^2 + 2\operatorname{Re}\!\left[R_\ell^{\mathrm{up}}(\omega)\, h_\ell(\omega, r)^2\right], \tag{2.8a}$$
   $$|\psi_\ell^{\mathrm{up}}(\omega, r)|^2 = \left(2 - |T_\ell(\omega)|^2\right)|h_\ell(\omega, r)|^2 + 2\operatorname{Re}\!\left[R_\ell^{\mathrm{up}}(\omega)\, h_\ell(\omega, r)^2\right]. \tag{2.8b}$$

**Proof.**
*Part 1:* Direct Fourier transformation of Eq. (1.13) using $\int d\tau\, e^{i(\omega \mp \omega')\tau} = 2\pi\delta(\omega \mp \omega')$ and the identity $(1 - e^{-\beta_H\omega})^{-1} = 1 + (e^{\beta_H\omega}-1)^{-1}$ gives Eqs. (2.3)–(2.4).
*Part 2:* From Eqs. (1.11a)–(1.11b) with $\omega \to -\omega$ and Eq. (1.5), we have $A_{\mathrm{in}}(-\omega) h(\omega, r') = g(-\omega, r') + A_{\mathrm{out}}(\omega) h(-\omega, r')$ and $A_{\mathrm{in}}(\omega) g(-\omega, r) = h(\omega, r) - A_{\mathrm{out}}(\omega) g(\omega, r)$. Multiplying and adding cancels $A_{\mathrm{out}}(\omega)$ identically:
$$h(\omega, r') g(\omega, r) A_{\mathrm{in}}(-\omega) + h(-\omega, r') g(-\omega, r) A_{\mathrm{in}}(\omega) = \left[g(-\omega, r') + A_{\mathrm{out}}(\omega) h(-\omega, r')\right] g(\omega, r) + h(-\omega, r')\left[h(\omega, r) - A_{\mathrm{out}}(\omega) g(\omega, r)\right]$$
$$= g(\omega, r) g(-\omega, r') + h(\omega, r) h(-\omega, r').$$
Dividing by $A_{\mathrm{in}}(\omega) A_{\mathrm{in}}(-\omega)$ yields $\mathcal{P}_\ell^{\mathrm{up}}(\omega; r, r') + \mathcal{P}_\ell^{\mathrm{in}}(\omega; r, r') = \frac{h_\ell(\omega, r') g_\ell(\omega, r)}{A_{\mathrm{in}}(\omega)} + \frac{h_\ell(-\omega, r') g_\ell(-\omega, r)}{A_{\mathrm{in}}(-\omega)}$. Moreover, for any two solutions $u, v$ of Eq. (1.1) at the same $\omega^2$, $u(r')v(r) - u(r)v(r') = -W[u, v]\,\Delta_\ell(\omega^2; r, r')$ where $\Delta_\ell(\omega^2; r, r')$ is even in $\omega$. Hence
$$\frac{h(\omega, r') g(\omega, r) - h(\omega, r) g(\omega, r')}{A_{\mathrm{in}}(\omega)} + \frac{h(-\omega, r') g(-\omega, r) - h(-\omega, r) g(-\omega, r')}{A_{\mathrm{in}}(-\omega)} = (-2i\omega + 2i\omega)\,\Delta_\ell(\omega^2; r, r') = 0,$$
proving symmetry in $(r, r')$ and Eq. (2.5).
*Part 3:* Substitute Eq. (1.11a) for $\psi_\ell^{\mathrm{up}}(\omega, r)$ and $\psi_\ell^{\mathrm{up}}(-\omega, r')$ into $\mathcal{P}_\ell^{\mathrm{up}} = \psi_\ell^{\mathrm{up}}(\omega, r)\psi_\ell^{\mathrm{up}}(-\omega, r')$ and apply analytic unitarity Eq. (1.9): $R_\ell^{\mathrm{up}}(\omega) R_\ell^{\mathrm{up}}(-\omega) = 1 - T_\ell(\omega) T_\ell(-\omega)$, noting $T_\ell(\omega) T_\ell(-\omega) h_\ell(\omega, r) h_\ell(-\omega, r') = \mathcal{P}_\ell^{\mathrm{in}}(\omega; r, r')$. Adding $\mathcal{P}_\ell^{\mathrm{in}}$ cancels the $-T_\ell(\omega) T_\ell(-\omega)$ term and yields Eqs. (2.7)–(2.8). $\blacksquare$

*Numerical cross-check (`verify_all.py`, Check 5):* Both Eq. (2.5) and Eq. (2.8a) hold to maximum relative error $6.62 \times 10^{-9}$ across 240 frequencies and 5 near-zone radii.

---

## 3. Analytic Continuation, IR Exactness, and Exact Cancellation of Matsubara Poles

### Theorem 2 (Complete Singularity Atlas, IR Regularity, and Exact Matsubara Cancellation)

1. **Analytic domains of Jost solutions:**
   - Writing $h_\ell(\omega, r) = e^{-i\omega r_*} \sum_{k=0}^\infty c_k(\omega) (r - 2M)^k$ ($c_0 = 1$) in Eq. (1.1) yields the exact Frobenius recursion (with $L = \ell(\ell+1)$ and $M=1$):
     $$4k(k - 4i\omega)\, c_k = -\left[4(k-1)(k-2) + (2 - 24i\omega)(k-1) - (2L+2)\right] c_{k-1} - \left[(k-2)(k-3) - 12i\omega(k-2) - L\right] c_{k-2} + 2i\omega(k-3)\, c_{k-3}. \tag{3.1}$$
     The series converges absolutely on the disk $|r - 2M| < 2M$ (encompassing the entire near zone $2M < r \le 3M$ at geometric rate $\le 2^{-k}$). Its denominators vanish solely at $k - 4iM\omega = 0$, i.e., at the negative-imaginary Matsubara frequencies $\omega = -i k\kappa = -i k/(4M)$ ($k \in \mathbb{Z}_{\ge 1}$), where the indicial difference $\rho_+ - \rho_- = 4iM\omega = k \in \mathbb{Z}_{\ge 1}$ forces a logarithmic second solution so $h_\ell(\omega, r)$ has simple poles with residue proportional to the horizon-regular outgoing solution $h_\ell(+i k\kappa, r)$:
     $$\operatorname{Res}_{\omega = -ik\kappa} h_\ell(\omega, r) = \mu_{\ell,k}\, h_\ell(+i k\kappa, r) \qquad (\mu_{\ell,k} \neq 0). \tag{3.2}$$
     (For $k=1$, $c_1(\omega) = \frac{\ell(\ell+1)+1}{2M(1 - 4iM\omega)}$ has strictly positive numerator $\ell(\ell+1) + 1 \ge 1$ for every $\ell \ge 0$.) Consequently, $h_\ell(\omega, r)$ is holomorphic in the entire closed upper half-plane $\operatorname{Im}\omega \ge 0$ and meromorphic on $\mathbb{C}$ with simple poles only at $\{-ik\kappa : k \ge 1\}$.
   - Because $V_\ell(r) \sim \ell(\ell+1)/r^2 + 2M/r^3$ is long-range, the infinity-outgoing Jost solution $g_\ell(\omega, r)$ is holomorphic in $\mathbb{C} \setminus (-i\infty, 0]$ with a logarithmic Price-tail branch cut along the negative imaginary axis $\omega \in -i[0,\infty)$ [7, 8]. By reflection, $g_\ell(-\omega, r)$ is holomorphic in $\mathbb{C} \setminus [0, +i\infty)$ with a branch cut along $+i[0, \infty)$.
   - By Schwarzschild mode stability, $A_{\mathrm{in},\ell}(\omega) = W[h_\ell, g_\ell]/(2i\omega)$ has **no zeros in $\operatorname{Im}\omega \ge 0$** (nor on $\mathbb{R}\setminus\{0\}$ by Eq. (1.6)), and its zeros in $\operatorname{Im}\omega < 0$ are the discrete simple QNM frequencies $\{\omega_{n\ell}, -\omega_{n\ell}^*\}$ ($n = 0, 1, 2, \dots$).

2. **Exact IR Regularity and Closed-Form Zero-Frequency Spectrum ($\omega \to 0$):**
   For every $\ell \ge 0$ and all $r, r' > 2M$,
   $$\psi_\ell^{\mathrm{up}}(\omega, r) = -4i\omega r\, Q_\ell\!\left(\frac{r}{M} - 1\right) + O(\omega^2), \qquad \psi_\ell^{\mathrm{in}}(\omega, r) = O(\omega^{\ell+1}) \quad \text{with } \psi_0^{\mathrm{in}}(\omega, r) = -2i\omega r + O(\omega^2), \tag{3.3}$$
   where $Q_\ell(z)$ is the Legendre function of the second kind. Consequently, $S_\ell^U(\omega; r, r')$ is **continuous and strictly finite at $\omega = 0$** for all $\ell \ge 0$ (with a slope kink at $\omega=0$ for $\ell=0$ from $\Theta(\omega) K_0^{\mathrm{in}} = 2\omega\Theta(\omega) + O(\omega^2)$):
   $$S_\ell^U(0; r, r') = K_\ell^{\mathrm{up}}(0; r, r') = \frac{1}{\pi M}\, Q_\ell\!\left(\frac{r}{M} - 1\right) Q_\ell\!\left(\frac{r'}{M} - 1\right) \qquad (\forall\,\ell \ge 0), \tag{3.4}$$
   whereas $S_0^H(0; r, r') = S_0^U(0; r, r') + \frac{1}{4\pi M}$ and $S_\ell^H(0; r, r') = S_\ell^U(0; r, r')$ for $\ell \ge 1$.
   Summing over all $\ell \ge 0$ yields the exact closed-form zero-gap static UDW detector transition rates for all $r > 2M$:
   $$\dot{\mathcal{F}}_U(E=0; r) = \left(\frac{2M}{r}\right)^2 \frac{T_{\mathrm{loc}}(r)}{2\pi}, \qquad \dot{\mathcal{F}}_H(E=0; r) = \left[\left(\frac{2M}{r}\right)^2 + 1 - \frac{2M}{r}\right] \frac{T_{\mathrm{loc}}(r)}{2\pi}, \qquad T_{\mathrm{loc}}(r) \equiv \frac{T_H}{\sqrt{f(r)}}. \tag{3.5}$$

3. **Exact Cancellation of ALL Matsubara Poles in the Unruh `up`-Sector Kernel $K_\ell^{\mathrm{up}}(\omega; r, r')$:**
   At every Matsubara frequency $\omega_k = -i k\kappa = -i k/(4M)$ ($k \in \mathbb{Z}_{\ge 1}$), approached from either side of the branch cut ($\omega = \omega_k \pm \epsilon$, $\epsilon \to 0^+$):
   - $A_{\mathrm{in},\ell}(\omega) = W[h_\ell(\omega), g_\ell(\omega)]/(2i\omega)$ inherits a simple pole from $h_\ell(\omega)$ (Eq. (3.2)) with residue $\frac{\mu_{\ell,k}}{2k\kappa} W[h_\ell(+ik\kappa), g_\ell(-ik\kappa \pm 0^+)] \neq 0$, while $g_\ell(\omega, r)$, $g_\ell(-\omega, r')$, and $A_{\mathrm{in},\ell}(-\omega)$ are finite and nonzero.
   - Hence $\mathcal{P}_\ell^{\mathrm{up}}(\omega_k \pm \epsilon; r, r') = \frac{g_\ell(\omega, r) g_\ell(-\omega, r')}{A_{\mathrm{in},\ell}(\omega) A_{\mathrm{in},\ell}(-\omega)} = O(\epsilon)$ has a **simple zero** at every $\omega_k = -i k\kappa$ (and by $\omega \to -\omega$, at every $+i k\kappa$), canceling the simple pole of $(1 - e^{-\beta_H\omega})^{-1}$ **identically**!
   - Thus **$K_\ell^{\mathrm{up}}(\omega; r, r')$ has ZERO Matsubara poles anywhere in $\mathbb{C}$** (remaining finite on both sides of the Price-tail branch cuts $\pm i(0,\infty)$). Its **only** poles in the entire complex $\omega$-plane are the simple QNM poles $\{\omega_{n\ell}, -\omega_{n\ell}^*, \omega_{n\ell}^*, -\omega_{n\ell}\}$.
   - Conversely, in $\mathcal{P}_\ell^{\mathrm{in}}(\omega; r, r') = \frac{h_\ell(\omega, r) h_\ell(-\omega, r')}{A_{\mathrm{in},\ell}(\omega) A_{\mathrm{in},\ell}(-\omega)}$, the simple poles of $h_\ell(\omega, r)$ and $A_{\mathrm{in},\ell}(\omega)$ cancel in the ratio, leaving $\mathcal{P}_\ell^{\mathrm{in}}(\omega_k \pm 0^+; r, r')$ finite and nonzero. Consequently, **the Matsubara poles embedded along the imaginary-axis branch cut in the Hartle–Hawking kernel $S_\ell^H$ arise 100% from the thermally populated `in` sector, and are completely absent in the Unruh state** (where `in` is at zero temperature).

**Proof.**
*Part 2:* At $\omega = 0$, setting $z = r/M - 1 \in (1, \infty)$ turns Eq. (1.1) for $\Phi = \psi/r$ into Legendre's equation $\frac{d}{dz}[(z^2-1)\Phi'] - \ell(\ell+1)\Phi = 0$, with general solution $c_1 P_\ell(z) + c_2 Q_\ell(z)$. Since $\psi_\ell^{\mathrm{up}}(\omega, r)$ decays as $r^{-\ell}$ in the intermediate zone $2M \ll r \ll \omega^{-1}$, it selects $Q_\ell(z)$. Near the horizon $z \to 1^+$, $Q_\ell(z) = -\frac{1}{2}\ln\frac{z-1}{2} + O(1)$ for every $\ell \ge 0$ (since $P_\ell(1) = 1$), while $R_\ell^{\mathrm{up}}(\omega) = -1 + O(\omega)$ implies $\psi_\ell^{\mathrm{up}}(\omega, r) \sim e^{i\omega r_*} + R_\ell^{\mathrm{up}}(\omega) e^{-i\omega r_*} \sim 2i\omega r_* \sim 4iM\omega\ln(\frac{r-2M}{2M}) = 4iM\omega\ln(\frac{z-1}{2})$. Matching $r\Phi_\ell^{\mathrm{up}} = c_\ell r Q_\ell(z)$ at $r \to 2M$ gives $2M c_\ell(-\frac{1}{2}) = 4iM\omega \implies c_\ell = -4i\omega$, proving Eq. (3.3) for all $\ell \ge 0$. For $\ell=0$, $h_0(0, r) = r/(2M)$ and $T_0(\omega) = -4iM\omega + O(\omega^2)$ give $\psi_0^{\mathrm{in}}(\omega, r) = -2i\omega r + O(\omega^2)$. Substituting Eq. (3.3) into Eq. (2.2) gives Eq. (3.4). For the $\ell$-sum, Parseval's theorem on $Q_\ell(z) = \frac{1}{2}\int_{-1}^1 \frac{P_\ell(t)}{z-t}dt$ gives
$$\sum_{\ell=0}^\infty \frac{2\ell+1}{2}\left[Q_\ell(z)\right]^2 = \frac{1}{4}\int_{-1}^1 \frac{dt}{(z-t)^2} = \frac{1}{2(z^2 - 1)} = \frac{M^2}{2 r^2 f(r)}.$$
Multiplying by $\sqrt{f(r)} / (2\pi^2 M)$ gives $\dot{\mathcal{F}}_U(0; r) = \frac{M}{4\pi^2 r^2 \sqrt{f(r)}} = \left(\frac{2M}{r}\right)^2 \frac{T_{\mathrm{loc}}(r)}{2\pi}$; adding the $\ell=0$ Hartle–Hawking `in`-sector contribution $\sqrt{f(r)} \cdot \frac{1}{4\pi} \cdot \frac{1}{4\pi M} = f(r)\frac{T_{\mathrm{loc}}}{2\pi}$ gives Eq. (3.5).
*Part 3:* Follows directly from Eq. (3.2) and the Wronskian representation Eq. (1.4); note that $g_\ell(-ik\kappa \pm 0^+, r) \sim e^{+k\kappa r_*}$ at $r\to\infty$ is linearly independent from the horizon-regular $h_\ell(+ik\kappa, r)$ (which grows/decays without matching the outgoing Stokes sector), so $W[h_\ell(+ik\kappa), g_\ell(-ik\kappa \pm 0^+)] \neq 0$, confirmed numerically below. $\blacksquare$

*Numerical verification (`verify_all.py`, Checks 3 & 4):* At $r=r'=2.5M$, for $\ell \in \{0,1,2\}$ and $k \in \{1,2\}$, $|\mathcal{P}_\ell^{\mathrm{up}}(\omega_k + \epsilon)|$ drops by $99.97\text{--}100.00\times$ between $\epsilon=10^{-4}$ and $10^{-6}$ (exact linear zero), $|K_\ell^{\mathrm{up}}(\omega_k + \epsilon)|$ converges to a finite nonzero limit (`0.0786500` for $\ell=0, k=1$; `0.0122846` for $\ell=1, k=1$; `0.0012830` for $\ell=2, k=1$), while $|\epsilon S_\ell^H(\omega_k + \epsilon)|$ converges to a finite nonzero pole residue (`3.0117e-3`, `1.0169e-4`, `6.3037e-7`). For the zero-gap UDW rate at $r = 2.5M$, the $\ell$-sum matches Eq. (3.5) to relative error $9.57 \times 10^{-16}$.

---

## 4. Exact QNM Pole Residues, Radial Scaling, and Exponential Thermal Suppression

### Theorem 3 (Exact QNM Residues, Radial Dependence, and Thermal-to-Vacuum Ratio)

Let $\omega_{n\ell} = \omega_{R,n\ell} - i\gamma_{n\ell}$ ($\omega_{R,n\ell} > 0$, $\gamma_{n\ell} > 0$) be a simple zero of $A_{\mathrm{in},\ell}(\omega)$ in the fourth quadrant (Q4). At $\omega = \omega_{n\ell}$, the Jost solutions become linearly dependent,
$$h_\ell(\omega_{n\ell}, r) = A_{\mathrm{out},\ell}(\omega_{n\ell})\, g_\ell(\omega_{n\ell}, r), \qquad B_{\mathrm{in},\ell}(\omega_{n\ell}) = \frac{1}{A_{\mathrm{out},\ell}(\omega_{n\ell})}, \tag{4.1}$$
and the Berti–Cardoso/Leaver quasinormal excitation factor (QNEF) [6] is
$$B_{n\ell} \equiv \frac{A_{\mathrm{out},\ell}(\omega_{n\ell})}{2\omega_{n\ell}\, A_{\mathrm{in},\ell}'(\omega_{n\ell})}. \tag{4.2}$$
Since $-\omega_{n\ell}$ lies in the upper half-plane, $A_{\mathrm{in},\ell}(-\omega_{n\ell}) \neq 0$, and every pole at $\omega_{n\ell}$ is **simple**.

1. **Exact mode-product residues at $\omega = \omega_{n\ell}$ (Q4):**
   $$\operatorname{Res}_{\omega = \omega_{n\ell}} \left(\mathcal{P}_\ell^{\mathrm{up}} + \mathcal{P}_\ell^{\mathrm{in}}\right)(\omega; r, r') = 2\omega_{n\ell}\, B_{n\ell}\, g_\ell(\omega_{n\ell}, r)\, g_\ell(\omega_{n\ell}, r') = \left(\operatorname{Res}_{\omega_{n\ell}} R_\ell^{\mathrm{up}}\right) h_\ell(\omega_{n\ell}, r)\, h_\ell(\omega_{n\ell}, r'), \tag{4.3a}$$
   $$\operatorname{Res}_{\omega = \omega_{n\ell}} \mathcal{P}_\ell^{\mathrm{in}}(\omega; r, r') = \frac{h_\ell(\omega_{n\ell}, r)\, h_\ell(-\omega_{n\ell}, r')}{A_{\mathrm{in},\ell}'(\omega_{n\ell})\, A_{\mathrm{in},\ell}(-\omega_{n\ell})}, \tag{4.3b}$$
   $$\operatorname{Res}_{\omega = \omega_{n\ell}} \mathcal{P}_\ell^{\mathrm{up}}(\omega; r, r') = 2\omega_{n\ell}\, B_{n\ell}\, g_\ell(\omega_{n\ell}, r)\, g_\ell(\omega_{n\ell}, r') - \frac{h_\ell(\omega_{n\ell}, r)\, h_\ell(-\omega_{n\ell}, r')}{A_{\mathrm{in},\ell}'(\omega_{n\ell})\, A_{\mathrm{in},\ell}(-\omega_{n\ell})}, \tag{4.3c}$$
   where the $r$-independent scattering residues are $\operatorname{Res}_{\omega_{n\ell}} R_\ell^{\mathrm{up}} = \frac{1}{A_{\mathrm{out},\ell}(\omega_{n\ell}) A_{\mathrm{in},\ell}'(\omega_{n\ell})}$ and $\operatorname{Res}_{\omega_{n\ell}} T_\ell = \frac{1}{A_{\mathrm{in},\ell}'(\omega_{n\ell})}$.
   At the mirror Q3 pole $-\omega_{n\ell}^*$, Schwarz reflection $\mathcal{P}_\ell^{\mathrm{up,in}}(-\omega^*; r, r') = [\mathcal{P}_\ell^{\mathrm{up,in}}(\omega; r, r')]^*$ gives
   $$\operatorname{Res}_{\omega = -\omega_{n\ell}^*} \mathcal{P}_\ell^{\mathrm{up,in}}(\omega; r, r') = -\left[\operatorname{Res}_{\omega = \omega_{n\ell}} \mathcal{P}_\ell^{\mathrm{up,in}}(\omega; r, r')\right]^*. \tag{4.4}$$
   (Similarly, the UHP conjugate poles at $\omega_{n\ell}^*$ and $-\omega_{n\ell}$ satisfy $\operatorname{Res}_{\omega_{n\ell}^*} K_\ell^{\mathrm{up}}(r, r') = [\operatorname{Res}_{\omega_{n\ell}} K_\ell^{\mathrm{up}}(r', r)]^*$ and $\operatorname{Res}_{-\omega_{n\ell}} K_\ell^{\mathrm{up}}(r, r') = [\operatorname{Res}_{-\omega_{n\ell}^*} K_\ell^{\mathrm{up}}(r', r)]^*$.)

2. **Exact frequency-kernel residues and universal thermal suppression:**
   $$\operatorname{Res}_{\omega = \omega_{n\ell}} K_\ell^{\mathrm{up}}(\omega; r, r') = \frac{\operatorname{Res}_{\omega_{n\ell}} \mathcal{P}_\ell^{\mathrm{up}}(\omega; r, r')}{2\omega_{n\ell}\left(1 - e^{-\beta_H\omega_{n\ell}}\right) r r'}, \qquad \operatorname{Res}_{\omega = \omega_{n\ell}} K_\ell^{\mathrm{in}}(\omega; r, r') = \frac{\operatorname{Res}_{\omega_{n\ell}} \mathcal{P}_\ell^{\mathrm{in}}(\omega; r, r')}{2\omega_{n\ell} r r'}, \tag{4.5a}$$
   $$\operatorname{Res}_{\omega = -\omega_{n\ell}^*} K_\ell^{\mathrm{up}}(\omega; r, r') = -\left[\frac{\operatorname{Res}_{\omega_{n\ell}} \mathcal{P}_\ell^{\mathrm{up}}(\omega; r, r')}{2\omega_{n\ell}\left(e^{\beta_H\omega_{n\ell}} - 1\right) r r'}\right]^*, \qquad \operatorname{Res}_{\omega = \omega_{n\ell}} S_\ell^H(\omega; r, r') = \frac{B_{n\ell}\, g_\ell(\omega_{n\ell}, r)\, g_\ell(\omega_{n\ell}, r')}{\left(1 - e^{-\beta_H\omega_{n\ell}}\right) r r'}. \tag{4.5b}$$
   The ratio of the thermal-excitation (Q3) pole residue to the vacuum-dominated (Q4) pole residue is **exact and strictly independent of $(r, r')$**:
   $$\frac{\left|\operatorname{Res}_{\omega = -\omega_{n\ell}^*} K_\ell^{\mathrm{up}}(\omega; r, r')\right|}{\left|\operatorname{Res}_{\omega = +\omega_{n\ell}} K_\ell^{\mathrm{up}}(\omega; r, r')\right|} = \left|\frac{1 - e^{-\beta_H\omega_{n\ell}}}{e^{\beta_H\omega_{n\ell}} - 1}\right| = e^{-\beta_H\operatorname{Re}\omega_{n\ell}} = e^{-8\pi M \omega_{R,n\ell}}. \tag{4.6}$$

3. **Radial dependence in $2M < r, r' \le 3M$ and resolution of near-horizon growth:**
   - Because $h_\ell(\omega_{n\ell}, r) \sim e^{-i\omega_{R,n\ell} r_*} e^{+\gamma_{n\ell}|r_*|}$ and $h_\ell(-\omega_{n\ell}, r') \sim e^{+i\omega_{R,n\ell} r_*'} e^{-\gamma_{n\ell}|r_*'|}$ as $r, r' \to 2M^+$ ($r_*, r_*' \to -\infty$), the **`in`-sector coincident residue approaches a finite, nonzero constant** at the horizon:
     $$\lim_{r \to 2M^+} \operatorname{Res}_{\omega = \omega_{n\ell}} K_\ell^{\mathrm{in}}(\omega; r, r) = \frac{1}{8 M^2 \omega_{n\ell}\, A_{\mathrm{in},\ell}'(\omega_{n\ell})\, A_{\mathrm{in},\ell}(-\omega_{n\ell})}, \tag{4.7a}$$
     whereas the **`up`-sector and Hartle–Hawking residues diverge as a power law** near the horizon:
     $$\operatorname{Res}_{\omega = \omega_{n\ell}} K_\ell^{\mathrm{up}}(\omega; r, r') \sim \frac{\operatorname{Res}_{\omega_{n\ell}} R_\ell^{\mathrm{up}}}{8 M^2 \omega_{n\ell}(1 - e^{-\beta_H\omega_{n\ell}})}\, e^{-i\omega_{n\ell}(r_* + r_*')} \propto \left(\frac{r}{2M}-1\right)^{-2M\gamma_{n\ell}}\!\left(\frac{r'}{2M}-1\right)^{-2M\gamma_{n\ell}}. \tag{4.7b}$$
   - **Why this does NOT produce a diverging real-frequency resonance:** By Eq. (2.7b), the factor $e^{-i\omega_{n\ell}(r_*+r_*')}$ is purely the analytic continuation of the **causal round-trip phase** $e^{-i\omega(r_*+r_*')}$ (which has unit modulus $|e^{-i\omega(r_*+r_*')}| = 1$ on $\mathbb{R}$) into $\operatorname{Im}\omega < 0$. The $r$-independent scattering residue $|\operatorname{Res}_{\omega_{0\ell}} R_\ell^{\mathrm{up}}|$ stays modest ($0.071\text{--}0.195$ for $\ell=0\text{--}10$), and on $\mathbb{R}$ unitarity enforces $|R_\ell^{\mathrm{up}}(\omega)| \le 1$, $|T_\ell(\omega)| \le 1$ with a smooth greybody transition $|T_\ell(\omega_{R,0\ell})|^2 \approx 1/2$.

4. **Large-$\ell$ eikonal scaling:**
   For the fundamental branch $n=0$, $\omega_{0\ell} = \left(\ell + \frac{1}{2}\right)\Omega_{\mathrm{ph}} - \frac{i}{2}\Omega_{\mathrm{ph}} + O(\ell^{-1})$, while the parabolic-barrier WKB matching constant yields
   $$|B_{0\ell}| \sim \frac{c_B}{\sqrt{\ell + 1/2}}, \qquad |\operatorname{Res}_{\omega_{0\ell}} T_\ell| \sim c_T\sqrt{\ell + 1/2}, \qquad |A_{\mathrm{in},\ell}(-\omega_{0\ell})| \sim c_A\sqrt{\ell + 1/2},$$
   with $c_B \approx 0.192$, $c_T \approx 0.0667$, $c_A \approx 2.18$ (verified at $\ell = 10$ to $0.1\%$). Hence $|\operatorname{Res}_{\omega_{0\ell}} K_\ell^{\mathrm{up}}| \propto (\ell + 1/2)^{-1/2}$, $|\operatorname{Res}_{\omega_{0\ell}} K_\ell^{\mathrm{in}}| \propto (\ell + 1/2)^{-1}$, and the thermal excitation residue decays super-exponentially in $\ell$:
   $$\left|\operatorname{Res}_{\omega = -\omega_{0\ell}^*} K_\ell^{\mathrm{up}}(\omega; r, r)\right| \propto (\ell + 1/2)^{-1/2}\, \exp\!\left(-\frac{8\pi}{3\sqrt{3}}\left(\ell + \frac{1}{2}\right)\right) \approx (\ell + 1/2)^{-1/2} \cdot 0.0890 \times (7.932\times 10^{-3})^\ell. \tag{4.8}$$

**Proof.**
Evaluating the residue of $\mathcal{P}_\ell^{\mathrm{up}} + \mathcal{P}_\ell^{\mathrm{in}}$ from Eq. (2.5) at the simple zero $A_{\mathrm{in},\ell}(\omega_{n\ell}) = 0$ immediately gives $\frac{h_\ell(\omega_{n\ell}, r_<) g_\ell(\omega_{n\ell}, r_>)}{A_{\mathrm{in},\ell}'(\omega_{n\ell})} = \frac{A_{\mathrm{out},\ell}(\omega_{n\ell})}{A_{\mathrm{in},\ell}'(\omega_{n\ell})} g_\ell(\omega_{n\ell}, r) g_\ell(\omega_{n\ell}, r') = 2\omega_{n\ell} B_{n\ell} g_\ell(\omega_{n\ell}, r) g_\ell(\omega_{n\ell}, r')$, and by Eq. (4.1) this equals $\frac{1}{A_{\mathrm{out},\ell} A_{\mathrm{in},\ell}'} h_\ell(\omega_{n\ell}, r) h_\ell(\omega_{n\ell}, r') = (\operatorname{Res}_{\omega_{n\ell}} R_\ell^{\mathrm{up}}) h_\ell(\omega_{n\ell}, r) h_\ell(\omega_{n\ell}, r')$. Evaluating the residue of Eq. (2.1b) directly gives Eq. (4.3b), and subtracting Eq. (4.3b) from Eq. (4.3a) yields Eq. (4.3c). Multiplying by the regular prefactors at $\omega_{n\ell}$ and $-\omega_{n\ell}^*$ gives Eqs. (4.5)–(4.6). $\blacksquare$

### 4.1 High-Precision Numerical Tables (Verified to 30 dps & Cauchy Contour $\le 10^{-10}$)

#### Table 1: Schwarzschild Scalar QNM Frequencies, QNEFs, Scattering Residues, and Boltzmann Factors ($M=1$)

| $\ell$ | $n$ | $M\omega_{n\ell}$ | $|A_{\mathrm{in}}(\omega_{n\ell})|$ | $|B_{n\ell}|$ | $|\operatorname{Res} R_\ell^{\mathrm{up}}|$ | $|\operatorname{Res} T_\ell|$ | $|A_{\mathrm{in}}(-\omega_{n\ell})|$ | $e^{-8\pi M\operatorname{Re}\omega_{n\ell}}$ |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 0 | 0 | $0.110454939 - 0.104895717i$ | $1.47\times 10^{-10}$ | $0.220467213$ | $0.07123917$ | $0.069173$ | $1.833880$ | $6.22850\times 10^{-2}$ |
| 0 | 1 | $0.086116919 - 0.348052448i$ | $2.27\times 10^{-8}$ | $0.091680347$ | $0.05687148$ | $0.061147$ | $1.391797$ | $1.14824\times 10^{-1}$ |
| 1 | 0 | $0.292936133 - 0.097659989i$ | $9.30\times 10^{-13}$ | $0.152387979$ | $0.08002407$ | $0.086782$ | $2.746172$ | $6.34744\times 10^{-4}$ |
| 1 | 1 | $0.264448651 - 0.306257392i$ | $6.33\times 10^{-13}$ | $0.191030112$ | $0.09282493$ | $0.119792$ | $3.350634$ | $1.29879\times 10^{-3}$ |
| 2 | 0 | $0.483643872 - 0.096758776i$ | $1.61\times 10^{-12}$ | $0.120107755$ | $0.09800733$ | $0.107759$ | $3.477325$ | $5.26044\times 10^{-6}$ |
| 2 | 1 | $0.463850579 - 0.295603937i$ | $1.39\times 10^{-12}$ | $0.266648463$ | $0.16620278$ | $0.220800$ | $6.710789$ | $8.65099\times 10^{-6}$ |
| 3 | 0 | $0.675366233 - 0.096499628i$ | $3.39\times 10^{-12}$ | $0.102009886$ | $0.11422770$ | $0.126092$ | $4.091891$ | $4.24982\times 10^{-8}$ |
| 4 | 0 | $0.867415642 - 0.096391692i$ | $2.64\times 10^{-12}$ | $0.090147079$ | $0.12871010$ | $0.142313$ | $4.629229$ | $3.40525\times 10^{-10}$ |
| 5 | 0 | $1.059611821 - 0.096336781i$ | $1.48\times 10^{-11}$ | $0.081625011$ | $0.14183950$ | $0.156961$ | $5.111899$ | $2.71848\times 10^{-12}$ |
| 10 | 0 | $2.021320267 - 0.096255773i$ | $1.34\times 10^{-13}$ | $0.059165251$ | $0.19505516$ | $0.216118$ | $7.051101$ | $8.65501\times 10^{-23}$ |

*(External benchmark check: $B_{00} = 0.212350 - 0.059275i$ and $B_{02} = 0.119355 + 0.013428i$, matching Berti & Cardoso 2006 [6] to all 5 published digits. Direct 12-point Cauchy contour integrals match Eq. (4.5) to relative error $8.2\times 10^{-11}$ at $(\ell=0, n=0, r=r'=2.5M)$, $3.4\times 10^{-12}$ at $(\ell=1, n=0, r=r'=2.5M)$, and $7.7\times 10^{-12}$ at off-diagonal $(\ell=2, n=0, r=2.2M, r'=2.8M)$.)*

#### Table 2: Radial Profile of Fundamental ($n=0$) QNM Residues and Real-Axis Breit–Wigner Weights ($r = r'$, $M=1$)

For a real-valued meromorphic function $F(\omega)$ on $\mathbb{R}$, a conjugate pole pair $(\omega_0, \omega_0^*)$ ($\omega_0 = \omega_R - i\gamma$) contributes $\frac{2(\omega-\omega_R)\operatorname{Re} R_0 + 2\gamma\operatorname{Im} R_0}{(\omega-\omega_R)^2 + \gamma^2}$, whose signed value at $\omega = \omega_R$ is $2\operatorname{Im}(R_0)/\gamma$ and whose modulus envelope is $\mathrm{env} = 2|R_0|/\gamma$.

| $\ell$ | $r/M$ | $|\operatorname{Res}_{+\omega_{0\ell}} K_\ell^{\mathrm{up}}|$ | $|\operatorname{Res}_{-\omega_{0\ell}^*} K_\ell^{\mathrm{up}}|$ | $|\operatorname{Res}_{+\omega_{0\ell}} K_\ell^{\mathrm{in}}|$ | $S_\ell^U(+\omega_R)$ | $\frac{2\operatorname{Im}(\operatorname{Res}_U^+)}{\gamma}$ | $S_\ell^U(-\omega_R)$ | $\frac{2\operatorname{Im}(\operatorname{Res}_U^-)}{\gamma}$ | $\frac{\mathrm{env}(-)}{S_\ell^U(-\omega_R)}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 2.05 | $1.590\times 10^{-1}$ | $9.902\times 10^{-3}$ | $3.075\times 10^{-2}$ | $2.835$ | $+3.206$ | $1.482\times 10^{-1}$ | $-1.859\times 10^{-1}$ | $1.274$ |
| 0 | 2.20 | $7.037\times 10^{-2}$ | $4.383\times 10^{-3}$ | $3.019\times 10^{-2}$ | $1.719$ | $+1.680$ | $7.934\times 10^{-2}$ | $-6.616\times 10^{-2}$ | $1.053$ |
| 0 | 2.50 | $3.546\times 10^{-2}$ | $2.209\times 10^{-3}$ | $2.928\times 10^{-2}$ | $1.097$ | $+0.993$ | $4.182\times 10^{-2}$ | $-2.472\times 10^{-2}$ | $1.007$ |
| 0 | 2.80 | $2.330\times 10^{-2}$ | $1.451\times 10^{-3}$ | $2.856\times 10^{-2}$ | $0.848$ | $+0.780$ | $2.747\times 10^{-2}$ | $-1.321\times 10^{-2}$ | $1.007$ |
| 0 | 3.00 | $1.871\times 10^{-2}$ | $1.166\times 10^{-3}$ | $2.817\times 10^{-2}$ | $0.748$ | $+0.709$ | $2.196\times 10^{-2}$ | $-9.501\times 10^{-3}$ | $1.012$ |
| 1 | 2.05 | $1.042\times 10^{-1}$ | $6.612\times 10^{-5}$ | $1.289\times 10^{-2}$ | $1.430$ | $+0.126$ | $7.797\times 10^{-4}$ | $-8.872\times 10^{-4}$ | $1.737$ |
| 1 | 2.20 | $5.084\times 10^{-2}$ | $3.227\times 10^{-5}$ | $1.318\times 10^{-2}$ | $1.234$ | $+1.069$ | $6.509\times 10^{-4}$ | $-6.218\times 10^{-4}$ | $1.015$ |
| 1 | 2.50 | $2.437\times 10^{-2}$ | $1.547\times 10^{-5}$ | $1.370\times 10^{-2}$ | $0.739$ | $+0.605$ | $3.277\times 10^{-4}$ | $-1.708\times 10^{-4}$ | $0.967$ |
| 1 | 2.80 | $1.510\times 10^{-2}$ | $9.586\times 10^{-6}$ | $1.416\times 10^{-2}$ | $0.542$ | $+0.429$ | $1.958\times 10^{-4}$ | $-5.574\times 10^{-5}$ | $1.003$ |
| 1 | 3.00 | $1.173\times 10^{-2}$ | $7.444\times 10^{-6}$ | $1.443\times 10^{-2}$ | $0.473$ | $+0.381$ | $1.481\times 10^{-4}$ | $-2.583\times 10^{-5}$ | $1.030$ |
| 2 | 2.05 | $7.255\times 10^{-2}$ | $3.816\times 10^{-7}$ | $8.003\times 10^{-3}$ | $0.347$ | $-1.431$ | $1.161\times 10^{-6}$ | $+4.616\times 10^{-6}$ | $6.796$ |
| 2 | 2.20 | $4.417\times 10^{-2}$ | $2.324\times 10^{-7}$ | $8.455\times 10^{-3}$ | $0.954$ | $+0.649$ | $4.303\times 10^{-6}$ | $-4.760\times 10^{-6}$ | $1.116$ |
| 2 | 2.50 | $2.090\times 10^{-2}$ | $1.100\times 10^{-7}$ | $9.359\times 10^{-3}$ | $0.609$ | $+0.504$ | $2.383\times 10^{-6}$ | $-1.464\times 10^{-6}$ | $0.954$ |
| 2 | 2.80 | $1.230\times 10^{-2}$ | $6.471\times 10^{-8}$ | $1.022\times 10^{-2}$ | $0.431$ | $+0.334$ | $1.342\times 10^{-6}$ | $-3.895\times 10^{-7}$ | $0.997$ |
| 2 | 3.00 | $9.258\times 10^{-3}$ | $4.870\times 10^{-8}$ | $1.075\times 10^{-2}$ | $0.373$ | $+0.292$ | $9.747\times 10^{-7}$ | $-1.342\times 10^{-7}$ | $1.033$ |

**Key structural discovery in Table 2 (complex Boltzmann phase inversion):**
- On the vacuum-dominated de-excitation side ($\omega = +\omega_R$), the Q4 pole gives a positive Lorentzian weight accounting for $80\text{--}91\%$ of the broad turning-point peak at $r = 2.5M$.
- On the Hawking-excitation side ($\omega = -\omega_R$), however, the thermal factor $-(e^{\beta_H\omega_{0\ell}^*} - 1)^{-1} \approx -e^{-\beta_H\omega_R} e^{-i\beta_H\gamma_{0\ell}}$ introduces a **complex Boltzmann phase rotation** of $\beta_H\gamma_{0\ell} = 8\pi M\gamma_{0\ell} \approx 2.636\text{ rad}$ ($151.1^\circ$, $\ell=0$), $2.455\text{ rad}$ ($140.6^\circ$, $\ell=1$), $2.432\text{ rad}$ ($139.3^\circ$, $\ell=2$), approaching $\frac{4\pi}{3\sqrt{3}} = 2.418\text{ rad}$ ($138.6^\circ$) as $\ell\to\infty$. This phase rotation inverts the sign of $2\operatorname{Im}(\operatorname{Res}_U^-)/\gamma$ to **negative** across $2.2M \le r \le 3M$, turning the QNM pole into a destructive/dispersive Fano-like interference against the non-resonant thermal continuum while keeping its envelope $\mathrm{env}(-)/S_\ell^U(-\omega_R) \approx 1.00$ across $2.2M \le r \le 3M$. At $r = 2.05M$, the causal phase $e^{-2i\omega_{0,2}r_*}$ grows and rotates rapidly, causing $\mathrm{env}(-)/S_2^U(-\omega_R) = 6.80$ — illustrating why bare isolated-pole Lorentzians break down near the horizon while the full real-frequency spectrum stays strictly bounded.

---

## 5. Partial-Wave and Summed Local Real-Frequency Spectra & Static UDW Detector Response

### Theorem 4 (Partial-Wave Real-Frequency Spectra Across $2M < r, r' < 3M$)

1. **Excitation / Hawking branch ($\omega < 0$, $S_\ell^U(-\Omega; r, r') = K_\ell^{\mathrm{up}}(-\Omega; r, r')$):**
   - For all $\ell \in \{0,\dots,5\}$ across $2.20M \le r \le 3M$, for $\ell \in \{0,1,2\}$ even at $r = 2.05M$, for separated near-zone points $|S_\ell^U(-\Omega; 2.2M, 2.8M)|$, and under Gaussian frequency smearing of width $\sigma \in \{0.02, 0.05, 0.15\}/M$, **$S_\ell^U(-\Omega; r, r')$ is strictly monotonically decreasing in $\Omega > 0$** from its exact IR maximum $S_\ell^U(0; r, r') = \frac{1}{\pi M} Q_\ell(r/M-1) Q_\ell(r'/M-1)$, with **zero QNM peaks**.
   - **Near-horizon sub-barrier standing-wave nodes ($r \to 2M^+$, $\ell \ge 3$):** Only when $|r_*|$ is sufficiently large that the first destructive horizon-barrier standing-wave phase $\Omega |r_* - r_*^{\mathrm{turn}}| = \pi$ occurs below the centrifugal barrier ($\Omega < \omega_{R,0\ell}$, where $|R_\ell^{\mathrm{up}}| \approx 1$) does $|\psi_\ell^{\mathrm{up}}(\Omega, r)|^2 \approx 4\sin^2(\Omega|r_* - r_*^{\mathrm{turn}}|)$ dip near zero and rebound to $O(1)$ (e.g., at $r = 2.05M$: $\ell=3$ node at $\Omega=0.657/M$ with $|\psi|^2 = 0.040$, rebound at $\Omega=0.707/M$ with $S = 3.29\times 10^{-9}$; $\ell=4$ rebound $S = 1.35\times 10^{-10}$; $\ell=5$ rebound $S = 5.34\times 10^{-12}$). This is a radius-dependent sub-barrier destructive node, not a QNM enhancement, is Boltzmann-suppressed by $>10^7$ below $S_\ell^U(0)$, and washes out completely in the $\ell$-sum.

2. **De-excitation / Vacuum-dominated branch ($\omega > 0$, $S_\ell^U(+\omega; r, r) = \rho_\ell(\omega; r, r) + S_\ell^U(-\omega; r, r)$):**
   - Each partial wave displays a broad $O(1)$ peak near the classical turning frequency $\omega \approx \sqrt{V_\ell(r)} \lesssim \omega_{R,0\ell}$ (caused by WKB Airy swelling of $|h_\ell(\omega, r)|^2$ and barrier reflection $2\operatorname{Re}[R_\ell^{\mathrm{up}} h_\ell^2]$ in Eq. (2.8)).
   - By Eq. (2.4), the fractional Unruh thermal excess at $\omega = \omega_{R,0\ell}$ is $S_\ell^U(-\omega_R)/S_\ell^U(+\omega_R) \approx e^{-\beta_H\omega_{R,0\ell}}$, meaning **$93.8\%$ ($\ell=0$), $99.95\%$ ($\ell=1$), and $>99.999\%$ ($\ell \ge 2$) of this partial-wave bump belongs to the state-independent zero-temperature Boulware vacuum density of states $\rho_\ell(\omega; r, r)$**, not spontaneous Unruh Hawking excitation.

### Theorem 5 (Summed Local Correlator, Static UDW Detector Rate, and Geodesic–QNM Ripple Duality)

Consider the full local spectrum $S^U(\omega; r, r) = \sum_{\ell=0}^\infty \frac{2\ell+1}{4\pi} S_\ell^U(\omega; r, r)$, the static UDW transition rate $\dot{\mathcal{F}}_U(E; r) = \sqrt{f(r)}\, S^U(-\sqrt{f(r)} E; r, r)$, and the local Rindler thermal baseline at $T_{\mathrm{loc}}(r) = (8\pi M\sqrt{f(r)})^{-1}$:
$$\dot{\mathcal{F}}_{\mathrm{Rind}}(E; r) = \frac{E}{2\pi\left(e^{E/T_{\mathrm{loc}}} - 1\right)} \iff S_{\mathrm{Rind}}(\pm\Omega; r) = \frac{\Omega}{2\pi f(r)\left(\pm 1 \mp e^{\mp\beta_H\Omega}\right)} \quad (\Omega > 0). \tag{5.1}$$
Define the dimensionless Rindler-normalized ratios $\mathcal{R}_-^U(\Omega; r) \equiv S^U(-\Omega; r, r)/S_{\mathrm{Rind}}(-\Omega; r) = \dot{\mathcal{F}}_U(+E; r)/\dot{\mathcal{F}}_{\mathrm{Rind}}(+E; r)$ and $\mathcal{R}^H(\Omega; r) \equiv S^H(\Omega; r, r)/S_{\mathrm{Rind}}(\Omega; r) = \rho(\Omega; r, r)/\rho_{\mathrm{Rind}}(\Omega; r)$.

1. **Exact low- and high-frequency asymptotes (black-hole shadow solid angle):**
   $$\mathcal{R}_-^U(0; r) = \left(\frac{2M}{r}\right)^2, \qquad \lim_{\Omega\to\infty} \mathcal{R}_-^U(\Omega; r) = f_{\mathrm{up}}^{\mathrm{GO}}(r) \equiv \frac{1}{2}\left[1 + \left(\frac{3M}{r} - 1\right)\sqrt{1 + \frac{6M}{r}}\right] \qquad (2M < r \le 3M). \tag{5.2}$$
   *(Proof of high-$\Omega$ limit:* In geometric optics, an outgoing null ray at radius $r \in (2M, 3M)$ launched at polar angle $\alpha$ from the outward radial direction has impact parameter $b = \frac{r}{\sqrt{f(r)}}\sin\alpha$ and escapes to $\mathscr{I}^+$—hence is time-reversed to an `in` mode from $\mathscr{I}^-$—if and only if $b < b_c = 3\sqrt{3}M$. Using the exact identity $1 - \frac{27 M^2 f(r)}{r^2} = \frac{(r-3M)^2(r+6M)}{r^3}$, the `in`-mode sky fraction is $\frac{1 - \cos\alpha_c}{2} = \frac{1}{2}[1 - (\frac{3M}{r}-1)\sqrt{1+\frac{6M}{r}}]$, whose complement is Eq. (5.2), decreasing smoothly from $1$ at $r \to 2M^+$ to $1/2$ at $r = 3M$.)

2. **Strict monotonicity of the raw static-detector excitation rate:**
   Because the maximum positive logarithmic slope of the normalized modulation satisfies $\max_{\Omega} \frac{d}{d\Omega}\ln\mathcal{R}_-^U(\Omega; r) \le 3.79\,M \ll \beta_H = 8\pi M \approx 25.133\,M$, we have
   $$\frac{d}{d\Omega}\ln S^U(-\Omega; r, r) \le -11.368\,M < 0 \qquad \forall\, r \in [2.05M, 2.95M], \quad \Omega \in [0.02, 2.40]/M. \tag{5.3}$$
   Hence **the raw static UDW detector excitation rate $\dot{\mathcal{F}}_U(E > 0; r)$ has zero local maxima and zero inflection bumps anywhere in the near zone**.

3. **Surviving collective QNM / closed null-geodesic ripples in normalized spectra and de-excitation:**
   Because in Schwarzschild the fundamental QNM full-width at half-maximum equals the multipole spacing,
   $$\lim_{\ell\to\infty}\frac{2|\operatorname{Im}\omega_{0\ell}|}{\operatorname{Re}\omega_{0,\ell+1} - \operatorname{Re}\omega_{0\ell}} = \frac{\lambda_{\mathrm{ph}}}{\Omega_{\mathrm{ph}}} = 1, \tag{5.4}$$
   individual $\ell$-resonances overlap at the blending threshold, preventing sharp isolated spikes (unlike small Schwarzschild–AdS black holes [4]). Nevertheless, coherent **periodic spectral ripples survive** in both $\mathcal{R}^H(\Omega; r)$ (equivalently Boulware/Unruh de-excitation $\dot{\mathcal{F}}_U(E<0; r)/\dot{\mathcal{F}}_{\mathrm{Rind}}(E<0; r)$) and the Boltzmann-normalized Unruh excitation ratio $\mathcal{R}_-^U(\Omega; r)$. Their frequency period is $\Delta\omega(r) = 2\pi / T_1(r)$ to $0.01\text{--}0.05\%$, where $T_1(r)$ is the exact coordinate return time of the first closed self-returning photon-sphere null geodesic ($\Delta\varphi = 2\pi$, turning at $r_t \in (r, 3M)$), converging to $\Omega_{\mathrm{ph}} = (3\sqrt{3}M)^{-1} = 0.19245/M$ as $r \to 3M^-$ — the Poisson-summed collective imprint of the fundamental QNM ladder.

#### Table 3: Converged $\ell$-Summed Near-Zone Local Spectra, Monotonicity, and Geodesic–QNM Ripple Duality ($M=1$)

| $r/M$ | $f(r)$ | $(2M/r)^2$ | $f_{\mathrm{up}}^{\mathrm{GO}}(r)$ | $\mathcal{R}_-^U(2.4)$ | $T_1^{\mathrm{geod}}(r)/M$ | $\tau_{\mathrm{FFT}}(\mathcal{R}^H)/M$ | $\tau_{\mathrm{FFT}}(\mathcal{R}_-^U)/M$ | Geodesic rel. err | $\max\frac{d\ln S^U(-\Omega)}{d\Omega}$ | Ripple $\mathcal{R}^H$ | Ripple $\mathcal{R}_-^U$ (rel.) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2.05 | 0.0244 | 0.9518 | 0.9592 | 0.9625 | 40.5252 | 40.5132 | 40.5517 | $2.95\times 10^{-4}$ | $-13.459\,M$ | $\pm 0.0150$ | $\pm 0.0197$ ($2.1\%$) |
| 2.20 | 0.0909 | 0.8264 | 0.8510 | 0.8699 | 35.6771 | 35.6609 | 35.5453 | $4.55\times 10^{-4}$ | $-12.819\,M$ | $\pm 0.0513$ | $\pm 0.0490$ ($5.8\%$) |
| 2.50 | 0.2000 | 0.6400 | 0.6844 | 0.7109 | 33.3449 | 33.3502 | 33.2347 | $1.61\times 10^{-4}$ | $-12.076\,M$ | $\pm 0.1012$ | $\pm 0.0649$ ($9.5\%$) |
| 2.80 | 0.2857 | 0.5102 | 0.5633 | 0.5891 | 32.7295 | 32.7341 | 32.7726 | $1.38\times 10^{-4}$ | $-11.579\,M$ | $\pm 0.1205$ | $\pm 0.0629$ ($11.2\%$) |
| 2.95 | 0.3220 | 0.4596 | 0.5148 | 0.5302 | 32.6529 | 32.6570 | 32.6570 | $1.28\times 10^{-4}$ | $-11.368\,M$ | $\pm 0.1271$ | $\pm 0.0596$ ($11.6\%$) |

**Observational consequence:** Even though the normalized ripple reaches $\pm 11.6\%$ relative in $\mathcal{R}_-^U$ near $r = 3M$ (comparable to, and in absolute amplitude smaller than, the state-independent local density-of-states ripple $\pm 12.7\%$), in raw static-detector excitation each period $\Delta\omega \approx 0.19245/M$ suffers a Boltzmann drop of $e^{-\beta_H\Delta\omega} \approx 7.93\times 10^{-3}$ (a factor of $126$ per oscillation cycle). Extracting even two cycles from a static UDW detector therefore requires dividing out the exponential Boltzmann envelope over $>10^4$ dynamic range—whereas in the de-excitation rate ($E < 0$), the $\pm 12\text{--}14\%$ oscillations are directly visible (consistent with the exterior $R = 4M$ oscillations found by Hodgkinson–Louko–Ottewill [3]), but are almost entirely a Boulware-vacuum geometric density-of-states effect.

---

## 6. Time-Domain Competition: QNM Ringdown vs. Universal $\tau^{-2}$ Unruh Thermal Tail

### Theorem 6 (Time-Domain Structure of $G_{U,\ell}^+(\tau; r, r)$)

Splitting the coincident partial-wave Unruh Wightman function into its imaginary (antisymmetric) and real (symmetric) parts,
$$G_{U,\ell}^+(\tau; r, r) = \operatorname{Re} G_{B,\ell}^+(\tau; r, r) + \Delta G_\ell^{U-B}(\tau; r, r) - \frac{i}{2}\, G_{R,\ell}(\tau; r, r) \qquad (\tau > 0), \tag{6.1}$$
reveals a sharp dichotomy between state-independent response and state-specific thermal fluctuations:

1. **Imaginary part (state-independent commutator / retarded Green's function):**
   $G_{R,\ell}(\tau; r, r) = \int_0^\infty \frac{d\omega}{\pi} \sin(\omega\tau)\,\rho_\ell(\omega; r, r)$ is identical in Boulware, Unruh, and Hartle–Hawking states. Deforming into the LHP picks up the QNM poles (with zero Matsubara poles), producing textbook intermediate-time QNM ringdown
   $$G_{R,\ell}^{\mathrm{QNM}}(\tau; r, r) = \frac{2}{r^2} \sum_{n=0}^\infty \operatorname{Re}\!\left[B_{n\ell}\, g_\ell(\omega_{n\ell}, r)^2\, e^{-i\omega_{n\ell}\tau}\right], \tag{6.2}$$
   followed by the Price branch-cut tail $\propto \tau^{-(2\ell+3)}$ [7, 8]. At $r = 2.5M$, $\tau = 30M$, the single fundamental mode $n=0$ of Eq. (6.2) reproduces the exact numerical Fourier integral to $0.11\%$ ($\ell=1$: $+1.8741\times 10^{-4}$ vs. $+1.8762\times 10^{-4}$) and $0.074\%$ ($\ell=2$: $+2.0134\times 10^{-3}$ vs. $+2.0149\times 10^{-3}$).

2. **State-specific Unruh thermal excess $\Delta G_\ell^{U-B}(\tau; r, r) = G_{U,\ell}^+(\tau; r, r) - G_{B,\ell}^+(\tau; r, r)$:**
   $$\Delta G_\ell^{U-B}(\tau; r, r) = \int_0^\infty \frac{d\omega}{\pi}\cos(\omega\tau)\, K_\ell^{\mathrm{up}}(-\omega; r, r). \tag{6.3}$$
   Although the fundamental QNM damping rate $\gamma_{0\ell} \approx 0.096\text{--}0.105/M$ is strictly smaller than the first Matsubara rate $\kappa = 0.25/M$ (and all Matsubara poles cancel in $K_\ell^{\mathrm{up}}$), the half-line integrand $K_\ell^{\mathrm{up}}(-\omega; r, r)$ has a **nonzero linear slope at $\omega = 0^+$**:
   $$\left.\frac{\partial}{\partial\omega} K_\ell^{\mathrm{up}}(-\omega; r, r)\right|_{\omega=0^+} = -\frac{\beta_H}{2}\, K_\ell^{\mathrm{up}}(0; r, r) = -4\,\left[Q_\ell\!\left(\frac{r}{M}-1\right)\right]^2. \tag{6.4}$$
   Integrating Eq. (6.3) by parts twice therefore establishes an **exact universal $\tau^{-2}$ thermal IR tail for every $\ell \ge 0$**:
   $$\Delta G_\ell^{U-B}(\tau; r, r) = \frac{4\, K_\ell^{\mathrm{up}}(0; r, r)}{\tau^2} + O(\tau^{-4}) = \frac{4}{\pi M}\,\frac{\left[Q_\ell(r/M-1)\right]^2}{\tau^2} + O(\tau^{-4}) \qquad (\tau \to \infty). \tag{6.5}$$
   Because the exponentially damped thermal QNM contribution ($\propto e^{-\beta_H\omega_{R,0\ell}} e^{-\gamma_{0\ell}\tau}$) is both Boltzmann-suppressed and subdominant to Eq. (6.5), **$\Delta G_\ell^{U-B}(\tau; r, r)$ remains strictly positive and monotonically decreasing with zero sign changes and zero local maxima** across $\tau \in [0.5M, 60M]$ (`verify_all.py`, Check 6: at $\tau = 60M$, $\Delta G_\ell^{U-B}/(4K_\ell^{\mathrm{up}}(0)/\tau^2) = 0.9173$ for $\ell=0$, $0.9787$ for $\ell=1$, $0.9883$ for $\ell=2$). Notice how this contrasts with static de Sitter and planar BTZ black holes [9], where the absence of an open asymptotically flat infinity removes the $\omega=0$ slope kink and allows canonical-temperature thermal correlators to exhibit pure QNM-governed exponential relaxation.

---

## 7. Exact Physical Contrast with the Sonic-Horizon Analogue

The problem asks specifically for *"the state-specific strength of the gravitational effect suggested by spontaneous stationary QNM excitation in sonic-horizon analogues"* (Jacquet et al. 2023 [1]; Burkhard et al. 2025 [2]). Our analysis isolates **four exact, quantitative structural obstructions** explaining why the prominent stationary QNM peak observed in polariton sonic-horizon analogues does **not** carry over as a resonant Hawking-excitation peak in 4D Schwarzschild:

| Mechanism | Polariton Sonic-Horizon Analogue ([1, 2]) | 4D Schwarzschild Unruh State (PC-014096) |
|---|---|---|
| **Norm structure & scattering unitarity** | Attractive defect creates a localized **negative-norm** resonator inside the sonic horizon tunnel-coupled to positive-norm modes: **pseudo-unitary Bogoliubov scattering** ($|R| > 1$ for negative-norm waves), giving sub-threshold parametric vacuum amplification at $\omega_{\mathrm{QNM}}$ (even above $\omega_{\max}$). | Exterior Killing field $\partial_t$ is strictly timelike everywhere for $r > 2M$: **no ergoregion, no negative-norm modes**, strictly unitary $2\times 2$ scattering ($|T_\ell|^2 + |R_\ell|^2 = 1$), zero parametric gain. |
| **Potential geometry & $Q$-factor** | Effective two-interface cavity/resonator producing a genuine Breit–Wigner transmission peak ($Q \gg 1$ regulated by polariton loss $\gamma$). | Single repulsive Regge–Wheeler barrier $V_\ell(r)$ open to absorption at $r_* \to -\infty$: greybody transmission $|T_\ell(\omega)|^2$ is a smooth step ($|T_\ell(\omega_{R,0\ell})|^2 \approx 1/2$, no peak); low-$Q$ fundamental modes ($Q_{00} = 0.526$, $Q_{01} = 1.500$) and multipole blending $\lambda_{\mathrm{ph}}/\Omega_{\mathrm{ph}} = 1$ (unlike small SAdS cavities [4]). |
| **Thermal scale vs. QNM frequency** | Tunable pump/flow geometry places $\omega_{\mathrm{QNM}}$ accessible to vacuum parametric mixing without prohibitive thermal suppression. | Hawking temperature $T_H = (8\pi M)^{-1}$ is geometrically locked far below QNMs: $T_H/\Omega_{\mathrm{ph}} = \frac{3\sqrt{3}}{8\pi} = 0.20675$, enforcing $e^{-\beta_H\omega_{R,0\ell}} = 6.23\times 10^{-2}$ ($\ell=0$), $6.35\times 10^{-4}$ ($\ell=1$), $5.26\times 10^{-6}$ ($\ell=2$), and complex phase inversion $\beta_H\gamma_{0\ell} \approx 139^\circ\text{--}151^\circ$. |
| **Causal access & IR background** | Superluminal Bogoliubov dispersion allows direct spatial correlation measurement across the sonic horizon. | Strictly one-way event horizon; universal finite IR peak $S_\ell^U(0; r, r) = \frac{1}{\pi M} Q_\ell(r/M-1)^2$ dominates both the real-frequency excitation spectrum and the strictly positive $\tau^{-2}$ time-domain thermal excess tail. |

**Conclusion for PC-014096:** In a four-dimensional Schwarzschild black hole in the Unruh state, spontaneous stationary Hawking fluctuations in the near zone $2M < r, r' < 3M$ do **not** exhibit enhanced QNM resonance peaks in either partial-wave or local real-frequency excitation spectra or static-detector excitation rates. The QNM poles are indeed present (and free of Matsubara-pole interference in $K_\ell^{\mathrm{up}}$), and their collective eikonal sum leaves a subtle $\pm 2.1\%\text{--}11.6\%$ periodic geodesic-QNM modulation at $\Delta\omega(r) = 2\pi/T_1(r) \to \Omega_{\mathrm{ph}}$ once the exponential Hawking-Boltzmann envelope is divided out (and a $\pm 1.5\%\text{--}12.7\%$ state-independent modulation in the de-excitation rate), but the state-specific spontaneous gravitational excitation at the QNM frequencies is severely Boltzmann-suppressed ($e^{-8\pi M\operatorname{Re}\omega_{n\ell}}$), phase-inverted on the negative-frequency axis, and strictly overwhelmed by the monotonic thermal IR background.

---

## References (All Verified and Opened)

1. M. J. Jacquet, L. Giacomelli, Q. Valnais, M. Joly, F. Claude, E. Giacobino, Q. Glorieux, I. Carusotto, and A. Bramati, *"Quantum vacuum excitation of a quasi-normal mode in an analog model of black hole spacetime"*, Phys. Rev. Lett. **130**, 111501 (2023), https://arxiv.org/abs/2110.14452
2. M. Burkhard, M. Kroj, K. Falque, A. Bramati, I. Carusotto, and M. J. Jacquet, *"Stimulated Hawking effect and quasinormal mode resonance in a polariton simulator of field theory on curved spacetime"* (2025), https://arxiv.org/abs/2511.12339
3. L. Hodgkinson, J. Louko, and A. C. Ottewill, *"Static detectors and circular-geodesic detectors on the Schwarzschild black hole"*, Phys. Rev. D **89**, 104002 (2014), https://arxiv.org/abs/1401.2667
4. K. K. Ng, L. Hodgkinson, J. Louko, R. B. Mann, and E. Martín-Martínez, *"Unruh-DeWitt detector response along static and circular-geodesic trajectories for Schwarzschild-AdS black holes"*, Phys. Rev. D **90**, 064003 (2014), https://arxiv.org/abs/1406.2688
5. S. Gholizadeh Siahmazgi, P. R. Anderson, and A. Fabbri, *"Late-time behaviors of scalar field modes for a collapsing null shell spacetime and for the Unruh state in Schwarzschild spacetime"* (2025), https://arxiv.org/abs/2502.12910
6. E. Berti and V. Cardoso, *"Quasinormal ringing of Kerr black holes: The excitation factors"*, Phys. Rev. D **74**, 104020 (2006), https://arxiv.org/abs/gr-qc/0605118
7. M. Casals and A. C. Ottewill, *"Spectroscopy of the Schwarzschild Black Hole at Arbitrary Frequencies"*, Phys. Rev. Lett. **109**, 111101 (2012), https://arxiv.org/abs/1205.6592
8. M. Casals, S. Dolan, A. C. Ottewill, and B. Wardell, *"Self-Force and Green Function in Schwarzschild spacetime via Quasinormal Modes and Branch Cut"*, Phys. Rev. D **88**, 044022 (2013), https://arxiv.org/abs/1306.0884
9. D. V. Diakonov and G. S. Zverev, *"On the late time behavior of thermal two point function in curved space-time"* (2025), https://arxiv.org/abs/2509.02181
