# Polar-crystal cavity reductions with a mixed electric profile

**Claim (`partial / illustrative model-level result`):** This submission provides two harmonic, constrained-crystal model constructions rather than a general ab-initio interacting-solid theory:
1. In the **baseline three-oscillator model** below (`static susceptibility 10/23`), only a single collective optical polarization coordinate $X$ is present and there is **no eliminated polarization or screening channel**, so single-counting of screening holds there by construction.
2. To explicitly demonstrate non-double-counted screening when a high-energy channel of the **same solid** is eliminated into the effective parameters while optical and cavity modes are retained, we also add a **two-channel model** (`## Eliminating a high-energy electronic background channel without double counting`) containing both the optical coordinate $X$ and a high-energy electronic background oscillator $Y$ eliminated into $K_{\mathrm{eff}}$ (`static susceptibility 263/588`).

I specify a harmonic polar solid with a constrained optical displacement. This example allows exact response matching rather than a fitted dielectric constant. Use units $\epsilon_0=c=1$, perfectly conducting grounded plates at $z=0,\pi$ and periodic lateral coordinates with period $2\pi$. Work in the dipole approximation with normalized real mode functions.

## Microscopic model

Each neutral cell has two opposite charges $\pm e$ with relative displacement $u_j$ along $z$, reduced mass $m_j$ and compact or cell-distributed polarization profile $w_j$. The linearized microscopic polarization is $\mathbf e_z\sum e u_j w_j$, so bound charge is minus its divergence and current is its time derivative. Model one optical branch by a rigid collective pattern $u_j=s_j X$, with $\sum m_j s_j^2=1$. This is a holonomic harmonic crystal model, equivalently the limit of infinite short-range restoring stiffness in the perpendicular coordinates. Bare short-range energy in this coordinate is $X^2/2$. Other charge transitions are absent. No measured dielectric constant is inserted.

For definiteness use the continuous array version of these cells with uniform mass density and pattern chosen so the polarization per mass-normalized displacement is
$$
F=\mathbf e_z\,C\cos x\,(\cos z+\cos 2z).
$$
Here each term has unit squared norm, $C^{-2}=\int \cos^2x\cos^2 z\,d^3r$. This fixes the charge-to-square-root-mass scale of the solid. Equivalently this model has two interpenetrating oppositely charged elastic continua with their relative motion constrained to that standing displacement. The electromagnetic calculation also works for the discrete cell functions using their exact overlaps instead.

For each $j=1,2$ define normalized fields $Z_j=C\mathbf e_z\cos x\cos jz$ and $X_j=C\mathbf e_x\sin x\sin jz$. The orthonormal combinations
$$
l_j=(-X_j+j Z_j)/\omega_j,\qquad
t_j=(jX_j+Z_j)/\omega_j,\quad \omega_j=\sqrt{1+j^2}
$$
are respectively the normalized gradient of a Dirichlet potential and a divergence-free cavity mode. Thus $F_L=\sum j l_j/\omega_j$ and $F_T=\sum c_j t_j$ with $c_j=1/\omega_j$. In particular $\|F_L\|^2=13/10$.

## Joint Hamiltonian and response

Gauss's law fixes $E_L=-F_L X$ in this notation, including the conducting boundary condition. The transverse field in the electric dipole gauge has energy $\|D_T-F_T X\|^2/2$, with the magnetic energy providing its conjugate quadratic term. This follows also by starting from the transverse Lagrangian $\sum(\dot A_j^2-\omega_j^2 A_j^2)/2-\sum c_j X\dot A_j$ (integrate the current coupling by parts), then using $D_j=-\partial L/\partial\dot A_j$ and the canonical rotation $Q_j=D_j/\omega_j$, $P_j=\omega_j A_j$. Consequently the entire coupled sector is
$$
H=\tfrac12(P_X^2+X^2)+\tfrac12\|F_L\|^2X^2+
\tfrac12\sum_j[P_j^2+(\omega_j Q_j-c_j X)^2].
$$
All orthogonal photon modes are spectators and may be kept freely if below a desired total cutoff. In coordinates $(X,Q_1,Q_2)$ the Hessian is
$$
K=\begin{pmatrix}3&-1&-1\\-1&2&0\\-1&0&5\end{pmatrix}.
$$
The $XX$ susceptibility to a force on the optical displacement is
$$
[3-s-(2-s)^{-1}-(5-s)^{-1}]^{-1},\quad s=(\omega+i0)^2 .
$$
At zero it is $10/23$, precisely the inverse of the bare stiffness plus the longitudinal contribution. This cancellation of the static transverse terms is a useful double-counting test.

## Low-energy modes

Take the two smallest roots of
$$
(3-s)(2-s)(5-s)-(5-s)-(2-s)=0 .
$$
There is one root in each of $(0,2),(2,5),(5,8)$ by the endpoint signs and the degree. At each root normalize $u_s=(1,(2-s)^{-1},(5-s)^{-1})$. The canonical transformation with these orthonormal columns acts on momenta and coordinates together. Keeping the first two coordinates $q_s,p_s$ yields
$$
H_{\rm low}=\frac12\sum_{s<5}(p_s^2+s q_s^2)
$$
up to a vacuum constant and independent low spectator photons. For each $s$ the electric field multiplying $q_s$ is
$$
-(u_s)_0 F_L+\sum_{j=1}^2[\omega_j (u_s)_j-c_j(u_s)_0]t_j.
$$
Both transverse coefficients are nonzero and their relative magnitude depends on the matter-shifted pole. Each normal coordinate carries its own longitudinal field too. The Hamiltonian is exact on the coupled low-excitation sector with the omitted oscillator in its vacuum. For driven response the high pole contributes the analytic term $|(u_{s_3})_0|^2/(s_3-s)$, bounded by $1/(s_3-S)$ on $|s|\le S<s_3$. Keep that term as a background response if required.

The material parameters contain no Coulomb depolarization, photon dressing or active phonon screening. Electrostatics appears once through the longitudinal projection. The transverse square is retained in full and generates dynamical dressing by diagonalization. Projecting onto the hybrid modes already includes the active polarization, so one must not add a further susceptibility from the same cells. In this single-polarization-coordinate model there is no non-retained polarization or screening channel, so avoiding double counting holds by construction rather than by eliminating a high-energy degree of freedom. The model is deliberately harmonic and constrained; it does not substitute an empirical material fit for microscopic matching.

## Eliminating a high-energy electronic background channel without double counting

To exhibit non-trivial separation between eliminated background screening and retained optical-cavity screening within the **same** solid, augment the crystal with a high-energy electronic background oscillator $Y$ (bare frequency $\Omega_e$, coupling amplitude $\eta$) sharing the same microscopic polarization pattern $P = F(X + \eta Y)$:
$$
H_{\mathrm{full}} = \tfrac{1}{2}\bigl(P_X^2 + X^2 + P_Y^2 + \Omega_e^2 Y^2\bigr) + \tfrac{1}{2}\|F_L\|^2 (X + \eta Y)^2 + \tfrac{1}{2}\sum_{j=1}^2\bigl[P_j^2 + (\omega_j Q_j - c_j(X+\eta Y))^2\bigr].
$$
With $\|F_L\|^2 = 13/10$, $c_1^2 + c_2^2 = 7/10$, so $1 + \|F_L\|^2 + \sum c_j^2 = 3$, the exact $4\times 4$ microscopic Hessian in coordinates $(X, Y, Q_1, Q_2)$ is
$$
K_{\mathrm{full}} = \begin{pmatrix} 3 & 2\eta & -1 & -1 \\ 2\eta & \Omega_e^2 + 2\eta^2 & -\eta & -\eta \\ -1 & -\eta & 2 & 0 \\ -1 & -\eta & 0 & 5 \end{pmatrix} = \begin{pmatrix} K_{RR} & K_{RY} \\ K_{YR} & K_{YY} \end{pmatrix},
$$
where $R = (X, Q_1, Q_2)$ are the retained modes, $K_{YY} = \Omega_e^2 + 2\eta^2$, and $K_{RY} = \eta(2, -1, -1)^T$.

Performing Born–Oppenheimer / static Schur elimination of $Y$ ($Y = -K_{YY}^{-1}K_{YR}R$) gives the $3\times 3$ effective Hessian on $(X, Q_1, Q_2)$,
$$
K_{\mathrm{eff}} = K_{RR} - \frac{1}{K_{YY}} K_{RY} K_{YR}.
$$
This makes the screening bookkeeping completely explicit:
1. **What enters the effective parameters ($K_{\mathrm{eff}}$):** Eliminating $Y$ shifts the optical stiffness, dipole–cavity couplings, and effective cavity block by $-\frac{\eta^2}{K_{YY}}(2,-1,-1)^T(2,-1,-1)$, screening the static longitudinal depolarization from $\|F_L\|^2$ to $\|F_L\|^2 / \varepsilon_{L,\infty}$ with high-energy electronic dielectric factor $\varepsilon_{L,\infty} = 1 + (\eta^2/\Omega_e^2)\|F_L\|^2$.
2. **What is generated by the retained modes ($X, Q_1, Q_2$):** All dynamical transverse photon dressing, polariton level repulsion, and optical screening come exclusively from diagonalizing $K_{\mathrm{eff}}$; no second phenomenological $\varepsilon_\infty$ or electronic susceptibility is applied on top of $K_{\mathrm{eff}}$.

**Exact static match and dynamic bound.** By the Schur complement identity, the static $3\times 3$ Green's block of $H_{\mathrm{full}}$ equals $K_{\mathrm{eff}}^{-1}$ **identically** entrywise: $(K_{\mathrm{full}}^{-1})_{RR} = K_{\mathrm{eff}}^{-1}$, and in particular
$$
\chi_{XX}^{\mathrm{full}}(0) = \chi_{XX}^{\mathrm{eff}}(0) = \left(1 + \frac{\|F_L\|^2}{1 + (\eta^2/\Omega_e^2)\|F_L\|^2}\right)^{-1}.
$$
At dynamic frequency squared $s = (\omega + i0)^2$ with $|s| \le S < K_{YY}$, exact Schur algebra compares the **effective inverse operators** (the static reduced inverse $K_{\mathrm{eff}} - sI_3$ versus the exact frequency-dependent Schur complement $M(s) - sI_3 := K_{RR} - sI_3 - K_{RY}(K_{YY} - s)^{-1}K_{YR}$):
$$
(K_{\mathrm{eff}} - sI_3) - (M(s) - sI_3) = \frac{s}{K_{YY}(K_{YY}-s)} K_{RY} K_{RY}^T,
$$
whose operator norm is bounded identically by $\frac{6\eta^2 |s|}{K_{YY}(K_{YY}-|s|)} = O(|s|/\Omega_e^4)$ (since $\|K_{RY}\|_2^2 = 6\eta^2$). *Important clarification:* this `2/153` bound controls the difference of the **effective inverse operators**, **not** the resolvent (Green's function) difference $[(K_{\mathrm{full}} - sI)^{-1}]_{RR} - (K_{\mathrm{eff}} - sI_3)^{-1}$, which diverges near the slightly shifted polariton poles inside $|s| \le 6$ (e.g., $\approx 3.1365$ vs. $3.1397$).

**Pole-position consequence (Weyl's inequality).** Every real low-energy pole $s_* \in [0, 6]$ of $K_{\mathrm{full}}$ satisfies $\det(M(s_*) - s_* I_3) = 0$, i.e., $s_*$ is an eigenvalue of the symmetric $3\times 3$ matrix $M(s_*)$. Since $\|K_{\mathrm{eff}} - M(s_*)\|_2 \le \frac{6\eta^2 s_*}{K_{YY}(K_{YY}-s_*)} \le \frac{2}{153}$ for all $s_* \in [0, 6]$, **Weyl's inequality** implies that every real low-energy pole $s_* \in [0, 6]$ of $K_{\mathrm{full}}$ lies within distance at most $\frac{2}{153}$ of an eigenvalue of $K_{\mathrm{eff}}$ (verified directly in `check.py` via exact rational characteristic-polynomial bracketing).

For concrete parameters $\Omega_e^2 = 100, \eta = 2$ ($K_{YY} = 108$, verified in exact `Fraction` arithmetic in `check.py`), $\varepsilon_{L,\infty} = 263/250$, $\chi_{XX}(0) = 263/588$ identically in both the $4\times 4$ full and $3\times 3$ reduced models, and the dynamical effective-inverse-operator discrepancy (and hence real low-energy pole shift on $[0, 6]$) is bounded by $\frac{24\cdot 6}{108\cdot 102} = \frac{2}{153} \approx 0.0131$.
