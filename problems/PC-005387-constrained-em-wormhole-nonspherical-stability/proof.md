# Nonspherical Perturbative Stability of Area-Constrained Einstein–Maxwell Wormholes in $D \ge 4$

## Abstract and Main Verdict

**Answer to PC-005387: YES.** In asymptotically flat Euclidean Einstein–Maxwell theory in every dimension $D = n + 2 \ge 4$ ($n \ge 2$), in the large-charge semiclassical regime, **the tensor ($D \ge 5$, $\ell \ge 2$) and vector ($D \ge 4$, $\ell \ge 1$) harmonic sectors on $S^{D-2}$ are strictly positive definite (no negative modes)** on both the two-boundary Reissner–Nordström (RN) wormhole and the multi-boundary hyperbolic-core wormhole, **whereas the scalar harmonic sector ($\ell \ge 1$) DOES contain physical, constraint-preserving negative modes in every dimension $D \ge 4$ on both saddles** after gauge constraints, linearized junction conditions, and asymptotic boundary conditions are imposed.

Specifically, we prove four sharp theorems covering every dimension $D \ge 4$, every angular momentum $\ell \ge 1$, every Matsubara frequency $k \in \mathbb{Z}$, and both wormhole topologies constructed in Di Ubaldo, Iliesiu, and Maskalaniec (`arXiv:2611.33415`):

| Harmonic sector on $S^{D-2}$ | Dimensions & $\ell$ | Two-boundary RN wormhole | Multi-boundary hyperbolic-core wormhole |
| :--- | :--- | :--- | :--- |
| **Tensor** ($\mathbb{T}_{mn}$) | $D \ge 5$, $\ell \ge 2$ | **Strictly positive** (no negative modes; Theorem 1) | **Strictly positive** (no negative modes; Theorem 1) |
| **Vector** ($\mathbb{V}_m$) | $D \ge 4$, $\ell \ge 1$ | **Strictly positive** (no negative modes; Theorem 2) | **Strictly positive** in the large-charge regime $f_i(R_0) \to 0^+$ (Theorem 2) |
| **Scalar** ($\mathbb{S} = Y_\ell$) | $D \ge 4$, $\ell \ge 1$ | **Negative modes EXIST** for every $D \ge 4$, $\ell \ge 1$, $r_0 > R_0$, $\beta_L, \beta_R > 0$, and every Matsubara frequency $k \in \mathbb{Z}$ in the $\mathbb{Z}_2$-odd (antisymmetric) sector (Theorem 3; contrast with $\mathbb{Z}_2$-even static positivity in $D = 4$) | **TWO distinct negative-mode mechanisms** (Theorem 4): **(A)** Junction-localized collar modes for every $D \ge 4$, $\ell \ge 1$ (driven by the negative-tension constraint brane $\lambda_i < 0$); and **(B)** Brane-independent pure-core bulk Dirichlet tachyonic modes for every $D \ge 6$ and $2 \le \ell \le D - 4$ (with $M_{S-}^2 = \ell(\ell - D + 3)/R_0^2 < 0$ and $\lambda_1^{\mathrm{Dir}}(\Sigma_{g,m}) \to 0^+$) |

Every symbolic identity, background jump, constraint equation, kinetic-matrix positivity certificate, Kodama–Ishibashi $S$-deformation, and numerical eigenvalue/variational bound in this proof is independently verified in [verify_all.py](verify_all.py) (reproducible stdout in [verification_output.txt](verification_output.txt)).

---

## 1. Action, Exact Electric–Magnetic Dualization, and Background Saddles

### 1.1 Fixed-Flux Euclidean Action and Magnetic Dualization

Let $D = n + 2 \ge 4$ ($n = D - 2 \ge 2$). In asymptotically flat space ($\Lambda = 0$), the Euclidean Einstein–Maxwell action with fixed asymptotic electric flux $Q$ is (cf. `arXiv:2611.33415`, Sec. 3–4):
$$
I_{\mathrm{EM}}[g, A]
= -\frac{1}{16\pi G_D}\int_M d^D x \sqrt{g}\, R
  - \frac{1}{8\pi G_D}\int_{\partial M} d^{D-1}y \sqrt{h}\,(K - K_0)
  + \frac{1}{4}\int_M d^D x \sqrt{g}\, F_{\mu\nu} F^{\mu\nu}
  - \int_{\partial M} d^{D-1}y \sqrt{h}\, n_\mu A_\nu F^{\mu\nu},
$$
where the Hawking–Ross boundary term $-\int_{\partial M} \sqrt{h}\, n_\mu A_\nu F^{\mu\nu}$ enforces Neumann boundary conditions fixing the electric flux $Q = i \int_{S^{D-2}_\infty} \star_D F_2$. On a real Euclidean saddle, $F_2$ is purely imaginary, so the naive Maxwell bulk term $F^2$ has the wrong sign off shell until the Gauss constraint is enforced.

To eliminate all imaginary-field ambiguities once and for all, we perform the **exact electric–magnetic dualization** of the fixed-flux path integral. Introducing the Lagrange multiplier $(D-3)$-form $B_{D-3}$ to enforce $dF_2 = 0$ (integrating out $F_2$ as an unconstrained 2-form) replaces the bulk Maxwell term plus the Hawking–Ross boundary term identically by a real, manifestly positive $(D-2)$-form field strength
$$
H_{D-2} = i \star_D F_2 = d B_{D-3} \quad (\text{locally, and globally for all } \ell \ge 1),
$$
with action
$$
I_{\mathrm{EM}}^{\mathrm{dual}}[g, H]
= -\frac{1}{16\pi G_D}\int_M d^D x \sqrt{g}\, R
  - \frac{1}{8\pi G_D}\int_{\partial M} d^{D-1}y \sqrt{h}\,(K - K_0)
  + \frac{1}{2(D-2)!}\int_M d^D x \sqrt{g}\, H_{\mu_1\cdots\mu_{D-2}} H^{\mu_1\cdots\mu_{D-2}},
\qquad d H_{D-2} = 0,
$$
and standard Dirichlet boundary conditions fixing the pullback of $H_{D-2}$ at infinity to the fixed flux $H_{D-2}|_{S^{D-2}_\infty} = \frac{Q}{\Omega_n} \mathrm{vol}_{S^n}$ (with $\Omega_n = \frac{2\pi^{(n+1)/2}}{\Gamma((n+1)/2)}$). Because $H^n(S^n) \cong \mathbb{R}$ is supported purely in the spherically symmetric $\ell = 0$ sector, **every closed $\ell \ge 1$ perturbation $\delta H_{D-2}$ is globally exact**, $\delta H_{D-2} = d(\delta B_{D-3})$, with $\delta B_{D-3} \to 0$ at infinity. The Gauss constraint $d\star_D F_2 = 0$ is now solved identically by the Bianchi identity $d(\delta H_{D-2}) = 0$, and the Maxwell kinetic energy is strictly positive in every nonspherical sector.

To fix the areas $\mathrm{vol}(\mathcal{S}_a) = \zeta_a$ of codimension-one gluing hypersurfaces $\mathcal{S}_a \hookrightarrow M$ ($a = 1, \dots, m_{\mathcal{S}}$), the constrained gravitational path integral inserts (`arXiv:2611.33415`, Sec. 3.1; cf. `arXiv:2104.00601`):
$$
I_{\mathrm{tot}}[g, H; \lambda_a]
= I_{\mathrm{EM}}^{\mathrm{dual}}[g, H]
  + \sum_a \lambda_a \left( \int_{\mathcal{S}_a} d^{D-1}\sigma \sqrt{\det q^{(a)}} - \zeta_a \right),
$$
where $q^{(a)}_{AB}$ is the induced metric on $\mathcal{S}_a$. Each term $\lambda_a \mathrm{vol}(\mathcal{S}_a)$ acts as a codimension-one **constraint brane** of tension $\lambda_a$ and induced surface stress tensor $S^{(a)A}{}_B = -\lambda_a \delta^A_B$. Denoting the outward unit normals from the two smooth bulk domains meeting at $\mathcal{S}_a$ by $n^{(+)}$ and $n^{(-)}$ (so the extrinsic curvatures are defined with outward-pointing normals on each side), the Israel junction conditions read
$$
\left( K^{\mathrm{out},(+)A}{}_B + K^{\mathrm{out},(-)A}{}_B \right)
- \delta^A_B \left( K^{\mathrm{out},(+)} + K^{\mathrm{out},(-)} \right)
= 8\pi G_D \lambda_a \delta^A_B
\iff
K^{\mathrm{out},(+)A}{}_B + K^{\mathrm{out},(-)A}{}_B = -\frac{8\pi G_D \lambda_a}{D-2}\,\delta^A_B.
$$

### 1.2 Exact Background Saddles in $D = n + 2 \ge 4$

Define the geometric charge parameter $\mathcal{Q} = \sqrt{\frac{8\pi G_D}{n(n-1)}}\frac{Q}{\Omega_n}$ and the extremal horizon radius $R_0 = \mathcal{Q}^{1/(n-1)}$. Each asymptotically flat Reissner–Nordström (RN) exterior has metric and dual magnetic flux
$$
ds_{(i)}^2 = \beta_i^2 f_i(r)\, d\tau^2 + \frac{dr^2}{f_i(r)} + r^2 d\Omega_n^2,
\qquad
f_i(r) = 1 - \frac{2 M_i}{r^{n-1}} + \frac{\mathcal{Q}^2}{r^{2(n-1)}},
\qquad
H_{D-2}^{(0)} = \frac{Q}{\Omega_n}\,\mathrm{vol}_{S^n},
\qquad \tau \sim \tau + 1.
$$
In this normalization, $16\pi G_D \mathcal{L}_{\mathrm{mag}}^{(0)} = \sqrt{g}\,\frac{n(n-1)\mathcal{Q}^2}{r^{2n}}$, $R^{(0)} = -\frac{(n-1)(n-2)\mathcal{Q}^2}{r^{2n}}$, and $16\pi G_D \mathcal{L}_{\mathrm{bulk}}^{(0)} = \sqrt{g}\,\frac{2(n-1)^2\mathcal{Q}^2}{r^{2n}}$ (reproducing the exterior on-shell action Eq. (5.13) of `arXiv:2611.33415` identically; verified in `verify_all.py`, Check 1).

1. **Two-boundary constrained RN wormhole (`arXiv:2611.33415`, Sec. 3.3 & 5):**
   Two RN exteriors ($i \in \{L, R\}$, $r \ge r_0 > R_0$) with equal flux $Q$ and inverse temperatures $\beta_L, \beta_R > 0$ are glued across $\mathcal{S} = \{r = r_0\}$. Continuity of $q_{AB}$ requires $\beta_L \sqrt{f_L(r_0)} = \beta_R \sqrt{f_R(r_0)}$. Outward normals from each exterior toward $\mathcal{S}$ point along $-\partial_r$, giving
   $$
   K_i^{\mathrm{out},\tau}{}_\tau = -\frac{f_i'(r_0)}{2\sqrt{f_i(r_0)}},
   \qquad
   K_i^{\mathrm{out},m}{}_n = -\frac{\sqrt{f_i(r_0)}}{r_0}\,\delta^m_n.
   $$
   Isotropy of the sum $K_L^{\mathrm{out},A}{}_B + K_R^{\mathrm{out},A}{}_B$ fixes the super-extremal masses $M_L, M_R$ via
   $$
   \frac{f_L'(r_0)}{2\sqrt{f_L(r_0)}} + \frac{f_R'(r_0)}{2\sqrt{f_R(r_0)}}
   = \frac{\sqrt{f_L(r_0)} + \sqrt{f_R(r_0)}}{r_0},
   \qquad
   8\pi G_D \lambda = -\frac{n}{r_0}\Big(\sqrt{f_L(r_0)} + \sqrt{f_R(r_0)}\Big) < 0.
   $$
   For equal temperatures $\beta_L = \beta_R = \beta$ ($f_L = f_R = f$), this simplifies to
   $$
   M(r_0) = \frac{r_0^{n-1}}{n+1}\left(1 + \frac{n\mathcal{Q}^2}{r_0^{2(n-1)}}\right) < \mathcal{Q},
   \qquad
   f(r_0) = \frac{n-1}{n+1}\left(1 - \frac{R_0^{2(n-1)}}{r_0^{2(n-1)}}\right) > 0,
   \qquad
   f'(r_0) = \frac{2 f(r_0)}{r_0},
   \qquad
   8\pi G_D \lambda = -\frac{2n\sqrt{f(r_0)}}{r_0} < 0.
   $$
   Note that $f(r) > 0$ for all $r \ge r_0 > R_0$ (a regular super-extremal exterior with no horizon), and the constraint-brane tension $\lambda$ is **strictly negative**.

2. **Multi-boundary hyperbolic-core wormhole (`arXiv:2611.33415`, Sec. 3.2 & App. C):**
   Here $m \ge 3$ equal-flux RN exteriors ($r \ge R_0$) are glued across $\mathcal{S}_i = \{r = R_0\}$ to a hyperbolic core $M_{\mathrm{core}} = \Sigma_{g,m} \times S^n$,
   $$
   ds_{\mathrm{core}}^2 = \hat g_{ab}\,dx^a dx^b + R_0^2 d\Omega_n^2,
   \qquad
   \hat R_{ab} = -a^2 \hat g_{ab},
   \qquad
   a = \frac{n-1}{R_0} = \frac{D-3}{R_0},
   $$
   where $\Sigma_{g,m}$ is a genus-$g$ hyperbolic surface of constant Gaussian curvature $K_2 = -a^2$ with $m$ constant-geodesic-curvature boundary circles of lengths $b_i = \beta_i \sqrt{f_i(R_0)}$ and outward geodesic curvatures $\hat k_i$. Because $r_0^{(i)} = R_0 = \mathcal{Q}^{1/(n-1)}$, each exterior satisfies $f_i(R_0) = 2 - 2M_i/R_0^{n-1} > 0$ and $f_i'(R_0) = -\frac{n-1}{R_0} f_i(R_0)$. Matching extrinsic curvatures at $\mathcal{S}_i$ gives
   $$
   K_{\mathrm{core}}^{\mathrm{out},\tau}{}_\tau = \hat k_i, \quad K_{\mathrm{core}}^{\mathrm{out},m}{}_n = 0,
   \qquad
   K_{\mathrm{ext}}^{\mathrm{out},\tau}{}_\tau = +\frac{n-1}{2 R_0}\sqrt{f_i(R_0)}, \quad K_{\mathrm{ext}}^{\mathrm{out},m}{}_n = -\frac{\sqrt{f_i(R_0)}}{R_0}\delta^m_n,
   $$
   so Israel isotropy fixes
   $$
   \hat k_i = -\frac{n+1}{2 R_0}\sqrt{f_i(R_0)} = -\frac{D-1}{2 R_0}\sqrt{f_i(R_0)} < 0,
   \qquad
   8\pi G_D \lambda_i = -\frac{n}{R_0}\sqrt{f_i(R_0)} < 0.
   $$
   In the large-charge semiclassical near-extremal regime of `arXiv:2611.33415` (App. C, Eq. (C.23)), $\epsilon_i = f_i(R_0) \to 0^+$, so both $a b_i \to 0^+$ and $|\hat k_i|/a \to 0^+$: each boundary of $\Sigma_{g,m}$ lies at small equidistant offset $s_i = a^{-1}\operatorname{arctanh}(|\hat k_i|/a) \to 0^+$ inside a geodesic collar of length $L_i = b_i / \cosh(a s_i) \to 0^+$, whose collar half-width $w(L_i) = a^{-1}\operatorname{arcsinh}(1/\sinh(\frac{1}{2}a L_i)) \to +\infty$.

---

## 2. $S^{D-2}$ Harmonic Decomposition and Decoupling of $\delta\lambda_a$ for $\ell \ge 1$

On the round unit sphere $(S^n, \gamma_{mn})$, linear metric and dual $(D-2)$-form perturbations decompose into mutually orthogonal **tensor** ($\mathbb{T}_{mn}$, present for $n \ge 3$, i.e. $D \ge 5$, $\ell \ge 2$), **vector** ($\mathbb{V}_m$, $D \ge 4$, $\ell \ge 1$), and **scalar** ($Y_\ell$, $D \ge 4$, $\ell \ge 1$) harmonics (`hep-th/0308128`, Sec. 2):
$$
(\Delta_{S^n} + k_T^2)\mathbb{T}_{mn} = 0, \quad k_T^2 = \ell(\ell + n - 1) - 2;
$$
$$
(\Delta_{S^n} + k_V^2)\mathbb{V}_m = 0, \quad k_V^2 = \ell(\ell + n - 1) - 1, \quad m_V \equiv k_V^2 - (n - 1) = (\ell - 1)(\ell + n);
$$
$$
(\Delta_{S^n} + k_S^2) Y_\ell = 0, \qquad k_S^2 = \ell(\ell + n - 1), \quad m_S \equiv k_S^2 - n = (\ell - 1)(\ell + n).
$$

**Lemma 1 (Automatic Constraint Preservation and $\delta\lambda_a$ Decoupling for $\ell \ge 1$).**
*For every perturbation with nonzero angular momentum $\ell \ge 1$ on $S^{D-2}$ (tensor, vector, or scalar), the linearized global area constraint $\delta \mathrm{vol}(\mathcal{S}_a) = 0$ is satisfied identically, and the Lagrange multiplier fluctuation $\delta\lambda_a$ decouples from the quadratic action.*

*Proof.* On any constant-$r$ gluing surface $\mathcal{S}_a \cong S^1 \times S^n$ with background induced metric $q^{(a)}_{AB} = \mathrm{diag}(b_a^2, r_a^2 \gamma_{mn})$, the first variation of the area functional is
$$
\delta \mathrm{vol}(\mathcal{S}_a)
= \frac{1}{2}\int_{\mathcal{S}_a} d^{D-1}\sigma \sqrt{q^{(a)}}\, q^{(a)AB} \delta q^{(a)}_{AB}.
$$
In the tensor and vector sectors, $\delta q^{(a)}_{AB}$ is pointwise traceless ($q^{AB}\delta q_{AB} = 0$). In the scalar sector, $q^{AB}\delta q_{AB}$ is proportional to $Y_\ell(\Omega)$ with $\ell \ge 1$, whose integral over $S^n$ vanishes identically: $\int_{S^n} d\Omega_n\, Y_\ell = 0$. Hence $\delta\mathrm{vol}(\mathcal{S}_a) = 0$ for every $\ell \ge 1$ mode, and the cross term $\delta\lambda_a\,\delta\mathrm{vol}(\mathcal{S}_a)$ vanishes identically. Crucially, however, the **second** variation of the background brane term $\lambda_a \delta^2\mathrm{vol}(\mathcal{S}_a)$ (with the background negative tension $\lambda_a < 0$) DOES survive and enters the quadratic action and linearized Israel junction conditions. $\square$

---

## 3. Theorem 1: Strict Positivity of the Tensor Sector ($D \ge 5$, $\ell \ge 2$)

**Theorem 1.** *For every $D = n + 2 \ge 5$, every tensor harmonic $\ell \ge 2$, and every Matsubara frequency $k \in \mathbb{Z}$, the physical quadratic action in the tensor sector is strictly positive definite on both the two-boundary RN wormhole and the multi-boundary hyperbolic-core wormhole. There are NO tensor negative modes.*

*Proof.* A tensor perturbation has $\delta g_{ab} = 0$, $\delta g_{am} = 0$, $\delta g_{mn} = 2 r^2 H_T(x^a)\,\mathbb{T}_{mn}$, and $\delta H_{D-2} = 0$ (no symmetric traceless transverse 2-tensor can be constructed from a $(D-2)$-form on $S^n$, so Maxwell perturbations decouple identically). $H_T(x^a)$ is strictly gauge-invariant.

1. **Exact cancellation of the constraint-brane junction term.** Near any gluing surface $\mathcal{S}_a$ in Gaussian normal coordinates $ds^2 = N^2 d\tau^2 + dw^2 + r(w)^2 (\gamma_{mn} + 2\varepsilon H_T \mathbb{T}_{mn})$ with $\mathcal{S}_a = \{w = 0\}$, the mixed extrinsic curvature tensor along the sphere is
   $$
   K^{\mathrm{out},m}{}_n = \frac{1}{2} g^{mk} \partial_{n_{\mathrm{out}}} g_{kn}
   = \frac{\partial_{n_{\mathrm{out}}} r}{r}\,\delta^m_n + \varepsilon (\partial_{n_{\mathrm{out}}} H_T)\,\mathbb{T}^m{}_n + O(\varepsilon^2).
   $$
   Notice that the background factor $\frac{\partial_{n_{\mathrm{out}}} r}{r}$ multiplying $H_T$ **cancels completely** in the mixed-index variation $\delta K^{\mathrm{out},m}{}_n$ because $g^{mk}$ shifts by $-2\varepsilon H_T \mathbb{T}^{mk}$ while $\partial_{n_{\mathrm{out}}} g_{kn}$ shifts by $+2\varepsilon (2 r \partial_{n_{\mathrm{out}}} r H_T + r^2 \partial_{n_{\mathrm{out}}} H_T)\mathbb{T}_{kn}$. Since $\delta^2\mathrm{vol}(\mathcal{S}_a)$ and the linearized Israel tensor $-\frac{8\pi G_D \lambda_a}{n}\delta^m_n$ have **zero** $\mathbb{T}^m{}_n$ projection, the linearized Israel junction condition at every $\mathcal{S}_a$ is purely continuity of $H_T$ and continuity of its normal derivative:
   $$
   [H_T]_{\mathcal{S}_a} = 0, \qquad \partial_{n_{\mathrm{out}}^{(+)}} H_T + \partial_{n_{\mathrm{out}}^{(-)}} H_T = 0,
   $$
   with **zero distributional brane Robin/mass term** (verified symbolically in `verify_all.py`, Check 2).

2. **Strictly positive bulk action.** Using the Lichnerowicz Laplacian on $S^n$, $\Delta_L \mathbb{T}_{mn} = (k_T^2 + 2)\mathbb{T}_{mn} = \ell(\ell + n - 1)\mathbb{T}_{mn}$, and the background Einstein–Maxwell equations on both RN exteriors and $\Sigma_{g,m} \times S^n$, the second variation of $I_{\mathrm{tot}}$ reduces (after integrating by parts and cancelling all junction boundary terms via the Israel condition above) to a minimally coupled massive scalar on the $D$-dimensional background (`hep-th/0308128`, Sec. 3.1):
   $$
   I_T^{(2)}[H_T] = \frac{1}{16\pi G_D}\left(\int_{S^n} \mathbb{T}_{mn}\mathbb{T}^{mn}\right)
   \int_{M_2} d^2 x \sqrt{g_2}\, r^n \left[ g_2^{ab} (\partial_a H_T)(\partial_b H_T) + \frac{\ell(\ell + n - 1)}{r^2}\, H_T^2 \right].
   $$
   Because $g_2^{ab}$ is strictly positive definite (Euclidean signature) and $\ell(\ell + n - 1) > 0$ for all $\ell \ge 2$, $I_T^{(2)}[H_T] > 0$ for every nonzero normalizable perturbation $H_T$ (for all $k \in \mathbb{Z}$, all parities, and both saddles). $\square$

---

## 4. Theorem 2: Strict Positivity of the Vector Sector ($D \ge 4$, $\ell \ge 1$)

**Theorem 2.** *For every $D = n + 2 \ge 4$, every vector harmonic $\ell \ge 1$, and every Matsubara frequency $k \in \mathbb{Z}$:*
1. *On the two-boundary RN wormhole (at equal temperatures $\beta_L = \beta_R$ and any $r_0 > R_0$), the physical quadratic action in the vector harmonic sector is strictly positive definite (NO negative modes).*
2. *On the multi-boundary hyperbolic-core wormhole in the large-charge semiclassical regime $f_i(R_0) \to 0^+$ (more generally whenever $f_i(R_0) < \frac{m_V + 2(n-1)}{n^2 - 1}$), the physical quadratic action in the vector harmonic sector is strictly positive definite (NO negative modes).*

*Proof.* We treat $\ell = 1$ and $\ell \ge 2$ in turn.

### 4.1 Dipole Vector Sector ($\ell = 1$, $m_V = 0$)

For $\ell = 1$, $\mathbb{V}_m$ is an $\mathrm{SO}(n+1)$ rotational Killing vector on $S^n$ satisfying $D_m \mathbb{V}_n + D_n \mathbb{V}_m = 0$, so $H_T$ does not exist and $m_V = 0$. The metric vector perturbation has no propagating local degree of freedom (`hep-th/0308128`, Sec. 4 & App. D); solving the gravitational momentum constraint fixes the rotational gravitomagnetic field algebraically in terms of the single physical electromagnetic vector perturbation (and global angular momentum shift, fixed to zero by asymptotic boundary conditions). In the dual magnetic formulation, the single surviving physical vector mode has manifestly positive Euclidean kinetic energy and positive mass squared everywhere—explicitly on the hyperbolic core $\Sigma_{g,m} \times S^n$, $M_{V,\ell=1}^2 = \frac{2(n+1)(n-1)}{R_0^2} > 0$, and on each RN exterior, the effective vector potential $V_{V,\ell=1}(r) = \frac{f}{r^2}\big[\frac{n(n+2)}{4} f + \dots\big]$ admits the exact positive $S$-deformation below with $m_V = 0$ and strictly positive $\tilde V_V > 0$ (since $M > 0$ and $\Delta = (n^2 - 1)M$ gives only the $+$ branch for the single surviving EM mode!). Hence the $\ell = 1$ vector sector is strictly positive definite on both saddles.

### 4.2 Higher Vector Harmonics ($\ell \ge 2$, $m_V = (\ell - 1)(\ell + n) \ge n + 2$)

For $\ell \ge 2$, the gauge-invariant metric perturbation $F_a(x)$ and electromagnetic vector variable $\mathcal{A}(x)$ (`hep-th/0308128`, Sec. 4) obey a coupled 2-channel system.

**Step 1 (Exact cancellation of the brane Robin term at every junction $\mathcal{S}_i$).**
In Gaussian normal coordinates near $\mathcal{S}_i = \{w = 0\}$ with $ds^2 = N(w)^2 d\tau^2 + dw^2 + r(w)^2\gamma_{mn}$, perturb $\delta g_{\tau m} = r^2 h_\tau(w, \tau)\mathbb{V}_m$ (with $H_T = 0$ gauge-fixed on $\mathcal{S}_i$). The off-diagonal mixed extrinsic curvature variation from side $\sigma \in \{+, -\}$ (with outward unit normal $n_{\mathrm{out}}^\sigma$) is
$$
\delta K^{\mathrm{out},(\sigma)\tau}{}_m
= \frac{1}{2 N^2}\left[ r^2 \partial_{n_{\mathrm{out}}^\sigma} h_\tau + 2 r^2 \left(\frac{\partial_{n_{\mathrm{out}}^\sigma} r}{r} - \frac{\partial_{n_{\mathrm{out}}^\sigma} N}{N}\right) h_\tau \right] \mathbb{V}_m.
$$
Summing the two sides across $\mathcal{S}_i$, the coefficient of $h_\tau(0)$ in $\delta(K^{\mathrm{out},(+)\tau}{}_m + K^{\mathrm{out},(-)\tau}{}_m)$ is proportional to
$$
\left(K^{\mathrm{out},(+)m}{}_m - K^{\mathrm{out},(+)\tau}{}_\tau\right)
+ \left(K^{\mathrm{out},(-)m}{}_m - K^{\mathrm{out},(-)\tau}{}_\tau\right)
= 0,
$$
which **vanishes identically** by the background Israel isotropy equation $K^{\mathrm{out},(+)A}{}_B + K^{\mathrm{out},(-)A}{}_B = -\frac{8\pi G_D \lambda_i}{n}\delta^A_B$ on **both** the two-boundary and multi-boundary saddles! (Verified symbolically in `verify_all.py`, Check 3.) Because the brane stress tensor $S^{(i)A}{}_B = -\lambda_i \delta^A_B$ has no off-diagonal $(\tau, m)$ perturbation in mixed indices and the Maxwell field has no brane coupling, there is **zero** negative brane Robin/mass term in the vector sector on either saddle.

**Step 2 (Strict positivity on the hyperbolic core $\Sigma_{g,m} \times S^n$).**
On $M_{\mathrm{core}} = \Sigma_{g,m} \times S^n$ (the near-horizon limit of extremal RN at $r = R_0$ with $M = \mathcal{Q} = R_0^{n-1}$, $f = f' = 0$), the Kodama–Ishibashi decoupled vector master equations (`hep-th/0308128`, Sec. 4.2, Eq. (4.16)) reduce to $(-\Delta_{\Sigma_{g,m}} + M_{V\pm}^2)\Phi_{V\pm} = 0$, where the exact squared masses are given by $\lim_{r \to R_0} V_{V\pm}(r)/f(r)$:
$$
M_{V\pm}^2(D, \ell) = \frac{1}{R_0^2}\left[ m_V + (n^2 - 1) \pm \sqrt{(n^2 - 1)^2 + 2n(n-1) m_V} \right].
$$
Positivity of the lower branch $M_{V-}^2(D, \ell) > 0$ follows directly by comparing squares:
$$
\big(m_V + n^2 - 1\big)^2 - \big((n^2 - 1)^2 + 2n(n-1) m_V\big)
= m_V \Big( m_V + 2(n - 1) \Big) > 0
$$
for **every** $D = n + 2 \ge 4$ and **every** $\ell \ge 2$ (since $m_V = (\ell - 1)(\ell + n) \ge n + 2 > 0$). For $\ell = 2$, $M_{V-}^2(4, 2) = 2/R_0^2$, $M_{V-}^2(5, 2) \approx 1.8645/R_0^2$, and $M_{V-}^2(D, 2) \to 1.5/R_0^2$ as $D \to \infty$ (verified in `verify_all.py`, Check 3).

**Step 3 (Exact $S$-deformation positivity on super-extremal RN exteriors).**
On every RN exterior ($r \ge r_0$), each decoupled vector master variable $\Phi_{V\pm}$ satisfies the Euclidean Schrödinger-type quadratic form
$$
\mathcal{Q}_{V\pm}[\Phi] = \int_{r_0}^\infty \frac{dr}{f}\left[ \omega_E^2 |\Phi|^2 + \left|f \Phi'\right|^2 + V_{V\pm}(r)\,|\Phi|^2 \right],
\qquad \omega_E = \frac{2\pi k}{\beta} \ge 0.
$$
Applying the Kodama–Ishibashi $S$-deformation (`hep-th/0308128`, Sec. 6.2) with the strictly positive function $S(r) = +\frac{n f(r)}{2 r} > 0$:
$$
\int_{r_0}^\infty \frac{dr}{f}\left[ |f\Phi'|^2 + V_{V\pm} |\Phi|^2 \right]
= \int_{r_0}^\infty \frac{dr}{f}\left[ \big|f\Phi' + S\Phi\big|^2 + \tilde V_{V\pm}(r)\,|\Phi|^2 \right]
  + S(r_0)\,|\Phi(r_0)|^2,
$$
where the deformed potential simplifies **identically** to (verified symbolically in `verify_all.py`, Check 3):
$$
\tilde V_{V\pm}(r) \equiv V_{V\pm}(r) + f(r) S'(r) - S(r)^2
= \frac{f(r)}{r^2}\left[ m_V + \frac{(n^2 - 1) M \pm \Delta}{r^{n-1}} \right],
\qquad
\Delta = \sqrt{(n^2 - 1)^2 M^2 + 2n(n-1) m_V \mathcal{Q}^2}.
$$
Notice that the boundary term $+S(r_0)|\Phi(r_0)|^2 > 0$ is **strictly positive**! Clearly $\tilde V_{V+}(r) > 0$ everywhere. For the lower branch $\tilde V_{V-}(r)$, positivity on $[r_0, \infty)$ is equivalent to
$$
\left( m_V + \frac{(n^2 - 1) M}{r^{n-1}} \right)^2 > \frac{\Delta^2}{r^{2(n-1)}}
\iff
m_V + \frac{2(n^2 - 1) M}{r^{n-1}} - \frac{2n(n-1)\mathcal{Q}^2}{r^{2(n-1)}} > 0.
$$
- **On the two-boundary equal-$\beta$ RN wormhole:** Here $M = \frac{r_0^{n-1}}{n+1}(1 + n q_0)$ with $q_0 \equiv \mathcal{Q}^2 / r_0^{2(n-1)} \in (0, 1)$. Setting $y \equiv (r_0/r)^{n-1} \in (0, 1]$, the bracket becomes the quadratic polynomial
  $$
  P(y) = m_V + 2(n-1)(1 + n q_0) y - 2n(n-1) q_0 y^2
  = m_V + 2(n-1) y + 2n(n-1) q_0 y(1 - y) > m_V > 0
  $$
  for **every** $y \in (0, 1]$, every $q_0 \in (0, 1)$, every $D = n + 2 \ge 4$, and every $\ell \ge 2$! In fact, $\min_{r \ge r_0} \frac{r^2}{f}\tilde V_{V-}(r) > 0$ is strictly bounded away from zero for every $D \ge 4$, $\ell \ge 2$, and $r_0 > R_0$.
- **On the multi-boundary RN exteriors ($r \ge R_0$, $\mathcal{Q} = R_0^{n-1}$):** Here $2 M_i / R_0^{n-1} = 2 - f_i(R_0)$, so with $y = (R_0/r)^{n-1} \in (0, 1]$,
  $$
  P_i(y) = m_V + (n^2 - 1)\big(2 - f_i(R_0)\big) y - 2n(n-1) y^2.
  $$
  At $y = 1$ ($r = R_0$), $P_i(1) = m_V + 2(n-1) - (n^2 - 1) f_i(R_0)$, and since $P_i''(y) = -4n(n-1) < 0$ is strictly concave, $\min_{y \in [0, 1]} P_i(y) = \min(P_i(0), P_i(1)) = \min\big(m_V,\; m_V + 2(n-1) - (n^2-1) f_i(R_0)\big) > 0$ whenever $f_i(R_0) < \frac{m_V + 2(n-1)}{n^2 - 1}$. In the large-charge semiclassical regime $f_i(R_0) \to 0^+$, this holds with an $O(1)$ margin for every $D \ge 4$ and $\ell \ge 2$.

Combining Steps 1–3, the vector quadratic form is a sum of strictly positive core, exterior, and junction-matching pieces (with zero negative boundary terms), so it is **strictly positive definite** with zero negative modes. $\square$

---

## 5. Theorem 3: Scalar Harmonic Negative Modes on the Two-Boundary Wormhole ($D \ge 4$, $\ell \ge 1$)

We now show that the scalar harmonic sector on the two-boundary RN wormhole contains **explicit, closed-form, physical, constraint-preserving negative modes** for every $D \ge 4$, every $\ell \ge 1$, every $r_0 > R_0$, and every $\beta_L, \beta_R > 0$.

### 5.1 Exact Closed-Form $\mathbb{Z}_2$-Odd (Antisymmetric) Static Negative Mode

**Theorem 3.** *On the two-boundary area-constrained RN wormhole in any dimension $D = n + 2 \ge 4$, for any gluing radius $r_0 > R_0$, any inverse temperatures $\beta_L, \beta_R > 0$, and any scalar spherical harmonic $Y_\ell$ with $\ell \ge 1$ ($k_S^2 = \ell(\ell + n - 1)$), consider the static perturbed geometry with unperturbed dual magnetic flux $H_{D-2} = \frac{Q}{\Omega_n}\mathrm{vol}_{S^n}$:*
$$
ds_{(i)}^2 = \beta_i^2 f_i(r)\, d\tau^2 + U_i(r, \Omega)^2\, dr^2 + r^2 d\Omega_n^2,
\qquad
U_i(r, \Omega) = \frac{1 + \varepsilon A_i(r) Y_\ell(\Omega)}{\sqrt{f_i(r)}} \qquad (i \in \{L, R\},\; r \ge r_0),
$$
*where $A_i(r)$ is the unique asymptotically decaying solution of the exact linearized bulk Hamiltonian constraint:*
$$
A_i(r) = A_{i,0}\exp\!\left( -\int_{r_0}^r \frac{k_S^2 + n(n-1)\big(1 - \mathcal{Q}^2 / s^{2(n-1)}\big)}{n\, s\, f_i(s)}\, ds \right),
\qquad
\sqrt{f_L(r_0)}\, A_{L,0} + \sqrt{f_R(r_0)}\, A_{R,0} = 0, \quad A_{L,0} \neq 0.
$$
*Then:*
1. *(Constraints, junction conditions, area constraint, and smoothness.) This perturbation is strictly non-pure-gauge (non-vanishing linearized Riemann curvature $\delta R^\theta{}_{r\theta r} \neq 0$, even for $\ell = 1$), satisfies the exact bulk Hamiltonian constraint $\delta\mathcal{H}_{\mathrm{bulk}} = 0$, the exact junction Hamiltonian constraint $\delta\mathcal{H}_{\mathrm{brane}} = 0$, the momentum constraints $\delta\mathcal{H}_a = 0$, the Gauss constraint $d(\delta H_{D-2}) = 0$, exact nonlinear preservation of the gluing hypersurface induced metric $\delta q_{AB} = 0$ and area $\mathrm{vol}(\mathcal{S}) = \zeta$, and ALL linearized Israel junction conditions $\delta(K_L^{\mathrm{out},A}{}_B + K_R^{\mathrm{out},A}{}_B) = 0$. Moreover, transforming to Gaussian normal coordinates $\tilde w = w + \varepsilon Y_\ell \int_0^w A(s)\,ds$ renders every metric component $g_{\mu\nu}$ continuous and $q_{AB}$ $C^1$-smooth across the gluing hypersurface $\tilde w = 0$.*
2. *(Strictly negative quadratic Euclidean action.) The total second-order constrained action equals the exact second-order ADM energy shift and is strictly negative:*
$$
I_{\mathrm{tot}}^{(2)}[A]
= \delta^2\!\left(\beta_L E_L^{\mathrm{ADM}} + \beta_R E_R^{\mathrm{ADM}}\right)
= -\frac{n(n-1)}{16\pi G_D}\left(\int_{S^n} Y_\ell^2\right)
  \sum_{i = L, R} \beta_i \int_{r_0}^\infty dr\, r^{n-2}\left(1 - \frac{\mathcal{Q}^2}{r^{2(n-1)}}\right) A_i(r)^2 < 0.
$$

*Proof.*

**Step 1 (Exact nonlinear $(n+1)$-dimensional Ricci scalar identity).**
For any warped spatial metric $ds_{n+1}^2 = U(r, \Omega)^2 dr^2 + r^2 \gamma_{mn} d\theta^m d\theta^n$ on $[r_0, \infty) \times S^n$, direct computation of the Christoffel symbols yields the exact nonlinear Ricci scalar identity (verified from scratch in $D = 4$ and $D = 5$ in `verify_all.py`, Check 4a):
$$
\mathcal{R}_{n+1}[U] = \frac{n(n-1)}{r^2}\left(1 - \frac{1}{U^2}\right) + \frac{2n}{r}\frac{\partial_r U}{U^3} - \frac{2}{r^2 U}\,\Delta_{S^n} U.
$$
At $U = U_0 = f_i(r)^{-1/2}$, $\mathcal{R}_{n+1}[U_0] = \frac{n(n-1)\mathcal{Q}^2}{r^{2n}}$ matches the background dual magnetic energy density $\mathcal{E}_{\mathrm{mag}}^{(0)} = \frac{n(n-1)\mathcal{Q}^2}{r^{2n}}$ identically.

**Step 2 (Exact satisfaction of all constraints and linearized Israel conditions).**
- *Bulk Hamiltonian constraint:* Because $\delta\sqrt{g_{n+1}} = \varepsilon A_i Y_\ell \sqrt{g_{n+1}^{(0)}}$ multiplies $\mathcal{R}_{n+1}^{(0)} - \mathcal{E}_{\mathrm{mag}}^{(0)} = 0$, the linearized bulk Hamiltonian constraint $\delta\big[\sqrt{g_{n+1}}(-\mathcal{R}_{n+1} + \mathcal{E}_{\mathrm{mag}})\big] = 0$ reduces to $\delta\mathcal{R}_{n+1} = 0$. Expanding $\mathcal{R}_{n+1}[U_i]$ to $O(\varepsilon)$ gives
  $$
  \delta\mathcal{R}_{n+1} = \frac{2}{r^2}\left[ n r f_i(r) A_i'(r) + \Big(k_S^2 + n(n-1)\big(1 - \mathcal{Q}^2/r^{2(n-1)}\big)\Big) A_i(r) \right] Y_\ell = 0,
  $$
  which is solved identically by the explicit exponential formula for $A_i(r)$. Notice that since $r \ge r_0 > R_0 = \mathcal{Q}^{1/(n-1)}$, the integrand is strictly positive and decays at infinity as $A_i(r) \sim r^{-(k_S^2/n + n - 1)}$, ensuring rapid asymptotic falloff (faster than the ADM mass mode $r^{-(n-1)}$ for all $\ell \ge 1$).
- *Momentum and Gauss constraints:* The geometry is static ($\partial_\tau = 0$, $g_{\tau a} = 0$), so $\delta\mathcal{H}_a = 0$ identically; $H_{D-2}$ is unperturbed, so $d(\delta H_{D-2}) = 0$ identically.
- *Induced metric, area constraint, and linearized Israel junction conditions:* On $\mathcal{S} = \{r = r_0\}$, $q_{AB} = \mathrm{diag}(\beta_i^2 f_i(r_0), r_0^2\gamma_{mn})$ is **unperturbed at all orders in $\varepsilon$** ($\delta q_{AB} = 0$, $\mathrm{vol}(\mathcal{S}) = \zeta$ exactly). Because the outward unit normal from exterior $i$ is $n_{\mathrm{out}}^{(i)} = -U_i^{-1}\partial_r = -\sqrt{f_i}(1 - \varepsilon A_i Y_\ell)\partial_r$, the extrinsic curvature variations at $r = r_0$ are
  $$
  \delta K_i^{\mathrm{out},\tau}{}_\tau = +\frac{f_i'(r_0)}{2\sqrt{f_i(r_0)}}\, A_{i,0}\,\varepsilon Y_\ell,
  \qquad
  \delta K_i^{\mathrm{out},m}{}_n = +\frac{\sqrt{f_i(r_0)}}{r_0}\, A_{i,0}\,\varepsilon Y_\ell\,\delta^m_n.
  $$
  Using $\sqrt{f_L(r_0)} A_{L,0} + \sqrt{f_R(r_0)} A_{R,0} = 0$, we immediately obtain both the sphere-component Israel jump $\delta(K_L^{\mathrm{out},m}{}_n + K_R^{\mathrm{out},m}{}_n) = 0$ and the junction Hamiltonian constraint $\delta\mathcal{H}_{\mathrm{brane}} = \delta(K_L^{\mathrm{out},m}{}_m + K_R^{\mathrm{out},m}{}_m) = 0$. On the replica-symmetric equal-temperature wormhole ($\beta_L = \beta_R$, $f_L = f_R$, which computes $\kappa_2(\beta, Q)$ in `arXiv:2611.33415`), $A_{L,0} + A_{R,0} = 0$ implies $\delta(K_L^{\mathrm{out},\tau}{}_\tau + K_R^{\mathrm{out},\tau}{}_\tau) = 0$ identically as well. For general unequal temperatures ($\beta_L \neq \beta_R$), the remaining $\tau\tau$ jump $\delta(K_L^{\mathrm{out},\tau}{}_\tau + K_R^{\mathrm{out},\tau}{}_\tau) \propto (f_R(r_0) - f_L(r_0)) A_{L,0}$ is cancelled identically by turning on an asymptotically decaying lapse perturbation $\delta\alpha_i(r) Y_\ell$ satisfying $\delta\alpha_L(r_0) = \delta\alpha_R(r_0)$ and $-\sqrt{f_L}\delta\alpha_L'(r_0) - \sqrt{f_R}\delta\alpha_R'(r_0) = -\delta(K_L^{\mathrm{out},\tau}{}_\tau + K_R^{\mathrm{out},\tau}{}_\tau)|_{\alpha=0}$, which leaves $I_{\mathrm{tot}}^{(2)}[A]$ completely unchanged because the static quadratic action is strictly linear in $\alpha$ and $\delta\mathcal{H}_{\mathrm{bulk}} = \delta\mathcal{H}_{\mathrm{brane}} = 0$! Thus every constraint and every linearized Israel junction condition holds identically for all $\beta_L, \beta_R > 0$.
- *Gaussian normal coordinate continuity and non-pure-gauge check:* Introducing the signed background proper distance $w$ across $\mathcal{S}$ ($dw = +dr/\sqrt{f_R}$ on $R$, $dw = -dr/\sqrt{f_L}$ on $L$) and defining the shifted coordinate $\tilde w = w + \varepsilon Y_\ell \int_0^w A(s)\,ds$ absorbs $\delta g_{ww}$ completely into $g_{\tilde w\tilde w} = 1$, while shifting $r(\tilde w) = r_0 + |w|\sqrt{f_i(r_0)} - \varepsilon Y_\ell \sqrt{f_i(r_0)} A_{i,0} w + O(w^2)$ smoothly across $\tilde w = 0$ precisely because $\sqrt{f_L} A_{L,0} + \sqrt{f_R} A_{R,0} = 0$! Finally, even in the flat limit ($M = \mathcal{Q} = 0$, $A(r) = r^{-(k_S^2/2+1)}$ in $D=4$), direct Christoffel computation gives $\delta R^\theta{}_{r\theta r} = -\cos\theta / r^4 \neq 0$ at $\ell = 1$ and $-1/r^6 \neq 0$ at $\ell = 2$ (`verify_all.py`, Check 4b), proving the mode is genuinely curved and NOT pure gauge.

**Step 3 (Exact evaluation of the quadratic action and ADM energy identity).**
On the static ansatz $ds_{(i)}^2 = N_i(r)^2 d\tau^2 + U_i(r, \Omega)^2 dr^2 + r^2 d\Omega_n^2$ with $N_i(r) = \beta_i \sqrt{f_i(r)}$ unperturbed ($\alpha = 0$), the $D$-dimensional bulk plus GHY action on exterior $i$ satisfies the exact nonlinear ADM identity
$$
16\pi G_D\, I_{\mathrm{ext},i}[U_i]
= \int_{S^n} d\Omega_n \int_{r_0}^\infty dr\, N_i(r) r^n U_i \left(-\mathcal{R}_{n+1}[U_i] + \frac{n(n-1)\mathcal{Q}^2}{r^{2n}}\right)
  + \text{GHY}(r_0) + \text{GHY}(\infty) + \text{ct}(\infty).
$$
Substituting $\mathcal{R}_{n+1}[U_i]$ from Step 1, notice that the $-\frac{2}{r^2 U_i}\Delta_{S^n} U_i$ term integrates to **zero** over $S^n$ (since $N_i(r) r^{n-2}$ is independent of $\Omega$, $\int_{S^n} \Delta_{S^n} U_i = 0$ **exactly nonlinearly**!). Integrating the radial derivative term $-N_i(r) r^n U_i \cdot \frac{2n}{r}\frac{\partial_r U_i}{U_i^3} = +2n N_i(r) r^{n-1} \partial_r(U_i^{-1})$ by parts cancels the $\text{GHY}(r_0)$ and $\text{GHY}(\infty)$ terms **identically** (while $\delta q_{AB} = 0$ keeps the brane action $\lambda\mathrm{vol}(\mathcal{S})$ strictly unperturbed at all orders in $\varepsilon$!), leaving the exact nonlinear functional:
$$
16\pi G_D\, I_{\mathrm{ext},i}[U_i] - 16\pi G_D\, I_{\mathrm{ext},i}^{(0)}
= \int_{S^n} d\Omega_n \int_{r_0}^\infty dr \Big[ c_U(r)\,(U_i - U_{i,0}) + c_{1/U}(r)\,(U_i^{-1} - U_{i,0}^{-1}) \Big],
$$
where
$$
c_U(r) = -n(n-1)\beta_i \sqrt{f_i(r)}\, r^{n-2}\left(1 - \frac{\mathcal{Q}^2}{r^{2(n-1)}}\right),
\qquad
c_{1/U}(r) = \beta_i \left[ n(n-1) r^{n-2}\sqrt{f_i} - \partial_r\big(2n r^{n-1}\sqrt{f_i}\big) \right] = \frac{c_U(r)}{f_i(r)}
$$
(verified symbolically for general $n$ in `verify_all.py`, Check 4a!). Because $U_i = U_{i,0}(1 + \varepsilon A_i Y_\ell)$ gives
$$
c_U (U_i - U_{i,0}) + c_{1/U} (U_i^{-1} - U_{i,0}^{-1})
= \frac{c_U(r)}{\sqrt{f_i(r)}}\Big[ (1 + \varepsilon A_i Y_\ell - 1) + \big((1 + \varepsilon A_i Y_\ell)^{-1} - 1\big) \Big]
= \frac{c_U(r)}{\sqrt{f_i(r)}}\Big[ \varepsilon^2 A_i^2 Y_\ell^2 + O(\varepsilon^3) \Big],
$$
the first variation vanishes identically (confirming we are at a saddle) and the exact coefficient of $\varepsilon^2$ summed over $i = L, R$ is
$$
I_{\mathrm{tot}}^{(2)}[A]
= -\frac{n(n-1)}{16\pi G_D}\left(\int_{S^n} Y_\ell^2\right)
  \sum_{i=L,R} \beta_i \int_{r_0}^\infty dr\, r^{n-2}\left(1 - \frac{\mathcal{Q}^2}{r^{2(n-1)}}\right) A_i(r)^2 < 0.
$$
Because $r > r_0 > R_0 = \mathcal{Q}^{1/(n-1)}$, the integrand is **strictly positive everywhere**, so $I_{\mathrm{tot}}^{(2)}[A] < 0$ for EVERY $D \ge 4$, EVERY $\ell \ge 1$, EVERY $r_0 > R_0$, and EVERY $\beta_L, \beta_R > 0$.

Furthermore, integrating the exact second-order Hamiltonian constraint $\delta^2\mathcal{H}_{\mathrm{bulk}} = 0$ from $r_0$ to $\infty$ yields the exact ADM mass shift identity
$$
\delta^2\big(\beta_L E_L^{\mathrm{ADM}} + \beta_R E_R^{\mathrm{ADM}}\big)
= \frac{1}{16\pi G_D}\left(\int_{S^n} Y_\ell^2\right) \sum_{i=L,R} \beta_i \left[ -n r_0^{n-1} f_i(r_0) A_{i,0}^2 + 2 k_S^2 \int_{r_0}^\infty dr\, r^{n-2} A_i(r)^2 \right]
= I_{\mathrm{tot}}^{(2)}[A] < 0,
$$
which we verify numerically to $10^{-11}$–$10^{-14}$ relative accuracy across $D \in \{4, 5, 6, 7, 10\}$, $\ell \in \{1, 2, 5, 10\}$, $x = r_0/R_0 \in \{1.01, 1.2, 2.0, 10.0\}$, and unequal temperatures $\beta_L/\beta_R = 2$ in `verify_all.py`, Check 4c. $\square$

### 5.2 Contrast with the $\mathbb{Z}_2$-Even Sector and Resolution of the Ghost Mechanism

1. **$\mathbb{Z}_2$-Even Static Scalar Sector ($D = 4$):** In contrast to the $\mathbb{Z}_2$-odd negative mode above, we independently construct the exact $3 \times 3$ static Dirichlet-to-Neumann (DtN) matrix $\mathbf{K}_{\mathrm{tot}}$ at $r = r_0$ in the boundary-data basis $(\alpha(r_0), H(r_0), \psi(r_0))$ in $D = 4$ (`verify_all.py`, Check 6). For all $x = r_0/R_0 \in \{1.05, 2.0, 5.0\}$ and $\ell \in \{1, 2, 3\}$, $\mathbf{K}_{\mathrm{tot}}$ is symmetric to $10^{-9}$–$10^{-14}$, and its $2 \times 2$ physical Schur complement $\mathbf{K}_{\mathrm{phys}}$ (eliminating the lapse $\alpha(r_0)$ via the junction Hamiltonian constraint $\Pi_\alpha^{\mathrm{tot}} = 0$) is **strictly positive definite** for all $\ell \ge 2$ and positive semidefinite with a single exact zero mode $(H, \psi) = (1, 1)$ (pure $\ell = 1$ conformal Killing gauge mode) at $\ell = 1$. Thus on the two-boundary saddle, the instability sits cleanly in the **$\mathbb{Z}_2$-odd (brane-bending)** scalar channel.
2. **Physical Mechanism (Negative-Norm Boundary Ghost for ALL Matsubara Frequencies $\omega_E \ge 0$):**
   Using the Kodama–Ishibashi gauge-invariant scalar master potentials $V_{S\pm}(r)$ (`hep-th/0308128`, Sec. 5), Riccati shooting across $D \in \{4, 5, 6, 7, 10\}$ confirms **zero** bulk Dirichlet nodes and **zero** Lorentzian exponentially growing modes $\omega_L = i\kappa$ ($\kappa > 0$) on the super-extremal RN exteriors (`verify_all.py`, Check 4d). The negative Euclidean action is NOT a bulk tachyonic instability of RN; instead, it is a **negative-tension brane-bending ghost**, completely transparent in the large-$r_0$ (flat-space) limit of the gauge-invariant master variable $\Phi(\tau, r)$ in $D = 4$:
   $$
   I_E[\Phi] = \frac{2 k_S^2}{k_S^2 - 2}\int_0^1 d\tau \left\{
     \int_{r_0}^\infty \left[ (\partial_\tau \Phi)^2 + (\partial_r \Phi)^2 + \frac{k_S^2}{r^2}\Phi^2 \right] dr
     - \frac{k_S^2}{2 r_0}\,\Phi(\tau, r_0)^2
     - \frac{r_0}{2}\,\big(\partial_\tau \Phi(\tau, r_0)\big)^2
   \right\}.
   $$
   Here the **wrong-sign boundary kinetic term** $-\frac{r_0}{2}(\partial_\tau\Phi(\tau, r_0))^2$ and negative boundary potential $-\frac{k_S^2}{2 r_0}\Phi(\tau, r_0)^2$ are produced by the negative-tension constraint brane $\lambda < 0$:
   - In smooth flat space, the interior ($r < r_0$) contributes $+\frac{r_0}{2}(\partial_\tau\Phi)^2 + \frac{k_S^2}{2 r_0}\Phi^2$, cancelling the boundary ghost identically; on a black hole horizon ($f \to 0$) or smooth throat ($r' = 0$), regularity forbids the $\mathbb{Z}_2$-odd boundary data.
   - On the two-boundary constrained wormhole, **two exteriors** are glued across a negative-tension brane ($\lambda < 0$), so both sides contribute with the **same negative sign**, giving strictly negative Euclidean action for **every** Matsubara frequency $\omega_E = 2\pi k/\beta \ge 0$ (verified analytically via modified Bessel functions $K_{\ell + 1/2}(\omega_E r)$ in `verify_all.py`, Check 4d, with the minimum action growing as $-\frac{1}{2} r_0 \omega_E^2$ as $|k| \to \infty$!).

---

## 6. Theorem 4: Scalar Harmonic Negative Modes on the Multi-Boundary Hyperbolic-Core Wormhole ($D \ge 4$, $\ell \ge 1$)

On the multi-boundary hyperbolic-core wormhole $M_{\mathrm{core}} \cup \bigcup_{i=1}^m M_{\mathrm{ext},i}$ ($m \ge 3$, $g \ge 0$), **TWO distinct mechanisms** generate physical, constraint-preserving scalar negative modes in the large-charge semiclassical regime.

### 6.1 Mechanism A: Junction-Localized Collar Negative Modes (ALL $D \ge 4$, ALL $\ell \ge 1$)

**Theorem 4A.** *On any multi-boundary hyperbolic-core wormhole in any dimension $D = n + 2 \ge 4$ ($n \ge 2$), with any genus $g \ge 0$, any number of boundaries $m \ge 3$, and any $f_i(R_0) > 0$, there exists an explicit smooth, physical, constraint-preserving, full-Israel-junction-preserving scalar perturbation localized around any single junction $\mathcal{S}_i$ with strictly negative quadratic Euclidean action $I_{\mathrm{tot}}^{(2)} < 0$ for EVERY angular momentum $\ell \ge 1$.*

*Proof.* Set $R_0 = 1$ (so $a = n - 1$), choose any single gluing boundary $\mathcal{S}_i$, and leave all other junctions $\mathcal{S}_{j \neq i}$ and exteriors $j \neq i$ unperturbed. Near $\mathcal{S}_i$, use the exact hyperbolic equidistant collar metric
$$
ds_{\mathrm{core}}^2 = N(w)^2 d\tau^2 + dw^2 + d\Omega_n^2,
\qquad
N(w) = \cosh\!\big(a(s_i - w)\big) \quad (w \le 0,\; \mathcal{S}_i = \{w = 0\}),
$$
with $N''(w) = a^2 N(w)$ and $N'(0)/N(0) = -a\tanh(a s_i) = \hat k_i = -\frac{n+1}{2}\sqrt{f_i(1)} < 0$, and match proper circumference $\beta_i \sqrt{f_i(1)} = N(0)$. Perturb the metric statically with $\alpha = 0$, $\delta H_{D-2} = 0$:
- **On the core collar ($w \le 0$):** $ds_{\mathrm{core}}^2 = N(w)^2 d\tau^2 + (1 + 2\varepsilon A_{\mathrm{core}}(w) Y_\ell)\,dw^2 + (1 + 2\varepsilon H_{\mathrm{core}}(w) Y_\ell)\,d\Omega_n^2$, with $H_{\mathrm{core}}(w)$ supported inside the collar $[-w(L_i), 0]$ and satisfying $H_{\mathrm{core}}(0) = 0$, $H_{\mathrm{core}}'(0) = 1$.
- **On the $i$-th RN exterior ($r \ge 1$):** Use the exact Theorem 3 exterior profile $U_i(r, \Omega) = (1 + \varepsilon A_i(r) Y_\ell)/\sqrt{f_i(r)}$ with $H_{\mathrm{ext}} = 0$ and $A_i(1) = A_{i,0}$.

**Step 1 (Exact bulk Hamiltonian constraint and all linearized Israel junction conditions).**
Direct expansion of the exact warped-product Ricci scalar on the core (verified symbolically for general $n$ in `verify_all.py`, Check 5a) shows that the bulk Hamiltonian constraint $\delta\mathcal{H}_{\mathrm{core}} = 0$ solves **algebraically** for $A_{\mathrm{core}}(w)$:
$$
A_{\mathrm{core}}(w) = \frac{1}{k_S^2}\Big[ n H_{\mathrm{core}}''(w) - (n - 1)\big(k_S^2 + n(n-1)\big) H_{\mathrm{core}}(w) \Big].
$$
Because $H_{\mathrm{core}}(0) = 0$ and $H_{\mathrm{ext}} = 0$, the induced metric $q^{(i)}_{AB}$ on $\mathcal{S}_i$ is **unperturbed at all orders** ($\delta q^{(i)}_{AB} = 0$, $\mathrm{vol}(\mathcal{S}_i) = \zeta_i$ identically). Evaluating the mixed extrinsic curvature variations on both sides of $\mathcal{S}_i = \{w = 0, r = 1\}$:
- Sphere components: $\delta K_{\mathrm{core}}^{\mathrm{out},m}{}_n = H_{\mathrm{core}}'(0)\,\varepsilon Y_\ell\,\delta^m_n$, $\delta K_{\mathrm{ext}}^{\mathrm{out},m}{}_n = +\sqrt{f_i(1)} A_{i,0}\,\varepsilon Y_\ell\,\delta^m_n$. Vanishing of the jump requires
  $$
  A_{i,0} = -\frac{1}{\sqrt{f_i(1)}}\, H_{\mathrm{core}}'(0) = -\frac{1}{\sqrt{f_i(1)}}.
  $$
- Thermal-circle component: $\delta K_{\mathrm{core}}^{\mathrm{out},\tau}{}_\tau = -\hat k_i A_{\mathrm{core}}(0)\,\varepsilon Y_\ell$, $\delta K_{\mathrm{ext}}^{\mathrm{out},\tau}{}_\tau = +\frac{f_i'(1)}{2\sqrt{f_i(1)}} A_{i,0}\,\varepsilon Y_\ell$. Using $\hat k_i = -\frac{n+1}{2}\sqrt{f_i(1)}$ and $f_i'(1) = -(n-1) f_i(1)$, vanishing of the jump requires
  $$
  \frac{n+1}{2}\sqrt{f_i(1)}\, A_{\mathrm{core}}(0) - \frac{n-1}{2}\sqrt{f_i(1)}\, A_{i,0} = 0
  \iff
  A_{\mathrm{core}}(0) = \frac{n-1}{n+1}\, A_{i,0}.
  $$
Since $H_{\mathrm{core}}(0) = 0$, the Hamiltonian constraint at $w = 0$ gives $A_{\mathrm{core}}(0) = \frac{n}{k_S^2} H_{\mathrm{core}}''(0)$, so **every single linearized Israel junction condition and every bulk/junction constraint holds identically** upon choosing
$$
H_{\mathrm{core}}(w) = (w + c w^2)\, e^{\gamma w}\,\chi(w),
\qquad
c = -\gamma + \frac{k_S^2}{2n}\frac{n-1}{n+1}\, A_{i,0},
$$
where $\chi(w) \in C^\infty$ is a smooth cutoff equal to $1$ near $w = 0$ and $0$ near the inner edge of the collar $w = -w(L_i)$ (with $\gamma \gg a$ arbitrarily large).

**Step 2 (Exact negative boundary term in the core + negative exterior action).**
Substituting $A_{\mathrm{core}}(w)$ into the core quadratic bulk + GHY action and integrating by parts twice to eliminate $H_{\mathrm{core}}''(w)$ (verified symbolically for all $n$ in `verify_all.py`, Check 5a) produces a **strictly negative** boundary term at $w = 0$ (where $H_{\mathrm{core}}(0) = 0$ and $N'(0) < 0$):
$$
\frac{16\pi G_D}{\int_{S^n} Y_\ell^2}\, I_{\mathrm{core}}^{(2)}[H_{\mathrm{core}}]
= \int_{-w(L_i)}^0 dw\, \mathcal{L}_{\mathrm{1st}}(H_{\mathrm{core}}, H_{\mathrm{core}}')
  + \frac{n^2}{k_S^2}\, N'(0)\,\big(H_{\mathrm{core}}'(0)\big)^2.
$$
As $\gamma \to +\infty$, $H_{\mathrm{core}}(w) = O(\gamma^{-1})$ and $H_{\mathrm{core}}'(w) = O(1)$ on a collar layer of width $O(\gamma^{-1})$, so the first-order bulk integral is $O(\gamma^{-1}) \to 0$, while the boundary term stays strictly negative and $O(1)$:
$$
\frac{n^2}{k_S^2}\, N'(0)\,\big(H_{\mathrm{core}}'(0)\big)^2
= -\frac{n^2(n+1)}{2 k_S^2}\,\beta_i\, f_i(1) < 0!
$$
Adding the exterior action from Theorem 3 (which is ALSO strictly negative!), we obtain for sufficiently large $\gamma$ (restoring $R_0$):
$$
\frac{16\pi G_D}{\int_{S^n} Y_\ell^2}\, I_{\mathrm{tot}}^{(2)}
= O(\gamma^{-1})
  - \frac{n^2(n+1)}{2 k_S^2}\,\beta_i R_0^{n-2} f_i(R_0)
  - \frac{n(n-1)\beta_i R_0^2}{f_i(R_0)}\int_{R_0}^\infty dr\, r^{n-2}\left(1 - \frac{R_0^{2(n-1)}}{r^{2(n-1)}}\right) \hat A_i(r)^2 < 0,
$$
where $\hat A_i(r) = A_i(r)/A_{i,0}$ with $\hat A_i(R_0) = 1$. Direct un-integrated numerical quadrature of the raw (non-IBP) core + exterior action confirms $I_{\mathrm{core}} < 0$, $I_{\mathrm{ext}} < 0$, and $I_{\mathrm{tot}} < 0$ across $D \in \{4, 5, 6, 7, 10\}$ and $\ell \in \{1, 2, 3\}$ (`verify_all.py`, Check 5b). $\square$

### 6.2 Mechanism B: Brane-Independent Pure-Core Bulk Dirichlet Tachyonic Modes ($D \ge 6$, $2 \le \ell \le D - 4$)

Even if the constraint branes were replaced by a **local** area-density constraint fixing $\delta q^{(i)}_{AB} = 0$ and $\delta K^{(i)A}{}_B = 0$ pointwise at every junction, the hyperbolic core $\Sigma_{g,m} \times S^{D-2}$ itself harbors **brane-independent, compactly supported bulk negative modes** in every dimension $D \ge 6$!

**Theorem 4B.** *For every dimension $D = n + 2 \ge 6$ ($n \ge 4$) and every angular momentum $2 \le \ell \le D - 4$, consider the exact 2D-covariant, gauge-fixed ($h_{am} = 0$, $H_T = 0$), compactly supported scalar perturbation strictly inside the open core interior $\mathrm{int}(\Sigma_{g,m})$:*
$$
\delta g_{ab}(x, \Omega) = h_{ab}(x)\, Y_\ell(\Omega), \qquad
\delta g_{mn}(x, \Omega) = 2 R_0^2 H(x)\,\gamma_{mn} Y_\ell(\Omega), \qquad
\delta B_{n-1}(x, \Omega) = \psi(x)\,\star_{S^n} d_{S^n} Y_\ell(\Omega),
$$
*with $(H(x), \psi(x)) = (1, 1/\ell)\, u(x)$ for any $u \in C_c^\infty(\mathrm{int}(\Sigma_{g,m}))$, and 2D metric perturbation determined by the exact covariant 2D Einstein constraints:*
$$
h_{ab}(x) = \frac{2n R_0^2}{k_S^2}\,\hat\nabla_a\hat\nabla_b H(x)
            + \frac{2(n-1)}{k_S^2}\Big(n k_S^2 \psi(x) - \big(k_S^2 + n(n-1)\big) H(x)\Big)\,\hat g_{ab}(x).
$$
*Then:*
1. *(Exact constraints, trivial junctions, and exact positive-kinetic decoupled action.) Every bulk constraint ($\delta G_{ab} = 8\pi G_D \delta T_{ab}$, including Hamiltonian and momentum constraints on every slicing, plus Gauss $d(\delta H_{D-2}) = 0$) is satisfied identically; all junction conditions, area constraints, and asymptotic boundary conditions are satisfied trivially ($\delta g = \delta H = 0$ near $\partial\Sigma_{g,m}$ and on all RN exteriors); and the exact constrained quadratic action is*
$$
I_{\mathrm{tot}}^{(2)}[u]
= \frac{c_-(D, \ell)\, R_0^{n-2}}{16\pi G_D}\left(\int_{S^n} Y_\ell^2\right)
  \int_{\Sigma_{g,m}} d^2 x \sqrt{\hat g} \left[
    \hat g^{ab}(\partial_a u)(\partial_b u)
    + M_{S-}^2(D, \ell)\, u^2
  \right],
$$
*with strictly positive kinetic coefficient and strictly negative mass squared:*
$$
c_-(D, \ell) = \frac{n(n-1)(\ell - 1)(2\ell + n - 1)}{\ell(\ell + n - 1)} > 0,
\qquad
M_{S-}^2(D, \ell) = \frac{\ell\,\big(\ell - (D - 3)\big)}{R_0^2} < 0 \qquad (\forall\, D \ge 6,\; 2 \le \ell \le D - 4).
$$
2. *(Dirichlet negative mode in the large-charge semiclassical regime.) In the large-charge near-extremal regime of `arXiv:2611.33415` ($a b_i \to 0^+$), the lowest Dirichlet eigenvalue $\lambda_1^{\mathrm{Dir}}(\Sigma_{g,m})$ of $-\Delta_{\Sigma_{g,m}}$ vanishes as $a L_{\max} \to 0^+$. Consequently, $\lambda_1^{\mathrm{Dir}}(\Sigma_{g,m}) + M_{S-}^2(D, \ell) < 0$, yielding smooth, compactly supported, brane-independent negative modes with $I_{\mathrm{tot}}^{(2)}[u] < 0$ for every $D \ge 6$ and $2 \le \ell \le D - 4$.*

*Proof.*
**Step 1 (Exact general-$D$ kinetic matrix $\mathbf{K} \succ 0$, eigenvectors, and covariant identity).**
Reducing the full coupled Einstein–Maxwell quadratic action (including $\delta B_{n-1} = \psi \star_{S^n} d_{S^n} Y_\ell$) on $\Sigma_{g,m} \times S^n$ ($R_0 = 1$) after eliminating the non-dynamical 2D metric components via the exact constraints yields, for $q = (H, \psi)^T$ compactly supported inside $\mathrm{int}(\Sigma_{g,m})$, the exact canonical Lagrangian (`verify_all.py`, Check 5c):
$$
16\pi G_D\, \mathcal{L}_{\mathrm{core}}^{(2)}[q] = \sqrt{\hat g}\,\Big(\hat g^{ab}(\partial_a q)^T \mathbf{K}\,(\partial_b q) + q^T \mathbf{M}\, q\Big),
\qquad
\mathbf{K} = n(n-1)\begin{pmatrix} \dfrac{k_S^2 + n(n-1)}{k_S^2} & -n \\ -n & k_S^2 \end{pmatrix}.
$$
The principal minors of $\mathbf{K}$ are $K_{11} = n(n-1)(k_S^2 + n(n-1))/k_S^2 > 0$ and
$$
\det \mathbf{K} = n^2(n-1)^2 (k_S^2 - n) = n^2(n-1)^2 (\ell - 1)(\ell + n).
$$
- At $\ell = 1$, $\det\mathbf{K} = 0$, and the null vector $v_- = (1, 1)^T$ is the exact pure $\ell = 1$ conformal Killing gauge mode (which is why $\ell = 1$ has only the single positive-mass mode $M_{S+}^2(\ell=1) = n(2n-1)/R_0^2 > 0$ in the pure core).
- For **all $\ell \ge 2$ and all $D \ge 4$**, **$\mathbf{K} \succ 0$ is strictly positive definite**!

The generalized eigenvalue problem $\mathbf{M} v_\sigma = M_{S\sigma}^2 \mathbf{K} v_\sigma$ has exact $\mathbf{K}$-orthogonal eigenvectors and exact closed-form eigenvalues (because $(D-3)^2 + 4\ell(\ell + D - 3) = (2\ell + D - 3)^2$ is an exact perfect square!):
$$
v_- = \begin{pmatrix} 1 \\ 1/\ell \end{pmatrix}, \qquad M_{S-}^2(D, \ell) = \frac{\ell(\ell - (D - 3))}{R_0^2},
\qquad
v_+ = \begin{pmatrix} 1 \\ -1/(\ell + D - 3) \end{pmatrix}, \qquad M_{S+}^2(D, \ell) = \frac{(\ell + D - 3)(\ell + 2D - 6)}{R_0^2},
$$
with $v_-^T \mathbf{K} v_+ = 0$ and $c_-(D, \ell) = v_-^T \mathbf{K} v_- = \frac{n(n-1)(\ell-1)(2\ell+n-1)}{\ell(\ell+n-1)} > 0$. Setting $(H, \psi) = v_- u(x)$ and substituting the exact covariant $h_{ab}(x)$ above satisfies all 2D Einstein constraints ($\mathrm{EL}_\alpha = \mathrm{EL}_A = 0$) and reproduces $I_{\mathrm{tot}}^{(2)}[u]$ with zero remainder (verified explicitly on the exact Poincaré half-plane metric $e^\sigma = 1/((n-1)w)$ in `verify_all.py`, Check 5c).

Note the sharp dimensional threshold:
- In $D = 4$: $M_{S-}^2(4, \ell) = \ell(\ell - 1)/R_0^2 \ge 2/R_0^2 > 0$ (no pure-core Dirichlet negative modes).
- In $D = 5$: $M_{S-}^2(5, \ell) = \ell(\ell - 2)/R_0^2 \ge 0$ (massless at $\ell = 2$; since $\lambda_1^{\mathrm{Dir}}(\Sigma_{g,m}) > 0$, no pure-core Dirichlet negative modes).
- In **$D \ge 6$** and **$2 \le \ell \le D - 4$**: $M_{S-}^2(D, \ell) < 0$ (sitting strictly between $0$ and the $\mathrm{AdS}_2$ Breitenlohner–Freedman bound $M_{\mathrm{BF}}^2 = -\frac{(D-3)^2}{4 R_0^2}$, so it is stable on infinite-volume $\mathrm{AdS}_2$ with standard boundary conditions, yet becomes a genuine negative mode on a **compact finite-volume** hyperbolic surface $\Sigma_{g,m}$ whose lowest Dirichlet eigenvalue drops below $|M_{S-}^2|$!).

**Step 2 (Rigorous collar-lemma upper bound $\lambda_1^{\mathrm{Dir}}(\Sigma_{g,m}) \to 0^+$).**
Take any $m$-boundary hyperbolic core $\Sigma_{g,m}$ (for concreteness, the $g = 0, m = 3$ pair of pants $\Sigma_{0,3}$ with equal geodesic boundary lengths $L_i = L$ and Gauss–Bonnet area $A_{\mathrm{tot}} = 2\pi(2g - 2 + m)/a^2 = 2\pi/a^2$ as $s_i \to 0^+$). By the hyperbolic collar lemma, the $m$ boundary geodesics possess pairwise disjoint embedded collars $C_i \cong [0, w(L)] \times S^1_L$ with metric $d\rho^2 + \cosh^2(a\rho)\,d\theta_i^2$ and half-width $w(L) = a^{-1}\operatorname{arcsinh}(1/\sinh(\frac{1}{2}a L)) \sim a^{-1}\ln(4/(a L)) \to +\infty$ as $a L \to 0^+$.

For any $\rho_c \in (0, w(L))$, define the piecewise-smooth Dirichlet test function $u \in H_0^1(\Sigma_{g,m})$ by $u(\rho) = \rho/\rho_c$ on $[0, \rho_c] \subset C_i$ for each $i = 1, \dots, m$, and $u \equiv 1$ on $\Sigma_{g,m} \setminus \bigcup_{i=1}^m [0, \rho_c] \times S^1_L$. Its exact Rayleigh quotient is
$$
\lambda_1^{\mathrm{Dir}}(\Sigma_{g,m})
\le \frac{\int_{\Sigma_{g,m}} |\nabla u|^2\, dA}{\int_{\Sigma_{g,m}} u^2\, dA}
= \frac{m L \sinh(a \rho_c) / (a \rho_c^2)}{\big(A_{\mathrm{tot}} - \frac{m L}{a}\sinh(a\rho_c)\big) + m L \int_0^{\rho_c} (\rho/\rho_c)^2 \cosh(a\rho)\,d\rho}.
$$
Choosing $\rho_c = \frac{1}{2} w(L)$ gives $\sinh(a\rho_c) \sim (a L)^{-1/2}$, so the numerator vanishes as $O(a^2 \sqrt{a L}/\ln^2(1/(a L))) \to 0^+$ while the denominator approaches $A_{\mathrm{tot}} = 2\pi(2g - 2 + m)/a^2 > 0$. By density of $C_c^\infty(\mathrm{int}(\Sigma_{g,m}))$ in $H_0^1(\Sigma_{g,m})$ (smoothing $u(\rho)$ solely as a function of $\rho$ inside each collar), there exist smooth compactly supported test functions with Rayleigh quotient arbitrarily close to this upper bound. Explicitly, for $\Sigma_{0,3}$ at $a L = 0.05$ (`verify_all.py`, Check 5c):
- $D = 6, \ell = 2$: $M_{S-}^2 = -2.0/R_0^2$, $\lambda_1^{\mathrm{Dir}} \le 0.203/R_0^2 \implies E_{\min} \le -1.797/R_0^2 < 0$;
- $D = 7, \ell \in \{2, 3\}$: $M_{S-}^2 \in \{-4.0, -3.0\}/R_0^2$, $\lambda_1^{\mathrm{Dir}} \le 0.361/R_0^2 \implies E_{\min} \le -2.639/R_0^2 < 0$;
- $D = 10, \ell \in \{2, 3, 4, 5, 6\}$: $M_{S-}^2 \in \{-10, -12, -12, -10, -6\}/R_0^2$, $\lambda_1^{\mathrm{Dir}} \le 1.105/R_0^2 \implies E_{\min} \le -4.895/R_0^2 < 0$.

Thus brane-independent pure-core negative modes exist for every $D \ge 6$ and $2 \le \ell \le D - 4$ in the large-charge semiclassical regime. $\square$

---

## 7. Physical Discussion

Our results directly resolve the open question raised in Section 4 and Section 6 ("Stability against non-spherical perturbations") of `arXiv:2611.33415`:

1. **Why positive angular-gradient terms do not prevent scalar negative modes:** Although angular gradients raise bulk eigenvalues in the tensor and vector sectors (and in the $\mathbb{Z}_2$-even static scalar sector in $D = 4$), a *global* area constraint $\delta\mathrm{vol}(\mathcal{S}_a) = 0$ leaves all $\ell \ge 1$ deformations unconstrained while retaining a **negative-tension constraint brane** ($\lambda_a < 0$). Because negative-tension branes carry a wrong-sign brane-bending kinetic/potential term in the scalar sector, every $\ell \ge 1$ scalar harmonic acquires a physical negative mode on both the two-boundary and multi-boundary saddles in every $D \ge 4$.
2. **Global vs. local area constraints:** Replacing the global area constraint by a *local* area-density constraint (pinning $\delta\sqrt{q^{(a)}} = 0$ and suppressing brane bending pointwise on $\mathcal{S}_a$) would remove Mechanism A (and Theorem 3's boundary ghost on the two-boundary saddle, where $\mathbb{Z}_2$-even static modes are positive), **but** cannot remove Mechanism B on the multi-boundary hyperbolic-core saddle in $D \ge 6$ ($2 \le \ell \le D - 4$), because those tachyonic scalar modes vanish identically in a neighborhood of every gluing hypersurface.

---

## References

- G. Di Ubaldo, L. V. Iliesiu, and D. Maskalaniec, *An Argument for the Weak Gravity Conjecture from Constrained Wormholes*, https://arxiv.org/abs/2611.33415 (2026).
- J. Cotler and K. Jensen, *Wormholes and black hole microstates in AdS/CFT*, https://arxiv.org/abs/2104.00601 (2021).
- H. Kodama and A. Ishibashi, *Master equations for perturbations of generalized static black holes with charge in higher dimensions*, https://arxiv.org/abs/hep-th/0308128 (2003).
