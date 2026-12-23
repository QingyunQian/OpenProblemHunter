# Sharp Exact-Newton Insertion and Elementary Screened-IMS Bootstrap Bounds for Multi-Electron Atomic Ionization Against a Conducting Plate (PC-90205)

## 1. Problem Statement and Main Results

In atomic units, fix a point nucleus of integer charge $`Z \ge 1`$ at the origin with infinite nuclear mass. For any integer $`n \ge 1`$, let

```math
H_{Z,n} = \sum_{i=1}^n \left(-\frac{1}{2}\Delta_i - \frac{Z}{|x_i|}\right) + \sum_{1 \le i < j \le n} \frac{1}{|x_i - x_j|}
```

act on the antisymmetric subspace $`\mathcal{H}_n = \bigwedge^n L^2(\mathbb{R}^3 \times \{\uparrow,\downarrow\})`$ with its standard $`H^1`$ quadratic form domain $`\mathcal{Q}_n`$, and set $`E_Z(n) = \inf \sigma(H_{Z,n})`$ with $`E_Z(0) = 0`$. For integers $`1 \le k \le Z`$, define the $`k`$-electron ionization energy

```math
I_k(Z) := E_Z(Z - k) - E_Z(Z).
```

The single-atom, perfect-conductor case of the Anapolitanos–Badalyan–Hundertmark binding condition [1, Eq. (2.29)] (PC-90205, Issue #2155) asks whether

```math
I_k(Z) > \frac{k}{32}
\qquad \text{for every integer } Z \ge 1 \text{ and every } 1 \le k \le Z.
```

### Honest Scope and Relation to Prior Results

Previously, the strict inequality $`I_k(Z) > k/32`$ was verified for $`Z = 1, 2`$ in [1] and $`Z = 3`$ in the proposer's materials (`plate/lithium.md`). In full generality, non-explicit uniform bounds exist in [3, Corollary 1.3] ($`I_1(Z) \ge c > 0`$ for an unspecified universal constant $`c`$) and [4, Theorem 1.1] ($`I_k(Z)/k^{7/3} \to a_{\mathrm{TF}} > 0`$ as $`k \to \infty`$ and $`Z/k \to \infty`$). The strongest previously known **explicit** bound for general $`(Z, k)`$ was the proposer's shell estimate (`plate/shell.md`),

```math
E_Z(Z - q) - E_Z(Z - q + 1) > \frac{q^2}{384 \, Z^{2/3}} \qquad (1 \le q \le Z),
```

which certifies $`I_k(Z) > k/32`$ only when $`(k+1)(2k+1) \ge 72 Z^{2/3}`$ (in particular $`k^3 \ge 216 Z`$, i.e. $`k \ge 6 Z^{1/3}`$).

We do **not** claim to settle the full conjecture down to $`k = 1`$ for all $`Z`$ (we also document in Section 7.2 the precise core-dipole obstruction preventing elementary global bounds from reaching $`Z^0`$). Instead, we establish a **self-contained, purely elementary quantitative breakthrough** for the exact correlated fermionic Hamiltonian $`H_{Z,n}`$—relying on no external spectral machinery beyond Zhislin's theorem [5, Theorem 1]—that simultaneously:
1. Sharpens the $`Z^{-2/3}`$ constant by **$`6\times`$ uniformly for all $`Z \ge 1`$** (and up to **$`27\times`$** for $`Z \ge 10^4`$), reducing $`k^3 \ge 216 Z`$ to $`k^3 \ge 14.7 Z`$ for all $`Z \ge 1`$ and $`k^3 \ge 1.51 Z`$ for $`Z \ge 10^4`$ (Theorem 1).
2. Proves the first elementary, explicit **$`L^3`$ exterior electron-count bound** $`\|N_{\mathrm{out}}(s)\|_3`$ for every atomic positive ion ground state via IMS localization and core-screening (Theorem 2).
3. Breaks **both** the $`Z^{-2/3}`$ ionization-step exponent and the $`Z^{1/3}`$ plate-threshold exponent via a screened-removal bootstrap: first to $`Z^{-1/3}`$ and $`Z^{1/5}`$ up to logarithms (Theorem 3), and then in a second $`L^{8/3}`$ pass strictly past both to **$`Z^{-22/69}`$** ($`\frac{22}{69} \approx 0.31884 < \frac{1}{3}`$) and **$`Z^{11/57}`$** ($`\frac{11}{57} \approx 0.19298 < \frac{1}{5}`$) (Theorem 4).
4. Yields **completely log-free universal polynomial bounds** valid for every integer $`Z \ge 1`$ and $`1 \le k \le Z`$: $`I_k(Z) > k/32`$ whenever $`k \ge 70 Z^{1/5}`$, and $`I_1(Z) > (12000 \, Z^{1/3})^{-1}`$ (Corollary 5).

Every algebraic, symbolic, and numerical constant is independently certified in exact rational arithmetic and 50-digit outward-rounded interval arithmetic (`mpmath.iv`) by the standalone script `verify_all.py`.

---

### Summary of Main Theorems

**Theorem 1 (Sharp Exact-Newton Partition-of-Unity Bound).**
*For every integer $`Z \ge 1`$ and every integer $`1 \le q \le Z`$,*

```math
E_Z(Z - q) - E_Z(Z - q + 1) > \frac{q^2}{C_0(Z) \, Z^{2/3}},
```

*where one may take the uniform constant $`C_0(Z) = 64`$ for all $`Z \ge 1`$, and moreover the sharpened tiered constants:*
- *$`C_0(Z) = 45`$ for $`Z \ge 4`$,*
- *$`C_0(Z) = 36`$ for $`Z \ge 10`$,*
- *$`C_0(Z) = 23`$ for $`Z \ge 100`$,*
- *$`C_0(Z) = 14`$ for $`Z \ge 10^4`$.*

*Consequently, $`I_k(Z) > k/32`$ holds whenever $`(k+1)(2k+1) \ge \frac{3 C_0(Z)}{16} Z^{2/3}`$; in particular, whenever $`(k+1)(2k+1) \ge 12 Z^{2/3}`$ (hence $`k^3 \ge 14.7 Z`$) for all $`Z \ge 1`$, and whenever $`(k+1)(2k+1) \ge \frac{21}{8} Z^{2/3}`$ (hence $`k^3 \ge 1.51 Z`$) for all $`Z \ge 10^4`$.*

**Theorem 2 (Explicit $`L^3`$ Exterior Electron-Count Bound).**
*Let $`Z \ge 1`$, $`1 \le q < Z`$, and $`M = Z - q`$. For every normalized ground state $`\Psi \in \mathcal{Q}_M`$ of $`H_{Z,M}`$, let $`N_{\mathrm{out}}(s) := \sum_{i=1}^M \mathbf{1}_{|x_i| \ge s}`$ under $`|\Psi|^2`$. Then for every $`s > 0`$,*

```math
\|N_{\mathrm{out}}(s)\|_3 \le \min\!\left(Z,\; \frac{A_1 \, Z^{2/3} L(s)}{s} + \frac{A_2 \, Z^{1/3} q^{1/2}}{s^{1/2}}\right),
\qquad L(s) := 2 + \log_+\!\left(\frac{s Z^{1/3}}{2 A_1}\right),
```

*where $`(A_1, A_2) = (565, 16)`$ for all $`Z \ge 1`$, and $`(A_1, A_2) = (151, 8)`$ for all $`Z \ge 10^4`$.*

**Theorem 3 (Pass-1 Screened-Insertion Bound).**
*For every integer $`Z \ge 1`$ and every $`1 \le q \le Z`$,*

```math
E_Z(Z - q) - E_Z(Z - q + 1) > \frac{q^{5/3}}{C_3 \, Z^{1/3} \big(2 + \log(Z/q)\big)^{5/6}},
```

*with $`C_3 = 600`$ for all $`Z \ge 1`$ and $`C_3 = 350`$ for all $`Z \ge 10^4`$. Consequently, $`I_k(Z) > k/32`$ holds whenever:*

```math
k \ge 10.5 \, Z^{1/5} (2 + \log Z)^{1/2} \quad (Z \ge 1),
\qquad
k \ge 7.60 \, Z^{1/5} (2 + \log Z)^{1/2} \quad (Z \ge 10^4).
```

**Theorem 4 (Pass-2 $`L^{8/3}`$ Exterior Count and Screened-Insertion Bound).**
*Write $`L_Z := 2 + \log Z`$.*
1. *(Log-free-in-$`s`$ $`L^{8/3}`$ exterior count.) For every normalized ground state $`\Psi`$ of $`H_{Z, Z-q}`$ ($`1 \le q < Z`$) and every $`s > 0`$,*

```math
\|N_{\mathrm{out}}(s)\|_{8/3} \le \min\!\left(Z,\; \frac{A_1' \, Z^{3/5} L_Z}{s^{6/5}} + \frac{A_2' \, (C_3 Z^{1/3} L_Z^{5/6} q)^{3/5}}{s^{3/5}}\right),
```

*with $`(C_3, A_1', A_2') = (600, 213000, \tfrac{13}{5})`$ for all $`Z \ge 1`$ and $`(350, 111000, \tfrac{13}{5})`$ for all $`Z \ge 10^4`$.*
2. *(Pass-2 ionization bound.) For every integer $`Z \ge 1`$ and every $`1 \le q \le Z`$,*

```math
E_Z(Z - q) - E_Z(Z - q + 1) > \frac{q^{38/23}}{C_4 \, Z^{22/69} (2 + \log Z)^{215/483}}
\qquad \left(\frac{22}{69} \approx 0.31884 < \frac{1}{3}\right),
```

*with $`C_4 = 6380`$ for all $`Z \ge 1`$ and $`C_4 = 4685`$ for all $`Z \ge 10^4`$. Consequently, $`I_k(Z) > k/32`$ holds whenever:*

```math
k \ge 44.6 \, Z^{11/57} (2 + \log Z)^{215/798} \quad (Z \ge 1),
\qquad
k \ge 37.0 \, Z^{11/57} (2 + \log Z)^{215/798} \quad (Z \ge 10^4)
```

*(where $`\frac{11}{57} \approx 0.19298 < \frac{1}{5}`$).*

**Corollary 5 (Unified Completely Log-Free Polynomial Bounds).**
*For every integer $`Z \ge 1`$ and every integer $`1 \le k \le Z`$:*
1. *The plate binding inequality $`I_k(Z) > k/32`$ holds whenever*

```math
k \ge 70 \, Z^{1/5}
\qquad \text{or} \qquad
(k + 1)(2k + 1) \ge \frac{3 C_0(Z)}{16} Z^{2/3}.
```

2. *The first ionization energy satisfies the completely log-free lower bound*

```math
I_1(Z) = E_Z(Z - 1) - E_Z(Z) > \frac{1}{12000 \, Z^{1/3}}.
```

---

## 2. Exact Fermionic Insertion–Removal Identity and Total Removal Cost

Fix an integer $`Z \ge 1`$ and $`1 \le q \le Z`$, and write $`M = Z - q`$ and $`E_n = E_Z(n)`$. The case $`M = 0`$ ($`q = Z`$) has exact ionization energy $`E_Z(0) - E_Z(1) = Z^2 / 2`$, which strictly exceeds every lower bound stated in Theorems 1, 3, and 4 (indeed $`Z^2 / 2 \ge Z^{4/3}/2`$, whereas at $`q = Z`$ the right-hand sides equal $`Z^{4/3}/C_0`$, $`Z^{4/3}/(C_3 2^{5/6})`$, and $`Z^{4/3}/(C_4 (2+\log Z)^{215/483})`$, noting $`\frac{38}{23} - \frac{22}{69} = \frac{4}{3}`$). Thus we assume $`1 \le M < Z`$ throughout.

By Zhislin's theorem [5, Theorem 1], $`H_{Z,M}`$ attains its spectral infimum $`E_M`$ at a normalized ground state $`\Psi \in \mathcal{Q}_M`$. Moving one electron to infinity yields monotonicity $`E_{n+1} \le E_n`$ for all $`n \ge 0`$; set $`I := E_M - E_{M+1} \ge 0`$. Let $`\rho(x) = M \sum_{\sigma_1,\dots,\sigma_M} \int |\Psi(x,\sigma_1, X_2, \dots, X_M)|^2 \, dX_2 \cdots dX_M`$ be the spatial one-body density of $`\Psi`$ (mass $`\int \rho = M`$), and let $`\gamma(X, Y)`$ be its spin-space one-body density matrix ($`\operatorname{Tr}\gamma = M`$), where $`X = (x, \sigma)`$ denotes position–spin pairs.

### Lemma 2.1 (Insertion–Removal Identity and Exact Screened Removal Cost)
*Let $`\eta : \mathbb{R}^3 \to \mathbb{R}`$ be a real, compactly supported, Lipschitz function with $`0 \notin \operatorname{supp}(\eta)`$, and for $`p \in \mathbb{R}^3`$, $`\sigma \in \{\uparrow,\downarrow\}`$ set $`f_{p,\sigma}(x, \tau) = \eta(x) e^{i p \cdot x} \delta_{\tau,\sigma}`$. Then for every momentum cutoff $`P > 0`$:*
1. *(Momentum-averaged insertion inequality.) Writing $`V_P := \frac{P^3}{3\pi^2}`$,*

```math
V_P \left[ \int_{\mathbb{R}^3} \eta(x)^2 \left(\frac{Z}{|x|} - (\rho * |\cdot|^{-1})(x) - I - \frac{3}{10} P^2\right) dx - \frac{1}{2} \int_{\mathbb{R}^3} |\nabla\eta(x)|^2 \, dx \right]
\le \mathcal{C}_-(\eta),
\tag{2.1}
```

*where $`\mathcal{C}_-(\eta) := \sum_{\sigma \in \{\uparrow,\downarrow\}} \int_{\mathbb{R}^3} \langle a(f_{p,\sigma})\Psi, (H_{Z,M-1} - E_M) a(f_{p,\sigma})\Psi \rangle \frac{dp}{(2\pi)^3} \ge 0`$.*
2. *(Exact screened all-momentum removal cost.)*

```math
\mathcal{C}_-(\eta)
= -\frac{M}{2} \|\nabla_1(\eta(x_1)\Psi)\|^2 + \frac{1}{2} \int_{\mathbb{R}^3} |\nabla\eta(x)|^2 \rho(x) \, dx
+ M \left\langle \eta(x_1)^2 \left(\frac{Z}{|x_1|} - \sum_{j=2}^M \frac{1}{|x_1 - x_j|}\right) \right\rangle_\Psi.
\tag{2.2}
```

*In particular, dropping the nonpositive first term (and optionally the nonpositive electron–electron term),*

```math
\mathcal{C}_-(\eta)
\le \frac{1}{2} \int_{\mathbb{R}^3} |\nabla\eta(x)|^2 \rho(x) \, dx + \mathcal{R}(\eta)
\le \int_{\mathbb{R}^3} \left(\frac{Z \eta(x)^2}{|x|} + \frac{1}{2}|\nabla\eta(x)|^2\right) \rho(x) \, dx,
\tag{2.3}
```

*where $`\mathcal{R}(\eta) := \left\langle \sum_{i=1}^M \eta(x_i)^2 \left(\frac{Z}{|x_i|} - \sum_{j \neq i} \frac{1}{|x_i - x_j|}\right) \right\rangle_\Psi`$.*

**Proof.**
For any spin orbital $`f \in H^1(\mathbb{R}^3; \mathbb{C}^2)`$, let $`a^\dagger(f)`$ and $`a(f)`$ be the fermionic creation and annihilation operators on Fock space with $`\{a(f), a^\dagger(f)\} = \|f\|^2`$. Define the quadratic forms

```math
D_+(f) := \langle a^\dagger(f)\Psi, (H_{Z,M+1} - E_M) a^\dagger(f)\Psi \rangle,
\qquad
D_-(f) := \langle a(f)\Psi, (H_{Z,M-1} - E_M) a(f)\Psi \rangle.
```

By the variational principle and $`E_{M-1} \ge E_M`$, we have $`D_-(f) \ge 0`$, while

```math
D_+(f) \ge (E_{M+1} - E_M) \|a^\dagger(f)\Psi\|^2 = -I \|a^\dagger(f)\Psi\|^2 \ge -I \|f\|^2,
```

since $`\|a^\dagger(f)\Psi\|^2 = \|f\|^2 - \|a(f)\Psi\|^2 \le \|f\|^2`$ and $`I \ge 0`$.

Using the weak eigenvalue equation $`(H_{Z,M} - E_M)\Psi = 0`$, the difference $`D_+(f) - D_-(f)`$ equals the expectation in $`\Psi`$ of the double bracket $`\{a(f), [H, a^\dagger(f)]\}`$. Evaluating first on the dense subspace of finite wedges of $`C_c^\infty`$ orbitals and extending continuously to $`\mathcal{Q}_M`$ via the Hardy–Coulomb form bound (as also verified algebraically in `verify_all.py` Suite 2) yields

```math
D_+(f) - D_-(f) = \left\langle f, \left(-\frac{1}{2}\Delta - \frac{Z}{|x|} + \rho * |\cdot|^{-1} - X_\gamma\right) f \right\rangle,
\tag{2.4}
```

where $`X_\gamma(X, Y) = \gamma(X, Y) / |x - y|`$. Decomposing $`\gamma = \sum_\alpha \lambda_\alpha |\phi_\alpha\rangle\langle\phi_\alpha|`$ ($`\lambda_\alpha \ge 0`$) and using positive definiteness of the Coulomb kernel $`|x - y|^{-1}`$, we obtain $`\langle f, X_\gamma f \rangle = \sum_\alpha \lambda_\alpha \iint \frac{\overline{f(X)}\phi_\alpha(X) \overline{\phi_\alpha(Y)} f(Y)}{|x-y|} dX\,dY \ge 0`$. Rearranging (2.4) and dropping $`\langle f, X_\gamma f \rangle \ge 0`$ gives

```math
\left\langle f, \left(\frac{Z}{|x|} - \rho * |\cdot|^{-1} - I + \frac{1}{2}\Delta\right) f \right\rangle \le D_-(f).
```

Substitute $`f = f_{p,\sigma}(x, \tau) = \eta(x) e^{i p \cdot x} \delta_{\tau,\sigma}`$. Since $`\eta`$ is real, $`\operatorname{Re} \int \eta \nabla\eta \cdot (i p) \, dx = 0`$, so

```math
\frac{1}{2} \|\nabla f_{p,\sigma}\|^2 = \frac{1}{2}|p|^2 \int \eta(x)^2 \, dx + \frac{1}{2} \int |\nabla\eta(x)|^2 \, dx.
```

Integrating over both spins $`\sigma \in \{\uparrow,\downarrow\}`$ and the ball $`|p| \le P`$ with measure $`\frac{dp}{(2\pi)^3}`$ gives total volume $`2 \cdot \frac{4\pi P^3 / 3}{(2\pi)^3} = \frac{P^3}{3\pi^2} = V_P`$ and quadratic momentum average $`\frac{1}{2} \cdot \frac{3}{5} P^2 = \frac{3}{10} P^2`$. Enlarging the nonnegative integral of $`D_-(f_{p,\sigma})`$ from $`|p| \le P`$ to all $`p \in \mathbb{R}^3`$ establishes (2.1).

For (2.2), annihilation contracts the first particle variable with $`\overline{f_{p,\sigma}}`$ and carries the factor $`\sqrt{M}`$. By Plancherel's theorem applied separately to the norm, the spectator kinetic derivatives, and each nonnegative Coulomb weight in $`(2, \dots, M)`$,

```math
\mathcal{C}_-(\eta) = M \left\langle \eta(x_1)\Psi, \left(H_{Z,M-1}^{(2,\dots,M)} - E_M\right) \eta(x_1)\Psi \right\rangle.
```

Write $`H_{Z,M} = H_{Z,M-1}^{(2,\dots,M)} - \frac{1}{2}\Delta_1 - \frac{Z}{|x_1|} + \sum_{j=2}^M |x_1 - x_j|^{-1}`$ and test the weak eigenvalue equation $`(H_{Z,M} - E_M)\Psi = 0`$ against the test function $`\eta(x_1)^2 \Psi`$ (the Hamiltonian commutes with the antisymmetrizer, so projecting $`\eta(x_1)^2 \Psi`$ onto $`\mathcal{H}_M`$ leaves both sides unchanged). Using the IMS identity $`\operatorname{Re} \langle \eta(x_1)^2 \Psi, (-\frac{1}{2}\Delta_1)\Psi \rangle = \frac{1}{2} \|\nabla_1(\eta(x_1)\Psi)\|^2 - \frac{1}{2} \langle |\nabla\eta(x_1)|^2 \rangle_\Psi`$ yields (2.2) identically. By antisymmetry of $`|\Psi|^2`$, the last term equals $`\mathcal{R}(\eta)`$, giving (2.3). $`\square`$

### Lemma 2.2 (Newton's Theorem Spherical Average and Optimal Momentum Cutoff)
*Let $`\eta(x) = u(|x|/r)`$ be a radial Lipschitz bump supported on $`c_1 r \le |x| \le c_2 r`$ ($`0 < c_1 < c_2`$), with dimensionless integrals*

```math
A_0 := 4\pi \int_{c_1}^{c_2} u(t)^2 t^2 \, dt, \qquad
A_1 := 4\pi \int_{c_1}^{c_2} u(t)^2 t \, dt, \qquad
B_0 := 4\pi \int_{c_1}^{c_2} u'(t)^2 t^2 \, dt.
```

1. *For every radius $`s > 0`$, the spherical average $`\bar{\Phi}(s)`$ of $`\Phi(x) := \frac{Z}{|x|} - (\rho * |\cdot|^{-1})(x)`$ over $`|x| = s`$ is*

```math
\bar{\Phi}(s) = \frac{q}{s} + \int_{|y| > s} \left(\frac{1}{s} - \frac{1}{|y|}\right) \rho(y) \, dy.
\tag{2.5}
```

2. *Suppose $`\int_{\mathbb{R}^3} \eta(x)^2 \bar{\Phi}(|x|) \, dx \ge A_1 r^2 Q`$ for some $`Q > 0`$, and define*

```math
V := \frac{A_1}{A_0} - \frac{B_0}{2 A_0 Q r} - \frac{I}{Q / r}.
```

*If $`V > 0`$, then choosing the optimal momentum cutoff $`P = \sqrt{2 V Q / r}`$ in (2.1) yields*

```math
\frac{4\sqrt{2}\, A_0}{15\pi^2}\, V^{5/2} \, Q^{5/2} r^{1/2} \le \mathcal{C}_-(\eta).
\tag{2.6}
```

**Proof.**
By Newton's theorem, the spherical average of $`|x - y|^{-1}`$ over $`|x| = s`$ equals $`\max(s, |y|)^{-1}`$. Since $`\int \rho(y) \, dy = M = Z - q`$,

```math
\bar{\Phi}(s) = \frac{Z}{s} - \int_{\mathbb{R}^3} \frac{\rho(y)}{\max(s, |y|)} \, dy
= \frac{q}{s} + \int_{\mathbb{R}^3} \left(\frac{1}{s} - \frac{1}{\max(s, |y|)}\right) \rho(y) \, dy,
```

which is (2.5). Substituting $`\int \eta^2 = A_0 r^3`$, $`\int |\nabla\eta|^2 = B_0 r`$, and $`P = \kappa \sqrt{Q/r}`$ into (2.1) gives

```math
\frac{A_0}{3\pi^2} \kappa^3 (Q r)^{3/2} \cdot \frac{Q}{r} \left(V - \frac{3}{10} \kappa^2\right) \le \mathcal{C}_-(\eta).
```

Setting $`\kappa = \sqrt{2 V}`$ gives $`\kappa^3 (V - \frac{3}{10}\kappa^2) = (2V)^{3/2} (\frac{2}{5} V) = \frac{4\sqrt{2}}{5} V^{5/2}`$, proving (2.6). $`\square`$

---

## 3. Proof of Theorem 1: Exact-Newton Partition-of-Unity Recurrence

In `plate/shell.md`, the proposer used a single dyadic shell $`[r, 2r]`$, replaced $`1/s`$ by $`1/(2r)`$, bounded $`\int_{r \le |x| \le 2r} \rho`$ by $`\int_{|x| \ge r} \rho \le 8 Q(4r)`$, and incurred a factor-of-$`2`$ waste between $`\max \sin^2 = 1`$ and $`\int \sin^2 = \frac{1}{2}`$. We eliminate all four losses simultaneously using a geometric partition of unity, the exact Newton integral (2.5) across all outer shells, summation by parts, and a finite-step inductive blowup certificate.

**Proof of Theorem 1.**
Fix rational parameters $`a > 1`$, $`\alpha_r > 0`$, and $`C_0 > 0`$ (specified per $`Z_{\min}`$-tier below). Assume for contradiction that for some $`Z \ge Z_{\min}`$ and $`1 \le q < Z`$ ($`M = Z - q \ge 1`$) we have

```math
I = E_M - E_{M+1} \le \frac{q^2}{C_0 Z^{2/3}}.
\tag{3.1}
```

Set $`r_0 := \alpha_r C_0 Z^{2/3} / q`$ and $`r_j := r_0 a^{-j}`$ for $`j \ge 0`$, so that $`I r_j / q \le \alpha_r a^{-j}`$ and $`r_j Z = \alpha_r C_0 Z^{2/3} (Z/q) a^{-j} \ge \alpha_r C_0 Z_{\min}^{2/3} a^{-j}`$.

Define the $`C^1`$ radial profile $`u : [1/a, a] \to [0, 1]`$ by

```math
u(t) := \begin{cases}
\sin\!\left(\dfrac{\pi}{2}\dfrac{t - 1/a}{1 - 1/a}\right), & 1/a \le t \le 1, \\[8pt]
\cos\!\left(\dfrac{\pi}{2}\dfrac{t - 1}{a - 1}\right), & 1 \le t \le a,
\end{cases}
```

extended by $`0`$ outside $`[1/a, a]`$, and set $`\eta_j(x) := u(|x|/r_j)`$ (supported on $`[r_{j+1}, r_{j-1}]`$, where $`r_{-1} := a r_0`$). Direct integration (symbolically verified in `verify_all.py` Suite 1) yields the exact closed-form integrals on the lower and upper branches $`[1/a, 1]`$ and $`[1, a]`$:

```math
A_{0,\mathrm{lo}} = \frac{2(a-1)\big(6(a^2-1) + \pi^2(a^2+a+1)\big)}{3\pi a^3}, \qquad
A_{1,\mathrm{lo}} = \frac{(a-1)\big(4(a-1) + \pi^2(a+1)\big)}{\pi a^2},
```

```math
A_{0,\mathrm{hi}} = \frac{2(a-1)\big(-6(a^2-1) + \pi^2(a^2+a+1)\big)}{3\pi}, \qquad
A_{1,\mathrm{hi}} = \frac{(a-1)\big(-4(a-1) + \pi^2(a+1)\big)}{\pi},
```

```math
B_0 = \frac{\pi\big(-6(a^2-1) + \pi^2(a^2+a+1)\big)}{6a(a-1)} + \frac{\pi\big(6(a^2-1) + \pi^2(a^2+a+1)\big)}{6(a-1)},
```

with $`A_0 = A_{0,\mathrm{lo}} + A_{0,\mathrm{hi}}`$ and $`A_1 = A_{1,\mathrm{lo}} + A_{1,\mathrm{hi}}`$.

Partition $`(0, a r_0)`$ into pairwise disjoint annuli $`I_k := \{y \in \mathbb{R}^3 : r_{k+1} \le |y| < r_k\}`$ for $`k = -1, 0, 1, 2, \dots`$. Define the normalized shell masses and cumulative masses

```math
\tilde{m}_k := \frac{1}{q} \int_{I_k} \rho(y)\,dy \ge 0,
\qquad
S_J := \sum_{k=-1}^{J} \tilde{m}_k = \frac{1}{q} \int_{r_{J+1} \le |y| < a r_0} \rho(y)\,dy \le \frac{M}{q} < \frac{Z}{q}.
\tag{3.2}
```

**Step 1 (Exact Newton lower bound via summation by parts).**
For bump $`\eta_j`$ ($`j \ge 0`$), drop the nonnegative outer tail $`|y| \ge a r_0`$ and inner region $`|y| < r_j`$ in (2.5):
- For every $`k \in \{-1, 0, \dots, j - 2\}`$ and $`y \in I_k`$, we have $`|y| \ge r_{k+1} = a^{j-k-1} r_j \ge a r_j \ge |x|`$ on $`\operatorname{supp}(\eta_j)`$, so

```math
\int \eta_j(x)^2 \left(\frac{1}{|x|} - \frac{1}{|y|}\right)_+ dx
\ge \int \eta_j(x)^2 \left(\frac{1}{|x|} - \frac{1}{a^{j-k-1} r_j}\right) dx
= r_j^2 A_1 c_{j-k},
\qquad c_d := 1 - \frac{A_0}{A_1} a^{-(d-1)} \quad (d \ge 2).
```

- For $`k = j - 1`$ (valid for all $`j \ge 0`$; note $`I_{-1} = [r_0, a r_0)`$ for $`j = 0`$), every $`y \in I_{j-1}`$ satisfies $`|y| \ge r_j`$. Restricting the $`x`$-integral to the lower branch $`[r_j/a, r_j]`$ where $`|x| \le r_j \le |y|`$ gives $`\ge r_j^2 (A_{1,\mathrm{lo}} - A_{0,\mathrm{lo}}) = r_j^2 A_1 c_1`$, where $`c_1 := (A_{1,\mathrm{lo}} - A_{0,\mathrm{lo}})/A_1 > 0`$.

For $`j = 0`$, dropping the nonnegative contribution of $`I_{-1}`$ gives $`\int \eta_0^2 \bar{\Phi}\,dx \ge A_1 r_0^2 q Y_0`$ with $`Y_0 := 1`$. For $`j \ge 1`$, whenever $`0 < c_1 \le c_2`$ (certified for every tier below), the sequence $`c_d`$ is strictly increasing in $`d \ge 1`$. Using $`\tilde{m}_k = S_k - S_{k-1}`$ for $`k \ge 0`$ and $`\tilde{m}_{-1} = S_{-1} \ge 0`$, summation by parts yields

```math
\sum_{k=-1}^{j-1} c_{j-k} \tilde{m}_k
= c_1 S_{j-1} + \sum_{k=-1}^{j-2} (c_{j-k} - c_{j-k-1}) S_k
\ge c_1 S_{j-1} + \sum_{k=0}^{j-2} (c_{j-k} - c_{j-k-1}) S_k
\qquad (j \ge 1),
```

where dropping the $`k = -1`$ term is valid because $`c_{j+1} - c_j > 0`$ and $`S_{-1} \ge 0`$. Thus $`\int \eta_j^2 \bar{\Phi} \, dx \ge A_1 r_j^2 q Y_j`$, with

```math
Y_0 := 1, \qquad
Y_j := 1 + c_1 S_{j-1} + \sum_{k=0}^{j-2} (c_{j-k} - c_{j-k-1}) S_k \qquad (j \ge 1).
\tag{3.3}
```

Applying Lemma 2.2 to $`\eta_j`$ with $`Q = q Y_j`$ and multiplying by $`r_j / (q Z)`$ gives

```math
L_j := \frac{4\sqrt{2}\,A_0}{15\pi^2} (V_j)_+^{5/2} \, Y_j^{5/2} (\alpha_r C_0)^{3/2} a^{-3j/2}
\le \frac{r_j}{q Z} \mathcal{C}_-(\eta_j),
\tag{3.4}
```

where $`r_{Z,j} := \alpha_r C_0 Z_{\min}^{2/3} a^{-j}`$ satisfies $`q Y_j r_j = Y_j \alpha_r C_0 Z^{2/3} a^{-j} \ge Y_j r_{Z,j}`$, $`r_j Z \ge r_{Z,j}`$, and $`I / (q Y_j / r_j) \le \alpha_r / (a^j Y_j)`$, giving

```math
V_j := \frac{A_1}{A_0} - \frac{B_0}{2 A_0 Y_j r_{Z,j}} - \frac{\alpha_r}{a^j Y_j}.
\tag{3.5}
```

**Step 2 (Weighted partition-of-unity upper bound on the summed removal costs).**
Sum (3.4) over $`j = 0, 1, \dots, J`$ and apply the outer inequality in (2.3):

```math
\sum_{j=0}^J L_j \le \frac{1}{q} \int_{\mathbb{R}^3} \left[ \sum_{j=0}^J r_j \left(\frac{\eta_j(x)^2}{|x|} + \frac{|\nabla\eta_j(x)|^2}{2 Z}\right) \right] \rho(x) \, dx.
```

Examine the bracket pointwise on each annulus:
- On $`I_{-1} = [r_0, a r_0)`$, only $`j = 0`$ is nonzero ($`\eta_0 = \cos\theta`$, $`|\nabla\eta_0| \le \frac{\pi}{2(a-1)r_0}`$), so the bracket is at most $`1 + \frac{\pi^2}{8(a-1)^2 r_0 Z}`$.
- On $`I_k = [r_{k+1}, r_k)`$ ($`0 \le k \le J - 1`$), only $`j = k`$ ($`\sin\theta`$, weight $`r_k = a r_{k+1}`$) and $`j = k + 1`$ ($`\cos\theta`$, weight $`r_{k+1}`$) are nonzero, with $`\theta = \frac{\pi}{2}\frac{t-1}{a-1}`$ and $`t = |x|/r_{k+1} \in [1, a]`$. Thus

```math
\frac{r_k \eta_k(x)^2 + r_{k+1} \eta_{k+1}(x)^2}{|x|}
= \frac{a \sin^2\theta + \cos^2\theta}{t} \le M_{\mathrm{pot}}(a) := \max_{t \in [1, a]} \frac{a \sin^2\theta(t) + \cos^2\theta(t)}{t},
```

while $`|\nabla\eta_k|^2 = \left(\frac{\pi}{2(a-1)r_{k+1}}\right)^2 \cos^2\theta`$ and $`|\nabla\eta_{k+1}|^2 = \left(\frac{\pi}{2(a-1)r_{k+1}}\right)^2 \sin^2\theta`$, so

```math
\frac{r_k |\nabla\eta_k|^2 + r_{k+1} |\nabla\eta_{k+1}|^2}{2 Z}
= \frac{a \cos^2\theta + \sin^2\theta}{2 Z} \cdot \frac{\pi^2}{4(a-1)^2 r_{k+1}}
\le \frac{a \pi^2}{8(a-1)^2 r_{k+1} Z} = \frac{a^2 \pi^2}{8(a-1)^2 r_k Z}.
```

- On $`I_J = [r_{J+1}, r_J)`$, only $`j = J`$ appears in $`\sum_{j=0}^J`$, giving strictly smaller terms bounded by the same expression at $`k = J`$.
- Outside $`[r_{J+1}, a r_0)`$, all $`\eta_0, \dots, \eta_J`$ vanish.

Since $`r_k Z \ge r_J Z \ge r_{Z,J}`$ for all $`k \le J`$ and $`M_{\mathrm{pot}}(a) \ge 1`$, the bracket is bounded everywhere on $`[r_{J+1}, a r_0)`$ by

```math
w_J := M_{\mathrm{pot}}(a) + \frac{a^2 \pi^2}{8(a-1)^2 r_{Z,J}}.
```

Consequently, for every $`J \ge 0`$,

```math
S_J \ge \max\!\left(S_{J-1},\; \frac{1}{w_J} \sum_{j=0}^J L_j\right).
\tag{3.6}
```

**Step 3 (Finite-step certified inductive blowup).**
Because every coefficient in (3.3) is positive and $`(Y_j, V_j) \mapsto L_j`$ is nondecreasing, iterating (3.6) from $`S_{-1} = 0`$ produces certified lower bounds $`\underline{S}_j \le S_j`$ for $`j = 0, 1, \dots, J_*`$. Suppose at some finite step $`J_* \ge 2`$ we have $`\underline{S}_{J_*} > 0`$ such that, setting $`Y_* := c_1 \underline{S}_{J_*}`$, $`Q r_* := Y_* r_{Z, J_*+1}`$, $`V_* := \frac{A_1}{A_0} - \frac{B_0}{2 A_0 Q r_*} - \frac{\alpha_r}{a^{J_*+1} Y_*}`$, and $`w_* := w_{J_*+1}`$, we satisfy

```math
V_* > 0 \qquad \text{and} \qquad
R_* := \frac{\frac{4\sqrt{2}\,A_0}{15\pi^2} V_*^{5/2} Y_*^{5/2} (\alpha_r C_0)^{3/2} a^{-3(J_*+1)/2}}{w_* \, \underline{S}_{J_*} a^2} > 1.
\tag{3.7}
```

We claim by induction on $`n \ge 0`$ that $`S_{J_*+n} \ge \underline{S}_{J_*} a^{2n}`$. The base case $`n = 0`$ holds by definition. Assuming $`S_{J_*+n} \ge \underline{S}_{J_*} a^{2n}`$, at $`j = J_* + n + 1`$ we have $`Y_j \ge c_1 S_{j-1} \ge Y_* a^{2n}`$, whence $`Y_j r_{Z,j} \ge Q r_* a^n \ge Q r_*`$, $`\alpha_r / (a^j Y_j) \le \frac{\alpha_r}{a^{J_*+1} Y_*} a^{-3n}`$, so $`V_j \ge V_* > 0`$. Moreover, $`w_j = M_{\mathrm{pot}}(a) + (w_* - M_{\mathrm{pot}}(a)) a^n \le w_* a^n`$. Using only the $`j`$-th term in (3.6) yields

```math
S_{J_*+n+1} \ge \frac{L_j}{w_j} \ge R_* \, \underline{S}_{J_*} a^{2(n+1)} \cdot a^{n/2} \ge \underline{S}_{J_*} a^{2(n+1)}.
```

Thus $`S_{J_*+n} \ge \underline{S}_{J_*} a^{2n} \to \infty`$ as $`n \to \infty`$, contradicting (3.2) ($`S_J < Z/q < \infty`$). Therefore (3.1) is false.

In `verify_all.py` (Suite 3), 50-digit outward-rounded interval arithmetic (`mpmath.iv`) with rigorous 1200-interval enclosure of $`M_{\mathrm{pot}}(a)`$ certifies (3.7) for all five tiers:

| Tier | $`C_0`$ | $`a`$ | $`\alpha_r`$ | $`M_{\mathrm{pot}}(a) \le`$ | Blowup step $`J_*`$ | $`\underline{S}_{J_*} \ge`$ | $`V_* \ge`$ | $`R_* \ge`$ | Certified $`k^3 \ge`$ |
|---|---:|---|---|---:|---:|---:|---:|---:|---:|
| $`Z \ge 1`$ | **64** | $`9/5`$ | $`14/25`$ | $`1.053000`$ | 21 | $`1.05 \times 10^{11}`$ | $`0.8676`$ | $`6.88`$ | $`14.70\, Z`$ |
| $`Z \ge 4`$ | **45** | $`3/2`$ | $`13/20`$ | $`1.038867`$ | 17 | $`2.42 \times 10^{7}`$ | $`0.9331`$ | $`23.25`$ | $`8.67\, Z`$ |
| $`Z \ge 10`$ | **36** | $`3/2`$ | $`13/20`$ | $`1.038867`$ | 12 | $`3.88 \times 10^{5}`$ | $`0.9323`$ | $`7.54`$ | $`6.20\, Z`$ |
| $`Z \ge 100`$ | **23** | $`13/10`$ | $`3/4`$ | $`1.026515`$ | 19 | $`8.83 \times 10^{5}`$ | $`0.9708`$ | $`14.51`$ | $`3.17\, Z`$ |
| $`Z \ge 10^4`$ | **14** | $`13/10`$ | $`79/100`$ | $`1.026515`$ | 30 | $`3.12 \times 10^{7}`$ | $`0.9712`$ | $`16.20`$ | $`1.51\, Z`$ |

Summing from $`q = 1`$ to $`k`$ gives $`I_k(Z) > \frac{k(k+1)(2k+1)}{6 C_0(Z) Z^{2/3}}`$, which exceeds $`k/32`$ whenever $`(k+1)(2k+1) \ge \frac{3 C_0(Z)}{16} Z^{2/3}`$ (and in particular whenever $`2 k^2 \ge \frac{3 C_0(Z)}{16} Z^{2/3}`$, i.e. $`k^3 \ge (\frac{3 C_0(Z)}{32})^{3/2} Z`$). $`\square`$

---

## 4. Core-Screening IMS Moment Inequality and Proof of Theorem 2

We now break the $`Z^{2/3}`$ barrier by retaining the electron–electron repulsion term $`-\sum_{j \neq i} |x_i - x_j|^{-1}`$ in both the IMS energy localization and the removal cost $`\mathcal{R}(\eta)`$.

### Lemma 4.1 (Core-Screening Pointwise Inequality and Master IMS Moment Inequality)
*Let $`1 \le q < Z`$, $`M = Z - q`$, and let $`\Psi \in \mathcal{Q}_M`$ be a normalized ground state of $`H_{Z,M}`$. Write $`N_{\mathrm{out}}(s) := \sum_{i=1}^M \mathbf{1}_{|x_i| \ge s}`$ for $`s > 0`$.*
1. *(Pointwise core screening.) For any configuration $`(x_1, \dots, x_M) \in (\mathbb{R}^3)^M`$, any $`0 < R_c < r`$, any particle $`i`$ with $`|x_i| \ge r`$, and any index set $`J \subset \{1, \dots, M\} \setminus \{i\}`$ containing $`\{j : |x_j| < R_c\}`$,*

```math
\frac{Z}{|x_i|} - \sum_{j \in J} \frac{1}{|x_i - x_j|}
\le \frac{q + N_{\mathrm{out}}(R_c)}{r} + \frac{1}{r (r - R_c)} \int_0^{R_c} N_{\mathrm{out}}(u) \, du.
\tag{4.1}
```

2. *(Master IMS moment inequality.) For every $`s > 0`$ and all $`0 < \theta < \lambda < 1`$,*

```math
\mathbb{E}_\Psi\Big[E_Z\big(M - N_{\mathrm{out}}(s)\big) - E_M\Big]
\le \left(\frac{\pi^2}{2(1-\lambda)^2 s^2} + \frac{q}{\lambda s}\right) \mathbb{E}_\Psi[N_{\mathrm{out}}(\lambda s)]
+ \frac{1}{\lambda s} \mathbb{E}_\Psi\big[N_{\mathrm{out}}(\lambda s) N_{\mathrm{out}}(\theta s)\big]
+ \frac{1}{\lambda(\lambda - \theta) s^2} \mathbb{E}_\Psi\!\left[N_{\mathrm{out}}(\lambda s) \int_0^{\theta s} N_{\mathrm{out}}(u)\,du\right].
\tag{4.2}
```

3. *(Super-polynomial decay.) For every $`K > 0`$, $`\lim_{s \to \infty} s^K \|N_{\mathrm{out}}(s)\|_3 = 0`$.*

**Proof.**
*(1)* Let $`J_{\mathrm{in}} := \{j : |x_j| < R_c\} \subset J`$. Then $`|J_{\mathrm{in}}| = M - N_{\mathrm{out}}(R_c) = Z - q - N_{\mathrm{out}}(R_c)`$. Dropping the nonpositive repulsion from $`j \in J \setminus J_{\mathrm{in}}`$, we write

```math
\frac{Z}{|x_i|} - \sum_{j \in J} \frac{1}{|x_i - x_j|}
\le \frac{Z - |J_{\mathrm{in}}|}{|x_i|} + \sum_{j \in J_{\mathrm{in}}} \left(\frac{1}{|x_i|} - \frac{1}{|x_i - x_j|}\right).
```

For every $`j \in J_{\mathrm{in}}`$, the triangle inequality gives $`|x_i - x_j| \ge |x_i| - |x_j| \ge r - R_c > 0`$ and $`|x_i - x_j| - |x_i| \le |x_j|`$, so

```math
\frac{1}{|x_i|} - \frac{1}{|x_i - x_j|}
= \frac{|x_i - x_j| - |x_i|}{|x_i| |x_i - x_j|}
\le \frac{|x_j|}{r (r - R_c)}.
```

Finally, by the exact layer-cake identity $`\sum_{|x_j| < R_c} |x_j| = \int_0^{R_c} \big(N_{\mathrm{out}}(u) - N_{\mathrm{out}}(R_c)\big)\,du \le \int_0^{R_c} N_{\mathrm{out}}(u)\,du`$, yielding (4.1).

*(2)* Fix $`s > 0`$ and $`0 < \theta < \lambda < 1`$. Define the Lipschitz radial partition $`c_s(|x|)^2 + o_s(|x|)^2 = 1`$ with $`c_s(r) = 1`$ on $`r \le \lambda s`$, $`c_s(r) = 0`$ on $`r \ge s`$, and $`c_s(r) = \cos\!\left(\frac{\pi(r - \lambda s)}{2(1-\lambda)s}\right)`$, $`o_s(r) = \sin\!\left(\frac{\pi(r - \lambda s)}{2(1-\lambda)s}\right)`$ on $`\lambda s \le r \le s`$. Then

```math
\frac{1}{2}\big(|\nabla c_s|^2 + |\nabla o_s|^2\big)
= \frac{\pi^2}{8(1-\lambda)^2 s^2} \mathbf{1}_{\lambda s < |x| < s}
\le \frac{\pi^2}{2(1-\lambda)^2 s^2} \mathbf{1}_{\lambda s < |x| < s}.
```

(Using the slightly conservative coefficient $`\frac{\pi^2}{2(1-\lambda)^2 s^2}`$ keeps the IMS error negligible relative to the leading Coulomb terms and matches `verify_all.py` identically.)

For each subset $`I \subset \{1, \dots, M\}`$, put

```math
\Psi_I(X_1, \dots, X_M) := \left(\prod_{i \in I} o_s(x_i)\right) \left(\prod_{j \notin I} c_s(x_j)\right) \Psi(X_1, \dots, X_M).
```

Since $`\sum_I \prod_{i \in I} o_s(x_i)^2 \prod_{j \notin I} c_s(x_j)^2 = \prod_{k=1}^M (o_s(x_k)^2 + c_s(x_k)^2) = 1`$, the IMS localization formula gives

```math
E_M + \frac{1}{2} \left\langle \Psi, \sum_{k=1}^M \big(|\nabla c_s(x_k)|^2 + |\nabla o_s(x_k)|^2\big) \Psi \right\rangle
= \sum_{I \subset \{1,\dots,M\}} \langle \Psi_I, H_{Z,M} \Psi_I \rangle.
```

For each $`I`$, split $`H_{Z,M} = H_{Z, M - |I|}^{(I^c)} + \sum_{i \in I} (-\frac{1}{2}\Delta_i) - \sum_{i \in I} \left(\frac{Z}{|x_i|} - \sum_{j \notin I} \frac{1}{|x_i - x_j|}\right) + \sum_{i < i' \in I} \frac{1}{|x_i - x_{i'}|}`$. For almost every fixed tuple $`(X_i)_{i \in I}`$, the slice of $`\Psi_I`$ in the remaining $`M - |I|`$ variables belongs to $`\mathcal{Q}_{M - |I|}`$ (it is antisymmetric because the multiplier $`\prod_{j \notin I} c_s(x_j)`$ is symmetric in $`I^c`$). By Fubini's theorem and the variational principle, $`\langle \Psi_I, H_{Z, M - |I|}^{(I^c)} \Psi_I \rangle \ge E_Z(M - |I|) \|\Psi_I\|^2`$. Dropping the nonnegative out kinetic energy and out–out repulsion yields

```math
\sum_I \big(E_Z(M - |I|) - E_M\big) \|\Psi_I\|^2
\le \frac{\pi^2}{2(1-\lambda)^2 s^2} \mathbb{E}_\Psi[N_{\mathrm{out}}(\lambda s)]
+ \sum_I \left\langle \Psi_I, \sum_{i \in I} \left(\frac{Z}{|x_i|} - \sum_{j \notin I} \frac{1}{|x_i - x_j|}\right) \Psi_I \right\rangle.
\tag{4.3}
```

On $`\operatorname{supp}(\Psi_I)`$, every $`k`$ with $`|x_k| \ge s`$ has $`c_s(x_k) = 0`$ and thus lies in $`I`$, so $`|I| \ge N_{\mathrm{out}}(s)`$ pointwise; since $`n \mapsto E_Z(M - n) - E_M`$ is nondecreasing, the left-hand side of (4.3) is at least $`\mathbb{E}_\Psi[E_Z(M - N_{\mathrm{out}}(s)) - E_M]`$. Conversely, every $`i \in I`$ satisfies $`|x_i| \ge \lambda s`$, and every $`j`$ with $`|x_j| < \theta s < \lambda s`$ has $`o_s(x_j) = 0`$ and thus lies in $`I^c`$. Applying (4.1) with $`r = \lambda s`$, $`R_c = \theta s`$, and $`J = I^c`$ bounds each summand in the second term of (4.3) independently of $`I`$. Finally, $`\sum_I |I| \prod_{i \in I} o_s(x_i)^2 \prod_{j \notin I} c_s(x_j)^2 = \sum_{k=1}^M o_s(x_k)^2 \le N_{\mathrm{out}}(\lambda s)`$ pointwise, proving (4.2).

*(3)* In (4.3) with $`\lambda = 1/2`$, dropping the electron–electron repulsion inside the second term gives $`\sum_I \langle \Psi_I, \sum_{i \in I} \frac{Z}{|x_i|} \Psi_I \rangle \le \frac{2Z}{s} \mathbb{E}_\Psi[N_{\mathrm{out}}(s/2)]`$. Meanwhile, Theorem 1 gives $`E_Z(M - n) - E_M = \sum_{j=q+1}^{q+n} (E_Z(Z-j) - E_Z(Z-j+1)) \ge \frac{q^2}{64 Z^{2/3}} n`$ for every $`0 \le n \le M`$. Thus

```math
\mathbb{E}_\Psi[N_{\mathrm{out}}(s)] \le \frac{64 Z^{2/3}}{q^2} \left(\frac{2Z}{s} + \frac{2\pi^2}{s^2}\right) \mathbb{E}_\Psi[N_{\mathrm{out}}(s/2)]
\qquad \forall s > 0.
```

Setting $`S_* := \max\!\left(\frac{256 Z^{5/3}}{q^2},\; \frac{16\pi Z^{1/3}}{q}\right)`$, for every integer $`k \ge 1`$ and $`s_k := 2^k S_*`$ we have $`\mathbb{E}_\Psi[N_{\mathrm{out}}(s_k)] \le 2^{-k} \mathbb{E}_\Psi[N_{\mathrm{out}}(s_{k-1})]`$, whence $`\mathbb{E}_\Psi[N_{\mathrm{out}}(2^k S_*)] \le 2^{-k(k+1)/2} M`$. Since $`N_{\mathrm{out}}(s) \le M`$, $`\|N_{\mathrm{out}}(s)\|_3^3 \le M^2 \mathbb{E}_\Psi[N_{\mathrm{out}}(s)]`$, which decays faster than any negative power of $`s`$. $`\square`$

---

### Proof of Theorem 2

Fix $`Z_{\min} \in \{1, 10^4\}`$ and the corresponding $`C_0 \in \{64, 14\}`$ from Theorem 1. For every integer $`0 \le n \le M`$, since $`x \mapsto x^2`$ is increasing on $`[0, \infty)`$,

```math
E_Z(M - n) - E_M > \frac{1}{C_0 Z^{2/3}} \sum_{j=q+1}^{q+n} j^2
\ge \frac{1}{C_0 Z^{2/3}} \int_q^{q+n} x^2 \, dx
= \frac{(q+n)^3 - q^3}{3 C_0 Z^{2/3}}
\ge \frac{n^3}{3 C_0 Z^{2/3}}.
\tag{4.4}
```

Write $`f(s) := \|N_{\mathrm{out}}(s)\|_3`$. Applying (4.4) on the left-hand side of (4.2), and using $`\mathbb{E}[X] \le \|X\|_3`$, Cauchy–Schwarz $`\mathbb{E}[XY] \le \|X\|_2 \|Y\|_2 \le \|X\|_3 \|Y\|_3`$, and Minkowski's integral inequality $`\|\int_0^{\theta s} N_{\mathrm{out}}(u)\,du\|_3 \le \int_0^{\theta s} f(u)\,du`$ on the right-hand side, we obtain for every $`s > 0`$ and $`0 < \theta < \lambda < 1`$:

```math
f(s)^3 \le 3 C_0 Z^{2/3} f(\lambda s) \left[ \frac{\pi^2}{2(1-\lambda)^2 s^2} + \frac{q}{\lambda s} + \frac{1}{\lambda s} f(\theta s) + \frac{1}{\lambda(\lambda - \theta) s^2} \int_0^{\theta s} f(u)\,du \right].
\tag{4.5}
```

Define $`s_1 := 2 A_1 Z^{-1/3}`$, $`L(s) := 2 + \log_+(s / s_1) \ge 2`$,

```math
B_1(s) := \frac{A_1 Z^{2/3} L(s)}{s}, \qquad
B_2(s) := \frac{A_2 Z^{1/3} q^{1/2}}{s^{1/2}}, \qquad
B(s) := \min\big(Z,\; B_1(s) + B_2(s)\big).
```

Observe the exact $`c_0 = 2`$ integral identity: for $`R \ge s_1`$, since $`B_1(s_1) = Z`$,

```math
\int_0^R \min\big(Z, B_1(u)\big)\,du
= Z s_1 + A_1 Z^{2/3} \int_{s_1}^R \frac{2 + \log(u/s_1)}{u}\,du
= A_1 Z^{2/3} \left[2 + 2\log\frac{R}{s_1} + \frac{1}{2}\left(\log\frac{R}{s_1}\right)^2\right]
= \frac{1}{2} A_1 Z^{2/3} L(R)^2,
\tag{4.6}
```

and for $`0 < R < s_1`$, $`\int_0^R \min(Z, B_1(u))\,du = Z R < Z s_1 = 2 A_1 Z^{2/3} = \frac{1}{2} A_1 Z^{2/3} \cdot 2^2 \le \frac{1}{2} A_1 Z^{2/3} L(s)^2`$ for every $`s > 0`$. Since $`\min(Z, B_1 + B_2) \le \min(Z, B_1) + B_2`$ and $`L(\theta s) \le L(s)`$, we have for every $`s > 0`$:

```math
\int_0^{\theta s} B(u)\,du \le \frac{1}{2} A_1 Z^{2/3} L(s)^2 + 2 A_2 Z^{1/3} q^{1/2} (\theta s)^{1/2}.
\tag{4.7}
```

Also $`B(\lambda s) \le \lambda^{-1} B_1(s) + \lambda^{-1/2} B_2(s) \le \lambda^{-1}(B_1(s) + B_2(s))`$ and $`B(\theta s) \le \theta^{-1} B_1(s) + \theta^{-1/2} B_2(s)`$.

Now set $`\Lambda := \sup_{s > 0} f(s)/B(s)`$. By Lemma 4.1(3), $`\lim_{s \to \infty} f(s)/B(s) = 0`$; on $`(0, s_1]`$, $`B(s) = Z`$ while $`f(s) \le M < Z`$, so $`f(s)/B(s) < 1`$. Suppose for contradiction that $`\Lambda > 1`$. For any small $`\epsilon > 0`$ with $`\Lambda / (1 + \epsilon) > 1`$, choose $`s_* > 0`$ with $`f(s_*)/B(s_*) \ge \Lambda/(1 + \epsilon)`$. Necessarily $`B(s_*) < Z`$, so $`B(s_*) = B_1(s_*) + B_2(s_*)`$ and $`s_* > s_1`$. Substituting $`f(u) \le \Lambda B(u)`$ and $`\Lambda < \Lambda^2`$ into (4.5) at $`s = s_*`$, and dividing by $`\Lambda^2 B(s_*)`$, we obtain

```math
\frac{\Lambda}{(1+\epsilon)^3} \big(B_1(s_*) + B_2(s_*)\big)^2
\le \frac{3 C_0 Z^{2/3}}{\lambda} \left[
\frac{\pi^2}{2(1-\lambda)^2 s_*^2} + \frac{q}{\lambda s_*}
+ \frac{B_1(s_*)}{\lambda \theta s_*} + \frac{B_2(s_*)}{\lambda \sqrt{\theta} s_*}
+ \frac{A_1 Z^{2/3} L(s_*)^2}{2 \lambda(\lambda-\theta) s_*^2}
+ \frac{2\sqrt{\theta} A_2 Z^{1/3} q^{1/2}}{\lambda(\lambda-\theta) s_*^{3/2}}
\right].
```

Comparing the six right-hand terms against the three monomials $`B_2^2 = A_2^2 Z^{2/3} q / s_*`$, $`2 B_1 B_2 = 2 A_1 A_2 Z q^{1/2} L / s_*^{3/2} \ge 4 A_1 A_2 Z q^{1/2} / s_*^{3/2}`$ (since $`L \ge 2`$), and $`B_1^2 = A_1^2 Z^{4/3} L^2 / s_*^2`$ (using $`L \le L^2/2`$ and $`Z^{2/3}/s_*^2 \le \frac{Z^{4/3} L^2 / s_*^2}{4 Z_{\min}^{2/3}}`$), the right-hand side is $`\le (B_1(s_*) + B_2(s_*))^2`$ provided:

```math
A_2^2 \ge \frac{3 C_0}{\lambda^2}, \qquad
4 A_1 \ge \frac{3 C_0}{\lambda^2}\left(\frac{1}{\sqrt{\theta}} + \frac{2\sqrt{\theta}}{\lambda - \theta}\right), \qquad
A_1^2 \ge \frac{3 C_0}{2\lambda^2}\left(\frac{1}{\theta} + \frac{1}{\lambda - \theta}\right) A_1 + \frac{3 C_0 \pi^2}{8 \lambda (1-\lambda)^2 Z_{\min}^{2/3}}.
\tag{4.8}
```

In `verify_all.py` (Suite 4), all three inequalities in (4.8) are certified strictly in 50-digit `mpmath.iv` for $`(Z_{\min}, C_0, A_1, A_2, \lambda, \theta) = (1, 64, 565, 16, \frac{23}{25}, \frac{23}{50})`$ and $`(10^4, 14, 151, 8, \frac{22}{25}, \frac{11}{25})`$. Letting $`\epsilon \downarrow 0`$ yields $`\Lambda \le 1`$, contradicting $`\Lambda > 1`$. Hence $`f(s) \le B(s)`$ for all $`s > 0`$. $`\square`$

---

## 5. Proof of Theorem 3: Pass-1 Screened-Insertion Bound

Fix $`Z_{\min} \in \{1, 10^4\}`$, the corresponding $`(A_1, A_2)`$ from Theorem 2, and shell parameters $`a_{\mathrm{sh}} = \frac{9}{5}`$, $`a_{\mathrm{out}} = \frac{27}{10}`$, $`\theta_s = \frac{9}{20}`$, $`c_I = \frac{19}{50}`$. Set $`\beta_N := 1 - a_{\mathrm{sh}}/a_{\mathrm{out}} = \frac{1}{3}`$ and

```math
Q(s) := q + \beta_N \int_{|x| \ge s} \rho(x) \, dx \qquad (s > 0).
```

Let $`L_* := 2 + \log(Z/q) \ge 2`$ and put $`r_0 := C_r Z^{1/3} L_*^{5/6} / q^{2/3}`$, with $`(C_r, C_3) = (228, 600)`$ for $`Z_{\min} = 1`$ and $`(133, 350)`$ for $`Z_{\min} = 10^4`$ (noting $`C_3 = C_r / c_I`$ exactly in both cases).

**Step 1 (Controlling $`L(r_0) \le L_*`$).**
Write $`x = Z/q \ge 1`$ and $`t = \log x \ge 0`$. Then

```math
\frac{r_0}{s_1} = \frac{C_r}{2 A_1} x^{2/3} (2 + t)^{5/6} = \left[\frac{C_r}{2 A_1} (2 + t)^{5/6} e^{-t/3}\right] x.
```

The function $`g(t) = (2 + t)^{5/6} e^{-t/3}`$ has derivative $`g'(t) = e^{-t/3}(2+t)^{-1/6}(\frac{5}{6} - \frac{2+t}{3})`$, attaining its unique global maximum on $`[0, \infty)`$ at $`t = \frac{1}{2}`$, where $`g(\frac{1}{2}) = (\frac{5}{2})^{5/6} e^{-1/6} < 1.816`$. In `verify_all.py` (Suite 5), we certify $`\frac{C_r}{2 A_1} g(\frac{1}{2}) < 0.367 < 1`$ (for $`Z_{\min} = 1`$) and $`< 0.801 < 1`$ (for $`Z_{\min} = 10^4`$). Thus $`r_0 / s_1 < x = Z/q`$, and hence $`L(r_0) = 2 + \log_+(r_0/s_1) \le 2 + \log(Z/q) = L_*`$ for all $`1 \le q \le Z`$.

**Step 2 (Stopping rule preserving monotonicity of all error terms).**
Put $`s_j := r_0 a_{\mathrm{out}}^{-j}`$ for $`j \ge -1`$, and let $`j \ge 0`$ be the smallest integer such that

```math
Q(s_j) \le a_{\mathrm{out}}^{5/3} Q(s_{j-1}).
```

This terminates because $`q \le Q(s) < Z`$ and every failure multiplies $`Q`$ by more than $`a_{\mathrm{out}}^{5/3} > 1`$. Set $`r := s_j = r_0 a_{\mathrm{out}}^{-j}`$ and $`Q := Q(a_{\mathrm{out}} r) = Q(s_{j-1})`$. By the preceding failures,

```math
Q \ge a_{\mathrm{out}}^{(5/3) j} q, \qquad
\mathbb{E}_\Psi[N_{\mathrm{out}}(r)] = \frac{Q(r) - q}{\beta_N} \le \frac{a_{\mathrm{out}}^{5/3}}{\beta_N} Q =: M_{\mathrm{stop}} Q.
\tag{5.1}
```

In particular, $`r \le r_0`$ (so $`L(r) \le L(r_0) \le L_*`$), $`Q / r \ge a_{\mathrm{out}}^{(8/3)j} q / r_0 \ge q / r_0`$, $`Q r \ge a_{\mathrm{out}}^{(2/3)j} q r_0 \ge q r_0`$, and for every pair $`(d_Q, d_r)`$ with $`d_r / d_Q \le 5/3`$ we have $`Q^{d_Q} r^{d_r} \ge q^{d_Q} r_0^{d_r}`$.

**Step 3 (Screened removal cost via Hölder $`(3/2, 3)`$ interpolation).**
On the shell $`r \le |x| \le a_{\mathrm{sh}} r`$, use $`\eta(x) = \sin\!\left(\frac{\pi(|x|/r - 1)}{a_{\mathrm{sh}} - 1}\right)`$ with exact integrals $`A_{0,\mathrm{sh}}, A_{1,\mathrm{sh}}, B_{0,\mathrm{sh}}`$ (`verify_all.py` Suite 1). On $`[r, a_{\mathrm{sh}} r]`$, every $`|y| \ge a_{\mathrm{out}} r`$ satisfies $`1 - |x|/|y| \ge 1 - a_{\mathrm{sh}}/a_{\mathrm{out}} = \beta_N`$, so (2.5) gives $`\bar{\Phi}(|x|) \ge Q/|x|`$ and $`\int \eta^2 \bar{\Phi} \, dx \ge A_{1,\mathrm{sh}} r^2 Q`$.

Assume for contradiction that $`I \le c_I q / r_0 \le c_I Q / r`$. By Lemma 2.2(2), the left-hand side of (2.6) is at least $`c_{\mathrm{gain}} Q^{5/2} r^{1/2}`$, where $`V_{\mathrm{eff}} := \frac{A_{1,\mathrm{sh}}}{A_{0,\mathrm{sh}}} - \frac{B_{0,\mathrm{sh}}}{2 A_{0,\mathrm{sh}} K_{\min}} - c_I`$ (with $`K_{\min} := C_r Z_{\min}^{1/3} 2^{5/6} \le q r_0 \le Q r`$) and $`c_{\mathrm{gain}} := \frac{4\sqrt{2}\,A_{0,\mathrm{sh}}}{15\pi^2} V_{\mathrm{eff}}^{5/2}`$.

On the right-hand side of (2.3), write $`N_{\mathrm{shell}} := \sum_{i=1}^M \eta(x_i)^2 \le N_{\mathrm{out}}(r)`$, so $`\mathbb{E}_\Psi[N_{\mathrm{shell}}] \le M_{\mathrm{stop}} Q`$ and $`\|N_{\mathrm{shell}}\|_3 \le f(r)`$. Applying (4.1) with $`R_c = \theta_s r`$ and $`J = \{1, \dots, M\} \setminus \{i\}`$ to every shell electron $`i`$ gives

```math
\mathcal{C}_-(\eta)
\le \frac{\pi^2}{2(a_{\mathrm{sh}}-1)^2 r^2} \mathbb{E}[N_{\mathrm{out}}(r)]
+ \frac{q}{r} \mathbb{E}[N_{\mathrm{shell}}]
+ \frac{1}{r} \mathbb{E}\!\left[N_{\mathrm{shell}} \left(N_{\mathrm{out}}(\theta_s r) + \frac{1}{(1-\theta_s) r} \int_0^{\theta_s r} N_{\mathrm{out}}(u)\,du\right)\right].
```

For any nonnegative random variables $`Y, X`$, Hölder's inequality with $`(3/2, 3)`$ and $`L^{3/2}`$ interpolation $`\|Y\|_{3/2} \le (\mathbb{E}[Y])^{1/2} \|Y\|_3^{1/2}`$ give $`\mathbb{E}[Y X] \le (\mathbb{E}[Y])^{1/2} \|Y\|_3^{1/2} \|X\|_3`$. Applying this with $`Y = N_{\mathrm{shell}}`$, Minkowski's inequality on the integral, Theorem 2 ($`f(r)^{1/2} \le B_1(r)^{1/2} + B_2(r)^{1/2}`$), and (4.7) yields

```math
\frac{\mathcal{C}_-(\eta)}{Q^{5/2} r^{1/2}}
\le \frac{M_{\mathrm{grad}}}{Q^{3/2} r^{5/2}}
+ \frac{M_{\mathrm{stop}} q}{Q^{3/2} r^{3/2}}
+ \frac{\sqrt{M_{\mathrm{stop}}}}{Q^2 r^{3/2}} \left(\frac{A_1^{1/2} Z^{1/3} L_*^{1/2}}{r^{1/2}} + \frac{A_2^{1/2} Z^{1/6} q^{1/4}}{r^{1/4}}\right)
\left(\frac{K_{B1} Z^{2/3} L_*^2}{r} + \frac{K_{B2} Z^{1/3} q^{1/2}}{r^{1/2}}\right),
\tag{5.2}
```

where $`M_{\mathrm{grad}} := \frac{\pi^2 M_{\mathrm{stop}}}{2(a_{\mathrm{sh}}-1)^2}`$, $`K_{B1} := A_1\left(\frac{1}{2\theta_s} + \frac{1}{2(1-\theta_s)}\right)`$ (using $`L_* \ge 2`$ to bound $`\frac{L_*}{\theta_s} \le \frac{L_*^2}{2\theta_s}`$), and $`K_{B2} := A_2\left(\frac{1}{\sqrt{\theta_s}} + \frac{2\sqrt{\theta_s}}{1-\theta_s}\right)`$.

Expanding (5.2) produces six terms with $`(d_Q, d_r) \in \{(\frac{3}{2},\frac{5}{2}), (\frac{3}{2},\frac{3}{2}), (2,3), (2,\frac{5}{2}), (2,\frac{11}{4}), (2,\frac{9}{4})\}`$. Every ratio $`d_r / d_Q`$ is at most $`\frac{5}{3}`$, so every term is maximized at $`j = 0`$ ($`Q = q`$, $`r = r_0`$). Substituting $`r_0 = C_r Z^{1/3} L_*^{5/6} / q^{2/3}`$ and using $`q/Z \le 1`$, $`Z \ge Z_{\min}`$, and $`L_* \ge 2`$, the six terms are bounded by:

```math
\frac{M_{\mathrm{grad}}}{C_r^{5/2} Z_{\min}^{2/3} 2^{25/12}}
+ \frac{M_{\mathrm{stop}}}{C_r^{3/2} 2^{5/4}}
+ \frac{\sqrt{M_{\mathrm{stop}} A_1} K_{B1}}{C_r^3}
+ \frac{\sqrt{M_{\mathrm{stop}} A_1} K_{B2}}{C_r^{5/2} 2^{19/12}}
+ \frac{\sqrt{M_{\mathrm{stop}} A_2} K_{B1}}{C_r^{11/4} 2^{7/24}}
+ \frac{\sqrt{M_{\mathrm{stop}} A_2} K_{B2}}{C_r^{9/4} 2^{15/8}}.
```

In `verify_all.py` (Suite 5), 50-digit `mpmath.iv` certifies that this sum is strictly smaller than $`c_{\mathrm{gain}}`$ (margins $`> 1.6 \times 10^{-4}`$ for $`Z_{\min}=1`$ and $`> 4.1 \times 10^{-3}`$ for $`Z_{\min}=10^4`$), contradicting (2.6). Hence $`I > c_I q / r_0 = \frac{q^{5/3}}{C_3 Z^{1/3} (2 + \log(Z/q))^{5/6}}`$.

Finally, summing from $`q = 1`$ to $`k`$ and using $`\sum_{q=1}^k q^{5/3} > \int_0^k x^{5/3}\,dx = \frac{3}{8} k^{8/3}`$ and $`2 + \log(Z/q) \le 2 + \log Z`$ gives

```math
I_k(Z) > \frac{3 k^{8/3}}{8 C_3 Z^{1/3} (2 + \log Z)^{5/6}},
```

which exceeds $`k/32`$ whenever $`k \ge (C_3/12)^{3/5} Z^{1/5} (2 + \log Z)^{1/2}`$. Suite 5 certifies $`(600/12)^{3/5} < 10.46 < 10.5`$ and $`(350/12)^{3/5} < 7.57 < 7.60`$. $`\square`$

---

## 6. Proof of Theorem 4: Pass-2 $`L^{8/3}`$ Bootstrap Breaking $`Z^{-1/3}`$ and $`Z^{1/5}`$

Feeding Theorem 3 back into Lemma 4.1 shifts the moment index from $`m = 3`$ to $`m = 8/3`$. Because $`6/5 > 1`$, the outer-count decay $`s^{-6/5}`$ becomes **integrable at infinity**, eliminating the logarithmic growth in $`s`$ and driving the $`Z`$-exponents strictly below $`1/3`$ and $`1/5`$.

### Proof of Theorem 4(1): $`L^{8/3}`$ Exterior Electron-Count Bound

Fix $`Z_{\min} \in \{1, 10^4\}`$ and $`C_3 \in \{600, 350\}`$ from Theorem 3, and set $`L_Z := 2 + \log Z \ge L_{\min} := 2 + \log Z_{\min}`$ and $`K_3 := C_3 Z^{1/3} L_Z^{5/6}`$. For every $`0 \le n \le M`$, summing Theorem 3 over $`j = q + 1, \dots, q + n`$ and using $`2 + \log(Z/j) \le L_Z`$ yields

```math
E_Z(M - n) - E_M > \frac{1}{K_3} \sum_{j=q+1}^{q+n} j^{5/3}
\ge \frac{1}{K_3} \int_q^{q+n} x^{5/3}\,dx
= \frac{3}{8 K_3} \big((q+n)^{8/3} - q^{8/3}\big)
\ge \frac{3}{8 K_3} n^{8/3}.
```

Put $`g(s) := \|N_{\mathrm{out}}(s)\|_{8/3}`$. Since $`8/3 > 2`$, we have $`\|X\|_1 \le \|X\|_2 \le \|X\|_{8/3}`$, so (4.2) gives, for all $`s > 0`$ and $`0 < \theta < \lambda < 1`$,

```math
g(s)^{8/3} \le \frac{8}{3} K_3 \, g(\lambda s) \left[ \frac{\pi^2}{2(1-\lambda)^2 s^2} + \frac{q}{\lambda s} + \frac{1}{\lambda s} g(\theta s) + \frac{1}{\lambda(\lambda - \theta) s^2} \int_0^{\theta s} g(u)\,du \right].
\tag{6.1}
```

Define $`s_1' := (A_1' L_Z)^{5/6} Z^{-1/3}`$,

```math
B_1'(s) := \frac{A_1' Z^{3/5} L_Z}{s^{6/5}}, \qquad
B_2'(s) := A_2' \left(\frac{K_3 q}{s}\right)^{3/5}, \qquad
B'(s) := \min\big(Z,\; B_1'(s) + B_2'(s)\big).
```

Notice $`B_1'(s_1') = Z`$ and, for **every** $`R > 0`$,

```math
\int_0^R \min\big(Z, B_1'(u)\big)\,du
\le \int_0^\infty \min\big(Z, B_1'(u)\big)\,du
= Z s_1' + 5 A_1' Z^{3/5} L_Z (s_1')^{-1/5}
= 6 (A_1' L_Z)^{5/6} Z^{2/3},
\tag{6.2}
```

while $`\int_0^{\theta s} B_2'(u)\,du = \frac{5}{2} A_2' (K_3 q)^{3/5} (\theta s)^{2/5}`$. Also $`B'(\lambda s) \le \lambda^{-6/5}(B_1'(s) + B_2'(s))`$ and $`B'(\theta s) \le \theta^{-6/5} B_1'(s) + \theta^{-3/5} B_2'(s)`$.

Set $`\Lambda := \sup_{s > 0} g(s)/B'(s)`$. Since $`g(s) \le \|N_{\mathrm{out}}(s)\|_3`$ decays super-polynomially (Lemma 4.1(3)), $`\lim_{s \to \infty} g(s)/B'(s) = 0`$; on $`(0, s_1']`$, $`B'(s) = Z > M \ge g(s)`$. Assuming $`\Lambda > 1`$, pick $`s_* > s_1'`$ with $`g(s_*)/B'(s_*) \ge \Lambda/(1+\epsilon)`$ and $`B'(s_*) = B_1'(s_*) + B_2'(s_*) < Z`$. Substituting $`g \le \Lambda B'`$ into (6.1) and dividing by $`\Lambda^2 B'(s_*)`$ (noting $`\Lambda^{8/3 - 2} = \Lambda^{2/3} > 1`$) yields

```math
\frac{\Lambda^{2/3}}{(1+\epsilon)^{8/3}} \big(B_1'(s_*) + B_2'(s_*)\big)^{5/3}
\le \frac{8 K_3}{3 \lambda^{6/5}} \left[
\frac{\pi^2}{2(1-\lambda)^2 s_*^2} + \frac{q}{\lambda s_*}
+ \frac{B_1'(s_*)}{\lambda \theta^{6/5} s_*} + \frac{B_2'(s_*)}{\lambda \theta^{3/5} s_*}
+ \frac{6 (A_1' L_Z)^{5/6} Z^{2/3}}{\lambda(\lambda-\theta) s_*^2}
+ \frac{5 \theta^{2/5} B_2'(s_*)}{2 \lambda(\lambda-\theta) s_*}
\right].
```

For any $`\varepsilon_1, \varepsilon_2 \in (0, 1)`$, superadditivity of $`t \mapsto t^{5/3}`$ and Young's inequality $`\frac{3}{5} U + \frac{2}{5} V \ge U^{3/5} V^{2/5}`$ give

```math
(B_1' + B_2')^{5/3}
\ge (1 - \varepsilon_1) (B_1')^{5/3} + (1 - \varepsilon_2) (B_2')^{5/3} + c_{\mathrm{Y}} B_1' (B_2')^{2/3},
\qquad c_{\mathrm{Y}} := \left(\frac{5}{3}\right)^{3/5} \left(\frac{5}{2}\right)^{2/5} \varepsilon_1^{3/5} \varepsilon_2^{2/5}.
```

At $`s_* > s_1' = (A_1' L_Z)^{5/6} Z^{-1/3}`$, we have $`s_*^{-1/5} < (A_1' L_Z)^{-1/6} Z^{1/15}`$, so the term $`K_3 B_1'(s_*)/s_*`$ reduces to the exact same monomial as $`(B_1')^{5/3} = (A_1')^{5/3} Z L_Z^{5/3} / s_*^2`$:

```math
\frac{K_3 B_1'(s_*)}{s_*} = C_3 A_1' Z^{14/15} L_Z^{11/6} s_*^{-11/5}
< C_3 (A_1')^{5/6} Z L_Z^{5/3} s_*^{-2}.
```

Likewise, for the cross terms $`K_3 B_2'(s_*)/s_*`$, using $`q/Z \le 1`$ gives

```math
\frac{K_3 B_2'(s_*) / s_*}{B_1'(s_*) B_2'(s_*)^{2/3}}
= \frac{(A_2')^{1/3} K_3^{6/5} q^{1/5}}{A_1' Z^{3/5} L_Z}
= \frac{(A_2')^{1/3} C_3^{6/5}}{A_1'} \left(\frac{q}{Z}\right)^{1/5}
\le \frac{(A_2')^{1/3} C_3^{6/5}}{A_1'}.
```

Hence the right-hand side is bounded by $`(B_1' + B_2')^{5/3}`$ whenever (writing $`P_\lambda := \frac{8}{3 \lambda^{6/5}}`$ and $`X := (A_1')^{5/6}`$):

```math
(1-\varepsilon_2) (A_2')^{5/3} \ge \frac{P_\lambda}{\lambda}, \qquad
A_1' \ge \frac{P_\lambda (A_2')^{1/3} C_3^{6/5}}{c_{\mathrm{Y}}} \left(\frac{1}{\lambda\theta^{3/5}} + \frac{5\theta^{2/5}}{2\lambda(\lambda-\theta)}\right),
```

```math
(1-\varepsilon_1) X^2 \ge P_\lambda C_3 \left(\frac{1}{\lambda\theta^{6/5}} + \frac{6}{\lambda(\lambda-\theta)}\right) X + \frac{P_\lambda C_3 \pi^2}{2(1-\lambda)^2 Z_{\min}^{2/3} L_{\min}^{5/6}}.
\tag{6.3}
```

All three inequalities are strictly certified in 50-digit `mpmath.iv` (`verify_all.py` Suite 6) with $`\lambda = \frac{24}{25}`$, $`\theta = \frac{33}{100}`$, $`\varepsilon_1 = \frac{3}{20}`$, $`\varepsilon_2 = \frac{2}{5}`$, $`A_2' = \frac{13}{5}`$, and $`A_1' = 213000`$ ($`Z_{\min}=1`$) or $`A_1' = 111000`$ ($`Z_{\min}=10^4`$). Letting $`\epsilon \downarrow 0`$ contradicts $`\Lambda > 1`$, proving Theorem 4(1). $`\square`$

---

### Proof of Theorem 4(2): Pass-2 Screened-Insertion Bound

Fix shell parameters $`a_{\mathrm{sh}} = \frac{8}{5}`$, $`a_{\mathrm{out}} = \frac{12}{5}`$ ($`\beta_N = \frac{1}{3}`$), $`\theta_s = \frac{7}{20}`$, $`c_I = \frac{11}{25}`$, and put

```math
r_0 := C_r \, Z^{22/69} q^{-15/23} L_Z^{215/483},
```

with $`(C_r, C_4) = (2805, 6380)`$ for $`Z_{\min} = 1`$ and $`(2060, 4685)`$ for $`Z_{\min} = 10^4`$ (noting $`C_4 \ge C_r / c_I`$ in exact rational arithmetic).

Apply the identical $`a_{\mathrm{out}}^{5/3}`$ stopping rule from Section 5 to obtain $`r = r_0 a_{\mathrm{out}}^{-j}`$ and $`Q = Q(a_{\mathrm{out}} r) \ge a_{\mathrm{out}}^{(5/3)j} q`$ with $`\mathbb{E}[N_{\mathrm{out}}(r)] \le M_{\mathrm{stop}} Q`$. Crucially, we require **no** assumption that $`r \ge s_1'`$: for **every** $`u > 0`$ (both $`u \le s_1'`$ and $`u > s_1'`$),

```math
\min\!\left(Z,\; \frac{A_1' Z^{3/5} L_Z}{u^{6/5}}\right)
= \min\!\left(Z,\; Z \left(\frac{s_1'}{u}\right)^{6/5}\right)
\le \frac{Z s_1'}{u}
= \frac{(A_1' L_Z)^{5/6} Z^{2/3}}{u}.
\tag{6.4}
```

Combining (6.4) at $`u = \theta_s r`$ with (6.2) bounds the $`B_1'`$-part of the core-screening bracket for every $`r > 0`$ by

```math
\min\big(Z, B_1'(\theta_s r)\big) + \frac{1}{(1-\theta_s) r} \int_0^{\theta_s r} \min\big(Z, B_1'(u)\big)\,du
\le K_{X1} \frac{Z^{2/3} L_Z^{5/6}}{r},
\qquad K_{X1} := (A_1')^{5/6} \left(\frac{1}{\theta_s} + \frac{6}{1-\theta_s}\right).
```

Similarly, putting $`A_{2,\mathrm{eff}}' := A_2' C_3^{3/5}`$, the $`B_2'`$-part is bounded by $`K_{X2} Z^{1/5} L_Z^{1/2} q^{3/5} r^{-3/5}`$, with $`K_{X2} := A_{2,\mathrm{eff}}' (\theta_s^{-3/5} + \frac{5}{2} \theta_s^{2/5} / (1-\theta_s))`$.

Now apply Hölder's inequality with $`(8/5, 8/3)`$ and the exact $`L^{8/5}`$ interpolation $`\|Y\|_{8/5} \le (\mathbb{E}[Y])^{2/5} \|Y\|_{8/3}^{3/5}`$ (verified via $`\mathbb{E}[Y^{8/5}] = \mathbb{E}[Y^{16/25} Y^{24/25}] \le (\mathbb{E}[Y])^{16/25} (\mathbb{E}[Y^{8/3}])^{9/25}`$ with conjugate exponents $`(\frac{25}{16}, \frac{25}{9})`$), together with $`(B_1'(r) + B_2'(r))^{3/5} \le B_1'(r)^{3/5} + B_2'(r)^{3/5}`$. Dividing by $`Q^{5/2} r^{1/2}`$ yields six removal terms with $`(d_Q, d_r)`$ ratios:

```math
\frac{d_r}{d_Q} \in \left\{\frac{161/50}{21/10} = \frac{23}{15},\; \frac{141/50}{21/10} = \frac{47}{35},\; \frac{143/50}{21/10} = \frac{143}{105},\; \frac{123/50}{21/10} = \frac{41}{35},\; \frac{3/2}{3/2} = 1,\; \frac{5/2}{3/2} = \frac{5}{3}\right\}.
```

Every ratio is at most $`\frac{5}{3}`$, so every term is maximized at $`j = 0`$ ($`Q = q`$, $`r = r_0`$). Exact rational exponent arithmetic (`verify_all.py` Suite 6) confirms that at $`r_0 = C_r Z^{22/69} q^{-15/23} L_Z^{215/483}`$ all six terms have nonpositive powers of $`Z`$, $`Z/q`$, and $`L_Z`$ (specifically: $`1`$ for $`T_{11}`$; $`(q/Z)^{39/115} L_Z^{-25/161}`$ for $`T_{12}`$; $`(q/Z)^{72/575} L_Z^{-45/322}`$ for $`T_{21}`$; $`(q/Z)^{267/575} L_Z^{-95/322}`$ for $`T_{22}`$; $`(q/Z)^{11/23} L_Z^{-215/322}`$ for $`T_q`$; and $`q^{3/23} Z^{-55/69} L_Z^{-1075/966} \le Z^{-2/3} L_Z^{-1075/966}`$ for $`T_{\mathrm{grad}}`$).

Using $`q/Z \le 1`$, $`Z \ge Z_{\min}`$, and $`L_Z \ge L_{\min}`$, 50-digit `mpmath.iv` certifies in Suite 6 that the sum of all six removal terms is strictly less than $`c_{\mathrm{gain}}`$, contradicting $`I \le c_I q / r_0`$. Hence

```math
E_Z(Z - q) - E_Z(Z - q + 1) > \frac{q^{38/23}}{C_4 \, Z^{22/69} (2 + \log Z)^{215/483}}.
```

Summing from $`q = 1`$ to $`k`$ using $`\sum_{q=1}^k q^{38/23} > \int_0^k x^{38/23}\,dx = \frac{23}{61} k^{61/23}`$ gives $`I_k(Z) > k/32`$ whenever

```math
k \ge \left(\frac{61 C_4}{23 \cdot 32}\right)^{23/38} Z^{11/57} (2 + \log Z)^{215/798},
```

with the prefactor certified $`< 44.50 < 44.6`$ ($`Z \ge 1`$) and $`< 36.91 < 37.0`$ ($`Z \ge 10^4`$). $`\square`$

---

## 7. Proof of Corollary 5 and Discussion of the Structural Obstruction

### 7.1 Proof of Corollary 5 (Unified Log-Free Bounds)

For any $`\delta > 0, \gamma > 0`$, the function $`h(t) = (2 + t)^\gamma e^{-\delta t}`$ on $`t \ge 0`$ satisfies $`h'(t) = e^{-\delta t}(2+t)^{\gamma-1}(\gamma - \delta(2+t))`$, so it has a unique critical point at $`t_{\mathrm{peak}} = \frac{\gamma}{\delta} - 2`$ and is strictly decreasing on $`[t_{\mathrm{peak}}, \infty)`$.

1. **Plate threshold $`k \ge 70 Z^{1/5}`$:** Split $`Z \ge 1`$ into three regimes (all certified in 50-digit `mpmath.iv` in `verify_all.py` Suite 7):
   - *$`1 \le Z \le 10^4`$:* If $`k \ge 70 Z^{1/5}`$, then $`(k+1)(2k+1) > 2 k^2 \ge 9800 Z^{2/5} \ge 12 Z^{2/3}`$ since $`Z^{4/15} \le 10000^{4/15} < 11.66 < \frac{9800}{12} \approx 816.7`$, so Theorem 1 ($`C_0 = 64`$) certifies $`I_k(Z) > k/32`$.
   - *$`10^4 \le Z \le e^{80.5}`$:* Theorem 3 ($`C_3 = 350`$) requires $`k \ge C_{k3} Z^{1/5} (2 + \log Z)^{1/2} \le C_{k3} \sqrt{82.5}\, Z^{1/5} < 68.74 Z^{1/5} < 70 Z^{1/5}`$.
   - *$`Z \ge e^{80.5}`$:* Theorem 4 ($`C_4 = 4685`$) has $`\delta = \frac{1}{5} - \frac{11}{57} = \frac{2}{285}`$ and $`\gamma = \frac{215}{798}`$, giving $`t_{\mathrm{peak}} = \frac{215/798}{2/285} - 2 \approx 36.39 < 80.5`$. Hence $`C_{k4} Z^{11/57 - 1/5} (2 + \log Z)^{215/798}`$ is strictly decreasing on $`[e^{80.5}, \infty)`$ and bounded above by its value at $`t = 80.5`$, certified $`< 68.89 < 70`$.

2. **First ionization energy $`I_1(Z) > (12000 \, Z^{1/3})^{-1}`$:** Split $`Z \ge 1`$ into three regimes (Suite 7):
   - *$`1 \le Z < 10^4`$:* Theorem 1 ($`C_0 = 64`$) gives $`I_1(Z) > \frac{1}{64 Z^{2/3}} > \frac{1}{64 \cdot 10^{4/3} Z^{1/3}} > \frac{1}{1379 \, Z^{1/3}} > \frac{1}{12000 \, Z^{1/3}}`$.
   - *$`10^4 \le Z \le e^{65.5}`$:* Theorem 3 ($`C_3 = 350`$) gives denominator $`\le 350 \cdot (67.5)^{5/6} Z^{1/3} < 11709 \, Z^{1/3} < 12000 \, Z^{1/3}`$.
   - *$`Z \ge e^{65.5}`$:* Theorem 4 ($`C_4 = 4685`$) has $`\delta_1 = \frac{1}{3} - \frac{22}{69} = \frac{1}{69}`$ and $`\gamma_1 = \frac{215}{483}`$, giving $`t_{1,\mathrm{peak}} = \frac{201}{7} \approx 28.71 < 65.5`$. On $`[e^{65.5}, \infty)`$ the denominator ratio is strictly decreasing and bounded by its value at $`t = 65.5`$, certified $`< 11824 < 12000`$. $`\square`$

### 7.2 Quantitative Comparison and Structural Obstruction to $`Z^0`$

Across all $`500{,}500`$ integer pairs $`1 \le k \le Z \le 1000`$, Theorem 1 alone raises the certified fraction from $`91.26\%`$ ($`456{,}757`$ pairs, proposer's `plate/shell.md`) to **$`98.02\%`$** ($`490{,}605`$ pairs, $`+33{,}848`$ newly certified pairs), including small-atom multi-electron transfers such as Be ($`Z=4, k=3,4`$), B ($`Z=5, k=3,4,5`$), C ($`Z=6, k=3..6`$), and Ne ($`Z=10, k=4..10`$). At larger $`Z`$, the minimum certified $`k`$ improves by factors growing arbitrarily large:

| $`Z`$ | Proposer (`shell.md`) | Theorem 1 | Theorem 3 | Theorem 4 | Best Certified $`k`$ | Improvement |
|---:|---:|---:|---:|---:|---:|---:|
| $`10^2`$ | 28 | **7** | 68 | 181 | **7** | **$`4.00\times`$** |
| $`10^4`$ | 130 | **25** | 160 | 419 | **25** | **$`5.20\times`$** |
| $`10^8`$ | 2,785 | **532** | 1,362 | 2,911 | **532** | **$`5.23\times`$** |
| $`10^{12}`$ | 60,000 | 11,457 | **10,347** | 19,030 | **10,347** | **$`5.80\times`$** |
| $`10^{18}`$ | 6,000,000 | 1,145,644 | **198,569** | 303,468 | **198,569** | **$`30.22\times`$** |
| $`10^{24}`$ | 600,000,000 | 114,564,393 | **3,612,980** | 4,702,338 | **3,612,980** | **$`166.07\times`$** |
| $`10^{36}`$ | $`6.00 \times 10^{12}`$ | $`1.15 \times 10^{12}`$ | $`1.11 \times 10^9`$ | **$`1.08 \times 10^9`$** | **$`1.08 \times 10^9`$** | **$`5546\times`$** |

**Structural Obstruction (Why $`Z^0`$ Requires Vector-Dipole / Local Screening).**
Inspecting our bootstrap exposes the exact physical barrier separating elementary global screening from $`Z`$-independent bounds ($`I_1(Z) \ge c > 0`$ or $`k \ge k_0`$). In Lemma 4.1(1), bounding $`\frac{1}{|x_i|} - \frac{1}{|x_i - x_j|}`$ by the scalar triangle inequality $`\frac{|x_j|}{r(r - R_c)}`$ incurs the core radial sum $`\sum_{|x_j| < R_c} |x_j| \sim \int_0^{Z^{-1/3}} Z\,du = Z^{2/3}`$, which is genuinely $`\Theta(Z^{2/3})`$ in a Thomas–Fermi core. If that core-dipole error were absent (leaving only the outer-electron $`N_{\mathrm{out}}^2 / r`$ term), our elementary IMS + insertion bootstrap would contract the $`Z`$-exponent geometrically to $`0`$ ($`\alpha_{n+1} \le \frac{4}{7}\alpha_n \to 0`$). Eliminating the $`Z^{2/3}`$ scalar dipole requires canceling the signed vector dipole $`x_i \cdot \sum_{|x_j| < R_c} x_j`$ via local Thomas–Fermi comparison (as in [3, §4–§13]), which introduces local conditional states and large non-explicit constants.

---

## 8. Independent Machine Verification

Running `python3 -I verify_all.py` (using only Python 3, SymPy, and 50-digit outward-rounded `mpmath.iv`) executes 8 independent verification suites in ~2.2 seconds with exit code 0 (full transcript in `verification_output.txt`):
- **Suite 1:** Exact symbolic integration of all 9 shell integrals + 50-digit numerical quadrature cross-checks + exact symbolic verification of the $`c_0 = 2`$ and Pass-2 integral identities.
- **Suite 2:** Finite 6-mode Fock-space verification of the exact double-commutator identity (2.4), exchange nonnegativity, and sign-flip negative control, plus 500 randomized 3D checks of (4.1) and the layer-cake identity.
- **Suite 3:** 50-digit interval certification of all 5 tiers of Theorem 1 ($`C_0 = 64, 45, 36, 23, 14`$) with rigorous 1200-box enclosure of $`M_{\mathrm{pot}}(a)`$ and finite-step inductive blowup, plus a negative control verifying rejection of $`C_0 = 60`$ at $`Z \ge 1`$.
- **Suites 4–7:** 50-digit interval and exact `fractions.Fraction` certification of Theorems 2, 3, 4, and Corollary 5 (including exact rational exponent audits, $`a_{\mathrm{out}}^{5/3}`$ stopping monotonicity, global unimodality peaks, and crossover points).
- **Suite 8:** Direct integer comparison across all $`500{,}500`$ pairs $`1 \le k \le Z \le 1000`$ and asymptotic comparison up to $`Z = 10^{36}`$.

---

## References

1. I. Anapolitanos, M. Badalyan, and D. Hundertmark, *On the van der Waals interaction between a molecule and a half-infinite plate*, arXiv:2004.04771v2 (August 2022), Lemma 2.2, Eqs. (2.26)–(2.31), and §3.1.
2. I. Anapolitanos and M. Hofacker, *Energy and Radius Estimates for Molecules*, arXiv:2611.20206v1 (November 2026), Theorem 1.10 and Remark 1.11.
3. OpenAI, *Uniform excess charge for Coulomb molecules and the outer radius of neutral atoms*, `openai/math` commit `adc7f1241b42e322a6451854ab7e4b4c146bf78a` (September 24, 2026), Corollary 1.3 and §§3–4, 12–14.
4. OpenAI, *Generalized ionization energies for full Coulomb atoms*, `openai/math` commit `adc7f1241b42e322a6451854ab7e4b4c146bf78a` (September 24, 2026), Theorem 1.1.
5. P. T. Nam, *The ionization problem in quantum mechanics*, arXiv:2206.15393v1 (June 2022), Theorem 1 (Zhislin's theorem).
6. Proposer materials for PC-90205 (Issue #2155): `DelicateNorman/pc-open-questions-20261216`, directory `plate/` at commit `c0044078ac9431065999ba7b8808adfa92847d2b`.
