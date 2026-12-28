# PC-003942 (`PC-3942`): Strong-Coupling Deconfining and Large-Splitting Limit in LWGC-Violating Heterotic Orbifolds

## Executive Verdict

**No.** In the six-dimensional $E_8 \times E_8$ heterotic $T^4/\mathbb{Z}_3$ orbifold of Reece and Rudelius Sec. 4 (`arXiv:2603.04494`) with twist $\theta: (z_1, z_2) \mapsto (e^{2\pi i/3} z_1, e^{-2\pi i/3} z_2)$, standard-embedding gauge shift $\vec{e}_0 = \frac{1}{3}(1,-1,0,0,0,0,0,0)$ in the first $E_8$, and discrete Wilson line $\vec{e}_1 = \frac{1}{3}(0,0,1,1,2,0,0,0)$ on both cycles of the first $T^2$:

1. **No path into strongly coupled moduli space** (preserving identifiable $G$-charge assignments for $G = SU(3) \times [(SU(6)\times U(1))/\mathbb{Z}_2]$) achieves $m_{\mathrm{split}}/M_6 \to \infty$ (with or without $T_{\mathrm{flux}} \to 0$ in 6D Planck units). In fact, **$m_{\mathrm{split}}/M_6 = 0$ identically** at every regular point of the unbroken-$G$ moduli space $\mathcal{M}_{G\text{-unbroken}}$—at weak, moderate, and strong coupling alike.
2. **Deconfinement of the fractional $G/K$ monopoles and realization of the global gauge group $G/K$ ($K \cong \mathbb{Z}_3$) are strictly forbidden** by five interlocking, non-perturbative obstructions:
   - **Exact 6D massless chiral matter in $\Gamma \setminus \Gamma_{\mathrm{ext}}$ (Theorem 1):** The complete massless spectrum has $V = 292$, $T = 1$, and $H = 536$ ($H - V = 244$), containing **324 strictly massless full hypermultiplets** (162 from the three $k=1$ twisted fixed points and 162 from the three $k=2$ twisted fixed points) transforming in $K$-charged representations lying in $\Gamma \setminus \Gamma_{\mathrm{ext}}$. By 6D $\mathcal{N}=(1,0)$ chirality (no right-handed Weyl partners outside the $K$-neutral adjoint, no vector-multiplet scalars, and no gauge-invariant hypermultiplet superpotential), none of these 324 states can acquire a mass along any continuous path preserving 6D $\mathcal{N}=(1,0)$ supersymmetry and unbroken $G$. Since $m_{\mathrm{ext}}(w; \phi_6) > 0$ strictly everywhere on $\mathcal{M}_{G\text{-unbroken}}$, we have $m(w)^2 - m_{\mathrm{ext}}(w)^2 = -m_{\mathrm{ext}}(w)^2 < 0$ for all 90 distinct weights of these massless hypermultiplets, forcing $m_{\mathrm{split}} \equiv 0$.
   - **Exact $E=0$ breaking of $K \cong \mathbb{Z}_3$ and full massless generation of $\Gamma$ (Theorem 2):** The weights of the massless hypermultiplets alone generate the *entire* electric charge lattice $\Gamma$ ($[\Gamma : \mathrm{span}_{\mathbb{Z}}(\text{massless})] = 1$), and every one of the 90 distinct weights of the 324 massless $K$-charged hypermultiplets has exact fractional Dirac pairing $\vec{q}_{\mathrm{tw}} \cdot \vec{m} \in \{\frac{1}{3}, \frac{2}{3}\} \pmod 1$ with all 90 minimal ($\|\vec{m}\|^2 = 2$) confined monopoles $\vec{m} \in \tilde\Gamma_0 \setminus \tilde\Gamma$. Thus $K \cong \mathbb{Z}_3$ is explicitly broken at zero energy everywhere on $\mathcal{M}_{G\text{-unbroken}}$, preventing deconfinement into genuine $G/K$ monopoles. Moreover, every minimal LWGC-violating untwisted charge class ($(\mathbf{1},\mathbf{3},0)$, $(\mathbf{21},\mathbf{1},0)$, $(\mathbf{6},\mathbf{1},+3)$) sits at a zero-energy two- or three-particle threshold of massless hypermultiplets.
   - **Non-perturbative irreducible $\mathrm{tr}\, F_{SU(6)}^4$ gauge anomaly obstruction (Theorem 3):** Even non-perturbatively (and for *any* number of tensor multiplets $T \ge 0$, since irreducible $\mathrm{tr}\, F^4$ cannot be cancelled by any Green–Schwarz counterterm), the $SU(6)$ quartic anomaly decomposes as $B_{\mathrm{vec}} = 12$, $B_{\mathrm{hyp}}(\Gamma_{\mathrm{ext}}) = -6$, and $B_{\mathrm{hyp}}(\Gamma \setminus \Gamma_{\mathrm{ext}}) = +18$. Decoupling the $K$-charged sector $\Gamma \setminus \Gamma_{\mathrm{ext}}$ while retaining the $K$-neutral sector $\Gamma_{\mathrm{ext}}$ leaves an uncancellable irreducible anomaly $\Delta B_{SU(6)} = 12 - (-6) = +18 \neq 0$, forbidding an anomaly-free 6D global group $G/K$.
   - **Exhaustion of $\mathcal{M}_{G\text{-unbroken}}$ and finite-distance strong-coupling wall in $\mathcal{M}_{\mathrm{tensor}}$ (Theorem 4):** Exact spectrum enumeration shows there are **zero** gauge-singlet twisted hypermultiplets at all 9 $\mathbb{C}^2/\mathbb{Z}_3$ fixed points, so blowing up any orbifold singularity Higgses $G$. The entire unbroken-$G$ moduli space is strictly $\mathcal{M}_{G\text{-unbroken}} = \mathcal{M}_{\mathrm{tensor}} \times \mathcal{M}_{\mathrm{hyper}}^{\mathrm{untw}}$ ($\dim_{\mathbb{R}} = 1$ tensor modulus $\phi_6$ plus $2$ untwisted neutral torus hypermultiplets). Exact Green–Schwarz factorization in the $\mathbb{F}_{12}$ lattice $(C_0, f)$ yields $a = -2C_0 - 14f$, $b_{E_8^{(2)}} = C_0$, $b_{SU(6)} = b_{SU(3)} = C_\infty = C_0 + 12f$, and $b_{U(1)} = 18 C_\infty$, giving the 1-loop-exact gauge kinetic functions
     $$\frac{4\pi^2}{g_G(\phi_6)^2} = \sqrt{\pi}\, M_6^2\left(e^{-\phi_6} + 6 e^{+\phi_6}\right), \qquad \frac{4\pi^2}{g_{E_8^{(2)}}(\phi_6)^2} = \sqrt{\pi}\, M_6^2\left(e^{-\phi_6} - 6 e^{+\phi_6}\right).$$
     Consequently, $\mathcal{M}_{\mathrm{tensor}} = \{\phi_6 < \phi_0 = -\frac{1}{2}\ln 6\}$ terminates at **finite geodesic distance** at the Seiberg–Witten strong-coupling wall $g_6 = e^{\phi_0} = 1/\sqrt{6}$, where $1/g_{E_8^{(2)}}^2 \to 0$ and a non-critical minimal $E_8$ string becomes tensionless (with no $\mathbb{Z}_2$ reflection and no $T=0$ Higgs branch, discriminant $22 \neq 0$). Throughout $\phi_6 \le \phi_0$, the affected group $G$ remains a bounded-coupling spectator ($e^{-\phi_6} + 6 e^{\phi_6} \ge 2\sqrt{6}$), and the exact 6D Einstein–Maxwell–Dilaton extremal black-hole factor $\gamma_{\mathrm{eff}}(\phi_6)$ decreases smoothly from $1$ ($\phi_6 \to -\infty$) to $\gamma_{\mathrm{eff}}(\phi_0) = 0.7635410291\ldots > \frac{3}{4}$, keeping $m_{\mathrm{ext}}(w; \phi_6)^2 > 0$ everywhere.
   - **11D Hořava–Witten strong-10D-coupling limit and flux-tube scaling (Theorem 5):** The unique infinite-distance strong-10D-coupling path avoiding the warping collapse $V_4(L_{11})/V_4(0) = (1 - 6g_6^2)/(1 + 6g_6^2) \to 0$ is the 11D Hořava–Witten M-theory decompactification limit $g_{10} \to \infty$ with $v_{T^4} = g_{10}^2 / g_6^2 \ge 6 g_{10}^2 \to \infty$. A 10D codimension-2 Gukov–Witten 7-brane wrapped on $T^4/\mathbb{Z}_3$ produces a 6D codimension-2 **3-brane** flux tube (mass dimension $4$) whose tension on the $x^{11}=0$ M9-brane scales as $T_{\mathrm{flux}} = V_4(0) T_{\mathrm{GW}} \sim V_4(0) M_{11}^8$. Its dimensionless 6D tension vanishes as $T_{\mathrm{flux}}/M_6^4 \sim (1 + 6 g_6^2) g_{10}^{-2/3} \to 0$ (and reduced tension scale $T_{\mathrm{flux}}^{1/2}/M_6^2 \sim g_{10}^{-1/3} \to 0$), **solely as an artifact of decompactification**: $m_{\mathrm{split}}/M_6 = 0$ still holds identically, the flux-tube scale is **super-Planckian** relative to the physical UV/species scale $\Lambda_{\mathrm{sp}} = M_{11}$ ($T_{\mathrm{flux}}^{1/4}/M_{11} \sim g_{10}^{+1/6} g_6^{-1/2} \to \infty$), and for isotropic $T^4$ the massive $E_7/(SU(3)\times SU(6))$ $W$-bosons become light ($m_W \sim m_{\mathrm{KK},T^4} \sim g_{10}^{-1/2} M_6 \ll M_{11} \ll T_{\mathrm{flux}}^{1/4} \ll M_6$), restoring 10D $E_8$ rather than $G/K$. In anisotropic limits with $R_1$ fixed and $R_2 \to \infty$, $T^2_2 \times S^1/\mathbb{Z}_2$ decompactifies while even the untwisted winding mass $m_{\mathrm{wind}}/M_6$ stays $O(1)$ and $m_{\mathrm{split}} = 0$ persists.

All group-theoretic enumerations, Hermite normal form lattice indices, anomaly cancellations, Gram-matrix minors, and 6D extremal black-hole ODE solutions are independently verified in `verify_all.py` (outputs recorded in `verification_output.txt`).

---

## 1. Exact Orbifold Specification, Modular Invariance, and Unbroken Gauge Algebra

We follow the exact conventions of Reece and Rudelius Sec. 4 (`arXiv:2603.04494`) and Heidenreich–Reece–Rudelius Sec. 3.2 (`arXiv:1606.08437`). Compactify the 10D $E_8 \times E_8$ heterotic string on $T^4/\mathbb{Z}_3$, where each $T^2$ has complex structure $\tau = e^{2\pi i/3}$ and the $\mathbb{Z}_3$ orbifold action is
$$\theta: \quad z_1 \mapsto e^{2\pi i/3} z_1, \qquad z_2 \mapsto e^{-2\pi i/3} z_2, \qquad \Gamma_{16} \mapsto \Gamma_{16} + \vec{e}_0,$$
with spacetime twist vector $\vec{\phi} = \frac{1}{3}(1,-1,0,0)$ and gauge shift in the first $E_8$ (zero in the second $E_8$):
$$\vec{e}_0 = \frac{1}{3}(1,-1,0,0,0,0,0,0), \qquad \vec{e}_0^{(2)} = (0^8).$$
A discrete Wilson line of order $3$ is turned on along both cycles of the first torus $T^2_1$ (required by $\theta(\hat{e}_1) = \hat{e}_2$, $\theta(\hat{e}_2) = -\hat{e}_1 - \hat{e}_2$, forcing $W_1 = W_2 = \vec{e}_1$ with $3\vec{e}_1 \in \Gamma_8$):
$$\vec{e}_1 = \frac{1}{3}(0,0,1,1,2,0,0,0), \qquad \vec{e}_1^{(2)} = (0^8).$$

### 1.1 Modular Invariance
We have $\vec{\phi}^2 = \frac{2}{9}$, $\vec{e}_0^2 = \frac{2}{9}$ (standard embedding), $\vec{e}_1^2 = \frac{2}{3}$, $\vec{e}_0 \cdot \vec{e}_1 = 0$, and $3\vec{e}_1 = (0,0,1,1,2,0,0,0) \in \Gamma_8$ (all integers, sum $4 \in 2\mathbb{Z}$). The 9 fixed points of $T^4/\mathbb{Z}_3 = (T^2_1/\mathbb{Z}_3) \times (T^2_2/\mathbb{Z}_3)$ partition into three triples labeled by $k \in \{0, 1, 2\}$ (the three fixed points of $T^2_1/\mathbb{Z}_3$, each replicated 3 times across $T^2_2/\mathbb{Z}_3$), with local gauge shifts $\vec{V}_k = \vec{e}_0 + k \vec{e}_1$:
$$3(\vec{V}_0^2 - \vec{\phi}^2) = 0, \qquad 3(\vec{V}_1^2 - \vec{\phi}^2) = 3\left(\frac{8}{9} - \frac{2}{9}\right) = 2, \qquad 3(\vec{V}_2^2 - \vec{\phi}^2) = 3\left(\frac{26}{9} - \frac{2}{9}\right) = 8.$$
All three are even integers, satisfying the $\mathbb{Z}_3$ heterotic orbifold level-matching and modular invariance conditions identically.

### 1.2 Unbroken Gauge Group and Vector Multiplets
Of the $240$ roots of the first $E_8$, $126$ satisfy $\vec{q} \cdot \vec{e}_0 \in \mathbb{Z}$ (giving $\mathfrak{e}_7 \oplus \mathfrak{u}(1) \oplus \mathfrak{e}_8^{(2)}$, $V_0 = 133 + 1 + 248 = 382$ without the Wilson line). Imposing the Wilson-line masslessness condition $\vec{q} \cdot \vec{e}_1 \in \mathbb{Z}$ leaves $36$ roots, whose simple roots (Eq. (4.7) of `arXiv:2603.04494`) are
$$\begin{aligned}
\vec{\alpha}_1 &= \tfrac{1}{2}(1,1,-1,-1,1,-1,-1,1), & \vec{\alpha}_2 &= (0,0,0,0,0,0,1,-1), \\
\vec{\alpha}_3 &= (0,0,0,0,0,1,-1,0), & \vec{\alpha}_4 &= (0,0,0,0,0,0,1,1), \\
\vec{\alpha}_5 &= \tfrac{1}{2}(1,1,1,1,-1,-1,-1,-1), & \vec{\alpha}_6 &= (0,0,1,-1,0,0,0,0), \\
\vec{\alpha}_7 &= (0,0,0,1,1,0,0,0).
\end{aligned}$$
Direct inner products confirm $\{\vec{\alpha}_1,\dots,\vec{\alpha}_5\} \cong A_5 = \mathfrak{su}(6)$, $\{\vec{\alpha}_6,\vec{\alpha}_7\} \cong A_2 = \mathfrak{su}(3)$, and $\vec{\alpha}_i \cdot \vec{\alpha}_j = 0$ for $i \le 5 < j$. The orthogonal $U(1)$ charge generator matching the integer normalization of `arXiv:2603.04494` is
$$\vec{t}_{U(1)} = (3,-3,0,0,0,0,0,0), \qquad Q_{U(1)}(\vec{q}) = \vec{t}_{U(1)} \cdot \vec{q} = 3(q_1 - q_2), \qquad k_{U(1)} = \|\vec{t}_{U(1)}\|^2 = 18.$$
The second $E_8^{(2)}$ is completely unbroken, giving total vector multiplet count
$$V = \dim\mathfrak{su}(6) + \dim\mathfrak{su}(3) + 1 + \dim\mathfrak{e}_8 = 35 + 8 + 1 + 248 = 292,$$
with $T = 1$ tensor multiplet (containing the 6D dilaton $\phi_6$ and anti-self-dual 2-form) and $1$ gravity multiplet.

---

## 2. Theorem 1: Complete 6D Massless Hypermultiplet Spectrum and $m_{\mathrm{split}} \equiv 0$

### 2.1 Exact Enumeration of Untwisted and Twisted Massless Hypermultiplets

**Untwisted sector:**
- *Neutral moduli:* Under $(z_1, z_2) \mapsto (\omega z_1, \omega^{-1} z_2)$ ($\omega = e^{2\pi i/3}$), the $\mathbb{Z}_3$-invariant components of the internal metric $g_{ab}$ and Kalb–Ramond $B$-field are $(g_{1\bar 1}, g_{2\bar 2}, g_{12}, B_{1\bar 1}, B_{2\bar 2}, B_{12})$, comprising $4 + 4 = 8$ real scalars, i.e., **$2$ neutral hypermultiplets** $2 \times (\mathbf{1},\mathbf{1},0)$. No $\mathbb{Z}_3$-invariant 1-forms exist on $T^4/\mathbb{Z}_3$, so there are zero continuous Wilson-line moduli.
- *Charged untwisted matter:* Right-moving massless internal states have $\vec{r} = (1,0,0,0)$ or $(0,-1,0,0)$ ($\vec{r}\cdot\vec{\phi} = +\frac{1}{3}$), pairing with roots $\vec{q} \in \Gamma_8$ ($\vec{q}^2 = 2$) satisfying $\vec{q}\cdot\vec{e}_0 \equiv +\frac{1}{3} \pmod 1$ and $\vec{q}\cdot\vec{e}_1 \in \mathbb{Z}$ (together with CPT conjugates at $\vec{q}\cdot\vec{e}_0 \equiv -\frac{1}{3} \pmod 1$, forming one full hypermultiplet per $+\frac{1}{3}$ weight). Exhaustive enumeration over all 240 roots of $E_8$ yields exactly $21$ roots decomposing into
  $$1 \times (\mathbf{20}, \mathbf{1}, +3) \;\oplus\; 1 \times (\mathbf{1}, \mathbf{1}, -6), \qquad H_{\mathrm{untw}} = 2 + 20 + 1 = 23.$$

**Twisted sectors ($\theta$-twisted plus CPT-conjugate $\theta^2$-twisted):**
Each complex plane twisted by $\pm 1/3$ shifts the left-moving zero-point energy by $\frac{1}{2}\cdot\frac{1}{3}\cdot\frac{2}{3} = +\frac{1}{9}$, so $E_0^L = -1 + \frac{2}{9} = -\frac{7}{9}$ and massless left-moving states satisfy
$$\frac{1}{2}\vec{q}^2 + N_L = \frac{7}{9} \quad \Longleftrightarrow \quad \vec{q}^2 + 2 N_L = \frac{14}{9}, \qquad \vec{q} \in \Gamma_8 + \vec{V}_k.$$
On the right-moving side, $\vec{r} = \vec{r}_0 + \vec{\phi}$ ($\vec{r}_0$ in the $SO(8)$ vector/spinor lattice with odd entry sum) satisfies $\vec{r}^2 = \frac{5}{9}$, giving exactly $4$ states (2 real scalars + 2 chiral spinor components = 1 half-hypermultiplet from $\theta$, combined with $\theta^2$ into 1 full hypermultiplet), all carrying the identical phase $\vec{r}\cdot\vec{\phi} = -\frac{1}{9}$.
The fractional left-moving oscillators and their $\theta$-phases are:
- $N_L = 0$ ($\vec{q}^2 = \frac{14}{9}$): multiplicity $1$, oscillator phase $0$;
- $N_L = \frac{1}{3}$ ($\vec{q}^2 = \frac{8}{9}$): $2$ oscillators ($\tilde\alpha_{-1/3}^{z_1}, \tilde\alpha_{-1/3}^{\bar z_2}$), phase $\frac{2}{3} \pmod 1$;
- $N_L = \frac{2}{3}$ ($\vec{q}^2 = \frac{2}{9}$): $5$ oscillators ($3$ from $\mathrm{Sym}^2(\tilde\alpha_{-1/3})$ plus $2$ from $\tilde\alpha_{-2/3}^{\bar z_1}, \tilde\alpha_{-2/3}^{z_2}$), phase $\frac{1}{3} \pmod 1$.

Exhaustive enumeration of $\Gamma_8 + \vec{V}_k$ for $k = 0, 1, 2$ verifies that **every** state at $\vec{q}^2 \in \{\frac{14}{9}, \frac{8}{9}, \frac{2}{9}\}$ satisfies the exact orbifold projection condition
$$\vec{q}\cdot\vec{V}_k - \vec{r}\cdot\vec{\phi} - \frac{1}{2}(\vec{V}_k^2 - \vec{\phi}^2) \equiv \text{oscillator phase} \pmod 1$$
with multiplicity $3$ from the three fixed points of $T^2_2/\mathbb{Z}_3$. The resulting complete massless hypermultiplet spectrum is:

| Sector (fixed pts) | Mult. | Rep $(SU(6), SU(3), U(1))$ | $(n_6, n_3)$ | $(n_6 + n_3)\bmod 3$ | Lattice Membership | $\dim$ | $B_{SU(6)}$ |
|---|---|---|---|---|---|---|---|
| Untwisted | $2$ | $(\mathbf{1},\mathbf{1},0)$ | $(0,0)$ | $0$ | $\Gamma_{\mathrm{ext}}$ | $2$ | $0$ |
| Untwisted | $1$ | $(\mathbf{20},\mathbf{1},+3)$ | $(3,0)$ | $0$ | $\Gamma_{\mathrm{ext}}$ | $20$ | $-6$ |
| Untwisted | $1$ | $(\mathbf{1},\mathbf{1},-6)$ | $(0,0)$ | $0$ | $\Gamma_{\mathrm{ext}}$ | $1$ | $0$ |
| $k=0$ ($\times 3$) | $3$ | $(\mathbf{20},\mathbf{1},-1)$ | $(3,0)$ | $0$ | $\Gamma_{\mathrm{ext}}$ | $60$ | $-18$ |
| $k=0$ ($\times 3$) | $3$ | $(\mathbf{6},\overline{\mathbf{3}},-1)$ | $(1,2)$ | $0$ | $\Gamma_{\mathrm{ext}}$ | $54$ | $+9$ |
| $k=0$ ($\times 3$) | $3$ | $(\overline{\mathbf{6}},\mathbf{3},-1)$ | $(5,1)$ | $0$ | $\Gamma_{\mathrm{ext}}$ | $54$ | $+9$ |
| $k=0$ ($\times 3$) | $6$ | $(\mathbf{1},\mathbf{1},-4)$ | $(0,0)$ | $0$ | $\Gamma_{\mathrm{ext}}$ | $6$ | $0$ |
| $k=0$ ($\times 3$) | $15$ | $(\mathbf{1},\mathbf{1},+2)$ | $(0,0)$ | $0$ | $\Gamma_{\mathrm{ext}}$ | $15$ | $0$ |
| $k=1$ ($\times 3$) | $3$ | $(\mathbf{6},\mathbf{3},-1)$ | $(1,1)$ | $2$ | $\Gamma \setminus \Gamma_{\mathrm{ext}}$ | $54$ | $+9$ |
| $k=1$ ($\times 3$) | $3$ | $(\mathbf{15},\mathbf{1},+2)$ | $(2,0)$ | $2$ | $\Gamma \setminus \Gamma_{\mathrm{ext}}$ | $45$ | $-6$ |
| $k=1$ ($\times 3$) | $3$ | $(\mathbf{1},\overline{\mathbf{3}},-4)$ | $(0,2)$ | $2$ | $\Gamma \setminus \Gamma_{\mathrm{ext}}$ | $9$ | $0$ |
| $k=1$ ($\times 3$) | $6$ | $(\overline{\mathbf{6}},\mathbf{1},-1)$ | $(5,0)$ | $2$ | $\Gamma \setminus \Gamma_{\mathrm{ext}}$ | $36$ | $+6$ |
| $k=1$ ($\times 3$) | $6$ | $(\mathbf{1},\overline{\mathbf{3}},+2)$ | $(0,2)$ | $2$ | $\Gamma \setminus \Gamma_{\mathrm{ext}}$ | $18$ | $0$ |
| $k=2$ ($\times 3$) | $3$ | $(\overline{\mathbf{6}},\overline{\mathbf{3}},-1)$ | $(5,2)$ | $1$ | $\Gamma \setminus \Gamma_{\mathrm{ext}}$ | $54$ | $+9$ |
| $k=2$ ($\times 3$) | $3$ | $(\overline{\mathbf{15}},\mathbf{1},+2)$ | $(4,0)$ | $1$ | $\Gamma \setminus \Gamma_{\mathrm{ext}}$ | $45$ | $-6$ |
| $k=2$ ($\times 3$) | $3$ | $(\mathbf{1},\mathbf{3},-4)$ | $(0,1)$ | $1$ | $\Gamma \setminus \Gamma_{\mathrm{ext}}$ | $9$ | $0$ |
| $k=2$ ($\times 3$) | $6$ | $(\mathbf{6},\mathbf{1},-1)$ | $(1,0)$ | $1$ | $\Gamma \setminus \Gamma_{\mathrm{ext}}$ | $36$ | $+6$ |
| $k=2$ ($\times 3$) | $6$ | $(\mathbf{1},\mathbf{3},+2)$ | $(0,1)$ | $1$ | $\Gamma \setminus \Gamma_{\mathrm{ext}}$ | $18$ | $0$ |

**Gravitational anomaly check:**
$$H_{\mathrm{in}}(\Gamma_{\mathrm{ext}}) = 212, \qquad H_{\mathrm{out}}(\Gamma \setminus \Gamma_{\mathrm{ext}}) = 324, \qquad H = 536, \qquad H - V = 536 - 292 = 244 = 273 - 29T \;\; (T = 1).$$
(Without the Wilson line, all 9 fixed points replicate $k=0$, giving $H_0 = 2 + 57 + 9 \times 63 = 626$ and $H_0 - V_0 = 626 - 382 = 244$.)

### 2.2 Non-Perturbative Masslessness Protection and Proof that $m_{\mathrm{split}} \equiv 0$

**Theorem 1.** *Along every continuous path in the 6D $\mathcal{N}=(1,0)$ moduli space that preserves 6D Poincaré invariance, $\mathcal{N}=(1,0)$ supersymmetry, and unbroken gauge group $G$, all 324 $K$-charged twisted hypermultiplets remain strictly massless ($m(w) = 0$), while $m_{\mathrm{ext}}(w; \phi_6) > 0$. Consequently,*
$$m_{\mathrm{split}}^2 \equiv \max\!\left(0,\;\inf_{w \in \Gamma \setminus \Gamma_{\mathrm{ext}}}\left[m(w)^2 - m_{\mathrm{ext}}(w)^2\right]\right) = 0 \qquad \text{identically.}$$

*Proof.* In 6D $\mathcal{N}=(1,0)$ supergravity:
1. All hypermultiplet fermions have the same 6D Weyl chirality (say $\mathbf{2}_-$ of $\mathrm{Spin}(1,5)$), whereas the only opposite-chirality fermions ($\mathbf{2}_+$) are the gravitino, tensorino (both $G$-singlets), and gauginos (transforming strictly in the adjoint representation of $G$, which is $K$-neutral and lies in $\Gamma_{\mathrm{ext}}$).
2. In $D = 6 = 4k+2$, charge conjugation preserves chirality, so a 6D Lorentz-invariant Dirac mass term necessarily pairs a $\mathbf{2}_-$ Weyl fermion in representation $R$ with a $\mathbf{2}_+$ Weyl fermion in the *same* representation $R$. Since zero $\mathbf{2}_+$ fermions exist in any $K$-charged representation $R \subset \Gamma \setminus \Gamma_{\mathrm{ext}}$, no mass term can be generated for any of the 324 $K$-charged hypermultiplets without breaking $G$ (Higgsing) or violating 6D $\mathcal{N}=(1,0)$ invariance. Equivalently, 6D $\mathcal{N}=(1,0)$ vector multiplets contain no scalars and hypermultiplets admit no gauge-invariant superpotential mass terms.
3. By Theorem 4 below, the gauge coupling $g_G(\phi_6)$ is finite and nonzero at every regular point of $\mathcal{M}_{G\text{-unbroken}}$, and the exact 6D extremal black-hole mass satisfies $m_{\mathrm{ext}}(w; \phi_6)^2 > 0$ for every nonzero $w \in \Gamma \setminus \Gamma_{\mathrm{ext}}$ (reaching its maximum $5.9545\, M_6^2 |w|^2$ at the strong-coupling wall $\phi_0 = -\frac{1}{2}\ln 6$). Evaluating at any of the 90 distinct weights $w$ of the 324 massless $K$-charged hypermultiplets yields $m(w)^2 - m_{\mathrm{ext}}(w)^2 = -m_{\mathrm{ext}}(w)^2 < 0$, so $m_{\mathrm{split}} \equiv 0$. $\square$

---

## 3. Theorem 2: Exact Lattice Structure, Massless Generation of $\Gamma$, and Fractional Dirac Pairings

The electric charge lattice with Wilson line is $\Gamma = \Gamma_8 + \mathbb{Z}\vec{e}_0 + \mathbb{Z}\vec{e}_1$, while the superextremal sublattice $\Gamma_{\mathrm{ext}}$ (equal to the electric charge lattice $\Gamma_0$ of the $(E_7 \times U(1))/\mathbb{Z}_2$ theory without Wilson line) is $\Gamma_{\mathrm{ext}} = \Gamma_0 = \Gamma_8 + \mathbb{Z}\vec{e}_0$. Because $\Gamma_8$ is self-dual, the dual (confined) magnetic lattice is
$$\tilde\Gamma_0 = \{\vec{m} \in \Gamma_8 : \vec{m} \cdot \vec{e}_0 \in \mathbb{Z}\}, \qquad \tilde\Gamma = \{\vec{m} \in \Gamma_8 : \vec{m} \cdot \vec{e}_0 \in \mathbb{Z},\; \vec{m} \cdot \vec{e}_1 \in \mathbb{Z}\}.$$
The element $\vec{z}_K = (0,0,1,0,0,0,0,1) \in \tilde\Gamma_0 \setminus \tilde\Gamma$ satisfies $\vec{z}_K \cdot \vec{\alpha}_i \in \mathbb{Z}$ for all $i=1,\dots,7$, $\vec{z}_K \cdot \vec{e}_0 = 0$, and $\vec{z}_K \cdot \vec{e}_1 = \frac{1}{3}$. On the fundamental weights $\vec{w}^1 = \frac{1}{6}(3,3,-2,-2,2,0,0,0)$ of $SU(6)$ and $\vec{w}^6 = \frac{1}{3}(0,0,2,-1,1,0,0,0)$ of $SU(3)$ (with antifundamental $\vec{w}^7 = \vec{e}_1$), we have $\vec{z}_K \cdot \vec{w}^1 \equiv \frac{2}{3} \pmod 1$ and $\vec{z}_K \cdot \vec{w}^6 \equiv \frac{2}{3} \pmod 1$, giving the exact $K \cong \mathbb{Z}_3$ character
$$\chi_K(\vec{w}) \equiv 3(\vec{z}_K \cdot \vec{w}) \equiv -(n_6(\vec{w}) + n_3(\vec{w})) \pmod 3, \qquad \vec{w} \in \Gamma_{\mathrm{ext}} \iff n_6(\vec{w}) + n_3(\vec{w}) \equiv 0 \pmod 3.$$
*(Remark on a minor sign typo in `arXiv:2603.04494` Sec. 4.4: the untwisted vector $(1,1,-2,0^5) \in \Gamma_8$ equals $2\vec{w}^1 - 2\vec{w}^6$ rather than $2\vec{w}^1 + 2\vec{w}^6 = (1,1,\frac{2}{3},-\frac{4}{3},\frac{4}{3},0^3) \notin \Gamma_{\mathrm{ext}}$, while $2\vec{w}^1 + \vec{w}^6 = (1,1,0,-1,1,0^3) \in \Gamma_8$ has $n_6 + n_3 = 2 + 1 \equiv 0 \pmod 3$, confirming the paper's stated selection rule $n_6 + n_3 \equiv 0 \pmod 3$.)*

**Theorem 2.** *In the $T^4/\mathbb{Z}_3$ orbifold with Wilson line $\vec{e}_1$:*
1. *Exact integer Hermite normal form covolumes in $6\mathbb{Z}^8$ give $\mathrm{covol}(\Gamma_8) = 6^8$, $[\Gamma_0 : \Gamma_8] = 3$, $[\Gamma : \Gamma_0] = 3$, and $[\Gamma : \mathrm{span}_{\mathbb{Z}}(\text{massless hyper weights})] = 1$. Thus the massless hypermultiplets alone generate the full electric charge lattice $\Gamma$, fixing the IR global gauge group to $G$ (never $G/K$) everywhere on $\mathcal{M}_{G\text{-unbroken}}$.*
2. *Every one of the 90 distinct weights $\vec{q}_{\mathrm{tw}}$ in the $k=1,2$ massless twisted sectors has exact fractional Dirac pairing $\vec{q}_{\mathrm{tw}} \cdot \vec{m} \in \{\frac{1}{3}, \frac{2}{3}\} \pmod 1$ with every one of the 90 minimal ($\|\vec{m}\|^2 = 2$) confined fractional monopoles $\vec{m} \in \tilde\Gamma_0 \setminus \tilde\Gamma$.*
3. *Every minimal LWGC-violating untwisted representation (which requires nonzero winding as a single particle) is realized at zero energy as a multi-particle state of massless hypermultiplets:*
   $$(\mathbf{1},\mathbf{3},0) \subset (\mathbf{1},\mathbf{3},+2)_{k=2} \otimes \overline{(\mathbf{1},\mathbf{1},+2)}_{k=0}, \qquad (\mathbf{6},\mathbf{1},+3) \subset (\mathbf{6},\mathbf{1},-1)_{k=2} \otimes \overline{(\mathbf{1},\mathbf{1},-4)}_{k=0},$$
   $$(\mathbf{21},\mathbf{1},0) \subset \mathrm{Sym}^2\!\left[(\mathbf{6},\mathbf{1},-1)_{k=2}\right] \otimes (\mathbf{1},\mathbf{1},+2)_{k=0}.$$

Because dynamical $K$-charged states remain strictly massless and carry nontrivial Aharonov–Bohm phases $e^{\pm 2\pi i/3}$ around every fractional monopole $\vec{m} \in \tilde\Gamma_0 \setminus \tilde\Gamma$, the $K \cong \mathbb{Z}_3$ electric 1-form symmetry is explicitly broken at $E = 0$, and fractional monopoles cannot deconfine into genuine $G/K$ monopoles anywhere on $\mathcal{M}_{G\text{-unbroken}}$.

---

## 4. Theorem 3: Non-Perturbative Irreducible $\mathrm{tr}\, F_{SU(6)}^4$ Anomaly Obstruction

In any 6D $\mathcal{N}=(1,0)$ supergravity theory with *arbitrary* number of tensor multiplets $T \ge 0$ (`arXiv:1008.1062`), the Green–Schwarz counterterm cancels only reducible 8-forms $\frac{1}{2}\Omega_{\alpha\beta} X_4^\alpha X_4^\beta$. Hence the irreducible quartic gauge anomaly $\mathrm{tr}_{\mathbf{6}} F_{SU(6)}^4$ must vanish identically:
$$B_{\mathrm{adj}}(SU(6)) - \sum_R n_R\, B_R(SU(6)) = 0.$$
Directly from the $SU(6)$ weight systems (verified in `verify_all.py`):
$$B_{\mathrm{adj}} = +12, \qquad B_{\mathbf{6}} = B_{\overline{\mathbf{6}}} = +1, \qquad B_{\mathbf{15}} = B_{\overline{\mathbf{15}}} = -2, \qquad B_{\mathbf{20}} = -6.$$
Splitting the massless hypermultiplets of Table 2.1 by $K$-charge gives:
- **$K$-neutral sector ($\Gamma_{\mathrm{ext}}$):** $4 \times (\mathbf{20},\mathbf{1})$ gives $4(-6) = -24$; $3 \times (\mathbf{6},\overline{\mathbf{3}}) + 3 \times (\overline{\mathbf{6}},\mathbf{3})$ gives $18(+1) = +18$. Subtotal:
  $$B_{\mathrm{hyp}}(\Gamma_{\mathrm{ext}}) = -24 + 18 = -6.$$
- **$K$-charged sector ($\Gamma \setminus \Gamma_{\mathrm{ext}}$):** $3 \times (\mathbf{6},\mathbf{3}) + 3 \times (\overline{\mathbf{6}},\overline{\mathbf{3}})$ gives $18(+1) = +18$; $3 \times (\mathbf{15},\mathbf{1}) + 3 \times (\overline{\mathbf{15}},\mathbf{1})$ gives $6(-2) = -12$; $6 \times (\overline{\mathbf{6}},\mathbf{1}) + 6 \times (\mathbf{6},\mathbf{1})$ gives $12(+1) = +12$. Subtotal:
  $$B_{\mathrm{hyp}}(\Gamma \setminus \Gamma_{\mathrm{ext}}) = +18 - 12 + 12 = +18.$$
Total anomaly: $B_{\mathrm{vec}} - (B_{\mathrm{hyp}}(\Gamma_{\mathrm{ext}}) + B_{\mathrm{hyp}}(\Gamma \setminus \Gamma_{\mathrm{ext}})) = 12 - (-6 + 18) = 0$.

**Theorem 3.** *Decoupling the $K$-charged sector $\Gamma \setminus \Gamma_{\mathrm{ext}}$ while keeping $G$ unbroken and retaining the $K$-neutral massless spectrum $\Gamma_{\mathrm{ext}}$ leaves an uncancellable irreducible 6D quartic gauge anomaly*
$$\Delta B_{SU(6)} = B_{\mathrm{vec}} - B_{\mathrm{hyp}}(\Gamma_{\mathrm{ext}}) = 12 - (-6) = +18 \neq 0.$$
*No Green–Schwarz mechanism (for any $T \ge 0$) and no smooth strong-coupling renormalization can cancel $\Delta B_{SU(6)}$; hence no anomaly-free 6D phase realizing $G/K$ can arise by decoupling $\Gamma \setminus \Gamma_{\mathrm{ext}}$.*

Similarly, the mixed cubic anomalies vanish identically across the full spectrum: $\sum_R n_R Q_R E_R(SU(6)) = 0$ and $\sum_R n_R Q_R E_R(SU(3)) = 0$.

---

## 5. Theorem 4: Exhaustion of $\mathcal{M}_{G\text{-unbroken}}$, Exact Green–Schwarz Factorization on $\mathbb{F}_{12}$, Finite-Distance Strong-Coupling Wall, and Exact 6D Extremal Black Holes

### 5.1 Complete Characterization of the Unbroken-$G$ Moduli Space
Inspecting Table 2.1 reveals a striking structural property: **every single massless hypermultiplet in all 9 twisted sectors ($k = 0, 1, 2$) is charged under $G = SU(3) \times [(SU(6)\times U(1))/\mathbb{Z}_2]$** (zero gauge-singlet twisted hypermultiplets). In particular:
- Blowing up any of the three $k=0$ fixed points requires giving a VEV to $(\mathbf{1},\mathbf{1},+2)$ or $(\mathbf{1},\mathbf{1},-4)$, which spontaneously Higgses $U(1)$.
- Blowing up any of the six $k=1,2$ fixed points requires giving VEVs to $SU(3)/SU(6)/U(1)$-charged hypermultiplets, which Higgses the nonabelian factors.
- The second $E_8^{(2)}$ carries zero charged hypermultiplets ($n_2 = 0$).

Therefore, the **entire** continuous moduli space preserving unbroken $G$ is strictly
$$\mathcal{M}_{G\text{-unbroken}} = \underbrace{\mathcal{M}_{\mathrm{tensor}}}_{\dim_{\mathbb{R}} = 1 \;\; (\phi_6)} \;\times\; \underbrace{\mathcal{M}_{\mathrm{hyper}}^{\mathrm{untw}}}_{\dim_{\mathbb{H}} = 2 \;\; (g_{1\bar 1}, g_{2\bar 2}, g_{12}, B_{1\bar 1}, B_{2\bar 2}, B_{12})}.$$
There are no hidden blow-up, bundle, or Wilson-line moduli keeping $G$ unbroken.

### 5.2 Exact Green–Schwarz Anomaly Vectors and F-Theory Dual on $\mathbb{F}_{12}$
Using the 6D $\mathcal{N}=(1,0)$ anomaly equations (`arXiv:1008.1062`), with $a\cdot a = 9 - T = 8$, $-a\cdot b_i = \frac{1}{6}(\sum_R n_R A_R - A_{\mathrm{adj}})$, $b_i\cdot b_i = \frac{1}{3}(\sum_R n_R C_R - C_{\mathrm{adj}})$, $b_i \cdot b_j = \sum_{R,S} n_{R,S} A_R A_S$ ($i\neq j$), and the exact trace coefficients verified in `verify_all.py`, the $5\times 5$ anomaly Gram matrix for $(a, b_{SU(6)}, b_{SU(3)}, b_{U(1)}, b_{E_8^{(2)}})$ is:
$$G_{\mathrm{anom}} = \begin{pmatrix}
8 & -14 & -14 & -252 & 10 \\
-14 & 12 & 12 & 216 & 0 \\
-14 & 12 & 12 & 216 & 0 \\
-252 & 216 & 216 & 3888 & 0 \\
10 & 0 & 0 & 0 & -12
\end{pmatrix}.$$
All $\binom{5}{3}^2 = 100$ $3\times 3$ minors of $G_{\mathrm{anom}}$ vanish identically, confirming exact rank-2 $\mathrm{SO}(1,1)$ Green–Schwarz factorization. In the Hirzebruch surface $\mathbb{F}_{12}$ basis $(C_0, f)$ with intersection matrix $\Omega = \begin{pmatrix} -12 & 1 \\ 1 & 0 \end{pmatrix}$ and positive section $C_\infty = C_0 + 12f$ ($C_\infty^2 = +12$, $C_\infty \cdot C_0 = 0$), the exact anomaly vectors are:
$$a = K_{\mathbb{F}_{12}} = -2C_0 - 14f, \qquad b_{E_8^{(2)}} = C_0, \qquad b_{SU(6)} = b_{SU(3)} = C_\infty, \qquad b_{U(1)} = 18\, C_\infty.$$
This matches the F-theory dual on an elliptically fibered Calabi–Yau 3-fold over $\mathbb{F}_{12}$ (`hep-th/9602114`): $E_8^{(2)}$ sits on the $(-12)$-curve $C_0$ ($n_2 = 0$), while $SU(6)$ and $SU(3)$ sit on smooth rational curves $D_1, D_2 \in |C_\infty|$ intersecting at $D_1 \cdot D_2 = C_\infty^2 = 12$ points (matching the exact $3+3+3+3 = 12$ bifundamentals in Table 2.1), with Shioda height pairing $b_{U(1)} = 18 C_\infty$ and trivial $\mathbb{Z}_3$ Mordell–Weil torsion.

### 5.3 Exact 1-Loop Gauge Couplings and Finite-Distance Strong-Coupling Wall
Passing to the unimodular hyperbolic basis $(f, h)$ with $h = C_0 + 6f$ ($f^2 = h^2 = 0$, $f \cdot h = 1$), we have $C_0 = h - 6f$ and $C_\infty = h + 6f$. Parameterizing the unit Kähler/tensor vector $j \cdot j = 1$ by the 6D heterotic dilaton $g_6 = e^{\phi_6} \equiv (T_f / T_h)^{1/2} = (2\pi)^2 \alpha' g_{10} / \sqrt{V_{K3}}$,
$$j = \frac{1}{\sqrt{2}}\left(e^{-\phi_6} f + e^{+\phi_6} h\right),$$
the BPS tensions of the fundamental heterotic string ($f$) and wrapped NS5-brane ($h$) satisfy $T_f = \sqrt{\pi}\, M_6^2 e^{\phi_6}$, $T_h = \sqrt{\pi}\, M_6^2 e^{-\phi_6}$, and $T_f T_h = \pi M_6^4 = \pi/\kappa_6^2$ (exact 6D Dirac quantization). The 1-loop-exact 6D $\mathcal{N}=(1,0)$ gauge kinetic terms (`hep-th/9603003` Eq. (3.4)) are:
$$\frac{4\pi^2}{g_{SU(6)}(\phi_6)^2} = \frac{4\pi^2}{g_{SU(3)}(\phi_6)^2} = \frac{4\pi^2}{18\, g_{U(1)}(\phi_6)^2} = \sqrt{\pi}\, M_6^2 \left(e^{-\phi_6} + 6 e^{+\phi_6}\right),$$
$$\frac{4\pi^2}{g_{E_8^{(2)}}(\phi_6)^2} = \sqrt{\pi}\, M_6^2 \left(e^{-\phi_6} - 6 e^{+\phi_6}\right).$$
Consequently:
1. The Kähler cone $J \cdot f > 0$, $J \cdot C_0 > 0$ is the half-line $\phi_6 \in (-\infty, \phi_0)$ with
   $$\phi_0 = -\frac{1}{2}\ln 6 \approx -0.8958797346, \qquad g_{6,\max} = e^{\phi_0} = \frac{1}{\sqrt{6}} \approx 0.4082482905.$$
2. **Only** $\phi_6 \to -\infty$ lies at infinite geodesic distance (the unique emergent heterotic string limit on $\mathbb{F}_{12}$; `arXiv:1808.05958`, `arXiv:1910.01135`). The strong-coupling boundary $\phi_6 \to \phi_0$ lies at **finite geodesic distance** ($ds^2_{\mathcal{M}_{\mathrm{tensor}}} = d\phi_6^2$), where $1/g_{E_8^{(2)}}^2 \to 0$ and the minimal $E_8$ non-critical string (D3 wrapped on $C_0$) becomes tensionless.
3. By Seiberg–Witten Sec. 5 (`hep-th/9603003`), no continuation past $\phi_0$ exists within $T = 1$: a $\mathbb{Z}_2$ reflection requires $\phi_0 = 0$ ($n_1 \in \{12, 14\}$), and a $T = 0$ Higgs branch requires the restricted anomaly polynomial $\frac{9}{8}(\mathrm{tr} R^2)^2 - \frac{n_1-10}{2}\mathrm{tr} R^2 A_1 + \frac{n_1-12}{2} A_1^2$ to be a perfect square; for $n_1 = 24$, its discriminant is $7^2 - 4(\frac{9}{8})(6) = 49 - 27 = 22 \neq 0$. Moreover, small-instanton transitions into $T > 1$ phases pass through a singular 6D SCFT, changing $T$ and the chiral spectrum (destroying smooth charge identifiability), and still cannot overcome Theorem 3.
4. Throughout $\phi_6 \in (-\infty, \phi_0]$, the affected gauge group $G$ is a **spectator** whose coupling stays strictly bounded: $e^{-\phi_6} + 6 e^{\phi_6} \ge 2\sqrt{6} \approx 4.898979$ (attaining its global minimum precisely at $\phi_6 = \phi_0$).

### 5.4 Exact 6D Extremal Black-Hole Mass Across the Entire Kähler Cone
In 6D Einstein frame, the bosonic action for gravity, $\phi_6$, and a Cartan gauge field of $G$ is
$$S_6 = \int d^6 x \sqrt{-g} \left[ \frac{M_6^4}{2}\left(R - (\partial\phi_6)^2\right) - \frac{1}{4 g_G(\phi_6)^2} F_{\mu\nu}^2 \right], \qquad g_G(\phi_6)^{-2} = \frac{M_6^2}{4\pi^{3/2}} f(\phi_6), \qquad f(\phi_6) = e^{-\phi_6} + 6 e^{+\phi_6}.$$
For static, spherically symmetric, extremal ($T_H = 0$) 6D black holes with metric $ds^2 = -e^{2U(\tau)} dt^2 + e^{-\frac{2}{3}U(\tau)}(dr^2 + r^2 d\Omega_4^2)$ and $\tau = \frac{1}{3 r^3} \in (0, \infty)$, the reduced equations of motion and zero-energy constraint are
$$\frac{4}{3}(U')^2 + (\phi_6')^2 = \frac{e^{2U} Q^2}{f(\phi_6)}, \qquad \frac{4}{3} U'' = \frac{e^{2U} Q^2}{f(\phi_6)}, \qquad 2\phi_6'' = -\frac{e^{2U} Q^2 f'(\phi_6)}{f(\phi_6)^2}.$$
Setting $y(\phi_6) = \phi_6' / (e^U Q / \sqrt{f})$ and $x = U' / (e^U Q / \sqrt{f}) = -\frac{\sqrt{3}}{2}\sqrt{1 - y^2}$ yields the exact autonomous first-order ODE:
$$\frac{dy}{d\phi_6} = -\frac{1}{2}\tanh(\phi_6 - \phi_0)\,\frac{1 - y^2}{y} + \frac{\sqrt{3}}{2}\sqrt{1 - y^2}, \qquad \lim_{\phi_6 \to -\infty} y(\phi_6) = -\frac{1}{2}.$$
The exact extremal black-hole mass per unit charge is
$$m_{\mathrm{ext}}(w; \phi_6)^2 = \frac{4\pi^{3/2}\, M_6^2\, |w|^2}{\gamma_{\mathrm{eff}}(\phi_6)\left(e^{-\phi_6} + 6 e^{+\phi_6}\right)}, \qquad \gamma_{\mathrm{eff}}(\phi_6) = \frac{3}{4\left(1 - y(\phi_6)^2\right)}.$$
At weak coupling ($\phi_6 \to -\infty$), $\gamma_{\mathrm{eff}} \to 1$ and $m_{\mathrm{ext}}(w)^2 \to 4\pi T_f |w|^2 = \frac{2}{\alpha'}|w|^2$, matching Reece and Rudelius Eq. (3.2) identically. Integrating up to the Seiberg–Witten wall $\phi_0 = -\frac{1}{2}\ln 6$ (independently cross-checked against the full 2nd-order $(U(\tau), \phi_6(\tau))$ ODE to Hamiltonian residual $< 3\times 10^{-13}$ in `verify_all.py`) shows that the true lowest-mass extremal black hole flows smoothly to weak coupling near the horizon (beating the constant-scalar RN branch $\gamma_{\mathrm{RN}} = \frac{3}{4}$), yielding:

| $\phi_6$ | $g_6 = e^{\phi_6}$ | $\gamma_{\mathrm{eff}}(\phi_6)$ | $m_{\mathrm{ext}}(w; \phi_6)^2 / (M_6^2 |w|^2)$ |
|---|---|---|---|
| $-20.0$ | $2.06 \times 10^{-9}$ | $1.0000000000$ | $4.59 \times 10^{-8}$ |
| $-5.0$ | $0.006738$ | $0.9998638373$ | $0.1500560$ |
| $-2.0$ | $0.135335$ | $0.9505294209$ | $2.8572539$ |
| $-1.2$ | $0.301194$ | $0.8266013584$ | $5.2553478$ |
| $\phi_0 = -\frac{1}{2}\ln 6$ | $0.408248$ | $0.7635410291$ | $5.9545206$ |

Thus $m_{\mathrm{ext}}(w; \phi_6)^2 > 0$ strictly everywhere on $\mathcal{M}_{G\text{-unbroken}}$, completing Theorem 1.

---

## 6. Theorem 5: Strong 10D Coupling (11D Hořava–Witten M-Theory), Warping, and Flux-Tube Tension $T_{\mathrm{flux}}$

Although the 6D string coupling is bounded by $g_6 \le 1/\sqrt{6}$, the **10D** heterotic string coupling $g_{10} = g_6 \sqrt{v_{T^4}}$ can be sent to $+\infty$ by simultaneously scaling up the string-frame orbifold volume $v_{T^4} \ge 6 g_{10}^2 \to \infty$. This regime is governed by 11D Hořava–Witten M-theory (`hep-th/9602070`, `hep-th/9603003` Sec. 4) on $(T^4/\mathbb{Z}_3) \times (S^1/\mathbb{Z}_2)$ of interval length $L_{11} \sim g_{10}^{2/3} \ell_{11}$ and 11D Planck scale $M_{11} = \ell_{11}^{-1} \sim g_{10}^{-1/3} M_s$.

### 6.1 Exact Equivalence of the Hořava–Witten Warping Bound and the Seiberg–Witten Wall
The $x^{11} = 0$ M9-brane carries $n_1 = 24$ instantons (net M5 charge $Q_1 = n_1 - 12 = +12$) while the $x^{11} = L_{11}$ M9-brane carries $n_2 = 0$ ($Q_2 = -12$). The resulting bulk $G_4$-flux warps the physical $T^4/\mathbb{Z}_3$ volume linearly across the interval:
$$V_4(x^{11}) = V_4(0) - c\, \ell_{11}^3 x^{11}, \qquad \frac{V_4(0)}{\bar V_4} = 1 + 6 g_6^2 \in [1, 2], \qquad \frac{V_4(L_{11})}{\bar V_4} = 1 - 6 g_6^2 \ge 0.$$
Thus the positivity of the warped volume at the second wall ($V_4(L_{11}) > 0$) reproduces *identically* the 6D Seiberg–Witten Kähler-cone bound $g_6 < 1/\sqrt{6}$ ($v_{T^4} > 6 g_{10}^2$), confirming that **no** strong-10D-coupling path exists without $v_{T^4} \to \infty$.

### 6.2 Dimensionality and Scaling of the Wrapped Gukov–Witten Twist-Vortex Tension $T_{\mathrm{flux}}$
In $d = 6$, magnetic monopoles of a 1-form gauge field $A_1$ are **2-branes** (codimension 3), so the flux tube confining a fractional monopole is a **3-brane** (codimension 2, tension $T_{\mathrm{flux}}$ of mass dimension $4$). It arises from wrapping a 10D codimension-2 Gukov–Witten 7-brane twist vortex of $E_8^{(1)}$ (tension $T_{\mathrm{GW}}$ of mass dimension $8$) over all four internal dimensions of $T^4/\mathbb{Z}_3$:
$$T_{\mathrm{flux}} = V_4(0)\, T_{\mathrm{GW}}, \qquad \frac{T_{\mathrm{flux}}}{M_6^4} = \frac{V_4(0)\, T_{\mathrm{GW}}}{\bar V_4\, L_{11}\, M_{11}^9}.$$
*(Note: In weak-coupling heterotic units where $M_6^4 = V_{T^4} M_{10}^8$, this is precisely $T_{\mathrm{flux}}/M_6^4 = T_{\mathrm{GW}}/M_{10}^8 = O(1)$ as in `arXiv:2603.04494` Sec. 4.6. Whether one monitors the exact dimensionless 3-brane tension $T_{\mathrm{flux}}/M_6^4$ or the reduced area-tension scale $T_{\mathrm{flux}}^{1/2}/M_6^2$ corresponding to the prompt's shorthand $T_{\mathrm{flux}}/M_6^2$, both scale to zero by the same power law below.)*

Because the Wilson line $\vec{e}_1$ lies purely inside $E_8^{(1)}$, the Gukov–Witten 7-brane is localized on the $x^{11} = 0$ M9-brane, where the local 10D gauge coupling $g_{10,\mathrm{YM}}^{-2} \sim M_{11}^6$ is independent of $L_{11}$. Hence $T_{\mathrm{GW}} \sim M_{11}^8$ at $L_{11} \gg \ell_{11}$, giving:
$$\frac{T_{\mathrm{flux}}}{M_6^4} \sim \frac{V_4(0)}{\bar V_4} \cdot \frac{1}{M_{11} L_{11}} \sim (1 + 6 g_6^2)\, g_{10}^{-2/3} \;\longrightarrow\; 0 \qquad \left(\frac{T_{\mathrm{flux}}^{1/2}}{M_6^2} \sim g_{10}^{-1/3} \;\longrightarrow\; 0\right).$$

### 6.3 Complete Classification of Strong-Coupling Paths and Failure of Deconfinement

**Theorem 5.** *Every path into strongly coupled moduli space in $\mathcal{M}_{G\text{-unbroken}}$ fails to achieve simultaneous large splitting, physical flux-tube deconfinement, and global gauge group $G/K$:*

1. **Fixed $T^4$ moduli, increasing 6D coupling ($\phi_6 \to \phi_0 = -\frac{1}{2}\ln 6$):** Terminates at finite distance at the $E_8^{(2)}$ tensionless-string wall; $g_{10} = O(1)$, $m_{\mathrm{split}}/M_6 = 0$, and $T_{\mathrm{flux}}/M_6^4 = O(1)$ does not vanish.
2. **Isotropic Hořava–Witten limit ($g_{10} \to \infty$ at fixed $g_6 \in (0, 1/\sqrt{6}]$, $R_1 \sim R_2$, $v_{T^4} = g_{10}^2/g_6^2 \to \infty$):** Every scale in 6D Planck units obeys the exact power-law hierarchy:
   $$\frac{m_{\mathrm{KK},11}}{M_6} \sim g_6 g_{10}^{-1} \;\ll\; \frac{m_{\mathrm{KK},T^4}}{M_6} \sim \frac{m_W}{M_6} \sim g_6 g_{10}^{-1/2} \;\ll\; \frac{M_{11}}{M_6} = \frac{\Lambda_{\mathrm{sp}}}{M_6} \sim g_6^{1/2} g_{10}^{-1/3} \;\ll\; \frac{T_{\mathrm{flux}}^{1/4}}{M_6} \sim g_{10}^{-1/6} \;\ll\; 1 \;\ll\; \frac{m_{\mathrm{wind}}}{M_6} \sim g_{10}^{+1/2}.$$
   - First, $m_{\mathrm{split}}/M_6 = 0$ identically (the 324 massless $K$-charged hypermultiplets on the $x^{11} = 0$ M9-brane stay strictly massless).
   - Second, although $T_{\mathrm{flux}}/M_6^4 \sim g_{10}^{-2/3} \to 0$ in 6D Planck units, this is **purely a decompactification artifact**: relative to the true UV quantum-gravity / species scale $\Lambda_{\mathrm{sp}} = M_{11}$, the flux tube becomes **super-Planckian**, $T_{\mathrm{flux}}^{1/4} / M_{11} \sim g_{10}^{+1/6} g_6^{-1/2} \to +\infty$.
   - Third, well below $M_{11}$ and $T_{\mathrm{flux}}^{1/4}$, the massive $E_7/(SU(3)\times SU(6))$ $W$-bosons (mass $m_W \sim \frac{1}{3 R_1} \sim m_{\mathrm{KK},T^4} \to 0$) become parametrically light, enhancing the gauge symmetry back toward 10D $E_8$ rather than reducing to $G/K$.
3. **Anisotropic Hořava–Witten limits ($g_{10} \to \infty$, $v_1 v_2 = g_{10}^2 / g_6^2 \to \infty$):**
   - *Fixed $v_1 = (R_1 M_s)^2$, $v_2 = (R_2 M_s)^2 \to \infty$:* $T^2_2 \times S^1/\mathbb{Z}_2$ decompactifies ($m_{\mathrm{KK},11}, m_{\mathrm{KK},2}, M_{11} \to 0$), $m_{\mathrm{split}}/M_6 = 0$ identically, $T_{\mathrm{flux}}^{1/4}/M_{11} \to \infty$, and even the individual untwisted winding states ($m_{\mathrm{wind},1}/M_6 \sim g_6^{1/2} v_1^{1/2}$) remain $O(1)$ rather than diverging.
   - *Small $v_1 \to 0$, $v_2 \to \infty$ (with $v_1 v_2 \to \infty$):* $R_{1,\mathrm{phys}}/\ell_{11} = v_1^{1/2} g_{10}^{-1/3} \to 0$ enters the T-dual / Type IIB dual decompactification frame (analogous to warped 9D/10D running limits in `arXiv:2306.16440`), while Theorems 1–3 still enforce $m_{\mathrm{split}}/M_6 = 0$, $E=0$ breaking of $K$, and the irreducible $\Delta B_{SU(6)} = +18$ anomaly obstruction against $G/K$.

---

## 7. Summary Conclusion

No path into strongly coupled moduli space of the Reece–Rudelius Sec. 4 $E_8 \times E_8$ heterotic $T^4/\mathbb{Z}_3$ orbifold realizes $m_{\mathrm{split}}/M_6 \to \infty$, physical flux-tube deconfinement, or the global gauge group $G/K$. The obstruction is fundamentally chiral and topological rather than merely perturbative: 324 strictly massless $K$-charged twisted hypermultiplets enforce $m_{\mathrm{split}} = 0$ identically, generate the full electric charge lattice $\Gamma$, carry exact $\pm \frac{1}{3} \pmod 1$ Dirac pairings with all confined fractional monopoles, and are non-perturbatively required to cancel the irreducible $\mathrm{tr}\, F_{SU(6)}^4$ anomaly ($\Delta B_{SU(6)} = +18$). Simultaneously, the 6D tensor moduli space terminates at finite distance at the Seiberg–Witten $E_8^{(2)}$ wall $\phi_0 = -\frac{1}{2}\ln 6$, and the only infinite-distance strong-10D-coupling paths are 11D Hořava–Witten decompactification limits in which $T_{\mathrm{flux}}/M_6^4 \to 0$ solely via $M_6/M_{11} \to \infty$ while $T_{\mathrm{flux}}^{1/4}/M_{11} \to \infty$, $m_{\mathrm{split}} = 0$, and $K$ remains broken at zero energy.

---

## References (Directly Opened and Verified)

1. M. Reece and T. Rudelius, *Nonabelian Lattice Weak Gravity Conjecture and Monopole Confinement*, `https://arxiv.org/abs/2603.04494`
2. M. Etheredge, B. Heidenreich, N. Pittman, S. Rauch, M. Reece, and T. Rudelius, *Confined monopoles and failure of the Lattice Weak Gravity Conjecture*, JHEP 10 (2025) 186, `https://arxiv.org/abs/2502.14951`
3. B. Heidenreich, M. Reece, and T. Rudelius, *Evidence for a Lattice Weak Gravity Conjecture*, JHEP 08 (2017) 025, `https://arxiv.org/abs/1606.08437`
4. N. Seiberg and E. Witten, *Comments on String Dynamics in Six Dimensions*, Nucl. Phys. B 471 (1996) 121–134, `https://arxiv.org/abs/hep-th/9603003`
5. D. R. Morrison and C. Vafa, *Compactifications of F-Theory on Calabi-Yau Threefolds — I*, Nucl. Phys. B 473 (1996) 74–92, `https://arxiv.org/abs/hep-th/9602114`
6. E. Witten, *Strong Coupling Expansion of Calabi-Yau Compactification*, Nucl. Phys. B 471 (1996) 135–158, `https://arxiv.org/abs/hep-th/9602070`
7. V. Kumar, D. R. Morrison, and W. Taylor, *Global aspects of the space of 6D N = 1 supergravities*, JHEP 11 (2010) 118, `https://arxiv.org/abs/1008.1062`
8. S.-J. Lee, W. Lerche, and T. Weigand, *Tensionless Strings and the Weak Gravity Conjecture*, JHEP 10 (2018) 164, `https://arxiv.org/abs/1808.05958`
9. S.-J. Lee, W. Lerche, and T. Weigand, *Emergent Strings from Infinite Distance Limits*, JHEP 02 (2022) 190, `https://arxiv.org/abs/1910.01135`
10. M. Etheredge, B. Heidenreich, J. McNamara, T. Rudelius, I. Ruiz, and I. Valenzuela, *Running decompactification, sliding towers, and the distance conjecture*, JHEP 12 (2023) 182, `https://arxiv.org/abs/2306.16440`
