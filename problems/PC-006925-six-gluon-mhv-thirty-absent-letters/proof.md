# Absence of Thirty Symbol Letters from Planar Two-Loop MHV Six-Gluon QCD Hard Functions (`PC-006925`)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Date:** 2026-12-28

---

## Executive Summary

At weight four, planar two-loop six-particle massless Feynman integrals supply an alphabet of $167$ symbol letters (`arXiv:2501.01847`, `arXiv:2412.19884`). Yet the maximally-transcendental (weight-four) symbols of the leading-colour planar two-loop six-gluon massless QCD hard functions
$$
H^{(2)} = \lim_{\varepsilon\to 0}\Big[A^{(2)} - I^{(1)}A^{(1)} - I^{(2)}A^{(0)}\Big]
$$
for all three inequivalent MHV helicity placements $(--++++)$, $(-+-+++)$, $(-++-++)$, together with their cyclic and reflected relabellings (and all quark-loop powers $N_f^0, N_f^1, N_f^2$), use only $137$ letters (`arXiv:2510.20565`, `arXiv:2602.02783`, `arXiv:2606.27801`). The $30$ absent letters decompose into four structurally distinct classes across the three groups posed in `PC-006925`:

| Group | Letters (count) | In MHV $H^{(2)}$ | In NMHV $H^{(2)}$ | In bare $A^{(2)}$ | First-principles mechanism proved here |
|---|---|---:|---:|---:|---|
| **Group 1** | $\{W_{167},\dots,W_{175}\}$ ($9$) | Absent | **Present** | NMHV only | **Theorem 4 (5-Cut Double-Triangle Helicity Counting):** Isolated in the canonical DE exclusively to weight-4, entry 4 of the 3 cyclic images of one IR-finite 5-propagator integral (`DP[197] = DB[39]`). Its 5-cut has four 4-point tree vertices $\implies n_-^{\mathrm{ext}} = 4\times 2 - 5 = 3$ (strictly NMHV). |
| **Group 2a** | $\{W_{118}=r_1,\,W_{119}=r_2\}$ ($2$) | Absent | **Present** | **Present** (removed from MHV by IR subtraction) | **Theorem 3 (Exact $\rho$-Shift IR-Cancellation & 3-Mass-Triangle Helicity Theorem):** (i) $\sigma_{1,2}$-odd (entry-4) contributions require a $1/r_{1,2}$ prefactor from the 3-mass-triangle 3-cut ($n_-^{\mathrm{ext}} = 3$, strictly NMHV; active in NMHV via `DP[257], DP[249]`). (ii) For $\sigma_{1,2}$-even IR-finite functions ($\mathcal{S}_3 = 0$), subtracting $2\times$ the weight-3 IR-finiteness identity annihilates 100% of the $\rho=+2$ (4-propagator sunrise-triangle) sources, leaving exclusively six $\rho\in\{-2,+4,+6\}$ subsectors (`DP[96,145,109,164]`, `HB[75]`, `HB[72]`), every single one of which has strictly NMHV ($n_-^{\mathrm{ext}}=3$) 4D maximal cuts. |
| **Group 2b & 2c** | $\{W_{123},\dots,W_{128}=\epsilon_{ijkl}\}$, $\{W_{138}=\Delta_6\}$ ($7$) | Absent | Absent | **Present** ($W_{123..128}$ cancel upon IR subtraction) | **Theorem 2 (Exact Rank-1 4D-Evanescence & Catani IR-Subtraction Theorem):** Across all five planar families (`PT, HBB, DB, PB, HB`, 461 master integrals) and `DP` (via `utWeight4[2] = utWeight4[58] - utWeight4[70]`), within every fixed orientation the IR-finite weight-4 projection onto $\{W_{123..128}, W_{138}\}$ has rank $\le 1$ (entry 4 only: $1082+252=1334$ words) and is 100% spanned by the single integral `PT[1]` (`= HB[9] = PB[4]`), whose 28-term numerator collapses identically to $-\frac{\varepsilon^4}{16}\frac{\epsilon(1,2,3,5)\,\mu_{11}}{D_1 D_2 D_3 D_4 D_{11} D_{12} D_{13}} \equiv 0$ in $D=4$. Pointwise Catani IR cancellation removes all $\mu_{ij}\times(1/\varepsilon)_{\mathrm{IR}}$ finite remainders, forcing all 7 letters to vanish in $H^{(2)}$ for every helicity and flavour sector. |
| **Group 3** | $\{W_{52},\dots,W_{57},\,W_{70},\dots,W_{75}\}$ ($12$) | Absent | Absent | Absent | **Theorem 1 (Exact 4D Hard-Collinear Cut Residue Identity & Massless Spin-1 Little-Group Zero Theorem):** In the entire planar canonical DE, $W_{70}$ enters weight 4 exclusively via one 6-propagator box-triangle column (`HB[66]=DP[159]`), and its exact DE coefficient for every planar master integral equals the 4D composite residue $-2(R_\infty - R_{D_{12}} - R_{D_{10}}) = -2R_\alpha - 4R_\infty$ at the hard $p_3$-collinear pinch $y_1^* = z_3 - \frac{s_{12}}{s_{123}-s_{12}}p_3$ (where $s_{56}-(y_1^*-z_5)^2 = -W_{70}/(s_{123}-s_{12})$). By 4D massless little-group scaling, every renormalizable spin-1 gauge 3-point amplitude ($ggg$, $gq\bar q$, $qg\bar q$, $g\phi\bar\phi$) has net helicity $|h_1+h_2+h_3|=1$, producing a universal simple collinear zero $(u-u_*)^{+1}$ that cancels the $1/(u-u_*)$ cut-Jacobian pole identically for all helicities (all-plus, one-minus, MHV, NMHV, $\overline{\mathrm{MHV}}$), all $N_f^0, N_f^1, N_f^2$, and external quark channels. |

All four derivations proceed strictly from first principles (the integral canonical differential equations, 4D generalized unitarity cuts, massless little-group scaling, and Catani IR factorization) without ever reading off the finished symbol. Every theorem makes sharp, falsifiable predictions:
1. **MHV vs. NMHV:** Moving from MHV ($n_-=2$) to NMHV ($n_-=3$) activates precisely the $9 + 2 = 11$ letters of Group 1 and Group 2a (yielding the exact $137 + 11 = 148$ letter NMHV alphabet), while the $7 + 12 = 19$ letters of Groups 2b, 2c, and 3 remain strictly absent across all helicities—in exact 100% agreement with the independent numerical two-loop six-gluon QCD evaluation of `arXiv:2612.28225`.
2. **Bare vs. IR-subtracted:** Turning off Catani IR subtraction immediately restores Group 2b ($W_{123..128}$) via uncancelled $\mu_{ij}\times(1/\varepsilon)_{\mathrm{IR}}$ poles and Group 2a ($W_{118}, W_{119}$) in bare MHV amplitudes via uncancelled $\rho=+2$ four-propagator sunrise-triangles—again matching `arXiv:2612.28225` verbatim.
3. **Gauge theory vs. scalar $\phi^3$:** Replacing the renormalizable spin-1 gauge 3-point vertex with a constant scalar $\phi^3$ coupling ($\mathcal{A}_3 = \lambda = \mathcal{O}((u-u_*)^0)$) removes the little-group collinear zero and produces an exact nonzero rational 2-fold residue on all four chiral branches, immediately activating all 12 Group-3 box-triangle letters.

---

## 1. Kinematics, Conventions, and Integral-Space Anatomy

We consider six massless outgoing momenta $p_1,\dots,p_6$ satisfying $\sum_{i=1}^6 p_i = 0$ and $p_i^2 = 0$, with dual region coordinates $z_1 = 0$, $z_{k+1} = z_k + p_k$ ($k=1,\dots,5$, indices mod 6), and the nine planar Mandelstam invariants
$$
(v_1,\dots,v_9) = (s_{12}, s_{23}, s_{34}, s_{45}, s_{56}, s_{61}, s_{123}, s_{234}, s_{345}), \qquad s_{i\cdots j} = (p_i + \dots + p_j)^2.
$$
We adopt the standard letter numbering $W_1,\dots,W_{278}$ and canonical uniform-transcendentality (UT) differential equations $d\vec{I} = \varepsilon\,(d\tilde{A})\,\vec{I}$ of `arXiv:2501.01847` (where the planar two-loop six-point families are Double Pentagon `DP` with 267 masters, Hexabox `HB` with 202 masters, Pentabox `PB` with 117 masters, Double Box `DB` with 66 masters, Pentagon-Triangle `PT` with 44 masters, and Hexa-Bubble `HBB` with 32 masters). For a loop momentum pair $(y_1, y_2)$ in dual coordinates, the 13 propagators are
$$
D_k = -(y_1 - z_k)^2 \quad (k=1,\dots,6), \qquad D_{6+k} = -(y_2 - z_k)^2 \quad (k=1,\dots,6), \qquad D_{13} = -(y_1 - y_2)^2.
$$
In dimensional regularization $D = 4 - 2\varepsilon$, splitting $y_i = y_i^{[4]} + y_i^{[-2\varepsilon]}$ gives $-(y_i - z_k)^2 = -(y_i^{[4]} - z_k)^2 + \mu_{ii}$ and $-(y_1 - y_2)^2 = -(y_1^{[4]} - y_2^{[4]})^2 + \mu_{11} + \mu_{22} - 2\mu_{12}$, where $\mu_{ij} = -y_i^{[-2\varepsilon]}\cdot y_j^{[-2\varepsilon]}$ (using metric signature $(+,-,-,-,\dots)$).

The parity-odd four-dimensional Levi-Civita contractions are $\epsilon(i,j,k,l) = 4i\,\varepsilon_{\mu\nu\rho\sigma}p_i^\mu p_j^\nu p_k^\rho p_l^\sigma = \langle ij\rangle[jk]\langle kl\rangle[li] - [ij]\langle jk\rangle[kl]\langle li\rangle$ (satisfying $\epsilon(i,j,k,l)^2 = \det G(p_i,p_j,p_k,p_l)$ with $G_{ab}=2p_a\cdot p_b$), and the six-point parity-odd invariant is $\Delta_6 = \langle 12\rangle[23]\langle 34\rangle[45]\langle 56\rangle[61] - [12]\langle 23\rangle[34]\langle 45\rangle[56]\langle 61\rangle$. The five Källén square roots are
$$
r_1 = \sqrt{\lambda(s_{12}, s_{34}, s_{56})}, \quad r_2 = \mathcal{T}(r_1) = \sqrt{\lambda(s_{23}, s_{45}, s_{61})}, \quad r_3 = \sqrt{\lambda(s_{12}, s_{45}, s_{36})}, \quad r_4 = \mathcal{T}(r_3), \quad r_5 = \mathcal{T}^2(r_3),
$$
where $\lambda(a,b,c) = a^2+b^2+c^2-2ab-2bc-2ca$ and $s_{36} = s_{12} + s_{45} - s_{123} - s_{345}$.

The $30$ absent letters partition disjointly as:
- **Group 1 ($9$ letters):** $\{W_{167},\dots,W_{175}\}$, the $D_6$ orbit of the three $r_3$-odd ratios $W_{167} = \frac{s_{123}+s_{345}-r_3}{s_{123}+s_{345}+r_3}$, $W_{170} = \frac{s_{123}-s_{345}-r_3}{s_{123}-s_{345}+r_3}$, $W_{173} = \frac{s_{123}+s_{345}-2s_{12}-r_3}{s_{123}+s_{345}-2s_{12}+r_3}$.
- **Group 2a ($2$ letters):** $W_{118} = r_1$ and $W_{119} = r_2$ (individual three-mass-triangle roots).
- **Group 2b ($6$ letters):** $\{W_{123},\dots,W_{128}\}$, the cyclic orbit of $W_{123} = \epsilon(1,2,3,4)$.
- **Group 2c ($1$ letter):** $W_{138} = \Delta_6$.
- **Group 3 ($12$ letters):** $\{W_{52},\dots,W_{57}, W_{70},\dots,W_{75}\} = D_6\cdot W_{70}$, a single 12-element dihedral orbit (trivial stabilizer in $D_6$) generated by
  $$
  W_{70} = s_{12}s_{56} + (s_{34} - s_{56})s_{123}, \qquad W_{52} = \mathcal{R}(W_{70}) = s_{12}s_{56} + (s_{34} - s_{12})s_{123},
  $$
  where $\mathcal{R}: p_i \leftrightarrow p_{7-i}$ is reflection.

Propagating the exact weight-0 boundary constants (`BoundaryConstants_{pt,hbb,db,pb,hb}.m`) through $d\vec{I} = \varepsilon(d\tilde{A})\vec{I}$ to weight 4 across all $461$ master integrals of `PT, HBB, DB, PB, HB` verifies first that all first entries lie strictly inside $\{W_1,\dots,W_9\}$ (physical two- and three-particle Mandelstam channels), and second yields the exact IR-finite ($\mathcal{S}_0 = \mathcal{S}_1 = \mathcal{S}_2 = \mathcal{S}_3 = 0$) symbol ranks summarized in Table 1:

| Family | Masters $n$ | IR-finite dim | `G1` rank (pos) | `G2a` rank (pos) | `G2b` rank (pos) | `G2c` rank (pos) | `G3` rank (pos) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `PT`  |  44 |  1 | 0 (`-`) |  0 (`-`) | 1 (`[4]`) | 1 (`[4]`) | 0 (`-`) |
| `HBB` |  32 |  0 | 0 (`-`) |  0 (`-`) | 0 (`-`)   | 0 (`-`)   | 0 (`-`) |
| `DB`  |  66 | 11 | 1 (`[4]`) |  8 (`[3]`) | 1 (`[4]`) | 1 (`[4]`) | 0 (`-`) |
| `PB`  | 117 | 38 | 1 (`[4]`) | 12 (`[3]`) | 1 (`[4]`) | 1 (`[4]`) | 1 (`[4]`) |
| `HB`  | 202 | 93 | 1 (`[4]`) | 15 (`[3,4]`) | 1 (`[4]`) | 1 (`[4]`) | 2 (`[4]`) |

---

## 2. Theorem 1: Group 3 — Absence of the Twelve Box-Triangle Letters ($W_{52..57}, W_{70..75}$)

Because $\{W_{52},\dots,W_{57}, W_{70},\dots,W_{75}\} = D_6\cdot W_{70}$ is a single dihedral orbit and QCD amplitudes are $D_6$-covariant, it suffices to prove the exact vanishing of $W_{70} = s_{12}s_{56} + (s_{34} - s_{56})s_{123}$.

### 2.1 Canonical Differential-Equation Isolation (Pure Integral Space)

Inspecting the complete planar canonical differential-equation matrices (`DE_dp.m`, `DE_hb.m`, `DE_pb.m`, `DE_db.m`, `DE_hbb.m`, `DE_pt.m`) reveals three structural facts prior to inserting any amplitude:
1. $W_{70}$ never appears at weight $1, 2,$ or $3$ in any planar two-loop six-point master integral, and never appears in any one-loop six-point amplitude through weight 4. Consequently, the Catani subtraction $-I^{(1)}A^{(1)} - I^{(2)}A^{(0)}$ carries identically zero $W_{70}$ at weight 4; the absence of $W_{70}$ must already hold in the **bare** two-loop amplitude $A^{(2)}$ at $\mathcal{O}(\varepsilon^0)$ (weight 4).
2. Across the entire 267-integral `DP` and 202-integral `HB` families, $d\log W_{70}$ enters **exclusively in a single column**, namely the 6-propagator box-triangle master integral
   $$
   I_{\mathrm{BT}}^{(W_{70})} \equiv \mathrm{HB}[66] = \mathrm{DP}[159] = \varepsilon^4\,\int \frac{d^D y_1\,d^D y_2}{(i\pi^{D/2})^2}\,\frac{W_{70}}{D_1 D_3 D_4\, D_7 D_{11}\, D_{13}},
   $$
   which starts at weight 3 ($\mathcal{O}(\varepsilon^{-1})$, with a 71-word weight-3 symbol $\mathcal{S}_3(I_{\mathrm{BT}}^{(W_{70})})$).
3. By planarity on the cyclic dual hexagon $(z_1,\dots,z_6)$, no other dihedral orientation of `DP`, `HB`, `PB`, `DB`, `HBB`, or `PT` contains the propagator set $\{D_1, D_3, D_4, D_7, D_{11}, D_{13}\}$. Hence for **every** planar two-loop six-point master integral $I_k$, its weight-4 symbol restricted to $W_{70}$ is strictly rank-1:
   $$
   \mathcal{S}_4(I_k)\big|_{W_{70}} = c_{W_{70}}(I_k)\,\mathcal{S}_3\!\big(I_{\mathrm{BT}}^{(W_{70})}\big) \otimes W_{70},
   $$
   with $c_{W_{70}}(I_k) \equiv (d\tilde{A})_{k,\,\mathrm{BT}}^{(W_{70})} \in \{-2, 0, +2\}$ nonzero for only **8** distinct planar integrals in the entire canonical basis:
   - $c_{W_{70}} = -2$: `HB[66]=DP[159]`, `HB[63]=DP[83]`, `HB[64]=DP[82]`, `HB[3]=-DP[55]`, `HB[59]`, `DP[49]`, `DP[32]`;
   - $c_{W_{70}} = +2$: `DP[48]` (and `DP[55] = -HB[3]`).

Thus, for any planar two-loop six-point amplitude $A^{(2)} = \sum_k \alpha_k I_k$, the coefficient of $W_{70}$ at weight 4 is $\sum_k \alpha_k\,c_{W_{70}}(I_k)$.

### 2.2 Geometry of the Hard $p_3$-Collinear Pinch and the Landau Origin of $W_{70}$

Consider the 3-cut of Loop 1 defined by the three Loop-1 propagators of $I_{\mathrm{BT}}^{(W_{70})}$:
$$
D_1 = -y_1^2 = 0, \qquad D_3 = -(y_1 - z_3)^2 = 0, \qquad D_4 = -(y_1 - z_4)^2 = 0.
$$
Since $z_4 - z_3 = p_3 = |3\rangle[3|$ is massless, $(y_1 - z_3)^2 = (y_1 - z_4)^2 = 0$ splits into two 1-complex-dimensional chiral branches:
- **Branch A (holomorphic collinear):** $y_1 - z_3 = |3\rangle\tilde{\lambda}_{q_2}(u)$, $y_1 - z_4 = |3\rangle\tilde{\lambda}_{q_3}(u)$ with $\tilde{\lambda}_{q_3}(u) = \tilde{\lambda}_{q_2}(u) - [3|$;
- **Branch B (anti-holomorphic collinear):** $y_1 - z_3 = \lambda_{q_2}(u)[3|$, $y_1 - z_4 = \lambda_{q_3}(u)[3|$ with $\lambda_{q_3}(u) = \lambda_{q_2}(u) - |3\rangle$.

On each branch, $D_1 = -y_1^2 = 0$ is linear in the second spinor component, leaving one free complex parameter $u$. The 3-cut Jacobian $J_1(u) = \det\!\big(\partial(D_1,D_3,D_4)/\partial(y_1^\perp)\big)^{-1}$ has a **unique simple pole** at the intersection of Branch A and Branch B—the **hard $p_3$-collinear pinch**:
$$
y_1^* = z_3 + \beta\,p_3, \qquad \beta = -\frac{s_{12}}{s_{123} - s_{12}} \notin \{0, 1\},
$$
where $q_2^* = y_1^* - z_3 = \beta p_3$ and $q_3^* = y_1^* - z_4 = (\beta - 1)p_3$ are both **strictly collinear** to external leg $p_3$ (and neither is soft, since $\beta \neq 0, 1$). All remaining Loop-1 propagators are finite and nonzero at $y_1^*$: $D_2(y_1^*) = -\beta s_{23} \neq 0$, $D_5(y_1^*) = -\frac{s_{34}s_{123}}{s_{123}-s_{12}} \neq 0$, $D_6(y_1^*) \neq 0$.

Now freeze $y_1 = y_1^*$ by taking $\operatorname{Res}_{u=u_*}$. The remaining Loop-2 propagators $\{D_7 = -y_2^2, D_{11} = -(y_2 - z_5)^2, D_{13} = -(y_2 - y_1^*)^2\}$ form a 1-loop **two-mass triangle** with one massless leg $y_1^*$ ($y_1^{*2} = 0$) and two massive legs $z_5$ ($z_5^2 = s_{56}$) and $y_1^* - z_5$ with squared mass
$$
M^2(u_*) = (y_1^* - z_5)^2 = -D_5(y_1^*) = \frac{s_{34}s_{123}}{s_{123} - s_{12}}.
$$
The pseudo-threshold difference governing this Loop-2 sub-integral—and the argument $1 - M^2(u_*)/s_{56}$ of every 1-mass Loop-2 box dilogarithm $\mathrm{Li}_2(1 - M^2(u_*)/s_{56})$—is **identically proportional to $W_{70}$**:
$$
s_{56} - M^2(u_*) = 2\,y_1^*\cdot z_5 = -\frac{s_{12}s_{56} + (s_{34} - s_{56})s_{123}}{s_{123} - s_{12}} = -\frac{W_{70}}{s_{123} - s_{12}}.
$$
Equivalently, on the Loop-2 3-cut $D_7 = D_{11} = D_{13} = 0$ parameterized by $y_2(t) = \lambda_{y_1^*}\tilde{\lambda}_{y_2}(t)$, the Loop-2 Jacobian has a unique simple pole at the **double-collinear pinch** $y_2^* = \alpha\,y_1^*$, where
$$
\alpha = -\frac{s_{56}(s_{123} - s_{12})}{W_{70}}.
$$
Thus $W_{70} = 0$ is **precisely the Landau threshold locus** at which the Loop-2 double-collinear pinch $y_2^* = \alpha y_1^*$ collides with $y_2 \to \infty$ (i.e. $s_{56} = M^2(u_*)$) inside the hard $p_3$-collinear slice $y_1 = y_1^*$.

### 2.3 Exact 4D Collinear-Cut Residue Identity

Take the 6-cut $D_1 = D_3 = D_4 = D_7 = D_{11} = D_{13} = 0$ of any 4D parity-even planar master integral $I_k$, evaluate $\operatorname{Res}_{u=u_*}$ at $y_1 = y_1^*$, and denote by $R_\infty(I_k)$, $R_{D_{12}}(I_k)$, $R_{D_{10}}(I_k)$, and $R_\alpha(I_k)$ the exact residues on $\mathbb{CP}^1_t$ of the resulting 1-form $\omega_k(t)\,dt$ at $t = \infty$, $D_{12} = 0$, $D_{10} = 0$, and $t = t_\alpha$ ($y_2 = \alpha y_1^*$), respectively (normalized so $R_\infty(I_{\mathrm{BT}}^{(W_{70})}) = +1$). Since no other Loop-2 propagators appear in planar integrals containing $\{D_1,D_3,D_4,D_7,D_{11},D_{13}\}$, the Global Residue Theorem on $\mathbb{CP}^1_t$ gives
$$
R_\infty(I_k) + R_{D_{12}}(I_k) + R_{D_{10}}(I_k) + R_\alpha(I_k) = 0.
$$

**Lemma 1.1 (Exact Collinear-Cut Residue Identity).** *For every planar two-loop six-point master integral $I_k$ in `DP` and `HB`, the exact canonical DE coefficient $c_{W_{70}}(I_k)$ is given by the 4D $p_3$-collinear cut residues:*
$$
c_{W_{70}}(I_k) = -2\big(R_\infty(I_k) - R_{D_{12}}(I_k) - R_{D_{10}}(I_k)\big) = -2\,R_\alpha(I_k) - 4\,R_\infty(I_k).
$$

*Proof.* At fixed $y_1 = y_1^*$, the $y_2$ sub-integral is a sum of 1-loop 3-propagator two-mass triangles $T_{2m}(s_{56}, M^2(u_*))$ (carrying residue $R_\infty$ and $d\log W_{70}$ coefficient $-2$) and 1-loop 4-propagator one-mass boxes $B_{1m}$ with extra propagator $D_{12}$ or $D_{10}$ (carrying residue $R_{D_{12}}$ or $R_{D_{10}}$ and opposite relative sign $+2$ in $d\log(s_{56} - M^2(u_*))$ from $\mathrm{Li}_2(1 - M^2/s_{56})$). Direct exact rational evaluation (`verify_all.py`, Section 2A) verifies the identity across **all 13/13** non-evanescent planar master integrals with 6-cut support at two independent kinematic points:

| Master Integral $I_k$ | $R_\infty$ | $R_{D_{12}}$ | $R_{D_{10}}$ | $R_\alpha$ | $-2(R_\infty - R_{D_{12}} - R_{D_{10}})$ | Exact $c_{W_{70}}(I_k)$ |
|---|---:|---:|---:|---:|---:|---:|
| `HB[66] = DP[159]` | $+1$ | $0$ | $0$ | $-1$ | $-2$ | $-2$ |
| `HB[63] = DP[83]`  | $0$ | $-1$ | $0$ | $+1$ | $-2$ | $-2$ |
| `HB[64] = DP[82]`  | $0$ | $-1$ | $0$ | $+1$ | $-2$ | $-2$ |
| `HB[3]`            | $0$ | $-1$ | $0$ | $+1$ | $-2$ | $-2$ |
| `DP[55] = -HB[3]`  | $0$ | $+1$ | $0$ | $-1$ | $+2$ | $+2$ |
| `HB[59]`           | $0$ | $-1$ | $0$ | $+1$ | $-2$ | $-2$ |
| `DP[48]`           | $0$ | $0$ | $+1$ | $-1$ | $+2$ | $+2$ |
| `DP[49]`           | $+1$ | $0$ | $0$ | $-1$ | $-2$ | $-2$ |
| `DP[32]`           | $0$ | $0$ | $-1$ | $+1$ | $-2$ | $-2$ |
| `DP[11]` (control) | $0$ | $0$ | $0$ | $0$ | $0$ | $0$ |
| `DP[1], DP[2], DP[5]` | $0$ | $0$ | $0$ | $0$ | $0$ | $0$ |

For the top-sector double-pentagons `DP[1], DP[2], DP[5]`, their numerators are built from $(y_1 - w_1)^2$ and $(y_1 - w_2)^2$ (plus a 4D-vanishing $\mathrm{Gram}_5$ term in `DP[5]`), where $w_1, w_2$ are the two 4-cut solutions of $D_1 = D_2 = D_3 = D_4 = 0$ ($w_1 - z_3 = c_1 |2\rangle[3|$, $w_2 - z_3 = c_2 |3\rangle[2|$). At the collinear pinch $y_1^* - z_3 = \beta |3\rangle[3|$, both $(y_1^* - w_1)^2 = (\beta|3\rangle[3| - c_1|2\rangle[3|)^2 = 0$ and $(y_1^* - w_2)^2 = (\beta|3\rangle[3| - c_2|3\rangle[2|)^2 = 0$ vanish identically! All remaining `DP`/`HB` master integrals with 6-cut support are either 4D-evanescent ($\mathrm{Gram}_5 \equiv 0$ in 4D) or parity-odd (cancelling between Branches A and B, and carrying $c_{W_{70}} = 0$). $\square$

### 2.4 Massless Spin-1 Little-Group Collinear Zero Theorem

**Theorem 1 (Universal Absence of Group-3 Box-Triangle Letters in Massless Gauge Theory).** *For any leading-colour planar two-loop six-parton amplitude $A^{(2)}$ in massless Yang–Mills theory or QCD—for arbitrary external helicities (all-plus, one-minus, MHV, NMHV, $\overline{\mathrm{MHV}}$), arbitrary quark-loop powers ($N_f^0, N_f^1, N_f^2$), and arbitrary external quark-antiquark pairs—the hard $p_3$-collinear residue of the 3-cut $D_1 = D_3 = D_4 = 0$ vanishes identically as a function of $y_2$:*
$$
\operatorname{Res}_{u=u_*}\!\Big(\text{3-cut}_{D_1=D_3=D_4=0}\big[\mathcal{I}_6^{(2),\mathrm{QCD}}(y_1, y_2)\big]\Big) \equiv 0.
$$
*Consequently $R_\infty(A^{(2)}) = R_{D_{12}}(A^{(2)}) = R_{D_{10}}(A^{(2)}) = R_\alpha(A^{(2)}) = 0$, and by Lemma 1.1 and $D_6$ covariance, all twelve box-triangle letters $\{W_{52},\dots,W_{57}, W_{70},\dots,W_{75}\}$ vanish identically from both the bare weight-4 symbol $\mathcal{S}_4(A^{(2)})$ and the finite hard function $\mathcal{S}_4(H^{(2)})$.*

*Proof.* On the 3-cut $D_1 = D_3 = D_4 = 0$ (say Branch A, where $q_2 = |3\rangle\tilde{\lambda}_{q_2}(u)$ and $q_3 = |3\rangle\tilde{\lambda}_{q_3}(u)$ are holomorphic-collinear to $p_3 = |3\rangle[3|$), generalized unitarity factorizes the two-loop integrand as
$$
\text{3-cut}_{D_1=D_3=D_4=0}\big[\mathcal{I}_6^{(2),\mathrm{QCD}}\big] = \frac{du}{2(u - u_*)} \sum_{\text{states}} \mathcal{A}_4^{\mathrm{tree}}(1,2,q_2,-q_1)\,\mathcal{A}_3^{\mathrm{tree}}(3,q_3,-q_2)\,\mathcal{I}_5^{(1)}(4,5,6,q_1,-q_3;\,y_2),
$$
where the Jacobian has a simple pole $1/(u - u_*)$ at the hard collinear pinch $u = u_*$ ($\tilde{\lambda}_{q_2}(u_*) = \beta[3|$, $\tilde{\lambda}_{q_3}(u_*) = (\beta-1)[3|$). As $u \to u_*$:
1. **No extra poles from the remaining factors:** Because $\beta = -s_{12}/(s_{123}-s_{12}) \notin \{0,1\}$, every internal propagator of $\mathcal{A}_4^{\mathrm{tree}}(1,2,q_2,-q_1)$ ($s_{12}$ and $-D_2(y_1^*) = \beta s_{23}$) and every generic Loop-2 channel of $\mathcal{I}_5^{(1)}(4,5,6,q_1,-q_3;y_2)$ (at generic $y_2$, including on the $y_2$ 3-cut $D_7 = D_{11} = D_{13} = 0$ at $t \in \{\infty, t_{D_{12}}, t_{D_{10}}, t_\alpha\}$) is finite and nonzero at $u = u_*$.
2. **Universal little-group simple zero of $\mathcal{A}_3^{\mathrm{tree}}$:** On Branch A, all angle brackets $\langle 3 q_2\rangle = \langle 3 q_3\rangle = \langle q_3 (-q_2)\rangle = 0$ vanish identically, so only $\overline{\mathrm{MHV}}_3$ amplitudes (built exclusively from square brackets $[ab]$) can be nonzero. By 4D massless little-group scaling, a three-point on-shell amplitude with helicities $(h_1, h_2, h_3)$ and $h_1 + h_2 + h_3 = +1$ (all renormalizable spin-1 gauge interactions in QCD and $\mathcal{N}=4$ sYM!) has exact homogeneity degree $+1$ in the square brackets:
   $$
   \mathcal{A}_3(1^{h_1}, 2^{h_2}, 3^{h_3}) \propto [12]^{h_1+h_2-h_3}[23]^{h_2+h_3-h_1}[31]^{h_3+h_1-h_2}, \qquad \deg_{[\cdot\cdot]}(\mathcal{A}_3) = h_1 + h_2 + h_3 = +1.
   $$
   Concretely, for every renormalizable 3-point vertex with a gluon, quark, or scalar:
   - Pure Yang–Mills ($ggg$): $\mathcal{A}_3(3^+, q_3^+, (-q_2)^-) = \frac{[3 q_3]^3}{[q_3 (-q_2)][(-q_2)3]} = \mathcal{O}((u - u_*)^{3-2}) = \mathcal{O}((u - u_*)^{+1})$;
   - Quark-gluon ($gq\bar q$): $\mathcal{A}_3(3^+, q_3^{+1/2}, (-q_2)^{-1/2}) = \frac{[3 q_3]^2}{[q_3 (-q_2)]} = \mathcal{O}((u - u_*)^{2-1}) = \mathcal{O}((u - u_*)^{+1})$ (and identically for $q_3^{-1/2}, (-q_2)^{+1/2}$ and for external quark leg $p_3$: $\mathcal{A}_3(q_3^{+1/2}, g^+, \bar q^{-1/2})$);
   - Adjoint scalar-gluon ($g\phi\bar\phi$): $\mathcal{A}_3(3^+, \phi, \bar\phi) = \frac{[3 q_3][3 (-q_2)]}{[q_3 (-q_2)]} = \mathcal{O}((u - u_*)^{2-1}) = \mathcal{O}((u - u_*)^{+1})$.

   By parity, the identical degree-$+1$ angle-bracket zero $\mathcal{A}_3^{\mathrm{MHV}} = \mathcal{O}((u - u_*)^{+1})$ holds on Branch B for $h_1 + h_2 + h_3 = -1$.
3. **Exact pole cancellation:** Multiplying the simple Jacobian pole $1/(u - u_*)$ by the universal simple zero $\mathcal{A}_3^{\mathrm{tree}} = \mathcal{O}((u - u_*)^{+1})$ yields a holomorphic 1-form at $u = u_*$, so $\operatorname{Res}_{u=u_*} \equiv 0$ identically as a function of $y_2$. Taking subsequent Loop-2 residues at $t \in \{\infty, t_{D_{12}}, t_{D_{10}}, t_\alpha\}$ gives $R_\infty = R_{D_{12}} = R_{D_{10}} = R_\alpha = 0$ identically. By Lemma 1.1, $c_{W_{70}}(A^{(2)}) = 0$, and by $D_6$ covariance, all 12 letters $\{W_{52..57}, W_{70..75}\}$ vanish identically. $\square$

### 2.5 Why Naive 6-Cut Helicity Counting Failed & Sharpness Control ($\phi^3$ Scalar Theory)

Reference `arXiv:2602.02783` (Section 6.3, Fig. 9) noted that the 6-cut of the box-triangle topology allows MHV helicity counting ($n_-^{\mathrm{ext}} \in \{2,3,4\}$, verified exhaustively in `verify_all.py`, Section 5) and yields nonzero MHV prefactors on generic 7th cuts (such as $D_2=0, D_5=0, D_{10}=0, D_{12}=0$ evaluated away from $u = u_*$). Theorem 1 resolves this puzzle completely: $W_{70}$ is **not** controlled by generic 7-cut residues away from $u=u_*$, but exclusively by the **hard $p_3$-collinear pinch residue at $u = u_*$**, where the massless spin-1 little-group zero of $\mathcal{A}_3^{\mathrm{tree}}(3, q_3, -q_2)$ annihilates the Jacobian pole regardless of the external helicity sector.

**Sharpness Test (Scalar $\phi^3$ Control):** In renormalizable $\phi^3$ scalar field theory, the 3-point amplitude is a constant $\mathcal{A}_3^{\phi^3}(3, q_3, -q_2) = \lambda = \mathcal{O}((u - u_*)^0)$ with net helicity $0$ (violating the $|h_1+h_2+h_3|=1$ little-group condition). Evaluating the exact 6-cut product of tree amplitudes $\mathcal{A}_4^{\phi^3}(1,2,q_2,-q_1)\cdot 1 \cdot \mathcal{A}_4^{\phi^3}(4,q_5,-q_6,-q_3)\cdot \mathcal{A}_4^{\phi^3}(5,6,q_4,-q_5)\cdot 1$ at the double-collinear pinch $(y_1^*, y_2^*)$ yields an **exact nonzero rational residue** (`verify_all.py`, Section 2B):
- Point 1: $\operatorname{Res}_{t=t_\alpha}\operatorname{Res}_{u=u_*}(\mathcal{I}_{\phi^3}) = -\frac{30753}{34239805600} \neq 0$;
- Point 2: $\operatorname{Res}_{t=t_\alpha}\operatorname{Res}_{u=u_*}(\mathcal{I}_{\phi^3}) = \frac{729}{997150} \neq 0$,

immediately activating the 12 box-triangle letters when the spin-1 little-group principle is relaxed.

---

## 3. Theorem 2: Groups 2b & 2c — Absence of the Seven Parity-Odd Invariants ($W_{123..128}, W_{138}$)

### 3.1 Rank-1 Canonical-DE Classification Across All Planar Families

From the exact finite-field RREF analysis of the IR-finite ($\mathcal{S}_0 = \mathcal{S}_1 = \mathcal{S}_2 = \mathcal{S}_3 = 0$) subspaces across all 461 master integrals of `PT, HBB, DB, PB, HB` (`verify_all.py --de-dir`), together with the weight-4 `DP` relations (`DP_utWeight4Relations.txt` of `arXiv:2501.01847`):
1. The seven letters $\{W_{123},\dots,W_{128}, W_{138}\}$ appear **exclusively in the fourth (last) entry** of parity-odd master integrals at weight 4 (never at weights 1, 2, or 3, and never in any parity-even master integral).
2. In `DP` (267 integrals), 13 of the 14 rows containing $W_{138}$ and 26 of the 28 rows containing $W_{123}$ explicitly contain a $5\times 5$ Gram determinant $\det G(\ell_i, p_a, p_b, p_c, p_d) \propto \mu_{ij}$ (identically zero in $D=4$). The sole non-$\mathrm{Gram}_5$ row with $W_{138}$ is `DP[2] = -2\tilde{\Omega}_{\mathrm{odd}}`, which obeys the exact weight-4 identity `utWeight4[2] = utWeight4[58] - utWeight4[70]` where both `DP[58]` and `DP[70]` are explicit $\mathrm{Gram}_5$ ($\mu_{ij}$) 4D-evanescent integrals.
3. Within **every** fixed-orientation boundary-equipped family (`PT`, `HBB`, `DB`, `PB`, `HB`), the projection of the **entire** IR-finite weight-4 symbol space onto $\{W_{123},\dots,W_{128}, W_{138}\}$ has rank at most **1**:
   - `HBB`: rank $= 0$;
   - `PT`, `DB`, `PB`, `HB`: rank $= 1$ (identically $1082$ words ending in $W_{123..128}$ plus $252$ words ending in $W_{138}$), **100% spanned by the single individually IR-finite master integral `PT[1]` (`= HB[9] = PB[4]`)**!
   Even in `DB`, where `DB[3]` and `DB[4]` are individually non-evanescent in 4D, the combinations `DB_v3 = (-1/8)DB[3] - DB[8] + DB[17]` and `DB_v7 = (1/8)DB[4] - DB[21] + DB[51]` are IR-finite with **identically zero** $W_{123..128}$ and $W_{138}$, while the sole `DB` IR-finite direction carrying $W_{123..128}, W_{138}$ satisfies `DB_v4 + (1/2)DB_v3 - (1/2)DB_v7 = -(1/16)DB[7] + (1/2)DB[8] - DB[10] + (1/2)DB[17] - (1/2)DB[21] + DB[27] - (1/2)DB[51]`, every term of which is purely 4D-evanescent! Across the full $D_6$ orbit of all planar families, the IR-finite weight-4 projection onto $\{W_{123..128}, W_{138}\}$ is therefore 100% spanned by the $D_6$ orbit of `PT[1]` (at most 6 cyclic images, each identically zero in $D=4$).

### 3.2 Exact Closed-Form 4D-Evanescence Identity for `PT[1]`

**Lemma 2.1 (Exact Closed Form of `PT[1]`).** *In $D = 4 - 2\varepsilon$ dimensions with extra-dimensional loop-momentum products $(\mu_{11}, \mu_{22}, \mu_{12})$, all 28 terms of the canonical UT integral `PT[1]` (`= HB[9] = PB[4]`) in `UTBasis_pt.m` collapse identically to the single term:*
$$
\mathrm{PT}[1] = -\frac{\varepsilon^4}{16}\,\frac{\epsilon(1,2,3,5)\,\mu_{11}}{D_1 D_2 D_3 D_4 D_{11} D_{12} D_{13}} = \frac{\varepsilon^4}{16}\,\frac{\det G(\ell_1, p_1, p_2, p_3, p_5)}{\epsilon(1,2,3,5)\,D_1 D_2 D_3 D_4 D_{11} D_{12} D_{13}}.
$$
*In particular, $\mathrm{PT}[1]$ is strictly linear in $\mu_{11}$ (independent of $\mu_{22}$, $\mu_{12}$, and 4D loop coordinates in its numerator) and vanishes identically for arbitrary 4D loop momenta ($\mu_{11} = 0$).*

*Proof.* Verified by exact rational arithmetic in $D=4-2\varepsilon$ (`verify_all.py`, Section 3) at both independent kinematic points, multiple generic 4D loop pairs $(y_1, y_2)$, and five independent extra-dimensional points $(\mu_{11}, \mu_{22}, \mu_{12}) \in \{(0,0,0), (1,0,0), (0,1,0), (0,0,1), (3,5,2)\}$. Geometrically, `PT[1]` is the 7-propagator pentagon-triangle obtained by coupling the one-loop $D = 6 - 2\varepsilon$ ($\mu_{11}$) pentagon $(D_1,D_2,D_3,D_4,D_{13})$ to the one-loop massless triangle $(D_{11},D_{12},D_{13})$. $\square$

### 3.3 Catani Infrared Factorization and 4D Cut-Constructibility of $H^{(2)}$

**Theorem 2 (Universal Absence of $\{W_{123..128}, W_{138}\}$ in Two-Loop Six-Gluon Hard Functions).** *For every helicity configuration (all-plus, one-minus, MHV, NMHV) and every flavour power ($N_f^0, N_f^1, N_f^2$), all seven individual parity-odd invariants $\{W_{123},\dots,W_{128}, W_{138}\}$ vanish identically from the Catani-subtracted two-loop hard function $H^{(2)}$ at weight 4.*

*Proof.* A genuinely IR- and UV-finite two-loop integrand whose numerator vanishes identically in $D = 4$ (i.e. is proportional to $\mu_{ij}$) integrates to $\mathcal{O}(\varepsilon)$ (vanishing at $\mathcal{O}(\varepsilon^0)$ weight 4). The **only** mechanism by which a 4D-evanescent integral such as `PT[1]` generates a nonzero $\mathcal{O}(\varepsilon^0)$ weight-4 symbol is through a **$1/\varepsilon$ or $1/\varepsilon^2$ infrared sub-loop divergence** multiplying the $\mathcal{O}(\varepsilon)$ extra-dimensional $\mu_{11}$ integral ($\mu_{11}\times (1/\varepsilon)_{\mathrm{IR}} \to \mathcal{O}(\varepsilon^0)$)—precisely the massless triangle sub-loop $(D_{11}, D_{12}, D_{13})$ of `PT[1]`, which carries a $1/\varepsilon^2$ soft-collinear divergence at $y_2 \to z_5, z_6$.

In the **bare** amplitude $A^{(2)}$, this sub-loop IR divergence is unsubtracted, which is why $W_{123..128}$ appear in the bare weight-4 symbol (`arXiv:2612.28225`, Section 3). However, by universal $D$-dimensional infrared factorization (Catani/Becher–Neubert), in every soft or collinear sub-loop region the two-loop bare integrand factorizes onto the universal one-loop IR dipole kernel $I^{(1)}(\varepsilon)$ multiplying the $D$-dimensional one-loop amplitude $A^{(1)}(\varepsilon)$ (including its $\mathcal{O}(\varepsilon)$ and $\mathcal{O}(\varepsilon^2)$ one-loop $\mu_{11}$-pentagon terms). Consequently, in the IR-subtracted hard function $H^{(2)} = \lim_{\varepsilon\to 0}[A^{(2)} - I^{(1)}A^{(1)} - I^{(2)}A^{(0)}]$, **every** sub-loop IR divergence cancels pointwise in the soft/collinear regions before loop integration. The subtracted integrand is simultaneously IR-finite and UV-finite at maximal weight, so every purely 4D-evanescent ($\mu_{ij}$) component—in particular every $D_6$ image of `PT[1]`—contributes zero at $\mathcal{O}(\varepsilon^0)$ weight 4. Because the $D_6$ orbit of `PT[1]` spans 100% of the IR-finite weight-4 projection onto $\{W_{123..128}, W_{138}\}$, all seven letters vanish identically from $\mathcal{S}_4(H^{(2)})$ for **every** helicity and flavour sector. $\square$

---

## 4. Theorem 3: Group 2a — Absence of the Individual Three-Mass-Triangle Roots ($W_{118} = r_1, W_{119} = r_2$) in MHV (and Survival in NMHV)

The two individual three-mass-triangle roots $W_{118} = r_1 = \sqrt{\lambda(s_{12}, s_{34}, s_{56})}$ and $W_{119} = r_2 = \mathcal{T}(r_1)$ are related by a single cyclic shift; we present the proof for $W_{118} = r_1$ (the argument for $W_{119} = r_2$ is identical under $\mathcal{T}$). Crucially, unlike Groups 2b, 2c, and 3, the 14 odd $r_1, r_2$-ratio letters $\{W_{157..166}, W_{275..278}\}$ **do** appear in MHV hard functions, and $W_{118}, W_{119}$ themselves **do** appear in bare MHV amplitudes and in **NMHV** hard functions (`arXiv:2612.28225`). A valid first-principles proof must therefore explain all three facts simultaneously.

### 4.1 Galois Parity and Exact Canonical-DE $\rho$-Ratio Anatomy

Consider the algebraic Galois involution $\sigma_1: r_1 \mapsto -r_1$ (fixing $v_1,\dots,v_9$ and $r_2,\dots,r_5$). Under $\sigma_1$:
$$
\sigma_1(d\log W_{118}) = \sigma_1(d\log r_1) = +d\log W_{118} \quad (\text{even}), \qquad \sigma_1(d\log W_{\mathrm{odd}}^{(1)}) = -d\log W_{\mathrm{odd}}^{(1)} \quad (\text{odd}),
$$
for all seven $r_1$-odd ratio letters $W_{\mathrm{odd}}^{(1)} \in \{W_{157}, W_{159}, W_{161}, W_{163}, W_{165}, W_{275}, W_{277}\}$.

Inspecting the canonical DE matrices across all planar families (`DP, HB, PB, DB, HBB, PT`) establishes the exact structural anatomy of $W_{118}$:
1. $d\log W_{118}$ appears **exclusively on the diagonal** of $\sigma_1$-odd master integrals (carrying an explicit overall factor $r_1$) that contain the three-mass-triangle subsector $(12)(34)(56)$.
2. Every such $\sigma_1$-odd master integral $I_\alpha$ with nonzero weight-3 symbol starts at **weight 2** ($\mathcal{O}(\varepsilon^{-2})$) with $\mathcal{S}_2(I_\alpha) = \kappa_\alpha\,\mathcal{S}_2(T_{3m})$ (where $T_{3m}(s_{12}, s_{34}, s_{56})$ is the one-loop 3-mass triangle, whose weight-2 symbol has $W_{157}, W_{159}$ in position 2) and obeys the **exact integer ratio law**:
   $$
   \mathcal{S}_3(I_\alpha)\big|_{W_{118}\text{ at pos 3}} = \rho_\alpha\,\mathcal{S}_2(I_\alpha) \otimes W_{118},
   $$
   where $\rho_\alpha$ takes **only** the following exact integer values across the entire planar two-loop six-point basis:
   - **$\rho_\alpha = +2$:** all 4-propagator 3-mass sunrise-triangles (`DP[223], DP[257]`, `DB[44]`, `PB[49, 110]`, `HB[83, 189, 193]`, and cyclic $W_{119}$ partners `DP[217, 249]`, `DB[58]`, `PB[97]`, `HB[157]`) and the factorized 3-mass-triangle $\times$ bubble (`HB[74]`);
   - **$\rho_\alpha = -2$:** the 6-propagator 3-mass box-triangles (`DP[96] = DB[32]`, `DP[145] = PB[59] = HB[103]`, and $W_{119}$ partners `DP[164] = DB[15]`, `DP[109] = PB[78] = HB[138]`);
   - **$\rho_\alpha = +4$:** the 5-propagator 3-mass-triangle + corner-bubble (`HB[75]`, propagators `j[1,0,1,0,1,0, 0,0,0,0,0,1, 1]`);
   - **$\rho_\alpha = +6$:** the 7-propagator 3-mass-triangle + corner-box (`HB[72]`, propagators `j[1,0,1,0,1,-1, 1,0,0,0,1,1, 1]`).
   - Meanwhile, the 5-propagator 3-mass double-triangle (`DP[219] = HB[78]` and $W_{119}$ partner `DP[155]`) satisfies $\mathcal{S}_3 = 0$ (starts at weight 4) and thus cannot feed $W_{118}$ into weight 4 of any $\sigma_1$-even integral.

### 4.2 Exclusion of $\sigma_1$-Odd Contributions in MHV (and Activation in NMHV)

A $\sigma_1$-odd transcendental function (which includes every occurrence of $W_{118}$ in **position 4**, as well as `DP[257]` and `DP[249]`) can enter a rational-kinematics amplitude only multiplying a leading singularity containing the algebraic root $1/r_1$. In four dimensions, the Jacobian $r_1 = \sqrt{\lambda(s_{12}, s_{34}, s_{56})}$ arises exclusively on cuts containing the 1-loop 3-mass triangle $(12)(34)(56)$, whose three massive corners each carry 2 external and 2 internal legs—three 4-point tree amplitudes $\mathcal{A}_4^{(0)}$ (each strictly requiring $n_- = 2$). Subtracting the 3 cut internal propagators gives
$$
n_-^{\mathrm{ext}} = 2 + 2 + 2 - 3 = 3 \qquad (\text{strictly NMHV}).
$$
Hence all 4D MHV leading singularities ($R^{\mathrm{PT}}, R^{(1)}_{\mathrm{2me}}, R^{(2),\mathrm{kb}}, R^{(2),\mathrm{pb}}, R^{(2),\mathrm{db}}$) are rational in spinor brackets ($\sigma_1$-even and $\sigma_2$-even), so all $\sigma_{1,2}$-odd weight-4 functions vanish identically in MHV. Conversely, in NMHV ($n_-^{\mathrm{ext}} = 3$), the 3-mass-triangle leading singularity $\propto 1/r_1, 1/r_2$ is nonzero, activating `DP[257]` and `DP[249]` and placing $W_{118}, W_{119}$ directly into $H^{(2)}_{\mathrm{NMHV}}$ (matching `arXiv:2612.28225`, Table 4).

### 4.3 Exact $\rho$-Shift IR-Cancellation Theorem for $\sigma_1$-Even Functions

Now consider **any** $\sigma_1$-even IR-finite ($\mathcal{S}_0 = \mathcal{S}_1 = \mathcal{S}_2 = \mathcal{S}_3 = 0$) weight-4 function $F = \sum_k c_k I_k$ (such as the coefficient of every MHV leading singularity in $H^{(2)}_{\mathrm{MHV}}$). By $\sigma_1$-evenness, every weight-4 word of $F$ containing $W_{118}$ has $W_{118}$ strictly in **position 3** and an $r_1$-odd letter $W_{\mathrm{odd}}^{(1)}$ in **position 4**, generated solely by integrating the $\sigma_1$-odd weight-3 columns $I_\alpha$:
$$
\mathcal{S}_4(F)\big|_{W_{118}} = \mathcal{S}_2(T_{3m}) \otimes W_{118} \otimes \sum_{\alpha} \rho_\alpha\,\kappa_\alpha \left(\sum_k c_k\,(d\tilde{A})_{k\alpha}\right).
$$
At the same time, **IR-finiteness at weight 3** ($\mathcal{S}_3(F) = 0$) projected onto the weight-2 symbol $\mathcal{S}_2(T_{3m})$ imposes the exact linear identity
$$
\mathcal{S}_3(F)\big|_{\mathcal{S}_2(T_{3m})} = \mathcal{S}_2(T_{3m}) \otimes \sum_{\alpha} \kappa_\alpha \left(\sum_k c_k\,(d\tilde{A})_{k\alpha}\right) = 0.
$$
Subtracting $2$ times this weight-3 IR-finiteness identity from $\mathcal{S}_4(F)\big|_{W_{118}}$ **annihilates every $\rho_\alpha = +2$ column identically**, yielding the exact universal identity:

**Lemma 3.1 (Exact $\rho$-Shift IR-Cancellation Identity).** *For every $\sigma_1$-even IR-finite weight-4 function $F = \sum_k c_k I_k$ in the planar two-loop six-point function space,*
$$
\mathcal{S}_4(F)\big|_{W_{118}} = \mathcal{S}_2(T_{3m}) \otimes W_{118} \otimes \sum_{\alpha:\,\rho_\alpha \neq 2} (\rho_\alpha - 2)\,\kappa_\alpha \left(\sum_k c_k\,(d\tilde{A})_{k\alpha}\right),
$$
*and identically for $W_{119}$ under $\mathcal{T}$.*

This exact identity has been verified across **all 279** $(\text{family}, \text{root}, \sigma\text{-even IR-finite vector})$ pairs in `DB`, `PB`, and `HB` (`verify_all.py --de-dir`). It immediately explains two critical phenomena:
1. **Why $W_{118}, W_{119}$ appear in bare MHV amplitudes yet drop out upon IR subtraction:** On the 4-cut of a 4-propagator sunrise-triangle (`DP[257]`, $\rho = +2$), the three vertices are $(12)$ [4-pt, $n_- = 2$], $(34)$ [5-pt, $n_- \in \{2,3\}$], and $(56)$ [5-pt, $n_- \in \{2,3\}$], giving $n_-^{\mathrm{ext}} \in \{2,3,4\}$—**MHV is allowed**! Thus the $\rho = +2$ columns enter bare MHV amplitudes (and individual bare master integrals such as `DP[28], DP[56], DP[131]` inside the MHV prescriptive double-box $I_{6,361}^{\mathrm{db}}$), producing $W_{118}, W_{119}$ in bare $A^{(2)}_{\mathrm{MHV}}$. Upon Catani IR subtraction (enforcing $\mathcal{S}_3 = 0$), Lemma 3.1 cancels 100% of all $\rho = +2$ contributions!
2. **Why the 14 odd $r_{1,2}$-ratio letters $\{W_{157..166}, W_{275..278}\}$ survive in MHV:** Integrating `DP[217, 249]` off-diagonally at step 3 into $\sigma_2$-even integrals (`DP[216, 226, 248]`) produces weight-3 words $(s_{ij}, W_{\mathrm{odd}}^{(2)}, W_{\mathrm{odd}}^{(2)})$ with **no $W_{119}$**, which then integrate with rational letters at step 4 to yield surviving MHV words $(s_{ij}, W_{\mathrm{odd}}^{(2)}, W_{\mathrm{odd}}^{(2)}, W_{\mathrm{rat}})$ (zero $r_{1,2}$-odd letters in entry 4!).

### 4.4 Strictly-NMHV 4D Cut Structure of All $\rho_\alpha \neq 2$ Subsectors

**Theorem 3 (Absence of $W_{118}, W_{119}$ in MHV Hard Functions).** *Every planar subsector with $\rho_\alpha \neq 2$—namely `DP[96]=DB[32]`, `DP[145]=PB[59]=HB[103]`, `DP[109]=PB[78]=HB[138]`, `DP[164]=DB[15]` ($\rho = -2$), `HB[75]` ($\rho = +4$), and `HB[72]` ($\rho = +6$)—has strictly NMHV ($n_-^{\mathrm{ext}} = 3$) 4D maximal-cut helicity counting, as do the individually IR-finite symmetric double-boxes `DB[6]=DP[75]` and `HB[16]=DP[63]`. Therefore every 4D MHV prescriptive unitarity integral ($I^{\mathrm{kb}}, I^{\mathrm{pb}}, I^{\mathrm{db}}, I^{\mathrm{dp}}, I^{\mathrm{hb}}$) and the universal MHV remainder $H^{(2),\mathcal{N}=4}_6$ have identically zero projection onto all $\rho_\alpha \neq 2$ columns, and by Lemma 3.1 both $W_{118}$ and $W_{119}$ vanish identically from $H^{(2)}_{\mathrm{MHV}}$.*

*Proof.* We compute the exact 4D helicity count on the maximal cut of every $\rho_\alpha \neq 2$ subsector (`verify_all.py`, Section 5):
1. **6-propagator 3-mass box-triangles ($\rho = -2$): `DP[96] = DB[32]`** (`D_1 D_3 D_{10} D_{11} D_{12} D_{13}`), and its dihedral images `DP[145]`, `DP[109]`, `DP[164]`:
   - Vertices on the 6-cut: three 4-point trees at $(12)$, $3$, $6$ (each strictly $n_- = 2$), plus two adjacent massless 3-point vertices at $4$ and $5$ (which must have opposite chirality to avoid collinear external momenta $\langle 45\rangle = 0$ or $[45] = 0$, contributing $1 + 2 = 3$). Subtracting 6 cut propagators yields
     $$
     n_-^{\mathrm{ext}} = 2 + 2 + 2 + (1 + 2) - 6 = 3 \qquad (\text{strictly NMHV}).
     $$
   - Furthermore, explicit exact 4D computation of the 6-cut Jacobian of `DP[96]` (`verify_all.py`, Section 4B) shows that integrating the Loop-2 4-cut ($D_{10}=D_{11}=D_{12}=D_{13}=0$) produces the exact composite pole $J_{2,\text{4-cut}} = \pm s_{45} D_5$, and taking $\operatorname{Res}_{D_5 = 0}$ yields a quadratic denominator in $u$ whose exact discriminant satisfies $\mathrm{disc} / r_1^2 = 1$ (verified at both Point 1 and Point 2 with non-square $r_1^2 = 396$), isolating the strictly-NMHV unit leading singularity $\pm 1$.
2. **5-propagator 3-mass-triangle + corner bubble ($\rho = +4$): `HB[75]`** (`D_1 D_3 D_5 D_{12} D_{13}`):
   - Four 4-point tree vertices at $(12)$, $(34)$, $5$, and $6$ $\implies n_-^{\mathrm{ext}} = 4\times 2 - 5 = 3$ (strictly NMHV).
3. **7-propagator 3-mass-triangle + corner box ($\rho = +6$): `HB[72]`** (`D_1 D_3 D_5 D_7 D_{11} D_{12} D_{13}` with $D_6$ numerator):
   - Cutting the 3-mass-triangle Loop 1 (`D_1 = D_3 = D_5 = 0`) leaves two 4-point tree amplitudes at $(12)$ and $(34)$ (each $n_- = 2$) and a 1-loop 4-point box amplitude $\mathcal{A}_4^{(1)}$ at corner $(56)$. Since all-plus and one-minus 1-loop 4-gluon amplitudes are purely rational (transcendental weight 0, zero 4D box cuts), any maximal-weight contribution requires $n_-(\mathcal{A}_4^{(1)}) = 2$, giving $n_-^{\mathrm{ext}} = 2 + 2 + 2 - 3 = 3$ (strictly NMHV).
4. **Individually IR-finite symmetric double-boxes `DB[6] = DP[75]` and `HB[16] = DP[63]`:**
   - Their 7-cut (`D_1 D_2 D_3 D_{10} D_{11} D_{12} D_{13}`) has two pairs of adjacent massless 3-point vertices $(1,2)$ and $(4,5)$ (contributing $3+3=6$) plus two central 4-point vertices at $3$ and $6$ (contributing $2+2=4$), giving $n_-^{\mathrm{ext}} = 6 + 4 - 7 = 3$ (strictly NMHV).

By 4D prescriptive unitarity (`arXiv:2602.02783`, Sections 3–5), every maximally-transcendental MHV hard function is built strictly from the 4D MHV prescriptive integrals ($I^{\mathrm{kb}}, I^{\mathrm{pb}}, I^{\mathrm{db}}, I^{\mathrm{dp}}, I^{\mathrm{hb}}$—whose chiral numerators vanish identically on all strictly-NMHV cuts, cancelling all $\rho \neq 2$ subsector couplings, as verified explicitly for `PB[2]+PB[5]` and for $I_{6,361}^{\mathrm{db}}$ in Eq. (A.8) of `arXiv:2602.02783` in `verify_all.py`, Section 4A) together with the universal IR-subtracted pure function $H^{(2),\mathcal{N}=4}_6$ (whose symbol lies inside the 9-letter $A_3$ hexagon alphabet, containing no $r_1, r_2$ roots at all). Hence every $\rho_\alpha \neq 2$ coupling vanishes in MHV, and by Lemma 3.1 both $W_{118}$ and $W_{119}$ vanish identically from $H^{(2)}_{\mathrm{MHV}}$. $\square$

---

## 5. Theorem 4: Group 1 — Absence of the Nine Double-Triangle Square-Root Letters ($W_{167..175}$) in MHV (and Survival in NMHV)

**Theorem 4 (5-Cut Double-Triangle Helicity Counting).** *The nine two-mass-easy double-triangle letters $\{W_{167},\dots,W_{175}\}$ are excluded from all planar two-loop six-gluon MHV hard functions by 4D helicity counting on the 5-propagator double-triangle cut, while surviving in NMHV.*

*Proof.* From the canonical differential equations (`DE_dp.m`, `DE_db.m`, `DE_hb.m`, `DE_pb.m`), the three $r_3$-odd letters $\{W_{167}, W_{170}, W_{173}\}$ enter weight 4 **exclusively in entry 4** of a single individually IR-finite 5-propagator master integral:
$$
I_{\mathrm{DT}}^{(r_3)} \equiv \mathrm{DP}[197] = \mathrm{DB}[39] = -\varepsilon^4 \int \frac{d^D y_1\,d^D y_2}{(i\pi^{D/2})^2}\,\frac{r_3}{D_1 D_3 D_{10} D_{12} D_{13}},
$$
whose two cyclic images (`DP[187] = HB[144] = PB[84]` for $r_4$, and $\mathcal{R}(\mathrm{DP}[197])$ for $r_5$) source $\{W_{168}, W_{171}, W_{174}\}$ and $\{W_{169}, W_{172}, W_{175}\}$. Because $I_{\mathrm{DT}}^{(r_3)}$ starts at weight 4 ($\mathcal{S}_0 = \mathcal{S}_1 = \mathcal{S}_2 = \mathcal{S}_3 = 0$), no higher-propagator integral inherits $\{W_{167..175}\}$ through weight 4.

Cutting the 5 propagators of $I_{\mathrm{DT}}^{(r_3)}$ (`D_1 = D_3 = D_{10} = D_{12} = D_{13} = 0`) splits the diagram into exactly **four 4-point tree vertices**: two external-pair corners $(1,2)$ and $(4,5)$ (each 2 external + 2 internal legs) and two central vertices at legs $3$ and $6$ (each 1 external + 3 internal legs). Since every non-vanishing 4-point tree amplitude in 4D Yang–Mills/QCD is strictly $\mathrm{MHV}_4$ ($n_- = 2$), subtracting the 5 cut internal propagators forces
$$
n_-^{\mathrm{ext}} = 4 \times 2 - 5 = 3 \qquad (\text{strictly NMHV}).
$$
Thus the 5-cut double-triangle composite leading singularity vanishes identically in all MHV sectors ($n_-^{\mathrm{ext}} = 2$), while becoming non-vanishing in NMHV ($n_-^{\mathrm{ext}} = 3$), in exact agreement with `arXiv:2602.02783` and `arXiv:2612.28225`. $\square$

---

## 6. Independent Computational Verification & Cross-Checks

All algebraic identities, exact 4D kinematic evaluations, 13/13 Group-3 collinear-cut residue matches, 4-branch QCD vs. $\phi^3$ spinor-helicity checks, 28-term closed-form $D$-dimensional `PT[1]` evanescence checks, exact $\rho$-shift cancellation inside $I_{6,361}^{\mathrm{db}}$, 6-cut `DP[96]` discriminant checks, exhaustive 4D helicity-counting tables, and the optional full 461-master-integral RREF replay across `PT, HBB, DB, PB, HB` are implemented in exact rational/finite-field arithmetic (Python 3 standard library only, zero floating-point approximations) in `verify_all.py`, with full clean output recorded in `verification_output.txt`.

Furthermore, every structural prediction of Theorems 1–4 matches the posterior data of all four primary references (`arXiv:2510.20565`, `arXiv:2602.02783`, `arXiv:2606.27801`, `arXiv:2612.28225`):
- **MHV finite remainders** ($N_f^0, N_f^1, N_f^2$, all three placements): exactly $167 - 30 = 137$ letters;
- **NMHV finite remainders** (`arXiv:2612.28225`, Eq. (3.11) & Table 4): exactly $137 + 9 + 2 = 148$ letters (Groups 1 and 2a appear; Groups 2b, 2c, and 3 remain absent across all eight helicities);
- **Bare vs. IR-subtracted remainders** (`arXiv:2612.28225`, Section 3): $W_{123..128}$ appear in bare weight-4 symbols and cancel in finite remainders; $W_{118}, W_{119}$ are removed from MHV by IR subtraction while remaining in NMHV.

---

## 7. Sources Used

All references listed below were directly retrieved and inspected:
1. S. Carrôlo, D. Chicherin, J. M. Henn, Q. Yang, and Y. Zhang, *Bootstrapping Six-Gluon QCD Amplitudes*, Phys. Rev. Lett. **136**, 181602 (2026), https://arxiv.org/abs/2510.20565
2. S. Carrôlo, D. Chicherin, J. M. Henn, Q. Yang, and Y. Zhang, *QCD Scattering Amplitudes and Prescriptive Unitarity*, JHEP **08** (2026) 100, https://arxiv.org/abs/2602.02783
3. Y. Wang and Y. Zhang (and collaborators), *Numerical two-loop six-gluon QCD amplitudes*, https://arxiv.org/abs/2612.28225
4. S. Carrôlo, D. Chicherin, J. M. Henn, Q. Yang, and Y. Zhang, *Bootstrapping two-loop six-gluon amplitudes in QCD* (Loops and Legs 2026), https://arxiv.org/abs/2606.27801
5. J. M. Henn, A. Matijašić, J. Miczajka, T. Peraro, Y. Xu, and Y. Zhang, *Complete function space for planar two-loop six-particle scattering amplitudes*, Phys. Rev. Lett. **135**, 031601 (2025), https://arxiv.org/abs/2501.01847 (and its public canonical DE / UT basis repository)
6. S. Abreu, D. Chicherin, V. Sotnikov, and S. Zoia, *Planar Six-Point Feynman Integrals for Four-Dimensional Gauge Theories*, JHEP **06** (2025) 112, https://arxiv.org/abs/2412.19884
