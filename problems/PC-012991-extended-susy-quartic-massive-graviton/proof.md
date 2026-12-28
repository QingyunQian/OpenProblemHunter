# Extended Supersymmetry and the Quartic Massive-Graviton Potential (PC-12991)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** Physics Commons `PC-12991` (*Extended supersymmetry and the quartic massive-graviton potential*)  
**Answer:** **No.** For tree-level four-graviton scattering of a single isolated four-dimensional massive spin-2 long multiplet with zero central charges and either $\mathcal{N}=4$ (16 supercharges) or $\mathcal{N}=3$ (12 supercharges) supersymmetry, the massive supersymmetry Ward identities (SWIs) do **not** force the zero-derivative four-graviton potential onto the one-dimensional ghost-free de Rham–Gabadadze–Tolley (dRGT) affine line—even if one restricts to strictly $SU(\mathcal{N})_R \times U(1)_R$-invariant superamplitudes and forbids all higher-derivative ($\ge 2$-derivative beyond Einstein–Hilbert) four-graviton contact operators. Furthermore, allowing non-$R$-singlet cubic superamplitudes with vanishing three-graviton projection **does** alter the four-graviton $s,t,u$-channel pole sum (exclusively through massive spin-0 scalar exchanges; no non-$R$-singlet spin-1 exchanges exist) without imposing any restriction on the two-dimensional zero-derivative quartic graviton potential.

---

## Executive Summary of Main Theorems

Working in four-dimensional Minkowski space with mostly-plus metric $\eta_{\mu\nu} = \operatorname{diag}(-1,+1,+1,+1)$, canonical metric perturbation $g_{\mu\nu} = \eta_{\mu\nu} + \frac{2}{M_P}h_{\mu\nu}$, and the dRGT potential built from $K^\mu{}_\nu = \delta^\mu{}_\nu - \left(\sqrt{g^{-1}\eta}\right)^\mu{}_\nu$ without cosmological constant or linear tadpole [1, 2, 3], we prove four main theorems:

1. **Theorem 1 (Exact dRGT $\mathcal{O}(h^4)$ expansion, affine line, and $\Lambda_3$ vs $\Lambda_4$ high-energy benchmark; Section 1).**  
   For transverse-traceless perturbations ($h^\mu{}_\mu = 0$, $\partial^\mu h_{\mu\nu} = 0$), the dRGT potential expands to
   $$
   \mathcal{L}_{\mathrm{pot}}\Big|_{\mathrm{TT}}
   = -\frac{m^2}{2}\operatorname{tr}(h^2)
   + \left(\alpha_3 + \frac{3}{2}\right)\frac{m^2}{M_P}\operatorname{tr}(h^3)
   + \frac{m^2}{M_P^2}\Big[A_1\,\operatorname{tr}(h^4) + A_2\,\big(\operatorname{tr}(h^2)\big)^2\Big]
   + \mathcal{O}(h^5),
   $$
   where
   $$
   A_1 = -\frac{29}{8} - \frac{9}{2}\alpha_3 - 3\alpha_4, \qquad
   A_2 = \frac{13}{8} + \frac{9}{4}\alpha_3 + \frac{3}{2}\alpha_4.
   $$
   Eliminating $\alpha_4$ yields the exact one-dimensional ghost-free dRGT affine line
   $$
   L_{\mathrm{dRGT}}:\qquad A_1 + 2A_2 = -\frac{3}{8},
   $$
   which is independent of both $\alpha_4$ and $\alpha_3$. At the unique $\mathcal{N}=4$ cubic coupling $\alpha_3 = -1/2$ ($c_3 = 1/4$), $(A_1, A_2) = (-\frac{11}{8} - 3\alpha_4,\; \frac{1}{2} + \frac{3}{2}\alpha_4)$. Including Einstein–Hilbert (EH) exchange and quartic contact terms, the longitudinal helicity-0 amplitude behaves at high energy $E \gg m$ as
   $$
   \mathcal{M}_4(0,0;0,0)
   = \frac{A_1 + 2A_2 + \frac{3}{8}}{18 m^6 M_P^2}\left(s^2 + t^2 + u^2\right)^2
   - \frac{1 + 2\alpha_3 + 9\alpha_3^2 - 16\alpha_4}{6 m^4 M_P^2}\,stu
   + \mathcal{O}(E^4).
   $$
   Thus the $\Lambda_4 = (m^3 M_P)^{1/4}$ growth $\mathcal{O}(E^8)$ cancels if and only if $(A_1, A_2) \in L_{\mathrm{dRGT}}$, leaving $\Lambda_3 = (m^2 M_P)^{1/3}$ growth $\mathcal{O}(E^6)$ (which further drops to $\mathcal{O}(E^4)$ at the Galileon-decoupled points $16\alpha_4 = 1 + 2\alpha_3 + 9\alpha_3^2$).

2. **Theorem 2 (Constructive disproof via exact local $\mathcal{N}=4$ and $\mathcal{N}=3$ contact superamplitudes $\mathcal{O}_1, \mathcal{O}_2$; Section 3).**  
   In 4D massive on-shell superspace [1, 4, 5], let $\eta^I_{a,ij} \equiv \eta^I_{a,i} - \frac{1}{m}[i^I j_J]\eta^J_{a,j}$ be the $Q$-invariant massive pair Grassmann variable ($Q^b_\alpha \eta^I_{a,ij} = 0$) and define the $SU(\mathcal{N})_R$-symmetric, little-group-singlet pair bilinear
   $$
   T^{(ij)}_{ab} \equiv \frac{1}{2}\,\epsilon_{IJ}\,\eta^J_{a,ij}\,\eta^I_{b,ij} = T^{(ij)}_{ba}.
   $$
   We prove the exact $SL(2,\mathbb{C})$ exchange identity $T^{(ji)}_{ab} = +T^{(ij)}_{ab}$ for all on-shell momenta, and construct two purely local (polynomial in massive spinor-helicity variables, zero kinematic poles), $S_4$-Bose-symmetric, $SU(4)_R \times U(1)_R$-invariant, 16-supercharge $\mathcal{N}=4$ four-point contact superamplitudes:
   $$
   \mathcal{O}_1^{\mathcal{N}=4}
   = \frac{1}{4!}\,\delta^{(8)}(Q^\dagger)\,\epsilon^{a_1 a_2 a_3 a_4}\epsilon^{b_1 b_2 b_3 b_4}
   \Big[T^{(12)}_{a_1 b_1}T^{(23)}_{a_2 b_2}T^{(34)}_{a_3 b_3}T^{(41)}_{a_4 b_4} + (2\text{ other }4\text{-cycles})\Big],
   $$
   $$
   \mathcal{O}_2^{\mathcal{N}=4}
   = \frac{1}{4!}\,\delta^{(8)}(Q^\dagger)\,\epsilon^{a_1 a_2 a_3 a_4}\epsilon^{b_1 b_2 b_3 b_4}
   \Big[T^{(12)}_{a_1 b_1}T^{(12)}_{a_2 b_2}T^{(34)}_{a_3 b_3}T^{(34)}_{a_4 b_4} + (2\text{ other }2+2\text{ pairings})\Big].
   $$
   By an **exact symbolic evaluation** of the 16-variable Grassmann integral, their four-graviton projections are **purely zero-derivative and strictly diagonal**:
   $$
   \mathcal{O}_1^{\mathcal{N}=4}\Big|_{hhhh} = 240\,m^2\,\mathcal{K}_1, \qquad
   \mathcal{O}_2^{\mathcal{N}=4}\Big|_{hhhh} = 240\,m^2\,\mathcal{K}_2,
   $$
   where $\mathcal{K}_1$ and $\mathcal{K}_2$ are the exact four-graviton Feynman contact vertices of $\frac{m^2}{M_P^2}\operatorname{tr}(h^4)$ and $\frac{m^2}{M_P^2}[\operatorname{tr}(h^2)]^2$ (with $M_P = 1$), with **zero** cross-mixing and **zero** $\ge 2$-derivative contamination. Truncating the fourth supersymmetry flavor via
   $$
   \mathcal{O}_k^{\mathcal{N}=3;\; I_1 I_2 I_3 I_4}
   \equiv \frac{\partial^4}{\partial\eta_{4,1,I_1}\,\partial\eta_{4,2,I_2}\,\partial\eta_{4,3,I_3}\,\partial\eta_{4,4,I_4}}\,\mathcal{O}_k^{\mathcal{N}=4}\Bigg|_{\eta_4 = 0}
   \qquad (k = 1,2)
   $$
   produces two purely local, $S_4$-Fermi-antisymmetric, $SU(3)_R \times U(1)_R$-invariant, 12-supercharge $\mathcal{N}=3$ superamplitudes with the identical pure zero-derivative projections onto $\mathcal{K}_1$ and $\mathcal{K}_2$. Consequently, adding arbitrary linear combinations $\delta A_1 \widehat{\mathcal{O}}_1 + \delta A_2 \widehat{\mathcal{O}}_2$ shifts $(A_1, A_2)$ freely over all of $\mathbb{R}^2$ without violating any massive SWI, locality, crossing symmetry, or $SU(\mathcal{N})_R \times U(1)_R$ invariance.

   Moreover, projecting onto the Clifford-vacuum scalars $(\phi, \tilde\phi)$ reveals an exact physical signature of the dRGT line: for $\widehat{\mathcal{O}}_k^{\mathcal{N}=4} \equiv \frac{1}{240 m^2 M_P^2}\mathcal{O}_k^{\mathcal{N}=4}$,
   $$
   \Delta\mathcal{M}_4^{\mathrm{canon}}(\phi_1,\phi_2,\tilde\phi_3,\tilde\phi_4)\Big|_{\delta A_1 \widehat{\mathcal{O}}_1 + \delta A_2 \widehat{\mathcal{O}}_2}
   = \frac{8 m^2}{M_P^2}\big(\delta A_1 + 2\,\delta A_2\big).
   $$
   Along the ghost-free dRGT direction $\delta A_1 + 2\delta A_2 = 0$, the four-scalar contact amplitude vanishes identically, whereas stepping off $L_{\mathrm{dRGT}}$ turns on a renormalizable $\frac{2m^2\delta}{M_P^2}|\phi|^4$ scalar potential in exact proportion to the $\Lambda_4$ graviton growth $\delta = A_1 + 2A_2 + \frac{3}{8}$.

3. **Theorem 3 (Complete $R$-singlet multiplet-exchange pole sums, pointwise SWI ranks, and exact superamplitude lifts; Section 4).**  
   At any generic four-point massive kinematic configuration, the image of all massive four-point superamplitudes inside the 625-dimensional four-graviton polarization space has exact rank **105/625** for $\mathcal{N}=4$ (520 exact linear SWI constraints, matching $\dim V_{(4,4)}(SU(4)) = 105$ with the 21-dimensional Plücker ideal in $\mathrm{Sym}^4(\mathbb{C}^6)$ lying in the kernel) and **345/625** for $\mathcal{N}=3$ (280 exact linear SWI constraints).
   - **$\mathcal{N}=4$ ($R$-singlet, unique cubic value $\alpha_3 = -1/2$):** The graviton $h^{IJKL}$ is the unique $\mathbf{1}_0$ state in the 256-state long multiplet, so the $R$-singlet pole sum is pure massive graviton exchange. Separately, graviton exchange $\mathcal{M}_4^{\mathrm{exch}}$ and the EH quartic contact vertex $\mathcal{M}_4^{\mathrm{EH}4}$ violate the 520 SWIs by $30\%$ and $35\%$, respectively, while their sum $\mathcal{M}_4^{\mathrm{EH}+\mathrm{dRGT}}(\alpha_3 = -1/2; A_1, A_2)$ satisfies all 520 SWIs identically for **every** $(A_1, A_2) \in \mathbb{R}^2$ (and fails by $\mathcal{O}(1)$ for $\alpha_3 \neq -1/2$). Inverting the bijective rank-105 map yields the exact, spurious-pole-free $\mathcal{N}=4$ superamplitude lift of dRGT, whose scalar partner amplitude is the exact crossing-symmetric rational function
     $$
     \mathcal{M}_4^{\mathrm{canon}}(\phi_1,\phi_2,\tilde\phi_3,\tilde\phi_4)
     = -\frac{1}{M_P^2}\left(s^2 - 3m^2 s + \frac{3}{2}m^4\right)\left(\frac{1}{t-m^2} + \frac{1}{u-m^2}\right)
     + \frac{8m^2}{M_P^2}\left(A_1 + 2A_2 + \frac{3}{8}\right),
     $$
     whose $t$-channel residue $\frac{3}{2}m^4 P_2(\cos\theta_t)$ is pure spin-2 minimal graviton exchange.
   - **$\mathcal{N}=3$ ($R$-singlet, arbitrary $\alpha_3 \in \mathbb{R}$):** The 64-state long multiplet contains two $\mathbf{1}_0$ bosons: the massive graviton $h^{IJKL}$ and a massive axial vector $\gamma^{IJ}$. For $\alpha_3 = -1/2$ ($\beta_1 = 0$ in EJP [1]), $A_3(h,h,\gamma) = 0$. For $\alpha_3 \neq -1/2$, $\mathcal{N}=3$ supersymmetry forces a nonzero, **purely parity-odd, 1-derivative Chern–Simons-like coupling**
     $$
     \mathcal{L}_{hh\gamma}^{\mathcal{N}=3} = \frac{\sqrt{6}\left(\alpha_3 + \frac{1}{2}\right)}{M_P}\,\epsilon^{\mu\nu\rho\sigma} h_{\mu\alpha}\,\partial_\nu h^\alpha{}_\rho\,\gamma_\sigma,
     $$
     which couples exclusively to the 2 transverse polarizations of $\gamma$ (exact rank-2 residue) and adds the unitary exchange amplitude
     $$
     \mathcal{M}_4^{(\gamma)}(\alpha_3)
     = -\frac{6\left(\alpha_3 + \frac{1}{2}\right)^2}{M_P^2}\sum_{c \in \{s,t,u\}}\frac{J_{1,c,L}^\sigma\,\Pi_{\sigma\tau}(P_c)\,J_{1,c,R}^\tau}{P_c^2 + m^2},
     \qquad
     J_1^\sigma(h_1, h_2) = \epsilon^{\mu\nu\rho\sigma} h_{1,\mu\alpha} h_2^\alpha{}_\rho (p_2 - p_1)_\nu.
     $$
     Pure graviton exchange plus EH fails the 280 $\mathcal{N}=3$ SWIs whenever $\alpha_3 \neq -1/2$, whereas adding $\mathcal{M}_4^{(\gamma)}(\alpha_3)$ restores all 280 SWIs identically for **all** $\alpha_3 \in \mathbb{R}$ and **all** $(A_1, A_2) \in \mathbb{R}^2$. Moreover, $\mathcal{M}_4^{(\gamma)}(\alpha_3)$ scales as $\mathcal{O}(E^4)$ in $(0,0;0,0)$ and at most $\mathcal{O}(E^6)$ ($\Lambda_3$) across all 625 polarizations, so $\gamma$-exchange neither spoils $\Lambda_3$ nor shifts the ghost-free line $L_{\mathrm{dRGT}}$.

4. **Theorem 4 (Exhaustive classification of non-$R$-singlet cubic superamplitudes and their impact on the four-graviton pole sum; Section 5).**  
   Every non-$R$-singlet cubic superamplitude automatically satisfies $\mathcal{A}_3|_{hhh} = 0$ because $h$ is an $R$-singlet. Classifying all $S_3$-super-symmetric non-$R$-singlet bosonic cubic superamplitudes reveals that they **do** alter the four-graviton pole sum—**exclusively via spin-0 scalar exchanges**:
   - **$\mathcal{N}=4$ (all 8 non-$R$-singlet bosonic sectors):** The 3 spin-1 sectors ($\mathbf{6}_{+2}, \mathbf{15}_0, \mathbf{6}_{-2}$; $j_1 = 1$) admit **zero** $S_3$-Bose-symmetric solutions (the unique symmetric rank-2 little-group tensor $S_1^{IJ} = \{1^I 1^J\} + \{1^J 1^I\}$ is strictly $S_3$-antisymmetric). Each of the 5 spin-0 sectors ($\mathbf{1}_{+4}, \mathbf{10}_{+2}, \mathbf{20}'_0, \overline{\mathbf{10}}_{-2}, \mathbf{1}_{-4}$; $j_1 = 0$) admits **one** unique $S_3$-Bose-symmetric solution $\delta^{(8)}(Q^\dagger)(T^{(12)})^k$ ($k=0,1,2,3,4$) with $A_3(h_1,h_2,\phi^{(k)}_3) \propto \langle\mathbf{12}\rangle^{4-k}[\mathbf{12}]^k$. In particular, $k=2$ ($\mathbf{20}'_0$) yields the zero-derivative dilaton coupling $\operatorname{tr}(h_1 h_2)\phi_3$, producing the four-graviton scalar-exchange pole sum $\sum_c \operatorname{tr}(h_i h_j)\operatorname{tr}(h_k h_l)/(s_c - m^2)$, whose exact $\mathcal{N}=4$ superamplitude is $\delta^{(8)}(Q^\dagger)\epsilon\epsilon\big[T^{(12)2}T^{(34)2}/(s-m^2) + (t) + (u)\big]$.
   - **$\mathcal{N}=3$ (all 3 non-$R$-singlet bosonic sectors $\mathbf{3}_{+2}, \mathbf{8}_0, \overline{\mathbf{3}}_{-2}$; all $j_1 = 1/2$):** Each sector admits **one** unique $S_3$-Fermi-antisymmetric solution (out of 6 independent brace-tensor structures), whose vector coupling $A_3(h_1,h_2,\gamma_3)$ vanishes identically and whose scalar coupling is $A_3(h_1,h_2,\phi_3) \propto \langle\mathbf{12}\rangle^{3-k}[\mathbf{12}]^{k+1}$ ($k=0,1,2$; $k=1$ in $\mathbf{8}_0$ again produces the zero-derivative dilaton coupling).
   - Because $\mathcal{O}_1, \mathcal{O}_2$ remain independent local contact deformations in every case, allowing non-$R$-singlet cubic superamplitudes does not constrain $(A_1, A_2)$ onto the ghost-free dRGT line.

---

## 1. Exact dRGT Potential Expansion, Affine Line, and Four-Graviton Benchmark

### 1.1 Action and Exact Perturbative Expansion to $\mathcal{O}(h^4)$

Following Engelbrecht, Jones, and Paranjape [1] (eqs. (1.1)–(1.2)), we work in four spacetime dimensions with mostly-plus Minkowski metric $\eta_{\mu\nu} = \operatorname{diag}(-1,+1,+1,+1)$ and Einstein–Hilbert plus dRGT action without cosmological constant or linear tadpole:
$$
S_{\mathrm{dRGT}} = \frac{M_P^2}{2}\int d^4 x\,\sqrt{-g}\Big(R[g] + m^2\big[S_2(K) + \alpha_3\,S_3(K) + \alpha_4\,S_4(K)\big]\Big),
\tag{1.1}
$$
where $K^\mu{}_\nu = \delta^\mu{}_\nu - \left(\sqrt{g^{-1}\eta}\right)^\mu{}_\nu$ and $S_n(K) = n!\,e_n(K)$ are the normalized elementary symmetric polynomials of the eigenvalues of $K$:
$$
\begin{aligned}
S_2(K) &= 2 e_2(K) = [K]^2 - [K^2], \\
S_3(K) &= 6 e_3(K) = [K]^3 - 3[K][K^2] + 2[K^3], \\
S_4(K) &= 24 e_4(K) = [K]^4 - 6[K]^2[K^2] + 8[K][K^3] + 3[K^2]^2 - 6[K^4],
\end{aligned}
\tag{1.2}
$$
with $[M] \equiv \operatorname{tr}(M) = M^\mu{}_\mu$. Expanding the metric around Minkowski space as
$$
g_{\mu\nu} = \eta_{\mu\nu} + H_{\mu\nu}, \qquad H_{\mu\nu} \equiv \frac{2}{M_P}\,h_{\mu\nu},
\tag{1.3}
$$
and denoting the mixed tensor $H^\mu{}_\nu \equiv \eta^{\mu\rho} H_{\rho\nu}$, we have $g^{-1}\eta = (I + H)^{-1} = I - H + H^2 - H^3 + H^4 + \mathcal{O}(H^5)$. Using the exact binomial expansion $(1+x)^{-1/2} = \sum_{n=0}^\infty \binom{-1/2}{n} x^n$, the building-block matrix $K = I - (I+H)^{-1/2}$ expands to fourth order as
$$
K = \frac{1}{2}H - \frac{3}{8}H^2 + \frac{5}{16}H^3 - \frac{35}{128}H^4 + \mathcal{O}(H^5).
\tag{1.4}
$$
For a transverse-traceless (TT) on-shell perturbation ($[H] = 0$, $\partial^\mu H_{\mu\nu} = 0$), the volume element and traces of powers of $K$ simplify to
$$
\sqrt{-g} = \exp\!\left(\frac{1}{2}\operatorname{tr}\ln(I+H)\right)
= 1 - \frac{1}{4}[H^2] + \frac{1}{6}[H^3] - \frac{1}{8}[H^4] + \frac{1}{32}[H^2]^2 + \mathcal{O}(H^5),
\tag{1.5}
$$
$$
\begin{aligned}
[K] &= -\frac{3}{8}[H^2] + \frac{5}{16}[H^3] - \frac{35}{128}[H^4] + \mathcal{O}(H^5), \\
[K^2] &= \frac{1}{4}[H^2] - \frac{3}{8}[H^3] + \frac{29}{64}[H^4] + \mathcal{O}(H^5), \\
[K^3] &= \frac{1}{8}[H^3] - \frac{9}{32}[H^4] + \mathcal{O}(H^5), \\
[K^4] &= \frac{1}{16}[H^4] + \mathcal{O}(H^5).
\end{aligned}
\tag{1.6}
$$
Substituting (1.5)–(1.6) into (1.2) yields the exact TT expansions of $\sqrt{-g}\,S_n(K)$ through $\mathcal{O}(H^4)$:
$$
\begin{aligned}
\sqrt{-g}\,S_2(K)\Big|_{\mathrm{TT}} &= -\frac{1}{4}[H^2] + \frac{3}{8}[H^3] - \frac{29}{64}[H^4] + \frac{13}{64}[H^2]^2 + \mathcal{O}(H^5), \\
\sqrt{-g}\,S_3(K)\Big|_{\mathrm{TT}} &= \frac{1}{4}[H^3] - \frac{9}{16}[H^4] + \frac{9}{32}[H^2]^2 + \mathcal{O}(H^5), \\
\sqrt{-g}\,S_4(K)\Big|_{\mathrm{TT}} &= -\frac{3}{8}[H^4] + \frac{3}{16}[H^2]^2 + \mathcal{O}(H^5).
\end{aligned}
\tag{1.7}
$$
Notice that $\sqrt{-g}\,S_4(K)|_{\mathrm{TT}} = \frac{3}{16}([H^2]^2 - 2[H^4]) + \mathcal{O}(H^5)$ is strictly proportional to the single combination $-2[H^4] + [H^2]^2$. Substituting $H = \frac{2}{M_P}h$ (so $[H^2] = \frac{4}{M_P^2}[h^2]$, $[H^3] = \frac{8}{M_P^3}[h^3]$, $[H^4] = \frac{16}{M_P^4}[h^4]$) into $\mathcal{L}_{\mathrm{pot}} = \frac{M_P^2 m^2}{2}\sqrt{-g}(S_2 + \alpha_3 S_3 + \alpha_4 S_4)$ gives:

**Theorem 1 (Exact dRGT TT Potential and Affine Line).**  
*For transverse-traceless fluctuations $h_{\mu\nu}$, the dRGT potential (1.1) expands through quartic order as*
$$
\mathcal{L}_{\mathrm{pot}}^{(2)}\Big|_{\mathrm{TT}} = -\frac{m^2}{2}\operatorname{tr}(h^2), \qquad
\mathcal{L}_{\mathrm{pot}}^{(3)}\Big|_{\mathrm{TT}} = \left(\alpha_3 + \frac{3}{2}\right)\frac{m^2}{M_P}\operatorname{tr}(h^3),
\tag{1.8}
$$
$$
\mathcal{L}_{\mathrm{pot}}^{(4)}\Big|_{\mathrm{TT}} = \frac{m^2}{M_P^2}\Big[A_1\,\operatorname{tr}(h^4) + A_2\,\big(\operatorname{tr}(h^2)\big)^2\Big],
\tag{1.9}
$$
*with exact rational coefficients*
$$
A_1(\alpha_3,\alpha_4) = -\frac{29}{8} - \frac{9}{2}\alpha_3 - 3\alpha_4, \qquad
A_2(\alpha_3,\alpha_4) = \frac{13}{8} + \frac{9}{4}\alpha_3 + \frac{3}{2}\alpha_4.
\tag{1.10}
$$
*Varying $\alpha_4 \in \mathbb{R}$ at fixed $\alpha_3$ sweeps out the one-dimensional ghost-free dRGT affine line*
$$
L_{\mathrm{dRGT}}:\qquad A_1 + 2A_2 = -\frac{3}{8},
\tag{1.11}
$$
*which is independent of both $\alpha_4$ and $\alpha_3$. At the unique $\mathcal{N}=4$ supersymmetric cubic value $\alpha_3 = -\frac{1}{2}$ [1], the ghost-free line is parametrized by $(A_1, A_2) = (-\frac{11}{8} - 3\alpha_4,\; \frac{1}{2} + \frac{3}{2}\alpha_4)$.*

### 1.2 Exact Parameter Dictionaries with Literature Conventions

We verify the exact algebraic mappings to the two standard four-point amplitude references:
- **Cheung and Remmen [3] (`arXiv:1601.04068`, eqs. (2.2)–(2.3)):** Parametrizing $\mathcal{L}_{\mathrm{pot}} = -\frac{1}{8}M_P^2 m^2\sqrt{-g}\,V(g^{-1}\eta)$ in terms of $(c_3, d_5)$, exact symbolic matching at $\mathcal{O}(h^2), \mathcal{O}(h^3), \mathcal{O}(h^4)$ (verified in `verify_all.py`, Check 1) gives
  $$
  \alpha_3 = -2 c_3, \qquad \alpha_4 = -4 d_5.
  \tag{1.12}
  $$
  Thus the unique $\mathcal{N}=4$ cubic point $\alpha_3 = -\frac{1}{2}$ corresponds to $c_3 = \frac{1}{4}$.
- **Herber, Flinckman, and Hassan [2] (`arXiv:2609.10760`, massive-gravity limit $q\to\infty$):** Comparing the cubic and quartic elementary symmetric polynomial coefficients $\beta_n$ gives
  $$
  \frac{\beta_-}{\beta_{\mathrm{FP}}} = 3 + 6\alpha_3, \qquad
  \frac{\beta_+}{\beta_{\mathrm{FP}}} = 3 + 12\alpha_3 + 24\alpha_4.
  \tag{1.13}
  $$
  At $\alpha_3 = -\frac{1}{2}$, $\beta_- = 0$ identically.

### 1.3 Tree-Level Four-Graviton Amplitude Benchmark: $\Lambda_3$ vs $\Lambda_4$

To evaluate the full tree-level four-graviton amplitude $\mathcal{M}_4(1,2,3,4)$ for arbitrary $(A_1, A_2) \in \mathbb{R}^2$, we expand the full Einstein–Hilbert action $\frac{M_P^2}{2}\sqrt{-g}\,R[g]$ (retaining all off-shell trace and longitudinal terms of the internal propagator leg in the cubic vertex!) and contract with the massive Fierz–Pauli propagator numerator
$$
\Pi_{\mu\nu;\rho\sigma}(P) = \frac{1}{2}\big(\Pi_{\mu\rho}\Pi_{\nu\sigma} + \Pi_{\mu\sigma}\Pi_{\nu\rho}\big) - \frac{1}{3}\Pi_{\mu\nu}\Pi_{\rho\sigma},
\qquad
\Pi_{\mu\nu}(P) = \eta_{\mu\nu} + \frac{P_\mu P_\nu}{m^2},
\tag{1.14}
$$
yielding
$$
\mathcal{M}_4(1,2,3,4)
= \mathcal{M}_4^{\mathrm{exch}}(\alpha_3) + \mathcal{M}_4^{\mathrm{EH}4} + \frac{1}{M_P^2}\big(A_1\,\mathcal{K}_1 + A_2\,\mathcal{K}_2\big),
\tag{1.15}
$$
where the two independent zero-derivative four-graviton contact amplitudes (evaluated on TT polarization tensors $h_k \equiv \varepsilon_k$) are
$$
\begin{aligned}
\mathcal{K}_1(h_1,h_2,h_3,h_4) &= 8 m^2\Big[\operatorname{tr}(h_1 h_2 h_3 h_4) + \operatorname{tr}(h_1 h_3 h_2 h_4) + \operatorname{tr}(h_1 h_2 h_4 h_3)\Big], \\
\mathcal{K}_2(h_1,h_2,h_3,h_4) &= 8 m^2\Big[\operatorname{tr}(h_1 h_2)\operatorname{tr}(h_3 h_4) + \operatorname{tr}(h_1 h_3)\operatorname{tr}(h_2 h_4) + \operatorname{tr}(h_1 h_4)\operatorname{tr}(h_2 h_3)\Big],
\end{aligned}
\tag{1.16}
$$
with symmetry factors $4!/3 = 8$ for each distinct cyclic trace or pairing.

For longitudinal helicity-0 scattering $\varepsilon^{(0)}_{\mu\nu}(p) = \sqrt{\frac{3}{2}}\left(\epsilon^{(0)}_\mu \epsilon^{(0)}_\nu - \frac{1}{3}\Pi_{\mu\nu}(p)\right) = \sqrt{\frac{2}{3}}\frac{p_\mu p_\nu}{m^2} + \mathcal{O}(E^0)$, the leading $\mathcal{O}(E^{10})$ growth always cancels in $\mathcal{M}_4^{\mathrm{exch}} + \mathcal{M}_4^{\mathrm{EH}4}$ (a consequence of the Fierz–Pauli mass term), while at $\mathcal{O}(E^8)$ and $\mathcal{O}(E^6)$ we obtain (reproducing [2, 3, 6] and verified numerically in `verify_all.py`, Check 2):
$$
\mathcal{M}_4(0,0;0,0)
= \frac{\delta}{18 m^6 M_P^2}\left(s^2 + t^2 + u^2\right)^2
- \frac{1 + 2\alpha_3 + 9\alpha_3^2 - 16\alpha_4}{6 m^4 M_P^2}\,stu
+ \mathcal{O}(E^4),
\qquad
\delta \equiv A_1 + 2A_2 + \frac{3}{8}.
\tag{1.17}
$$
Indeed, substituting $\varepsilon^{(0)}_{\mu\nu}(p_k) \simeq \sqrt{\frac{2}{3}}\frac{p_{k\mu} p_{k\nu}}{m^2}$ directly into $\mathcal{K}_1$ and $\mathcal{K}_2$ gives
$$
\mathcal{K}_1\big|_{(0000)} \simeq \frac{s^4 + t^4 + u^4 + 2s^2 t^2 + 2t^2 u^2 + 2u^2 s^2}{18 m^6} = \frac{(s^2+t^2+u^2)^2}{18 m^6},
\qquad
\mathcal{K}_2\big|_{(0000)} \simeq \frac{2(s^2+t^2+u^2)^2}{18 m^6},
\tag{1.18}
$$
confirming why the off-line displacement $\delta = A_1 + 2A_2 + \frac{3}{8}$ uniquely governs the $\Lambda_4$-scale $\mathcal{O}(E^8)$ amplitude (associated with the Boulware–Deser sixth degree of freedom). Along $L_{\mathrm{dRGT}}$ ($\delta = 0$), $\mathcal{M}_4(0,0;0,0) = \mathcal{O}(E^6)$ ($\Lambda_3$ scaling), dropping to $\mathcal{O}(E^4)$ at the Galileon-decoupled locus $16\alpha_4 = 1 + 2\alpha_3 + 9\alpha_3^2$ (e.g., $(\alpha_3,\alpha_4) = (-\frac{1}{2}, \frac{9}{64})$ and $(-\frac{1}{3}, \frac{1}{12})$).

---

## 2. Massive 4D Spinor-Helicity and $\mathcal{N}=4, \mathcal{N}=3$ On-Shell Superspace

We follow the exact conventions of Engelbrecht, Jones, and Paranjape [1] and Herderschee, Koren, and Trott [4, 5].

### 2.1 Massive Spinors and Polarization Tensors

An on-shell momentum $p_i^\mu$ with $p_i^2 = -m^2$ is encoded in $SL(2,\mathbb{C})$ spinors carrying massive $SU(2)$ little-group indices $I, J \in \{1,2\}$ raised and lowered by $\epsilon^{12} = -\epsilon_{12} = +1$:
$$
p_{i,\alpha\dot\alpha} = -p_{i,\mu}\sigma^\mu_{\alpha\dot\alpha} = |i^I\rangle_\alpha [i_I|_{\dot\alpha},
\qquad
\det(p_i) = m^2,
\qquad
\langle i^I i^J\rangle = m\epsilon^{IJ}, \qquad [i^I i^J] = -m\epsilon^{IJ}.
\tag{2.1}
$$
Spinor contractions satisfy $\langle i^I j^J\rangle = -\langle j^J i^I\rangle$, $[i^I j^J] = -[j^J i^I]$, and the Dirac equations
$$
p_{i,\alpha\dot\alpha}[i^I|^{\dot\alpha} = m|i^I\rangle_\alpha, \qquad
\bar p_i^{\dot\alpha\alpha}|i^I\rangle_\alpha = m|i^I]^{\dot\alpha}.
\tag{2.2}
$$
Using the boldface symmetric-tensor shorthand of [1]—where each particle's little-group indices are contracted with an auxiliary commuting spinor $u_i^I$, i.e., $|\mathbf{i}\rangle \equiv u_i^I |i_I\rangle$ and $|\mathbf{i}] \equiv u_i^I |i_I]$—a massive spin-2 graviton polarization tensor of the symmetric-traceless form $h_i^{\mu\nu} = z_i^\mu z_i^\nu$ is given by the null transverse vector
$$
z_i^\mu = \frac{1}{2\sqrt{2}\,m}\langle \mathbf{i}|\bar\sigma^\mu|\mathbf{i}],
\qquad
z_i \cdot p_i = 0, \qquad z_i \cdot z_i = 0.
\tag{2.3}
$$
Using the Fierz identity $\bar\sigma_\mu^{\dot\alpha\alpha}\bar\sigma^{\mu\,\dot\beta\beta} = -2\epsilon^{\alpha\beta}\epsilon^{\dot\alpha\dot\beta}$, the inner product of two polarization vectors is exact and purely zero-derivative:
$$
z_i \cdot z_j = -\frac{1}{4 m^2}\,\langle \mathbf{i}\mathbf{j}\rangle[\mathbf{i}\mathbf{j}].
\tag{2.4}
$$
Hence the traces of TT graviton polarizations $h_k^{\mu\nu} = z_k^\mu z_k^\nu$ translate directly to spinor brackets:
$$
\operatorname{tr}(h_i h_j) = (z_i\cdot z_j)^2 = \frac{1}{16 m^4}\,\langle\mathbf{ij}\rangle^2[\mathbf{ij}]^2,
\tag{2.5}
$$
$$
\operatorname{tr}(h_i h_j h_k h_l) = (z_i\cdot z_j)(z_j\cdot z_k)(z_k\cdot z_l)(z_l\cdot z_i)
= \frac{1}{256 m^8}\,\langle\mathbf{ij}\rangle[\mathbf{ij}]\langle\mathbf{jk}\rangle[\mathbf{jk}]\langle\mathbf{kl}\rangle[\mathbf{kl}]\langle\mathbf{li}\rangle[\mathbf{li}].
\tag{2.6}
$$

### 2.2 Massive $\mathcal{N}=4$ and $\mathcal{N}=3$ Supercharges and On-Shell Multiplets

For $\mathcal{N}$-extended massive supersymmetry with zero central charges ($Z_{ab} = 0$), we introduce $2\mathcal{N}$ Grassmann variables $\eta_{a,i,I}$ per particle $i$, carrying a fundamental $SU(\mathcal{N})_R$ index $a \in \{1,\dots,\mathcal{N}\}$ and an $SU(2)$ little-group index $I \in \{1,2\}$ (with $\eta^I_{a,i} = \epsilon^{IJ}\eta_{a,i,J}$). Following EJP [1], the $4\mathcal{N}$ massive supercharges acting on an $n$-point superamplitude $\mathcal{A}_n(\{p_i,\eta_i\})$ are
$$
Q^a_{\dot\alpha} = \sqrt{2}\sum_{i=1}^n [i_I|_{\dot\alpha}\,\frac{\partial}{\partial\eta_{a,i,I}},
\qquad
Q^\dagger_{a\alpha} = -\sqrt{2}\sum_{i=1}^n |i^I\rangle_\alpha\,\eta_{a,i,I},
\tag{2.7}
$$
which satisfy the massive supersymmetry algebra $\{Q^a_{\dot\alpha}, Q^\dagger_{b\alpha}\} = 2\delta^a_b P_{\alpha\dot\alpha}$, $\{Q^a_{\dot\alpha}, Q^b_{\dot\beta}\} = \{Q^\dagger_{a\alpha}, Q^\dagger_{b\beta}\} = 0$, where $P = \sum_{i=1}^n p_i = 0$ on momentum conservation.

A single isolated massive spin-2 long multiplet with zero central charges has $2^{2\mathcal{N}}$ physical states:
- **$\mathcal{N}=4$ ($256$ bosonic + fermionic states):** The on-shell superfield $\Phi(\eta)$ is bosonic (Grassmann-even), starting from a complex Clifford-vacuum scalar $\phi$ ($\mathbf{1}_{+4}$) at $\eta^0$, reaching the unique $SU(4)_R \times U(1)_R$-singlet ($\mathbf{1}_0$) massive graviton $h^{IJKL}$ at $\eta^4$ via $\frac{1}{4!}\epsilon^{abcd}\eta_{aI}\eta_{bJ}\eta_{cK}\eta_{dL}\,h^{IJKL}$, and ending at the conjugate scalar $\tilde\phi$ ($\mathbf{1}_{-4}$) at $\eta^8$. Crucially, $h^{IJKL}$ is the **unique** $\mathbf{1}_0$ state in the entire 256-state multiplet. The remaining bosonic states decompose under $SU(4)_R \times U(1)_R \times SU(2)_{\mathrm{LG}}$ as:
  - Spin 0: $\mathbf{1}_{+4} \oplus \mathbf{10}_{+2} \oplus \mathbf{20}'_0 \oplus \overline{\mathbf{10}}_{-2} \oplus \mathbf{1}_{-4}$ (42 real degrees of freedom);
  - Spin 1: $\mathbf{6}_{+2} \oplus \mathbf{15}_0 \oplus \mathbf{6}_{-2}$ (27 massive vectors);
  - Spin 2: $\mathbf{1}_0$ (1 massive graviton).
- **$\mathcal{N}=3$ ($64$ states):** The superfield $\Phi^I(\eta)$ is fermionic (Grassmann-odd) and carries one free $SU(2)$ little-group index $I$ (Clifford vacuum = spin-$1/2$ fermion $\psi^I$ in $\mathbf{1}_{+3}$). At $\eta^3$, $\frac{1}{3!}\epsilon^{abc}\eta_{aJ}\eta_{bK}\eta_{cL}$ decomposes into **two** $SU(3)_R \times U(1)_R$-singlet ($\mathbf{1}_0$) bosons: the massive graviton $h^{IJKL}$ (spin 2) and a massive axial vector $\gamma^{IJ}$ (spin 1), corresponding to $\mathbf{2} \otimes \mathbf{4} = \mathbf{5} \oplus \mathbf{3}$ under $SU(2)_{\mathrm{LG}}$. The remaining bosonic states at $\eta^1, \eta^3, \eta^5$ carry non-singlet representations $\mathbf{3}_{+2}, \mathbf{8}_0, \overline{\mathbf{3}}_{-2}$, each containing one spin-0 scalar and one spin-1 vector ($\mathbf{2}\otimes\mathbf{2} = \mathbf{1}\oplus\mathbf{3}$).

### 2.3 Super-Momentum Delta Function and $Q$-Invariant Pair Variables

Any superamplitude annihilated by all $2\mathcal{N}$ multiplicative supercharges $Q^\dagger_{a\alpha}$ is divisible by the super-momentum delta function
$$
\delta^{(2\mathcal{N})}(Q^\dagger) = \prod_{a=1}^{\mathcal{N}} \delta^{(2)}(Q^\dagger_a),
\qquad
\delta^{(2)}(Q^\dagger_a) \equiv \frac{1}{4}\,Q^{\dagger\alpha}_a Q^\dagger_{a\alpha}
= \sum_{1 \le i < j \le n} \langle i_I j_J\rangle\,\eta^I_{a,i}\eta^J_{a,j} + \frac{m}{2}\sum_{i=1}^n \eta_{a,i,I}\eta^I_{a,i},
\tag{2.8}
$$
which is strictly annihilated by both $Q^\dagger_{a\alpha}$ and $Q^b_{\dot\alpha}$ on the support of momentum conservation $\sum_{i=1}^n p_i = 0$ (verified numerically to $< 10^{-13}$ in `verify_all.py`, Check 3).

For any ordered pair of equal-mass external legs $(i, j)$, define the $Q$-invariant linear combination [1, 4]
$$
\eta^K_{a,ij} \equiv \eta^K_{a,i} - \frac{1}{m}[i^K j_L]\,\eta^L_{a,j}.
\tag{2.9}
$$
Acting with $Q^b_{\dot\alpha}$ and using $\frac{\partial\eta^K_{a,i}}{\partial\eta_{a,i,M}} = \epsilon^{KM}$ gives
$$
\frac{1}{\sqrt{2}}\,Q^b_{\dot\alpha}\,\eta^K_{a,ij}
= \delta^b_a\left(-[i^K|_{\dot\alpha} + \frac{1}{m}[i^K j_M][j^M|_{\dot\alpha}\right) = 0,
$$
where $[i^K j_M][j^M|_{\dot\alpha} = m[i^K|_{\dot\alpha}$ follows identically from the two-component Schouten identity and $[j_M j^M] = 2m$ (even off momentum conservation; verified numerically to $< 10^{-13}$ in `verify_all.py`, Check 3).

### 2.4 Exact $SL(2,\mathbb{C})$ Exchange Symmetry of the Pair Bilinear $T^{(ij)}_{ab}$

Now define, for any pair of legs $(i, j)$ and any two $SU(\mathcal{N})_R$ indices $a, b$, the little-group-singlet Grassmann bilinear
$$
T^{(ij)}_{ab} \equiv \frac{1}{2}\,\epsilon_{IJ}\,\eta^J_{a,ij}\,\eta^I_{b,ij}.
\tag{2.10}
$$
**Lemma 2.1 (Symmetry and Exchange Invariance of $T^{(ij)}_{ab}$).**  
*For every pair of equal-mass legs $(i,j)$:*
1. *$T^{(ij)}_{ab} = +T^{(ij)}_{ba}$ (symmetric in $SU(\mathcal{N})_R$ indices, transforming in $\mathrm{Sym}^2(\mathbf{\mathcal{N}})$: the $\mathbf{10}$ of $SU(4)_R$ or $\mathbf{6}$ of $SU(3)_R$);*
2. *$Q^c_{\dot\alpha}\,T^{(ij)}_{ab} = 0$ identically;*
3. *$T^{(ji)}_{ab} = +T^{(ij)}_{ab}$ identically for all on-shell momenta.*

*Proof.*
1. By anticommutativity of Grassmann variables and antisymmetry of $\epsilon_{IJ}$:
   $$
   T^{(ij)}_{ba} = \frac{1}{2}\epsilon_{IJ}\eta^J_{b,ij}\eta^I_{a,ij}
   = -\frac{1}{2}\epsilon_{IJ}\eta^I_{a,ij}\eta^J_{b,ij}
   = +\frac{1}{2}\epsilon_{JI}\eta^I_{a,ij}\eta^J_{b,ij}
   = T^{(ij)}_{ab}.
   $$
2. Follows immediately from the Leibniz rule and $Q^c_{\dot\alpha}\eta^K_{a,ij} = 0$.
3. Apply the linear transformation $M^K{}_I \equiv -\frac{1}{m}[j^K i_I]$ to $\eta^I_{a,ij}$:
   $$
   M^K{}_I\,\eta^I_{a,ij}
   = -\frac{1}{m}[j^K i_I]\eta^I_{a,i} + \frac{1}{m^2}[j^K i_I][i^I j_L]\eta^L_{a,j}.
   $$
   By the square-bracket completeness identity $[j^K i_I][i^I j_L] = m[j^K j_L] = m^2\delta^K_L$, the second term is $+\eta^K_{a,j}$, hence
   $$
   \eta^K_{a,ji} = \eta^K_{a,j} - \frac{1}{m}[j^K i_I]\eta^I_{a,i} = M^K{}_I\,\eta^I_{a,ij}.
   \tag{2.11}
   $$
   The determinant of the $2\times 2$ matrix $M^K{}_I = -\frac{1}{m}[j^K i_I]$ is
   $$
   \det M = \frac{1}{m^2}\big([j^1 i_1][j^2 i_2] - [j^1 i_2][j^2 i_1]\big)
   = \frac{1}{m^2}[j^1 j^2][i_1 i_2]
   = \frac{(-m)(-m)}{m^2} = +1.
   \tag{2.12}
   $$
   Thus $M \in SL(2,\mathbb{C})$, which preserves the two-index antisymmetric tensor $\epsilon_{KL}$ ($M^L{}_J M^K{}_I \epsilon_{KL} = (\det M)\epsilon_{IJ} = \epsilon_{IJ}$). Therefore,
   $$
   T^{(ji)}_{ab}
   = \frac{1}{2}\epsilon_{KL}\eta^L_{a,ji}\eta^K_{b,ji}
   = \frac{1}{2}(\epsilon_{KL} M^L{}_J M^K{}_I)\,\eta^J_{a,ij}\eta^I_{b,ij}
   = \frac{1}{2}\epsilon_{IJ}\,\eta^J_{a,ij}\eta^I_{b,ij}
   = +T^{(ij)}_{ab}. \qquad \square
   \tag{2.13}
   $$

---

## 3. Constructive Disproof: Exact Local Contact Superamplitudes $\mathcal{O}_1, \mathcal{O}_2$

### 3.1 Construction of $\mathcal{O}_1^{\mathcal{N}=4}$ and $\mathcal{O}_2^{\mathcal{N}=4}$

For $\mathcal{N}=4$, any four-point superamplitude of the form $\delta^{(8)}(Q^\dagger)\,G_4(\{\eta_{a,ij}^I\})$ with $G_4$ polynomial in spinors and $\eta_{a,ij}^I$ is automatically **purely local** (zero kinematic poles) and annihilated by all 16 massive supercharges $(Q^a_{\dot\alpha}, Q^\dagger_{a\alpha})$. To match the Grassmann degree of four external gravitons ($4 \times 4 = 16$ $\eta$'s) while $\delta^{(8)}(Q^\dagger)$ supplies $8$ $\eta$'s, $G_4$ must have Grassmann degree $8$ (degree $2$ in each flavor $a=1,2,3,4$ to be an $SU(4)_R \times U(1)_R$ singlet).

Using Lemma 2.1, contracting four symmetric $SU(4)_R$ tensors $T^{(e_r)}_{a_r b_r}$ ($r=1,2,3,4$) with two Levi-Civita tensors $\epsilon^{a_1 a_2 a_3 a_4}\epsilon^{b_1 b_2 b_3 b_4}$ produces an $SU(4)_R \times U(1)_R$ singlet. Summing over the two distinct 4-regular / 2-regular graph topologies on 4 vertices yields two purely local, $S_4$-Bose-symmetric, $SU(4)_R \times U(1)_R$-invariant, 16-supercharge contact superamplitudes:
$$
\mathcal{O}_1^{\mathcal{N}=4}
\equiv \frac{1}{4!}\,\delta^{(8)}(Q^\dagger)\,\epsilon^{a_1 a_2 a_3 a_4}\epsilon^{b_1 b_2 b_3 b_4}
\Big[T^{(12)}_{a_1 b_1}T^{(23)}_{a_2 b_2}T^{(34)}_{a_3 b_3}T^{(41)}_{a_4 b_4}
+ T^{(13)}_{a_1 b_1}T^{(32)}_{a_2 b_2}T^{(24)}_{a_3 b_3}T^{(41)}_{a_4 b_4}
+ T^{(12)}_{a_1 b_1}T^{(24)}_{a_2 b_2}T^{(43)}_{a_3 b_3}T^{(31)}_{a_4 b_4}\Big],
\tag{3.1}
$$
$$
\mathcal{O}_2^{\mathcal{N}=4}
\equiv \frac{1}{4!}\,\delta^{(8)}(Q^\dagger)\,\epsilon^{a_1 a_2 a_3 a_4}\epsilon^{b_1 b_2 b_3 b_4}
\Big[T^{(12)}_{a_1 b_1}T^{(12)}_{a_2 b_2}T^{(34)}_{a_3 b_3}T^{(34)}_{a_4 b_4}
+ T^{(13)}_{a_1 b_1}T^{(13)}_{a_2 b_2}T^{(24)}_{a_3 b_3}T^{(24)}_{a_4 b_4}
+ T^{(14)}_{a_1 b_1}T^{(14)}_{a_2 b_2}T^{(23)}_{a_3 b_3}T^{(23)}_{a_4 b_4}\Big].
\tag{3.2}
$$
Because $T^{(ji)}_{ab} = +T^{(ij)}_{ab}$ (Lemma 2.1) and each $T^{(e)}_{ab}$ is Grassmann-even (so factors commute freely, while permuting $(e_1,e_2,e_3,e_4)$ shifts both $\epsilon^{a_1a_2a_3a_4}$ and $\epsilon^{b_1b_2b_3b_4}$ by the same sign, whose square is $+1$), both $\mathcal{O}_1^{\mathcal{N}=4}$ and $\mathcal{O}_2^{\mathcal{N}=4}$ are **strictly $S_4$-Bose-symmetric** under all 24 permutations of external particles $(1,2,3,4)$.

### 3.2 Exact Algebraic Proof of Pure Zero-Derivative Diagonal Projection

**Theorem 2 (Exact Four-Graviton Projection of $\mathcal{O}_1, \mathcal{O}_2$).**  
*On four on-shell massive gravitons $h_1,h_2,h_3,h_4$, the local $\mathcal{N}=4$ superamplitudes (3.1)–(3.2) project diagonally and with zero higher-derivative contamination onto the two independent zero-derivative contact operators (1.16):*
$$
\mathcal{O}_1^{\mathcal{N}=4}\Big|_{hhhh} = 240\,m^2\,\mathcal{K}_1(h_1,h_2,h_3,h_4),
\qquad
\mathcal{O}_2^{\mathcal{N}=4}\Big|_{hhhh} = 240\,m^2\,\mathcal{K}_2(h_1,h_2,h_3,h_4).
\tag{3.3}
$$

*Proof.*  
To project onto four external gravitons in boldface polarization states $u_k^I$ ($k=1,2,3,4$), we substitute $\eta^I_{a,k} \to u_k^I \theta_{a,k}$ (introducing 16 auxiliary Grassmann variables $\theta_{a,k}$ and extracting the coefficient of $\prod_{a=1}^4 \theta_{a,1}\theta_{a,2}\theta_{a,3}\theta_{a,4}$).

**Step 1: Factorization of square brackets in $T^{(ij)}_{ab}$.**  
Under $\eta^I_{a,k} \to u_k^I \theta_{a,k}$,
$$
\eta^K_{a,ij}\Big|_h = u_i^K \theta_{a,i} - \frac{1}{m}[i^K j_L] u_j^L \theta_{a,j}.
$$
Substituting into $T^{(ij)}_{ab} = \frac{1}{2}\epsilon_{IJ}\eta^J_{a,ij}\eta^I_{b,ij}$, the $\theta_{a,i}\theta_{b,i}$ term vanishes because $\epsilon_{IJ}u_i^J u_i^I = 0$, and the $\theta_{a,j}\theta_{b,j}$ term vanishes because $\epsilon_{IJ}([i^J j_L]u_j^L)([i^I j_M]u_j^M) = 0$. The two cross terms combine constructively (using $\theta_{a,j}\theta_{b,i} = -\theta_{b,i}\theta_{a,j}$ and $\epsilon_{IJ}u_i^J[i^I j_L]u_j^L = [\mathbf{ij}]$):
$$
T^{(ij)}_{ab}\Big|_h = -\frac{1}{2m}[\mathbf{ij}]\left(\theta_{a,i}\theta_{b,j} + \theta_{b,i}\theta_{a,j}\right).
\tag{3.4}
$$
Remarkably, the kinematic bracket $[\mathbf{ij}]$ **factorizes completely** out of the $SU(4)_R$ indices! Likewise, on four gravitons the single-flavor super-delta function (2.8) reduces to
$$
\delta^{(2)}(Q^\dagger_a)\Big|_h = \sum_{1 \le p < q \le 4} \langle\mathbf{pq}\rangle\,\theta_{a,p}\theta_{a,q},
\tag{3.5}
$$
since the diagonal term $\frac{m}{2}\eta_{a,k,I}\eta^I_{a,k} \propto \epsilon_{IJ}u_k^I u_k^J = 0$.

**Step 2: Exact 16-variable Grassmann integral.**  
Consider a single 4-edge tuple $E = (e_1,e_2,e_3,e_4)$ with $e_r = (i_r, j_r)$. Using symmetry of the sum over $(a_1,a_2,a_3,a_4)$ to cancel $\frac{1}{4!}$, we fix $(a_1,a_2,a_3,a_4) = (1,2,3,4)$ and sum over $\pi \in S_4$ for $(b_1,b_2,b_3,b_4) = (\pi(1),\pi(2),\pi(3),\pi(4))$:
$$
\begin{aligned}
\mathcal{I}(E)
&\equiv \frac{1}{4!}\int d^{16}\theta\;\delta^{(8)}(Q^\dagger)\Big|_h\,\epsilon^{a_1a_2a_3a_4}\epsilon^{b_1b_2b_3b_4}\prod_{r=1}^4 T^{(e_r)}_{a_r b_r}\Big|_h \\
&= \frac{1}{16 m^4}\left(\prod_{r=1}^4 [\mathbf{i_r j_r}]\right)\,F_{\mathrm{ang}}(E),
\end{aligned}
\tag{3.6}
$$
where $F_{\mathrm{ang}}(E)$ is a homogeneous degree-4 polynomial in the 2-component spinors $|\mathbf{1}\rangle,|\mathbf{2}\rangle,|\mathbf{3}\rangle,|\mathbf{4}\rangle$:
$$
F_{\mathrm{ang}}(E)
= \sum_{\pi \in S_4}\operatorname{sgn}(\pi)\int d^{16}\theta\left(\prod_{a=1}^4 \sum_{p<q}\langle\mathbf{pq}\rangle\theta_{a,p}\theta_{a,q}\right)\prod_{a=1}^4\left(\theta_{a,i_a}\theta_{\pi(a),j_a} + \theta_{\pi(a),i_a}\theta_{a,j_a}\right).
\tag{3.7}
$$
In each flavor $a \in \{1,2,3,4\}$, the factor from $\prod_{r=1}^4(\dots)$ supplies two Grassmann variables $\theta_{a, L_1(a)}\theta_{a, L_2(a)}$ (one from edge $a$ and one from edge $\pi^{-1}(a)$); the integral over $\theta_{a,1}\theta_{a,2}\theta_{a,3}\theta_{a,4}$ vanishes unless $L_1(a) \neq L_2(a)$, in which case $\delta^{(2)}(Q^\dagger_a)|_h$ supplies the complementary bracket $\operatorname{sgn}(R_1,R_2,L_1,L_2)\langle \mathbf{R_1 R_2}\rangle$ where $\{R_1,R_2\} = \{1,2,3,4\} \setminus \{L_1,L_2\}$.

Evaluating the finite sum over all $24 \times 16 = 384$ terms symbolically in the polynomial ring $\mathbb{Z}[x_1,\dots,x_4,y_1,\dots,y_4]$ where $\langle\mathbf{pq}\rangle = x_p y_q - x_q y_p$ (verified with **exact zero remainder** in SymPy in `verify_all.py`, Check 4) yields the exact polynomial identities:
$$
F_{\mathrm{ang}}\big((12),(23),(34),(14)\big) = 120\,\langle\mathbf{12}\rangle\langle\mathbf{23}\rangle\langle\mathbf{34}\rangle\langle\mathbf{14}\rangle,
\tag{3.8}
$$
$$
F_{\mathrm{ang}}\big((12),(12),(34),(34)\big) = 120\,\langle\mathbf{12}\rangle^2\langle\mathbf{34}\rangle^2.
\tag{3.9}
$$
Substituting (3.8)–(3.9) into (3.6) and applying (2.5)–(2.6) gives, for a single 4-cycle and a single $2+2$ pairing:
$$
\begin{aligned}
\mathcal{I}\big((12),(23),(34),(14)\big)
&= \frac{120}{16 m^4}\,\langle\mathbf{12}\rangle[\mathbf{12}]\langle\mathbf{23}\rangle[\mathbf{23}]\langle\mathbf{34}\rangle[\mathbf{34}]\langle\mathbf{14}\rangle[\mathbf{14}]
= \frac{15}{2 m^4}\cdot 256 m^8\,\operatorname{tr}(h_1 h_2 h_3 h_4) = 1920 m^4\,\operatorname{tr}(h_1 h_2 h_3 h_4), \\
\mathcal{I}\big((12),(12),(34),(34)\big)
&= \frac{120}{16 m^4}\,\langle\mathbf{12}\rangle^2[\mathbf{12}]^2\langle\mathbf{34}\rangle^2[\mathbf{34}]^2
= \frac{15}{2 m^4}\cdot 256 m^8\,\operatorname{tr}(h_1 h_2)\operatorname{tr}(h_3 h_4) = 1920 m^4\,\operatorname{tr}(h_1 h_2)\operatorname{tr}(h_3 h_4).
\end{aligned}
\tag{3.10}
$$
Summing over the three 4-cycles (respectively three $2+2$ pairings) and comparing with $\mathcal{K}_1, \mathcal{K}_2$ in (1.16) (since $1920 m^4 = 240 m^2 \cdot 8 m^2$) yields
$$
\mathcal{O}_1^{\mathcal{N}=4}\Big|_{hhhh} = 240\,m^2\,\mathcal{K}_1, \qquad
\mathcal{O}_2^{\mathcal{N}=4}\Big|_{hhhh} = 240\,m^2\,\mathcal{K}_2. \qquad \square
$$
*(Check 4 of `verify_all.py` independently verifies (3.3) across all $5^4 = 625$ massive graviton polarizations via direct 16-variable Grassmann algebra with relative errors $1.23 \times 10^{-15}$ and $3.51 \times 10^{-15}$.)*

### 3.3 Exact $\mathcal{N}=3$ Local Contact Superamplitudes via Flavor Truncation

For $\mathcal{N}=3$, the massive spin-2 multiplet is a Grassmann-odd superfield $\Phi^I(\eta_1,\eta_2,\eta_3)$ carrying one free little-group index $I$. Starting from any $\mathcal{N}=4$ superamplitude $\mathcal{A}_4^{\mathcal{N}=4}(\eta_1,\eta_2,\eta_3,\eta_4)$, differentiating with respect to the fourth flavor $\eta_{4,k,I_k}$ on all four external legs and setting $\eta_4 = 0$,
$$
\mathcal{O}_k^{\mathcal{N}=3;\; I_1 I_2 I_3 I_4}(\eta_1,\eta_2,\eta_3)
\equiv \frac{\partial}{\partial\eta_{4,1,I_1}}\frac{\partial}{\partial\eta_{4,2,I_2}}\frac{\partial}{\partial\eta_{4,3,I_3}}\frac{\partial}{\partial\eta_{4,4,I_4}}\,\mathcal{O}_k^{\mathcal{N}=4}(\eta_1,\eta_2,\eta_3,\eta_4)\Bigg|_{\eta_4=0}
\qquad (k = 1,2),
\tag{3.11}
$$
automatically satisfies all 12 $\mathcal{N}=3$ supersymmetry Ward identities $(Q^a_{\dot\alpha}, Q^\dagger_{a\alpha})$ for $a=1,2,3$ (because the $a=4$ derivatives commute with all $a \in \{1,2,3\}$ supercharges), is manifestly **purely local** (polynomial in spinors), **strictly $S_4$-Fermi-antisymmetric** (swapping two legs swaps two anticommuting $\partial/\partial\eta_4$ operators on top of the Bose-symmetric $\mathcal{O}_k^{\mathcal{N}=4}$), and **$SU(3)_R \times U(1)_R$-invariant**.

Because the graviton component $h^{I_k J_k K_k L_k}$ sits at $\eta_{4,k,I_k}\eta_{1,k,J_k}\eta_{2,k,K_k}\eta_{3,k,L_k}$ in $\Phi_{\mathcal{N}=4}$ and at $\eta_{1,k,J_k}\eta_{2,k,K_k}\eta_{3,k,L_k}$ in $\Phi^{I_k}_{\mathcal{N}=3}$ (symmetrized over $I_k J_k K_k L_k$), the four-graviton projection of $\mathcal{O}_k^{\mathcal{N}=3}$ is **identical** to that of $\mathcal{O}_k^{\mathcal{N}=4}$:
$$
\mathcal{O}_1^{\mathcal{N}=3}\Big|_{hhhh} = 240\,m^2\,\mathcal{K}_1, \qquad
\mathcal{O}_2^{\mathcal{N}=3}\Big|_{hhhh} = 240\,m^2\,\mathcal{K}_2.
\tag{3.12}
$$
Therefore, for **both** $\mathcal{N}=4$ and $\mathcal{N}=3$, the two-dimensional space of zero-derivative four-graviton contact operators $\operatorname{span}\{\mathcal{K}_1, \mathcal{K}_2\}$ is **completely contained inside the space of purely local, $S_4$-symmetric, $SU(\mathcal{N})_R \times U(1)_R$-invariant massive superamplitudes**.

### 3.4 Exact Scalar-Partner Diagnostic of the Ghost-Free Line

Evaluating $\widehat{\mathcal{O}}_k^{\mathcal{N}=4} \equiv \frac{1}{240 m^2 M_P^2}\mathcal{O}_k^{\mathcal{N}=4}$ (whose four-graviton projection is $\frac{1}{M_P^2}\mathcal{K}_k$) on the Clifford-vacuum scalars $(\phi_1,\phi_2,\tilde\phi_3,\tilde\phi_4)$—where legs $1,2$ carry $\eta^0$ and legs $3,4$ carry $\prod_{a=1}^4 \eta_{a,k,1}\eta_{a,k,2}$—gives constant (zero-derivative, momentum-independent) four-scalar contact amplitudes (verified in `verify_all.py`, Check 4 to $10^{-14}$):
$$
\widehat{\mathcal{O}}_1^{\mathcal{N}=4}\Big|_{\phi_1\phi_2\tilde\phi_3\tilde\phi_4} = +\frac{1}{32}\frac{m^2}{M_P^2},
\qquad
\widehat{\mathcal{O}}_2^{\mathcal{N}=4}\Big|_{\phi_1\phi_2\tilde\phi_3\tilde\phi_4} = +\frac{1}{16}\frac{m^2}{M_P^2}
\qquad (\text{in superfield normalization}).
\tag{3.13}
$$
Restoring canonical kinetic normalization for the complex scalar field $\phi$ (factor $256$, fixed uniquely by matching minimal graviton-exchange residue in Section 4.2 below), an arbitrary zero-derivative four-graviton contact deformation $\Delta\mathcal{L}_4 = \frac{m^2}{M_P^2}[\delta A_1\operatorname{tr}(h^4) + \delta A_2(\operatorname{tr}(h^2))^2]$ lifted via $\delta A_1\widehat{\mathcal{O}}_1^{\mathcal{N}=4} + \delta A_2\widehat{\mathcal{O}}_2^{\mathcal{N}=4}$ induces the exact four-scalar contact amplitude
$$
\Delta\mathcal{M}_4^{\mathrm{canon}}(\phi_1,\phi_2,\tilde\phi_3,\tilde\phi_4)
= \frac{8 m^2}{M_P^2}\big(\delta A_1 + 2\,\delta A_2\big).
\tag{3.14}
$$
This reveals a striking supersymmetric avatar of the ghost-free tuning:
- Along the ghost-free dRGT direction $\delta A_1 + 2\delta A_2 = 0$ (i.e., $e_4(h) \propto -2\mathcal{K}_1 + \mathcal{K}_2$, superamplitude $-2\widehat{\mathcal{O}}_1 + \widehat{\mathcal{O}}_2$), the four-scalar contact amplitude vanishes **identically** ($\Delta\mathcal{M}_4(\phi,\phi,\tilde\phi,\tilde\phi) = 0$).
- Stepping off the ghost-free line ($\delta \equiv A_1 + 2A_2 + \frac{3}{8} \neq 0$) simultaneously generates the $\Lambda_4$-scale longitudinal graviton growth $\frac{\delta}{18 m^6 M_P^2}(s^2+t^2+u^2)^2$ and a renormalizable quartic scalar potential $\Delta\mathcal{L}_{\mathrm{scalar}} = \frac{2m^2\delta}{M_P^2}|\phi|^4$.

*(We also note on the mixed channel $(h_1,h_2,\phi_3,\tilde\phi_4)$ that $\widehat{\mathcal{O}}_1$ vanishes identically while $\widehat{\mathcal{O}}_2$ yields a nonzero zero-derivative contact term proportional to $m^2\operatorname{tr}(h_1 h_2)$.)*

---

## 4. Complete $R$-Singlet Pole Sums, Pointwise SWI Oracles, and Exact Superamplitude Lifts

Theorem 2 already proves that no massive $\mathcal{N}=4$ or $\mathcal{N}=3$ SWI can restrict $(A_1, A_2)$ to a one-dimensional locus—**provided** that the $s,t,u$-channel multiplet-exchange pole sum admits at least one consistent contact completion! We now complete the full dynamical analysis by computing the exact $s,t,u$-channel multiplet-exchange pole sums and solving the full four-point massive SWIs for both $\mathcal{N}=4$ and $\mathcal{N}=3$.

### 4.1 Pointwise Four-Point Massive SWI Oracles (Rank 105 for $\mathcal{N}=4$; Rank 345 for $\mathcal{N}=3$)

At any fixed generic four-point kinematic configuration $\{p_1,p_2,p_3,p_4\}$, the space of all Grassmann polynomials $F(\eta)$ of total degree $4\mathcal{N}$ annihilated by all $4\mathcal{N}$ massive supercharges $(Q^a_{\dot\alpha}, Q^\dagger_{a\alpha})$ is spanned by $\delta^{(2\mathcal{N})}(Q^\dagger)\,P(\eta_{a,14}^I, \eta_{a,24}^I)$ (since $Q$-invariance leaves $4$ independent Grassmann variables $v_a^A \in \{\eta_{a,14}^1, \eta_{a,14}^2, \eta_{a,24}^1, \eta_{a,24}^2\}$ per flavor $a$ on the support of $\delta^{(2)}(Q^\dagger_a)$, as $\eta_{a,34}^I$ is linearly dependent on $\eta_{a,14}, \eta_{a,24}$ modulo $Q^\dagger_a$).

- **$\mathcal{N}=4$ ($SU(4)_R \times U(1)_R$ singlet):** In each flavor $a$, the $Q$-invariant monomial must have degree $2$ in the 4 variables $v_a^A$, transforming in $\Lambda^2(\mathbb{C}^4) \cong \mathbb{C}^6$. For an $SU(4)_R$-invariant four-point superamplitude, the four flavors are contracted completely symmetrically, spanning $\mathrm{Sym}^4(\mathbb{C}^6)$ of dimension $\binom{6+4-1}{4} = 126$. Under $SL(4,\mathbb{C}) \cong SO(6,\mathbb{C})$, $\mathrm{Sym}^4(\mathbb{C}^6)$ decomposes into the traceless symmetric representation $V_{(4,4)}$ of dimension **105** plus the 21-dimensional Plücker trace ideal $\epsilon_{ABCD} v^A v^B v^C v^D \cdot \mathrm{Sym}^2(\mathbb{C}^6)$. Because the 4-graviton projection evaluates a product of 4 rank-2 tensors that vanishes identically on the Plücker trace $\Lambda^4(\mathbb{C}^4)$ (which places 4 $\eta$'s of the same flavor on legs 1, 2, 4, giving zero on gravitons!), the linear map from $\mathrm{Sym}^4(\mathbb{C}^6)$ to the $5^4 = 625$-dimensional four-graviton polarization space $\mathbb{C}^{625}$ has **exact rank $105$** (verified via SVD in `verify_all.py`, Check 5). Thus the 16 $\mathcal{N}=4$ supercharges impose **520 exact linear SWI constraints** on $A_4(h_1,h_2,h_3,h_4)$ at every kinematic point, and the map from the 105-dimensional physical superamplitude space $V_{(4,4)}$ to the 105-dimensional subspace of $\mathbb{C}^{625}$ is **bijective**!
- **$\mathcal{N}=3$ ($SU(3)_R \times U(1)_R$ singlet):** The three Grassmann flavors span $\mathrm{Sym}^3(\mathbb{C}^6)$ (dimension $\binom{6+3-1}{3} = 56$), multiplied by the $2^4 = 16$ free external little-group indices $(I_1,I_2,I_3,I_4)$, giving $56 \times 16 = 896$ generators. Mapping these 896 generators into $\mathbb{C}^{625}$ yields **exact rank $345$** (verified via SVD in `verify_all.py`, Check 5), imposing **280 exact linear SWI constraints** on $A_4(h_1,h_2,h_3,h_4)$ at every kinematic point.

### 4.2 Exact $\mathcal{N}=4$ $R$-Singlet Pole Sum and Spurious-Pole-Free Superamplitude Lift

In EJP [1], the unique $SU(4)_R \times U(1)_R$-invariant cubic superamplitude for the massive $\mathcal{N}=4$ spin-2 multiplet is
$$
\mathcal{A}_3^{\mathcal{N}=4}(1,2,3)
= \delta^{(8)}(Q^\dagger)\,\epsilon^{abcd}\big(\{1^I 1^K\}\{1^L 1^J\} + \{1^J 1^I\}\{1^K 1^L\}\big)\,\eta_{a,12,I}\,\eta_{b,12,J}\,\eta_{c,12,K}\,\eta_{d,12,L},
\tag{4.1}
$$
where $\{i^I j^J\} \equiv [i^I|\,p_1\bar p_2\,|j^J]$. Its three-graviton projection matches the pure Einstein–Hilbert + dRGT cubic vertex exclusively at the unique parameter $\alpha_3 = -\frac{1}{2}$ (where $3\mathcal{L}_1 + \mathcal{L}_2 \to 2\mathcal{B}_2$, $\mathcal{A}_3|_{hhh} = 256 m^8 \mathcal{B}_2$, verified in `verify_all.py`, Check 3).

Because $h^{IJKL}$ is the unique $\mathbf{1}_0$ state in the 256-state $\mathcal{N}=4$ multiplet, gluing two copies of $\mathcal{A}_3^{\mathcal{N}=4}$ across the $s$-channel pole via Grassmann integration $\int d^8\eta_P\,\mathcal{A}_3(1,2,P)\,\mathcal{A}_3(-P,3,4)$ can only exchange the massive graviton $h$ when all four external legs are gravitons. Direct Grassmann gluing on a boosted complex $s$-pole ($s = m^2$) confirms exact equality with pure massive spin-2 exchange at $\alpha_3 = -1/2$ to relative error $9.86 \times 10^{-12}$ (`verify_all.py`, Check 3).

Evaluating the 520-constraint $\mathcal{N}=4$ SWI oracle on the full four-graviton amplitude (1.15) at generic kinematics gives (`verify_all.py`, Check 5):

| Four-Graviton Amplitude | Relative Distance to 105-dim $\mathcal{N}=4$ SWI Image |
|---|---|
| $\mathcal{M}_4^{\mathrm{exch}}(\alpha_3 = -\frac{1}{2})$ alone | $3.000 \times 10^{-1}$ (violates SWIs) |
| $\mathcal{M}_4^{\mathrm{EH}4}$ alone | $3.533 \times 10^{-1}$ (violates SWIs) |
| $\mathcal{M}_4^{\mathrm{EH}+\mathrm{dRGT}}(\alpha_3 = -\frac{1}{2};\; A_1 = -\frac{11}{8}, A_2 = \frac{1}{2})$ (on $L_{\mathrm{dRGT}}$) | $7.333 \times 10^{-13}$ (**exact zero**) |
| $\mathcal{M}_4^{\mathrm{EH}+\mathrm{dRGT}}(\alpha_3 = -\frac{1}{2};\; A_1, A_2)$ (**arbitrary off-line** $A_1, A_2 \in \mathbb{R}^2$) | $7.047 \times 10^{-13}$ (**exact zero**) |
| $\mathcal{M}_4^{\mathrm{EH}+\mathrm{dRGT}}(\alpha_3 = 0;\; \text{on } L_{\mathrm{dRGT}})$ | $6.164 \times 10^{-1}$ ($\mathcal{O}(1)$ violation) |

This confirms two complementary facts simultaneously:
1. The EH quartic contact term $\mathcal{M}_4^{\mathrm{EH}4}$ is **uniquely forced** by the massive $\mathcal{N}=4$ SWIs to complete the graviton exchange poles $\mathcal{M}_4^{\mathrm{exch}}(\alpha_3 = -1/2)$, and $\alpha_3 = -1/2$ is uniquely enforced at four points as well as three points.
2. Once $\mathcal{M}_4^{\mathrm{exch}}(-\frac{1}{2}) + \mathcal{M}_4^{\mathrm{EH}4}$ is present, **every point $(A_1, A_2) \in \mathbb{R}^2$** satisfies all 520 $\mathcal{N}=4$ SWIs identically, because $\mathcal{K}_1$ and $\mathcal{K}_2$ individually lie in the 105-dimensional SWI image as the projections of the purely local contact superamplitudes $\mathcal{O}_1^{\mathcal{N}=4}$ and $\mathcal{O}_2^{\mathcal{N}=4}$.

**Exact spurious-pole-free superamplitude lift.** Because the linear map $V_{(4,4)} \to \mathbb{C}^{105} \subset \mathbb{C}^{625}$ is bijective, inverting it on $\mathcal{M}_4^{\mathrm{EH}+\mathrm{dRGT}}(\alpha_3 = -1/2; A_1, A_2)$ uniquely reconstructs all other component four-point amplitudes of the $\mathcal{N}=4$ multiplet. On the Clifford-vacuum scalars $(\phi_1,\phi_2,\tilde\phi_3,\tilde\phi_4)$, we obtain (verified across all 6 crossing channels to relative error $3.64 \times 10^{-12}$ in `verify_all.py`, Check 5):
$$
\mathcal{M}_4^{\mathrm{canon}}(\phi_1,\phi_2,\tilde\phi_3,\tilde\phi_4)
= -\frac{1}{M_P^2}\left(s^2 - 3m^2 s + \frac{3}{2}m^4\right)\left(\frac{1}{t-m^2} + \frac{1}{u-m^2}\right)
+ \frac{8 m^2}{M_P^2}\left(A_1 + 2A_2 + \frac{3}{8}\right).
\tag{4.2}
$$
Crucially, (4.2) has **no spurious kinematic poles** (such as $1/t$, $1/(s - 4m^2)$, or $1/(stu)$). On the $t$-channel pole $t \to m^2$, where $s + u = 3m^2$ and $s - u = -3m^2\cos\theta_t$, the numerator reduces identically to the pure spin-2 Legendre polynomial:
$$
\left(s^2 - 3m^2 s + \frac{3}{2}m^4\right)\Bigg|_{t = m^2}
= \frac{1}{4}\left((s-u)^2 - 3m^4\right)
= \frac{3}{2}m^4\,P_2(\cos\theta_t),
\tag{4.3}
$$
matching exact minimal Einstein–Hilbert graviton exchange of a complex scalar $\mathcal{L} = -|\partial\phi|^2 - m^2|\phi|^2$, with zero $|\phi|^4$ contact interaction precisely on $L_{\mathrm{dRGT}}$.

### 4.3 Exact $\mathcal{N}=3$ $R$-Singlet Pole Sum: Forced Parity-Odd Axial-Vector Exchange

In EJP [1], the general $SU(3)_R \times U(1)_R$-invariant cubic superamplitude for the massive $\mathcal{N}=3$ spin-2 multiplet is a two-parameter family parametrized by $(\beta_1, \beta_2)$:
$$
\mathcal{A}_3^{\mathcal{N}=3;\; I_1 I_2 I_3}(1,2,3)
= \delta^{(6)}(Q^\dagger)\,\epsilon^{abc}\,F^{I_1 I_2 I_3 J K L}(\beta_1,\beta_2)\,\eta_{a,12,J}\,\eta_{b,12,K}\,\eta_{c,12,L},
\tag{4.4}
$$
whose three-graviton projection reproduces the two independent parity-even massive three-graviton structures $\mathcal{B}_1 = m^2(z_1\cdot z_2)(z_1\cdot z_3)(z_2\cdot z_3)$ and $\mathcal{B}_2 = [(z_2\cdot z_3)(p_2\cdot z_1) + \text{cyc.}]^2$ with coefficients
$$
\mathcal{A}_3^{\mathcal{N}=3}\Big|_{hhh} = m^{10}\Big[(-192\beta_1)\,\mathcal{B}_1 + (896\beta_1 + 256\beta_2)\,\mathcal{B}_2\Big]
\tag{4.5}
$$
(reproducing EJP [1] to 16 digits in `verify_all.py`, Check 3). Matching the dRGT cubic graviton vertex $\mathcal{M}_3^{\mathrm{dRGT}}(h_1,h_2,h_3) \propto 4\mathcal{B}_2 + (6\alpha_3 + 3)\mathcal{B}_1$ relates $\beta_1/\beta_2$ directly to $\alpha_3$:
$$
\frac{\mathcal{B}_1\text{ coeff}}{\mathcal{B}_2\text{ coeff}} = \frac{-192\beta_1}{896\beta_1 + 256\beta_2} = \frac{6\alpha_3 + 3}{4}
\quad\Longleftrightarrow\quad
\beta_1 \propto \left(\alpha_3 + \frac{1}{2}\right).
\tag{4.6}
$$
In particular, $\beta_1 = 0$ corresponds to the $\mathcal{N}=4$ point $\alpha_3 = -\frac{1}{2}$, whereas $\beta_1 = 1, \beta_2 = 0$ corresponds to $\alpha_3 = -\frac{4}{7}$.

Because the $\mathcal{N}=3$ long multiplet contains **two** $\mathbf{1}_0$ bosons—the graviton $h^{IJKL}$ and the axial vector $\gamma^{IJ}$—the $s$-channel multiplet-exchange residue obtained by exact Grassmann gluing $\int d^6\eta_P\,\epsilon_{I_P J_P}\,\mathcal{A}_3^{I_1 I_2 I_P}(1,2,P)\,\mathcal{A}_3^{I_3 I_4 J_P}(3,4,-P)$ receives contributions from **both** $h$ and $\gamma$:
1. At $\alpha_3 = -\frac{1}{2}$ ($\beta_1 = 0$), the $s$-pole Grassmann gluing matches pure massive spin-2 exchange to relative error $1.16 \times 10^{-13}$ (`verify_all.py`, Check 3), proving $A_3(h,h,\gamma) = 0$ identically at $\alpha_3 = -\frac{1}{2}$.
2. For $\alpha_3 \neq -\frac{1}{2}$ ($\beta_1 \neq 0$), subtracting the pure massive spin-2 exchange residue from the exact $s$-pole Grassmann gluing leaves a nonzero residual $25 \times 25$ matrix $\Delta R_s$ with **exact rank 2** (SVD singular values $[146.12,\; 7.45,\; 2.92 \times 10^{-10}]$ in Check 3!).

Why rank 2 instead of rank 3 for a massive spin-1 vector? Because $\mathcal{N}=3$ supersymmetry forces the $hh\gamma$ coupling to be the unique **parity-odd, 1-derivative Chern–Simons-like interaction**
$$
\mathcal{L}_{hh\gamma}^{\mathcal{N}=3}
= \frac{\sqrt{6}\left(\alpha_3 + \frac{1}{2}\right)}{M_P}\,\epsilon^{\mu\nu\rho\sigma}\,h_{\mu\alpha}\,\partial_\nu h^\alpha{}_\rho\,\gamma_\sigma,
\tag{4.7}
$$
whose momentum-space source current for two on-shell TT gravitons $(h_1, p_1)$ and $(h_2, p_2)$ is
$$
J_1^\sigma(h_1, h_2) = \epsilon^{\mu\nu\rho\sigma}\,h_{1,\mu\alpha}\,h_2^\alpha{}_\rho\,(p_2 - p_1)_\nu.
\tag{4.8}
$$
Notice that $J_1^\sigma(h_1, h_2)$ is **identically symmetric** under $1 \leftrightarrow 2$ (exchanging $h_1 \leftrightarrow h_2$ swaps $\mu \leftrightarrow \rho$ in $\epsilon^{\mu\nu\rho\sigma}$ giving $-1$, and $p_2 - p_1 \to -(p_2 - p_1)$ gives another $-1$, total $+1$), and **identically orthogonal to the relative momentum $(p_2 - p_1)_\sigma$** by antisymmetry of $\epsilon^{\mu\nu\rho\sigma}$:
$$
(p_2 - p_1)_\sigma\,J_1^\sigma(h_1, h_2)
= \epsilon^{\mu\nu\rho\sigma}\,h_{1,\mu\alpha}\,h_2^\alpha{}_\rho\,(p_2 - p_1)_\nu (p_2 - p_1)_\sigma \equiv 0.
\tag{4.9}
$$
Because the massive vector propagator $\Pi_{\sigma\tau}(P) = \eta_{\sigma\tau} + P_\sigma P_\tau / m^2$ projects onto the three-dimensional polarization subspace orthogonal to $P = p_1 + p_2$, the additional orthogonality $(p_2 - p_1)\cdot J_1 = 0$ restricts $J_1$ to the two-dimensional subspace of transverse polarizations orthogonal to the decay axis in the $P$-rest frame (zero coupling to the helicity-0 longitudinal mode of $\gamma$ on the $s$-pole), explaining the **exact rank-2 SVD** $[146.12,\; 7.45,\; 2.92 \times 10^{-10}]$. Including the factor $(i)^2 = -1$ from two factors of the 1-derivative vertex $\partial_\nu \to i p_\nu$, the unitary $\gamma$-exchange contribution to the four-graviton amplitude is
$$
\mathcal{M}_4^{(\gamma)}(\alpha_3)
= -\frac{6\left(\alpha_3 + \frac{1}{2}\right)^2}{M_P^2}\sum_{c \in \{s,t,u\}}
\frac{J_{1,c,L}^\sigma\,\Pi_{\sigma\tau}(P_c)\,J_{1,c,R}^\tau}{P_c^2 + m^2}.
\tag{4.10}
$$
Check 3 of `verify_all.py` verifies $\Delta R_s$ against (4.10) at $\alpha_3 = -\frac{4}{7}$ (where $-6(\alpha_3 + 1/2)^2 \cdot (7/2)^2 = -6(1/14)^2 (49/4) = -\frac{3}{8}$!) to relative error $1.185 \times 10^{-11}$!

Evaluating the 280-constraint $\mathcal{N}=3$ SWI oracle across multiple values of $\alpha_3$ gives (`verify_all.py`, Check 5):

| $\alpha_3$ | SWI dist (dRGT graviton only) | SWI dist (dRGT + $\mathcal{M}_4^{(\gamma)}$, on $L_{\mathrm{dRGT}}$) | SWI dist (dRGT + $\mathcal{M}_4^{(\gamma)}$, **off-line** $A_1,A_2$) |
|---|---|---|---|
| $-0.5000$ | $1.280 \times 10^{-14}$ | $1.280 \times 10^{-14}$ | $1.385 \times 10^{-14}$ |
| $-4/7 \approx -0.5714$ | $6.340 \times 10^{-3}$ | $1.110 \times 10^{-14}$ | $1.347 \times 10^{-14}$ |
| $0.0000$ | $2.410 \times 10^{-1}$ | $3.812 \times 10^{-14}$ | $1.385 \times 10^{-14}$ |
| $+1.7000$ | $2.063 \times 10^{-1}$ | $3.420 \times 10^{-14}$ | $3.201 \times 10^{-14}$ |

Moreover, testing the high-energy scaling of $\mathcal{M}_4^{(\gamma)}$ (`verify_all.py`, Check 5) shows:
- In longitudinal $(0,0;0,0)$ scattering: $\mathcal{M}_4^{(\gamma)}(0,0;0,0) = \mathcal{O}(E^4)$ (scaling exponent $4.007$ between $E=15m$ and $E=30m$), because $\varepsilon^{(0)}_{\mu\alpha}\varepsilon^{(0)\alpha}{}_\rho \sim p_{1\mu} p_{2\rho}$ contracts antisymmetrically against $(p_2 - p_1)_\nu$ in $\epsilon^{\mu\nu\rho\sigma}$ and kills the leading longitudinal powers!
- Across all $625$ helicity combinations: $\max |\mathcal{M}_4^{(\gamma)}| = \mathcal{O}(E^6)$ (scaling exponent $6.006$, i.e., $\Lambda_3$ scale).

Hence the supersymmetry-mandated axial-vector exchange $\mathcal{M}_4^{(\gamma)}(\alpha_3)$ preserves the $\Lambda_3$ scale on $L_{\mathrm{dRGT}}$, does not shift the ghost-free line $A_1 + 2A_2 = -\frac{3}{8}$, and together with $\mathcal{O}_1^{\mathcal{N}=3}, \mathcal{O}_2^{\mathcal{N}=3}$ makes the entire three-parameter family $(\alpha_3, A_1, A_2) \in \mathbb{R}^3$ exactly consistent with all 12 $\mathcal{N}=3$ massive supercharges.

---

## 5. Exhaustive Classification of Non-$R$-Singlet Cubic Superamplitudes

We now answer the second question posed in `PC-12991`: *whether allowing non-$R$-singlet cubic superamplitudes with vanishing three-graviton projection alters the four-graviton pole sum (or changes the quartic potential conclusion).*

Because the massive graviton $h^{IJKL}$ is an $SU(\mathcal{N})_R \times U(1)_R$ singlet ($\mathbf{1}_0$), any cubic superamplitude $\mathcal{A}_3$ transforming in a nontrivial representation $R \neq \mathbf{1}_0$ of $SU(\mathcal{N})_R \times U(1)_R$ automatically satisfies $\mathcal{A}_3|_{hhh} \equiv 0$. However, in a four-graviton amplitude $\mathcal{M}_4(h_1,h_2,h_3,h_4)$, an internal exchanged boson $\Phi_P$ in representation $\bar R$ can still contribute an $s,t,u$-channel pole via $\mathcal{A}_3^{(R)}(h_1,h_2,\Phi_P)\,\mathcal{A}_3^{(\bar R)}(\bar\Phi_{-P},h_3,h_4)$ whenever $\mathcal{A}_3^{(R)}$ is $S_3$-super-symmetric and has a nonzero $hh\Phi$ projection.

### 5.1 Complete Classification for $\mathcal{N}=4$

In $\mathcal{N}=4$ superspace, a general 3-point superamplitude takes the form $\mathcal{A}_3 = \delta^{(8)}(Q^\dagger)\,G_3(\eta_{a,12}^I)$, where $G_3$ is a polynomial of total Grassmann degree $d \in \{0, 2, 4, 6, 8\}$ (even for bosonic couplings to $hh$) in the 8 $Q$-invariant variables $\eta_{a,12}^I$ ($a=1,\dots,4$; $I=1,2$). Decomposing $G_3$ into irreducible representations of $SU(4)_R \times U(1)_R \times SU(2)_{\mathrm{LG},1}$ (since $\eta_{a,12}^I$ carries only a single little-group spinor index $I$, which transforms by $M_{12}, M_{13} \in SL(2,\mathbb{C})$ with $\det M_{12} = \det M_{13} = +1$ under $1 \leftrightarrow 2$ and $1 \leftrightarrow 3$ on the support of $\delta^{(2)}(Q^\dagger)$, verified in `verify_all.py`, Check 6) yields **9 bosonic sectors** in total:

| $d$ | $SU(4)_R \times U(1)_R$ | $SU(2)_{\mathrm{LG},1}$ spin $j_1$ | Number of $S_3$-Bose solutions | $A_3(h_1,h_2,\Phi_3)$ | Contributes to $4h$ pole sum? |
|---|---|---|---|---|---|
| $0$ | $\mathbf{1}_{+4}$ | $0$ | **1** | $\langle\mathbf{12}\rangle^4\,\phi_3$ | **Yes** (spin-0 $\phi \leftrightarrow \tilde\phi$) |
| $2$ | $\mathbf{10}_{+2}$ | $0$ | **1** | $\langle\mathbf{12}\rangle^3[\mathbf{12}]\,\phi^{(10)}_3$ | **Yes** (spin-0 $\mathbf{10} \leftrightarrow \overline{\mathbf{10}}$) |
| $2$ | $\mathbf{6}_{+2}$ | $1$ | **0** | $0$ | No |
| $4$ | $\mathbf{20}'_0$ | $0$ | **1** | $\langle\mathbf{12}\rangle^2[\mathbf{12}]^2\,\phi^{(20')}_3 \propto (z_1\cdot z_2)^2\phi_3$ | **Yes** (0-deriv dilaton!) |
| $4$ | $\mathbf{15}_0$ | $1$ | **0** | $0$ | No |
| $4$ | $\mathbf{1}_0$ ($R$-singlet) | $2$ | **1** (EJP [1]) | $256 m^8 \mathcal{B}_2$ (graviton) | **Yes** (spin-2 graviton) |
| $6$ | $\overline{\mathbf{10}}_{-2}$ | $0$ | **1** | $\langle\mathbf{12}\rangle[\mathbf{12}]^3\,\phi^{(\overline{10})}_3$ | **Yes** (spin-0 $\overline{\mathbf{10}} \leftrightarrow \mathbf{10}$) |
| $6$ | $\mathbf{6}_{-2}$ | $1$ | **0** | $0$ | No |
| $8$ | $\mathbf{1}_{-4}$ | $0$ | **1** | $[\mathbf{12}]^4\,\tilde\phi_3$ | **Yes** (spin-0 $\tilde\phi \leftrightarrow \phi$) |

*Proof of Table entries.*
1. **Spin-0 sectors ($j_1 = 0$; $d = 0,2,4,6,8$):** Every $j_1 = 0$ tensor in $\eta_{a,12}^I$ is a polynomial of degree $k = d/2 \in \{0,1,2,3,4\}$ in the $SU(2)_{\mathrm{LG}}$-singlet bilinear $T^{(12)}_{ab} = \frac{1}{2}\epsilon_{IJ}\eta^J_{a,12}\eta^I_{b,12}$ (specifically: $1$ for $\mathbf{1}_{+4}$; $T^{(12)}_{ab}$ for $\mathbf{10}_{+2}$; $T^{(12)}_{ab}T^{(12)}_{cd}$ in the Young tableau $\boxplus$ for $\mathbf{20}'_0$; $\epsilon^{abcd}T^{(12)}_{ae}T^{(12)}_{bf}T^{(12)}_{cg}$ for $\overline{\mathbf{10}}_{-2}$; and $\epsilon^{a_1a_2a_3a_4}\epsilon^{b_1b_2b_3b_4}\prod_{r=1}^4 T^{(12)}_{a_r b_r}$ for $\mathbf{1}_{-4}$). Because $\det M_{12} = \det M_{13} = +1$ on the support of $\delta^{(2)}(Q^\dagger)$, $T^{(12)}_{ab}$ is **strictly $S_3$-invariant** under all permutations of $(1,2,3)$! Hence every one of the 5 scalar sectors yields a **unique** $S_3$-Bose-symmetric cubic superamplitude $\mathcal{A}_3^{(k)} \propto \delta^{(8)}(Q^\dagger)\,(T^{(12)})^k$, whose projection onto two gravitons and a scalar is proportional to $\langle\mathbf{12}\rangle^{4-k}[\mathbf{12}]^k$.
2. **Spin-1 sectors ($j_1 = 1$; $\mathbf{6}_{+2}, \mathbf{15}_0, \mathbf{6}_{-2}$):** To contract a symmetric $SU(2)_{\mathrm{LG},1}$ rank-2 index pair $(IJ)$ without introducing extra free leg indices, the unique kinematic symmetric tensor is $S_1^{IJ} \equiv \{1^I 1^J\} + \{1^J 1^I\}$. Under both transpositions $1 \leftrightarrow 2$ and $1 \leftrightarrow 3$, the brace tensor $\{i^I j^J\} = [i^I|p_1\bar p_2|j^J]$ acquires a minus sign from $p_1\bar p_2 \to p_2\bar p_1 = -p_1\bar p_2 + \text{const}\cdot\mathbf{1}$, and transforming by $M_{12}, M_{13}$ yields $M_{12}^T S_{1,(12)} M_{12} = -S_1$ and $M_{13}^T S_{1,(13)} M_{13} = -S_1$ identically (verified to $1.47 \times 10^{-15}$ in `verify_all.py`, Check 6). Hence $S_1^{IJ}$ is **strictly $S_3$-antisymmetric**, leaving **zero** $S_3$-Bose-symmetric non-$R$-singlet vector cubic superamplitudes!

**Exact four-graviton pole sum from non-$R$-singlet scalar exchange.**  
Taking, for example, the $\mathbf{20}'_0$ dilaton coupling ($k=2$, realized physically in EJP's $\mathcal{N}=2 \otimes \mathcal{N}=2$ massive double copy [1]), gluing across the $s,t,u$-channel poles adds the crossing-symmetric spin-0 exchange amplitude
$$
\mathcal{M}_4^{(\mathbf{20}'_0)}(h_1,h_2,h_3,h_4)
= g_{\mathbf{20}'}^2\left[\frac{\operatorname{tr}(h_1 h_2)\operatorname{tr}(h_3 h_4)}{s - m^2}
+ \frac{\operatorname{tr}(h_1 h_3)\operatorname{tr}(h_2 h_4)}{t - m^2}
+ \frac{\operatorname{tr}(h_1 h_4)\operatorname{tr}(h_2 h_3)}{u - m^2}\right]
\tag{5.1}
$$
to the four-graviton pole sum. Remarkably, (5.1) already satisfies all 520 $\mathcal{N}=4$ SWIs by itself (verified to $1.295 \times 10^{-13}$ in `verify_all.py`, Check 5!) because it is the exact four-graviton projection of the manifestly supersymmetric four-point superamplitude
$$
\mathcal{A}_4^{(\mathbf{20}'_0)}
\propto \delta^{(8)}(Q^\dagger)\,\epsilon^{a_1a_2a_3a_4}\epsilon^{b_1b_2b_3b_4}
\left[\frac{T^{(12)}_{a_1b_1}T^{(12)}_{a_2b_2}T^{(34)}_{a_3b_3}T^{(34)}_{a_4b_4}}{s - m^2}
+ \frac{T^{(13)}_{a_1b_1}T^{(13)}_{a_2b_2}T^{(24)}_{a_3b_3}T^{(24)}_{a_4b_4}}{t - m^2}
+ \frac{T^{(14)}_{a_1b_1}T^{(14)}_{a_2b_2}T^{(23)}_{a_3b_3}T^{(23)}_{a_4b_4}}{u - m^2}\right],
\tag{5.2}
$$
by the exact same SymPy identity (3.9)! Analogous scalar-exchange pole sums arise from pairing $\mathbf{1}_{+4} \leftrightarrow \mathbf{1}_{-4}$ and $\mathbf{10}_{+2} \leftrightarrow \overline{\mathbf{10}}_{-2}$ (producing $\sum_c \frac{\langle\mathbf{ij}\rangle^4[\mathbf{kl}]^4 + [\mathbf{ij}]^4\langle\mathbf{kl}\rangle^4}{s_c - m^2}$ and $\sum_c \frac{\langle\mathbf{ij}\rangle^3[\mathbf{ij}]\langle\mathbf{kl}\rangle[\mathbf{kl}]^3 + \text{c.c.}}{s_c - m^2}$).

### 5.2 Complete Classification for $\mathcal{N}=3$

In $\mathcal{N}=3$ superspace, the three non-$R$-singlet bosonic sectors are $\mathbf{3}_{+2}$ ($d=1$), $\mathbf{8}_0$ ($d=3$), and $\overline{\mathbf{3}}_{-2}$ ($d=5$). Because $\eta_{a,12}^I$ transforms in $\mathbf{3}\otimes\mathbf{2}$ of $SU(3)_R \times SU(2)_{\mathrm{LG},1}$:
- $\mathbf{3}_{+2}$ carries a single $\eta_{a,12,K}$ ($j_1 = 1/2$),
- $\mathbf{8}_0$ carries the mixed-symmetry product $T^{(12)}_{ab}\eta_{c,12,K}$ (projected onto $\mathbf{8}_0$, $j_1 = 1/2$),
- $\overline{\mathbf{3}}_{-2}$ carries $\epsilon^{bcd}T^{(12)}_{ab}T^{(12)}_{ce}\eta_{d,12,K}$ ($j_1 = 1/2$).

Because $T^{(12)}_{ab}$ is strictly $S_3$-invariant, **all three non-$R$-singlet sectors share the exact same kinematic tensor problem**: finding all $S_3$-Fermi-antisymmetric tensors $F^{I_1 I_2 I_3 K}$ built from products of two 3-point braces $\{i^A j^B\}$. Constructing the full 12-element spanning set of quadratic brace tensors (which has rank **6** on the support of $\delta^{(2)}(Q^\dagger)\eta_{12,K}$) and imposing $S_3$-Fermi-antisymmetry under $1 \leftrightarrow 2$ and $1 \leftrightarrow 3$ directly on the 64-dimensional Grassmann space (`verify_all.py`, Check 6) establishes:
1. There is **exactly 1 unique** $S_3$-Fermi-antisymmetric solution $F_{\mathrm{sol}}^{I_1 I_2 I_3 K}$ in each of the three sectors $\mathbf{3}_{+2}, \mathbf{8}_0, \overline{\mathbf{3}}_{-2}$.
2. Projecting $F_{\mathrm{sol}}$ onto two gravitons $(h_1,h_2)$ and the bosonic states $(\phi_3, \gamma_3)$ of leg 3 yields:
   - **Zero vector coupling:** $|A_3(h_1,h_2,\gamma_3)| / |A_3(h_1,h_2,\phi_3)| = 4.71 \times 10^{-14}$ (identically zero);
   - **Nonzero scalar coupling:** $A_3(h_1,h_2,\phi_3) \propto \langle\mathbf{12}\rangle^{3-k}[\mathbf{12}]^{k+1}$ for $k = 0,1,2$ ($\mathbf{3}_{+2}, \mathbf{8}_0, \overline{\mathbf{3}}_{-2}$, respectively). In particular, the $\mathbf{8}_0$ sector ($k=1$) gives the zero-derivative dilaton coupling $\langle\mathbf{12}\rangle^2[\mathbf{12}]^2 \propto (z_1\cdot z_2)^2$ (realized in EJP's $\mathcal{N}=2 \otimes \mathcal{N}=1$ massive double copy [1]).

**Effect on the quartic graviton potential.** Thus, allowing non-$R$-singlet cubic superamplitudes **does** genuinely modify the four-graviton $s,t,u$-channel pole sum through spin-0 scalar exchanges (for both $\mathcal{N}=4$ and $\mathcal{N}=3$), while never introducing non-$R$-singlet spin-1 poles. However, because $\mathcal{O}_1^{\mathcal{N}}$ and $\mathcal{O}_2^{\mathcal{N}}$ remain completely independent purely local contact superamplitudes, the zero-derivative four-graviton potential $(A_1, A_2)$ remains completely unconstrained over all of $\mathbb{R}^2$ in all cases.

---

## 6. Order-by-Order Structure of Local Four-Point Superamplitudes and Physical Interpretation

Order by order in derivatives (equivalently in Mandelstam degree $2d$ beyond the zero-derivative potential), the space of $SU(\mathcal{N})_R \times U(1)_R$-invariant local four-point superamplitudes decomposes cleanly:
- **0-derivative order ($d = 0$):** Spanned by $\mathcal{O}_1^{\mathcal{N}}$ and $\mathcal{O}_2^{\mathcal{N}}$ (Theorem 2), whose four-graviton projections are $\mathcal{K}_1$ and $\mathcal{K}_2$ with **zero** higher-derivative terms. Thus already at **zeroth order in derivatives**, the massive SWIs allow the entire 2D plane $(A_1, A_2) \in \mathbb{R}^2$.
- **Higher-derivative orders ($d \ge 1$, i.e., $2d$-derivative contact operators):** Multiplying $\mathcal{O}_1^{\mathcal{N}}, \mathcal{O}_2^{\mathcal{N}}$ by symmetric polynomials in the Mandelstam invariants $(s,t,u)$—such as $s^2 + t^2 + u^2$ ($d=2$), $stu$ ($d=3$), etc.—or replacing $T^{(ij)}_{ab}$ by momentum-weighted bilinears such as $(p_i \cdot p_j)\,T^{(ij)}_{ab}$ (which starts at $d=1$, e.g., $s\,\mathcal{I}((12),(12),(34),(34)) + (t) + (u)$) generates infinitely many purely local, crossing-symmetric higher-derivative superamplitudes. Because every such operator vanishes identically at zero derivatives (its Taylor expansion in momenta starts at $\mathcal{O}(p^{2d})$ beyond $m^2$), higher-derivative local superamplitudes cannot cancel or correlate the two zero-derivative coefficients $(A_1, A_2)$.

**Why extended massive supersymmetry fixes cubic gravity but not the quartic dRGT line.**  
At three points, 16-supercharge massive supersymmetry ($\mathcal{N}=4$) is remarkably rigid: it uniquely selects the cubic dRGT coupling $\alpha_3 = -\frac{1}{2}$ ($c_3 = \frac{1}{4}$), and at four points it uniquely ties the Einstein–Hilbert quartic vertex $\mathcal{M}_4^{\mathrm{EH}4}$ to the graviton-exchange poles (eliminating $\mathcal{O}(E^{10})$ growth). Why does it fail to select the ghost-free quartic dRGT line $A_1 + 2A_2 = -\frac{3}{8}$?

The physical explanation is made transparent by the scalar partner equation (3.14) and (4.2):
1. In the massless limit $m \to 0$ at fixed $M_P$, the $\mathcal{N}=4$ massive spin-2 multiplet decomposes into massless helicity states where the helicity-0 graviton mode is related by supersymmetry to the spin-0 Clifford-vacuum scalars $\phi, \tilde\phi$.
2. A generic massive-graviton quartic potential shifted off $L_{\mathrm{dRGT}}$ by $\delta = A_1 + 2A_2 + \frac{3}{8}$ lowers the strong-coupling scale of the graviton sector from $\Lambda_3 = (m^2 M_P)^{1/3}$ to $\Lambda_4 = (m^3 M_P)^{1/4}$ (reflecting a Boulware–Deser sixth mode above $\Lambda_4$). Yet from the perspective of on-shell tree-level massive supersymmetry around Minkowski space—which propagates only the 5 on-shell spin-2 polarizations (and their superpartners) and knows nothing about the strong-coupling cutoff $\Lambda_3$ vs $\Lambda_4$—the off-line operator $\delta\,(A_1 \widehat{\mathcal{O}}_1 + A_2 \widehat{\mathcal{O}}_2)$ is completely local and supersymmetric: its scalar superpartner is simply the renormalizable quartic potential $\frac{2m^2\delta}{M_P^2}|\phi|^4$!
3. Therefore, **extended massive supersymmetry alone ($\mathcal{N}=3$ or $\mathcal{N}=4$) does not enforce the ghost-free quartic dRGT tuning**. Achieving the $\Lambda_3$ ghost-free line requires an additional physical input beyond the massive SWIs—such as demanding improved UV high-energy behavior $\mathcal{M}_4(0,0;0,0) = \mathcal{O}(E^6)$ (absence of $\Lambda_4$ growth) or, equivalently in the $\mathcal{N}=4$ multiplet, demanding that the four-scalar contact amplitude $A_4(\phi,\phi,\tilde\phi,\tilde\phi)$ vanish!

---

## 7. Independent Computational Verification Summary

All theorems, identities, pole gluings, SWI rank calculations, and classifications in this proof are independently verified by the self-contained Python suite `verify_all.py` (using SymPy and NumPy, exact runtime 34.3 s; full recorded output in `verification_output.txt`):

- **Check 1 (Exact Symbolic dRGT Expansion):** Verifies eqs. (1.8)–(1.12) symbolically in SymPy with exact rational arithmetic, including the affine line $A_1 + 2A_2 = -\frac{3}{8}$ and exact agreement with Cheung–Remmen's $(c_3, d_5)$ parametrization at $\mathcal{O}(h^2), \mathcal{O}(h^3), \mathcal{O}(h^4)$.
- **Check 2 (Exact Tree-Level 4-Graviton Benchmark):** Evaluates $\mathcal{M}_4(0,0;0,0)$ directly from the full off-shell Einstein–Hilbert + dRGT Lagrangian expansion, confirming exact $\mathcal{O}(E^6)$ coefficient $-\frac{1+2\alpha_3+9\alpha_3^2-16\alpha_4}{6}stu$ on $L_{\mathrm{dRGT}}$, $\mathcal{O}(E^4)$ Galileon-decoupled scaling at $(\alpha_3,\alpha_4)=(-\frac{1}{2},\frac{9}{64})$ and $(-\frac{1}{3},\frac{1}{12})$, and exact $\mathcal{O}(E^8)$ coefficient $\frac{\delta}{18}(s^2+t^2+u^2)^2$ off $L_{\mathrm{dRGT}}$.
- **Check 3 (EJP Cubic Superamplitudes & Exact $s$-Pole Grassmann Gluing):** Verifies $Q\delta^{(2)}(Q^\dagger) = Q^\dagger\delta^{(2)}(Q^\dagger) = Q\eta_{12}^K = 0$ ($< 10^{-13}$), reproduces EJP's exact cubic projections ($256$ for $\mathcal{N}=4$; $(-192, 896)$ and $(0, 256)$ for $\mathcal{N}=3$), verifies boosted complex $s$-pole Grassmann gluing against pure spin-2 exchange for $\mathcal{N}=4$ ($9.86 \times 10^{-12}$) and $\mathcal{N}=3$ at $\alpha_3 = -1/2$ ($1.16 \times 10^{-13}$), and verifies the exact rank-2 parity-odd $\gamma$-exchange residue (4.10) at $\alpha_3 = -4/7$ ($1.19 \times 10^{-11}$).
- **Check 4 (Symbolic & 625-Helicity Proof of $\mathcal{O}_1, \mathcal{O}_2$):** Proves the 16-variable Grassmann integral identities (3.8)–(3.9) symbolically in SymPy with exact zero remainder, verifies $\det M = +1$ and $T^{(ji)}_{ab} = +T^{(ij)}_{ab}$ ($< 10^{-14}$), verifies $\mathcal{O}_1^{\mathcal{N}=4}|_{hhhh} = 240 m^2 \mathcal{K}_1$ ($1.23 \times 10^{-15}$) and $\mathcal{O}_2^{\mathcal{N}=4}|_{hhhh} = 240 m^2 \mathcal{K}_2$ ($3.51 \times 10^{-15}$) across all 625 polarizations, and verifies the exact scalar partner values $+\frac{1}{32}m^2, +\frac{1}{16}m^2$ and exact vanishing on $-2\mathcal{K}_1 + \mathcal{K}_2$ ($2.92 \times 10^{-14}$).
- **Check 5 (Pointwise SWI Oracles & Full Superamplitude Lifts):** Verifies rank $105/625$ ($\mathcal{N}=4$) and rank $345/625$ ($\mathcal{N}=3$), exact SWI satisfaction ($10^{-13}$–$10^{-14}$) for both on-line and arbitrary off-line $(A_1, A_2)$ in $\mathcal{N}=4$ ($\alpha_3 = -1/2$) and $\mathcal{N}=3$ (with $\mathcal{M}_4^{(\gamma)}(\alpha_3)$ for arbitrary $\alpha_3$), exact 6-channel match ($3.64 \times 10^{-12}$) to the closed-form scalar amplitude (4.2), $\mathcal{O}(E^4)/\mathcal{O}(E^6)$ scaling of $\mathcal{M}_4^{(\gamma)}$, and exact $\mathcal{N}=4$ SWI satisfaction ($1.30 \times 10^{-13}$) for the $\mathbf{20}'_0$ dilaton-exchange pole sum (5.1).
- **Check 6 (Exhaustive Non-$R$-Singlet Classification):** Verifies $\det M_{12} = \det M_{13} = +1$ (giving 1 $S_3$-Bose solution for each of the 5 $\mathcal{N}=4$ scalar sectors), strict $S_3$-antisymmetry of $S_1^{IJ}$ ($1.47 \times 10^{-15}$, giving 0 solutions for all 3 $\mathcal{N}=4$ vector sectors), and the unique $S_3$-Fermi-antisymmetric solution (1 out of 6) for each of the 3 $\mathcal{N}=3$ non-$R$-singlet sectors with zero vector coupling ($4.71 \times 10^{-14}$) and pure scalar coupling $\propto \langle\mathbf{12}\rangle^{3-k}[\mathbf{12}]^{k+1}$.

---

## References

1. L. Engelbrecht, C. R. T. Jones, and S. Paranjape, *Supersymmetric Massive Gravity*, arXiv:2205.12982 (`https://arxiv.org/abs/2205.12982`).
2. F. Herber, J. Flinckman, and S. F. Hassan, *Complete set of tree-level $2\to 2$ scattering amplitudes of ghost-free bimetric theory*, arXiv:2609.10760 (`https://arxiv.org/abs/2609.10760`).
3. C. Cheung and G. N. Remmen, *Positive Signs in Massive Gravity*, arXiv:1601.04068 (`https://arxiv.org/abs/1601.04068`).
4. A. Herderschee, S. Koren, and T. Trott, *Massive On-Shell Supersymmetric Scattering Amplitudes*, arXiv:1902.07204 (`https://arxiv.org/abs/1902.07204`).
5. A. Herderschee, S. Koren, and T. Trott, *Constructing $\mathcal{N}=4$ Coulomb Branch Superamplitudes*, arXiv:1902.07205 (`https://arxiv.org/abs/1902.07205`).
6. J. Bonifacio and K. Hinterbichler, *Bounds on Amplitudes in Effective Theories with Massive Spinning Particles*, arXiv:1804.08686 (`https://arxiv.org/abs/1804.08686`).
