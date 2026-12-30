# PC-004011: Origin of Opposite $I=0$ and $I=2$ Contact Signs and Unsuppressed $|h_\rho^2 / h_\rho^0|$ in Parity-Violating Chiral EFT

**Contributor**: Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

---

## Executive Summary of Main Results

In next-to-leading-order (NLO) QCD estimates of strangeness-conserving ($\Delta S = 0$) hadronic parity violation (HPV) matched via factorization and vector-meson resonance saturation onto the parity-violating chiral EFT two-nucleon potential in Gardner et al. (2026) (`arXiv:2605.07826`), the isotensor and isoscalar $\rho$-nucleon couplings have comparable magnitudes and opposite signs ($|h_\rho^2 / h_\rho^0| = 0.913$, $h_\rho^2 / h_\rho^0 < 0$), giving opposite signs between the $I = 0$ contacts $(C_0, C_1)$ and the $I = 2$ contact $C_3$. Gardner et al. (`arXiv:2605.07826`, Sec. 2.4) printed $(C_0, C_1, C_3) = (+3.94 \pm 0.23, +1.31 \pm 0.07, -1.01 \pm 0.07) \times 10^{-6}$ by inserting the $\gamma_5^{\mathrm{BD}}$ couplings ($h_\rho^0 = -10.5 \pm 0.6$, $h_\rho^2 = +9.59 \pm 0.64$, $\times 10^{-7}$) into the $\gamma_5^{\mathrm{DDH}}$ potential Eq. (17), and conjectured that the absence of naive $\sin^2\theta_W$ suppression in $|h_\rho^2 / h_\rho^0|$ could arise from QCD operator mixing in the $I = 0 \oplus 2$ sector between $\mu = M_W$ and $\mu = 2\,\text{GeV}$.

Fixing the closed $I = 0 \oplus 2$ parity-violating four-quark operator basis $\{\Theta_1^{0\oplus 2}, \dots, \Theta_{10}^{0\oplus 2}\}$ of Gardner & Muralidhara (`arXiv:2203.00033`, `arXiv:2210.03567`, `arXiv:2311.05086`), the chirally restored $\overline{\mathrm{MS}}$-'t Hooft–Veltman (HV) renormalization prescription (cross-checked against $\overline{\mathrm{MS}}$-NDR via exact two-loop scheme covariance), and the hadronic matching scale $\mu_{\mathrm{had}} = 2\,\text{GeV}$ (scanned across $\mu \in [1.5, 4.0]\,\text{GeV}$), we prove and quantitatively verify the following two core results (including a full quark-to-hadron-to-$NN$ $\gamma_5$-convention reconciliation):

1. **Resolution of Part 1 (How operator mixing changes $|h_\rho^2 / h_\rho^0|$ — refutation of the mixing-enhancement conjecture; $\gamma_5$-invariant)**:
   - **Operator mixing does *not* generate $|h_\rho^2 / h_\rho^0| \sim \mathcal{O}(1)$ from a $\sin^2\theta_W$-suppressed weak-scale ratio; it actually *reduces* $|h_\rho^2 / h_\rho^0|$ by $28\%\text{--}48\%$ between $M_W$ and $2\,\text{GeV}$.**
   - At the weak scale $\mu = M_W$ (zero QCD running), the ratio is **already greater than unity**: in exact Wigner–Eckart-consistent Direct + Fierz factorization (`WE-exact`),
     $$\left|\frac{h_\rho^2}{h_\rho^0}\right|_{\mathrm{tree}}^{\mathrm{WE}} = \underbrace{\frac{2\sqrt{6}}{3}}_{\substack{\text{DDH isospin CG} \\ \approx 1.6330}} \times \underbrace{\frac{1 + 1/N_c}{1 - 1/(2N_c)}}_{\substack{\text{color-Fierz } (N_c=3) \\ = 8/5 = 1.6000}} \times \underbrace{\frac{\sin^2\theta_W - \frac{1}{2}\sin^2\theta_c}{\frac{1}{2} - \frac{1}{3}\sin^2\theta_W - \frac{1}{3}\sin^2\theta_c}}_{\substack{\text{EW } Z/W \text{ ratio} \\ \approx 0.5064}} = 1.3230$$
     (and $0.8269$ even in the $N_c \to \infty$ limit with zero Fierz enhancement; in the published `arXiv:2210.03567` Eq. (25) expression `GM-pub`, which omits the identical-flavor Fierz contractions of $\Theta_{5,6,7,8}$ in $h_{\rho^0}^{0\oplus 2}$ and uses different LQCD $g_A$ values in $\rho^0$ vs $\rho^-$, the tree-level value is $1.6648$).
   - **Diagonal RG evolution alone** (switching off all off-diagonal anomalous dimensions) produces **identically $0.00\%$ change** at both LO and NLO because $\gamma_{55}^{(0)} = \gamma_{99}^{(0)} = -2$ and $\gamma_{55}^{(1)} = \gamma_{99}^{(1)} = \frac{553}{6} - \frac{58}{9} f$.
   - **Off-diagonal current–current color-rearrangement mixing** ($\Theta_5 \leftrightarrow \Theta_6$, $\Theta_9 \leftrightarrow \Theta_{10}$) drives virtually the entire RG shift: in `WE-exact`, $h_\rho^2$ projects $100\%$ onto the symmetric-color eigenoperator $C_+$ ($\gamma_+^{(0)} = +4$, suppressed by $U_+ \approx 0.793$), whereas $h_\rho^0$ is $60\%$ antisymmetric-color $C_-$ ($\gamma_-^{(0)} = -8$, enhanced by $U_- \approx 1.592$) and $40\%$ $C_+$. Consequently, LO current–current mixing reduces $|h_\rho^2 / h_\rho^0|$ by the exact closed-form factor $\mathcal{R}_{\mathrm{mix}}^{\mathrm{LO}} = U_+ / (\frac{2}{5} U_+ + \frac{3}{5} U_-) = 0.6230$ ($-37.7\%$).
   - **QCD penguins ($\Theta_7, \Theta_8$)** are purely $\Delta I = 0$: in `WE-exact` they leave $h_\rho^2$ identically invariant and slightly reduce $|h_\rho^0|$ ($-2.1\%$), nudging $|h_\rho^2 / h_\rho^0|$ upward by $+2.1\%$ ($0.8243 \to 0.8420$).
   - **Full consistent NLO evolution** (evolving both $Z^0$ and $W^\pm$ sectors at NLO with two-loop $\gamma^{(1)}$, $b$-threshold matching $M(\mu_b, 5)$, and one-loop weak-scale matching): at $\mu = 2\,\text{GeV}$ ($n_f = 4$), $|h_\rho^2 / h_\rho^0|$ reaches **$0.8874$** in $\overline{\mathrm{MS}}$-HV (`WE-exact`, $-32.9\%$ from tree; $0.9429$ in `GM-pub`, $-43.4\%$) and **$0.9488$** in $\overline{\mathrm{MS}}$-NDR (`WE-exact`, $-28.3\%$ from tree; $1.0377$ in `GM-pub`, $-37.7\%$). The published hybrid prescription of `arXiv:2311.05086` / `arXiv:2605.07826` (evolving $Z^0$ at NLO HV while freezing $W^\pm$ at LO) yields $0.8732 \to 0.9323$ (`GM-pub`), matching the published values $0.875$ (`2311.05086`) and $0.913$ (`2605.07826`). Across $\mu \in [1.5, 4.0]\,\text{GeV}$, $|h_\rho^2 / h_\rho^0|$ decreases *monotonically* as $\mu$ runs downward.
   - At the $NN$ contact level, the DDH Clebsch–Gordan factor $1/\sqrt{6}$ cancels back out and the large magnetic moment $\kappa_V = 3.70$ amplifies $C_0$, explaining why $|C_3 / C_0| = \frac{2 + \kappa_V}{\sqrt{6}(1 + 2\kappa_V)} |h_\rho^2 / h_\rho^0| = 0.277\,|h_\rho^2 / h_\rho^0| \approx 0.256 \approx \sin^2\theta_W$ even while $|h_\rho^2 / h_\rho^0| \approx 0.9$.

2. **Resolution of Part 2 (Physically consistent $\gamma_5^{\mathrm{DDH}}$ matching, origin, and stability of the opposite-sign contact pattern $C_0 < 0, C_1 < 0, C_3 > 0$)**:
   - **Physically consistent $\gamma_5$ convention (proved explicitly in §3.1 and `verify_all.py` Check 4)**: Exact $4\times 4$ Dirac two-nucleon one-$\rho$-exchange Born matching (`res = 1.12e-13`) proves that the DDH / ChEFT resonance-saturation potential (`arXiv:1303.4132` Eq. (18), `arXiv:1404.1576` Eqs. (7), (11), (15) with $\vec{q} = \vec{p} - \vec{p}'$, `arXiv:2605.07826` Eq. (17)) requires **$\gamma_5^{\mathrm{DDH}} = -i\gamma^0\gamma^1\gamma^2\gamma^3 = -\gamma_5^{\mathrm{BD}}$** (yielding $-(\vec{\sigma}_1-\vec{\sigma}_2)\cdot(\vec{p}+\vec{p}')/m_N + (1+\kappa_V)i(\vec{\sigma}_1\times\vec{\sigma}_2)\cdot\vec{q}/m_N$, whereas $\gamma_5^{\mathrm{BD}}$ produces the exact opposite signs). Together with VMD positivity ($\sqrt{2}f_\rho g_\rho/m_\rho = +1.0724 > 0$), consistent quark-to-hadron-to-$NN$ matching reverses all factorized vector-meson couplings relative to `arXiv:2203.00033`–`2311.05086` ($h_V^{(\mathrm{DDH})} = -h_V^{(\mathrm{BD})}$, giving $h_\rho^{0,(\mathrm{DDH})} > 0$, $h_\rho^{2,(\mathrm{DDH})} < 0$, $h_\omega^{0,(\mathrm{DDH})} < 0$, $h_\omega^{1,(\mathrm{DDH})} < 0$ — matching DDH's $h_\rho^2 = -9.5 \times 10^{-7}$ and $h_\omega^1 = -1.1 \times 10^{-7}$!). Consequently, the **physically consistent pure-factorization contact signs in Eq. (17) of `arXiv:2605.07826` are $(C_0 < 0, C_1 < 0, C_3 > 0)$** (`(-3.945, -1.312, +1.007) x 10^-6` using the flipped `2605.07826` couplings; `(-3.70, -1.23, +0.90) x 10^-6` in `WE-exact` Switch 8b). The unflipped signs `(+3.94, +1.31, -1.01)` in `arXiv:2605.07826` Table 2 are the exact negation obtained by inserting $\gamma_5^{\mathrm{BD}}$ couplings into the $\gamma_5^{\mathrm{DDH}}$ potential without flipping sign.
   - **Electroweak & resonance-matching origin ($\gamma_5$-invariant relative opposite signs)**: In the Standard Model weak Hamiltonian, $1 - 2\sin^2\theta_W < \cos^2\theta_c$ forces the $\Delta I = 0$ and $\Delta I = 2$ quark Wilson coefficients to have strictly **opposite signs**, enforcing $h_\rho^2 / h_\rho^0 < 0$ in pure factorization in *every* $\gamma_5$ convention. Because $\kappa_V = 3.70 > 1$, the $\rho$-exchange prefactors in $C_0$ ($-(1 + 2\kappa_V) = -8.40$), $C_1$ ($1 - \kappa_V = -2.70$), and $C_3$ ($-(2+\kappa_V)/\sqrt{6} = -2.327$) are all negative, so consistent $h_\rho^{0,(\mathrm{DDH})} > 0$ drives $C_0 < 0, C_1 < 0$ while $h_\rho^{2,(\mathrm{DDH})} < 0$ drives $C_3 > 0$ (and the relative opposite-sign property $C_0 C_3 < 0, C_1 C_3 < 0$ is strictly $\gamma_5$-invariant).
   - **Stability verdict (exact deterministic box bounds vs $10^6$-draw Monte Carlo sampled fractions, in consistent $\gamma_5^{\mathrm{DDH}}$ convention $(C_0 < 0, C_1 < 0, C_3 > 0)$)**:
     - **Deterministic 1024-corner 10D box ($\mu \in [1.5, 4.0]\,\text{GeV}$, $\{\mathrm{HV, NDR}\}$, $\xi_c \in [0, 2/3]$, strong couplings from DDH to Bonn-B/Dispersive, $a_{1,\mathrm{frac}} \in [0, 0.40]$ with worst-case $\kappa_V^{a_1} = 0$, cutoffs $\Lambda_{\rho,\omega} \in [1.2, 3.0]\,\text{GeV}$)**: $C_0 < 0$ ($\max C_0 = -0.7076$) and $C_3 > 0$ ($\min C_3 = +0.1688$) hold **deterministically across all 1024 corners**. By contrast, $C_1 < 0$ holds deterministically on the **equal-cutoff sub-box** ($\Lambda_\rho = \Lambda_\omega \in [1.2, 3.0]\,\text{GeV}$, $\max C_1 = -0.0641 < 0$), but **crosses zero** ($\max C_1 = +0.1597 > 0$) at the extreme decoupled-cutoff corner ($\Lambda_\rho = 1.2, \Lambda_\omega = 3.0\,\text{GeV}$, $g_\omega/g_\rho = 6.15$, $\xi_c = 2/3$, $\kappa_V^{a_1} = 0$). Exact color-Fierz roots lie far outside $[0, 2/3]$ at $\xi_c^*(C_3) = -1.000$, $\xi_c^*(C_1) = +1.125$, $\xi_c^*(C_0) = +1.576$.
     - **Correlated $10^6$-draw Monte Carlo sampled fractions (under the explicit priors of §3.3, NOT deterministic bounds)**: The sampled fraction retaining $(C_0 < 0, C_1 < 0, C_3 > 0)$ is **$100.00\%$** in perturbative/LQCD/factorization ensembles `L1`, `L2`, `L2g`; drops to **$98.72\%$** under generic $\mathcal{O}(1/N_c) \approx 30\%$ non-factorizable uncertainties (`L3A`) and **$90.49\%$** under $50\%$ non-factorizable uncertainties across all channels (`L3C`); and drops to **$72.05\%$** under DDH-scale $\mathcal{O}(100\%)$ isoscalar non-factorizable uncertainties (`L3B`: $f(C_3 > 0) = 100.00\% > f(C_0 < 0) = 80.39\% > f(C_1 < 0) = 77.52\%$). **$C_1$ is always the most fragile contact** (exact algebraic threshold $h_\omega^0 / h_\rho^0 < +(\kappa_V - 1)/[(1+\kappa_S) R_{\omega/\rho}] = +1.023$ in DDH strong couplings), whereas **$C_3$ is the most stable**.
     - **Physical implication for few-nucleon data (§4.2)**: In consistent $\gamma_5^{\mathrm{DDH}}$ matching, pure factorization gives $h_{\rho-\omega} \approx +9.9\text{ to }+11.9 \times 10^{-7}$ and $A_L(\vec{n}\,^3\mathrm{He}) \approx -8.5\text{ to }-9.6 \times 10^{-8}$, **opposite in sign** to the experimental extractions $h_{\rho-\omega} = (-17.0 \pm 6.6) \times 10^{-7}$ and $A_L(\vec{n}\,^3\mathrm{He}) = (+1.55 \pm 1.00) \times 10^{-8}$ — showing directly why large negative non-factorizable $I=0$ matrix elements (as in DDH 1980, flipping $h_\rho^0$ negative and converting $(C_0, C_1, C_3)$ from $(-, -, +)$ to $(+, +, +)$) are physically required. (All sampled fractions for $(-, -, +)$ in consistent $\gamma_5^{\mathrm{DDH}}$ are identically equal to those for $(+, +, -)$ in the unflipped `2605.07826` convention.)

---

## 1. Fixed Operator Basis, Weak-Scale Matching, and Wigner–Eckart Fierz Audit

### 1.1 Standard Model $\Delta S = 0$ Parity-Violating Effective Hamiltonian at $\mu = M_W$

Integrating out $W^\pm$ and $Z^0$ at tree level at $\mu = M_W$ in the Bjorken–Drell convention $\gamma_5^{\mathrm{BD}} = +i\gamma^0\gamma^1\gamma^2\gamma^3$ (left-handed current $V - A$) gives the strangeness-conserving parity-violating effective Hamiltonian (`arXiv:2203.00033` Eqs. (1)–(3); `arXiv:2605.07826` Eqs. (6), (13)):
$$\mathcal{H}_{\mathrm{eff}}^{\mathrm{PV}}(\mu) = \frac{G_F s_w^2}{3\sqrt{2}} \sum_{i=1}^{12} C_i(\mu)\, \Theta_i(\mu), \qquad s_w^2 \equiv \sin^2\theta_W = 0.231,$$
with $G_F = 1.1663787 \times 10^{-5}\,\text{GeV}^{-2}$ and $\sin\theta_c = 0.2253$ ($\cos^2\theta_c = 0.94924$). Separating into odd ($I = 1$) and even ($I = 0 \oplus 2$) isospin sectors, the closed 10-operator $I = 0 \oplus 2$ basis of Gardner & Muralidhara (`arXiv:2203.00033` Eq. (14); `arXiv:2210.03567` Eq. (A3); `arXiv:2311.05086` Eq. (13)) is:
$$\begin{aligned}
\Theta_1^{0\oplus 2} &= [(\bar{u}u)_V + (\bar{d}d)_V + (\bar{s}s)_V]^{\alpha\alpha} [(\bar{s}s)_A]^{\beta\beta}, &
\Theta_2^{0\oplus 2} &= [(\bar{u}u)_V + (\bar{d}d)_V + (\bar{s}s)_V]^{\alpha\beta} [(\bar{s}s)_A]^{\beta\alpha}, \\
\Theta_3^{0\oplus 2} &= [(\bar{u}u)_A + (\bar{d}d)_A + (\bar{s}s)_A]^{\alpha\alpha} [(\bar{s}s)_V]^{\beta\beta}, &
\Theta_4^{0\oplus 2} &= [(\bar{u}u)_A + (\bar{d}d)_A + (\bar{s}s)_A]^{\alpha\beta} [(\bar{s}s)_V]^{\beta\alpha}, \\
\Theta_5^{0\oplus 2} &= [(\bar{u}u)_V - (\bar{d}d)_V]^{\alpha\alpha}[(\bar{u}u)_A - (\bar{d}d)_A]^{\beta\beta} + (\bar{s}s)_V^{\alpha\alpha}(\bar{s}s)_A^{\beta\beta}, &
\Theta_6^{0\oplus 2} &= [(\bar{u}u)_V - (\bar{d}d)_V]^{\alpha\beta}[(\bar{u}u)_A - (\bar{d}d)_A]^{\beta\alpha} + (\bar{s}s)_V^{\alpha\beta}(\bar{s}s)_A^{\beta\alpha}, \\
\Theta_7^{0\oplus 2} &= [(\bar{u}u)_V + (\bar{d}d)_V + (\bar{s}s)_V]^{\alpha\alpha}[(\bar{u}u)_A + (\bar{d}d)_A + (\bar{s}s)_A]^{\beta\beta}, &
\Theta_8^{0\oplus 2} &= [(\bar{u}u)_A + (\bar{d}d)_A + (\bar{s}s)_A]^{\alpha\beta}[(\bar{u}u)_V + (\bar{d}d)_V + (\bar{s}s)_V]^{\beta\alpha}, \\
\Theta_9^{0\oplus 2} &= (\bar{u}d)_V^{\alpha\alpha}(\bar{d}u)_A^{\beta\beta} + (\bar{d}u)_V^{\alpha\alpha}(\bar{u}d)_A^{\beta\beta}, &
\Theta_{10}^{0\oplus 2} &= (\bar{u}d)_V^{\alpha\beta}(\bar{d}u)_A^{\beta\alpha} + (\bar{d}u)_V^{\alpha\beta}(\bar{u}d)_A^{\beta\alpha},
\end{aligned}$$
where heavy flavors $(c, b)$ extend the $u$-like and $d$-like sums above their mass thresholds. The tree-level Wilson coefficient vector at $\mu = M_W$ is
$$\vec{C}^{0\oplus 2}(M_W) = \left(-1,\; 0,\; 0,\; 0,\; -3\!\left(\frac{1}{2s_w^2} - 1\right),\; 0,\; 0,\; 0,\; -\frac{3}{s_w^2}\cos^2\theta_c,\; 0\right)^T,$$
with $C_5^{0\oplus 2}(M_W) = -3.4935$ and $C_9^{0\oplus 2}(M_W) = -12.3278$.

Restricting to the $(u, d)$ currents $V_\mu^a = \bar{q}\gamma_\mu \tau^a q$ and $A_\mu^a = \bar{q}\gamma_\mu \gamma_5 \tau^a q$, we have $\Theta_5^{ud} = V^3 A^3$ and $\Theta_9^{ud} = \frac{1}{2}(V^1 A^1 + V^2 A^2)$. Therefore, at tree level,
$$\mathcal{H}_{\mathrm{eff}}^{I=0\oplus 2,\,ud}(M_W) = \frac{G_F}{\sqrt{2}} \left[ c_{I=0}\,\vec{V}\cdot\vec{A} + c_{I=2}\,\left(V^3 A^3 - \frac{1}{3}\vec{V}\cdot\vec{A}\right) \right],$$
where the exact Standard Model quark-level isoscalar and isotensor couplings are
$$c_{I=0} = -\left(\frac{1}{2} - \frac{1}{3}s_w^2 - \frac{1}{3}\sin^2\theta_c\right) = -0.40608, \qquad c_{I=2} = +\left(s_w^2 - \frac{1}{2}\sin^2\theta_c\right) = +0.20562.$$
**Proposition 1 (Electroweak opposite-sign theorem).** *Because $SU(2)_L$ symmetry requires $c_{I=2} = 0$ at $s_w^2 = \theta_c = 0$, and turning on electroweak mixing ($s_w^2 = 0.231 > \frac{1}{2}\sin^2\theta_c = 0.0254$) reduces the neutral-current coupling $1 - 2s_w^2 = 0.538$ below the charged-current coupling $\cos^2\theta_c = 0.949$, the $\Delta I = 0$ and $\Delta I = 2$ quark-level couplings strictly have **opposite signs** ($c_{I=2}/c_{I=0} = -0.50635 < 0$). Moreover, $|c_{I=2}/c_{I=0}| = 0.5064$ is already $2.19\times$ larger than $\sin^2\theta_W = 0.231$.*

---

### 1.2 Factorization Matching and Wigner–Eckart Fierz Consistency Audit

In the DDH weak meson–nucleon Hamiltonian (`arXiv:1303.4132` Eq. (17); `arXiv:1704.02617` Eq. (7)),
$$\mathcal{H}_{\mathrm{wk}}^{\rho} = \bar{N}\left[ h_\rho^0\,\vec{\tau}\cdot\vec{\rho}^\mu + h_\rho^1\,\rho_z^\mu + \frac{h_\rho^2}{2\sqrt{6}}\left(3\tau_z \rho_z^\mu - \vec{\tau}\cdot\vec{\rho}^\mu\right) \right]\gamma_\mu\gamma_5 N,$$
matching onto $\langle \rho^0 p | \mathcal{H}_{\mathrm{eff}}^{0\oplus 2} | p \rangle = h_{\rho^0}^{0\oplus 2}\epsilon_\rho^{*\mu}\bar{u}_p\gamma_\mu\gamma_5 u_p$ and $\langle \rho^- p | \mathcal{H}_{\mathrm{eff}}^{0\oplus 2} | n \rangle = h_{\rho^-}^{0\oplus 2}\epsilon_\rho^{*\mu}\bar{u}_p\gamma_\mu\gamma_5 u_n$ gives (`arXiv:2210.03567` Eq. (24)):
$$h_\rho^0 + \frac{1}{\sqrt{6}} h_\rho^2 = h_{\rho^0}^{0\oplus 2}, \qquad \sqrt{2}\, h_\rho^0 - \frac{1}{\sqrt{12}} h_\rho^2 = h_{\rho^-}^{0\oplus 2},$$
which inverts uniquely to
$$h_\rho^0 = \frac{1}{3}\left(h_{\rho^0}^{0\oplus 2} + \sqrt{2}\,h_{\rho^-}^{0\oplus 2}\right), \qquad h_\rho^2 = \frac{2\sqrt{6}}{3}\left(h_{\rho^0}^{0\oplus 2} - \frac{1}{\sqrt{2}}\,h_{\rho^-}^{0\oplus 2}\right). \tag{1}$$

Using the exact anticommuting-fermion Fierz identity
$$(\bar{\psi}_1 \psi_2)_V^{\alpha\alpha}(\bar{\psi}_3 \psi_4)_A^{\beta\beta} + (\bar{\psi}_1 \psi_2)_A^{\alpha\alpha}(\bar{\psi}_3 \psi_4)_V^{\beta\beta} = + \left[(\bar{\psi}_1 \psi_4)_V^{\alpha\beta}(\bar{\psi}_3 \psi_2)_A^{\beta\alpha} + (\bar{\psi}_1 \psi_4)_A^{\alpha\beta}(\bar{\psi}_3 \psi_2)_V^{\beta\alpha}\right],$$
together with the isospin-consistent vacuum-to-$\rho$ matrix elements $\langle \rho^0 | (\bar{u}u - \bar{d}d)_V | 0 \rangle = \sqrt{2}\,f_\rho m_\rho \epsilon_\rho^{*\mu}$ and $\langle \rho^- | (\bar{d}u)_V | 0 \rangle = f_\rho m_\rho \epsilon_\rho^{*\mu}$ and nucleon axial charges $\langle p | (\bar{u}u - \bar{d}d)_A | p \rangle = (g_A^u - g_A^d)\bar{u}_p\gamma_\mu\gamma_5 u_p$ and $\langle p | (\bar{u}d)_A | n \rangle = g_A^{u-d}\bar{u}_p\gamma_\mu\gamma_5 u_n$ ($g_A^{u-d} = g_A^u - g_A^d$ by isospin symmetry), we evaluate both direct and Fierz-rearranged contractions with general effective color factor $\xi_c \equiv 1/N_c^{\mathrm{eff}}$ ($\xi_c = 1/3$ in naive factorization):

- **Charged $\rho^-$ channel** (matches `arXiv:2210.03567` Eq. (28) identically):
  $$h_{\rho^-}^{0\oplus 2} = \frac{G_F s_w^2}{3\sqrt{2}} f_\rho m_\rho \left( -\xi_c C_5 - C_6 + \xi_c C_7 + C_8 + C_9 + \xi_c C_{10} \right) g_A^{u-d}. \tag{2}$$
- **Neutral $\rho^0$ channel — crucial Wigner–Eckart Fierz audit**:
  Expanding $\Theta_5^{ud} = (\bar{u}u)_V(\bar{u}u)_A + (\bar{d}d)_V(\bar{d}d)_A - (\bar{u}u)_V(\bar{d}d)_A - (\bar{d}d)_V(\bar{u}u)_A$ and $\Theta_7^{ud} = (\bar{u}u)_V(\bar{u}u)_A + (\bar{d}d)_V(\bar{d}d)_A + (\bar{u}u)_V(\bar{d}d)_A + (\bar{d}d)_V(\bar{u}u)_A$, the identical-flavor bilinears $(\bar{u}u)_V(\bar{u}u)_A + (\bar{d}d)_V(\bar{d}d)_A$ admit *both* a direct contraction and an exchange (Fierz) contraction, contributing $+\frac{\xi_c}{2} C_5 + \frac{1}{2} C_6 + \frac{\xi_c}{2} C_7 + \frac{1}{2} C_8$ to $h_{\rho^0}^{0\oplus 2}$. Including these contractions yields the **Wigner–Eckart-exact (`WE-exact`)** neutral-$\rho$ amplitude:
  $$h_{\rho^0}^{0\oplus 2,\,(\mathrm{WE})} = \frac{G_F s_w^2}{3} f_\rho m_\rho \left[ \left(1 + \frac{\xi_c}{2}\right) C_5 + \left(\xi_c + \frac{1}{2}\right) C_6 + \frac{\xi_c}{2} C_7 + \frac{1}{2} C_8 - \frac{\xi_c}{2} C_9 - \frac{1}{2} C_{10} \right] (g_A^u - g_A^d). \tag{3}$$
  By contrast, Eq. (25) of Gardner & Muralidhara (`arXiv:2210.03567`, denoted `GM-pub`) omits the identical-flavor exchange terms $+\frac{\xi_c}{2} C_5 + \frac{1}{2} C_6 + \frac{\xi_c}{2} C_7 + \frac{1}{2} C_8$ and uses $g_A^u - g_A^d = 1.215$ ($N_f = 2+1+1$) in $h_{\rho^0}^{0\oplus 2}$ versus $g_A^{u-d} = 1.31$ ($N_f = 2+1$) in $h_{\rho^-}^{0\oplus 2}$.
  (Note also a typographical print error in Eq. (22) of `arXiv:2210.03567` for $h_\omega^0$, which prints $C_9 + C_{10}/3$, whereas the actual Fierz contraction is $\frac{\xi_c}{2} C_9 + \frac{1}{2} C_{10} = \frac{1}{6} C_9 + \frac{1}{2} C_{10}$, which reproduces their published values $h_\omega^0 = +0.270 \times 10^{-7}$ at LO and $+0.277 \times 10^{-7}$ at NLO to four significant digits!)

**Theorem 1 (Exact Wigner–Eckart decoupling and tree-level ratio).** *Substituting Eqs. (2)–(3) into Eq. (1) with isospin-symmetric $g_A^{u-d} = g_A^u - g_A^d$ gives:*
$$h_\rho^{0,\,(\mathrm{WE})} = \frac{G_F s_w^2}{9} f_\rho m_\rho g_A^{u-d} \left[ \left(1 - \frac{\xi_c}{2}\right)(C_5 + C_9) + \left(\xi_c - \frac{1}{2}\right)(C_6 + C_{10}) + \frac{3\xi_c}{2} C_7 + \frac{3}{2} C_8 \right], \tag{4}$$
$$h_\rho^{2,\,(\mathrm{WE})} = \frac{G_F s_w^2}{3} f_\rho m_\rho g_A^{u-d} \cdot \frac{\sqrt{6}}{3}(1 + \xi_c)\Big[ (2 C_5 - C_9) + (2 C_6 - C_{10}) \Big]. \tag{5}$$
*Consequently:*
1. *For all $\xi_c = 1/N_c$, every pure $\Delta I = 0$ operator ($\vec{V}\cdot\vec{A} = \Theta_5^{ud} + 2\Theta_9^{ud}$, $\Theta_7^{0\oplus 2}$, and $\Theta_8^{0\oplus 2}$) has **identically zero** projection onto $h_\rho^2$ (verified to $< 10^{-15}$ in `verify_all.py`, whereas `GM-pub` leaves a spurious leakage $-0.484 \times 10^{-7}$ for $\vec{V}\cdot\vec{A}$ and $-1.934 \times 10^{-7}$ for $\Theta_7 + \Theta_8$).*
2. *Evaluating Eqs. (4)–(5) at tree level ($\mu = M_W$, $C_6 = C_7 = C_8 = C_{10} = 0$, $\xi_c = 1/N_c$) yields the exact closed-form ratio:*
   $$\left|\frac{h_\rho^2}{h_\rho^0}\right|_{\mathrm{tree}}^{\mathrm{WE}} = \frac{2\sqrt{6}}{3}\cdot \frac{1 + 1/N_c}{1 - 1/(2N_c)} \cdot \frac{s_w^2 - \frac{1}{2}\sin^2\theta_c}{\frac{1}{2} - \frac{1}{3}s_w^2 - \frac{1}{3}\sin^2\theta_c} = \begin{cases} 1.3230 & (N_c = 3), \\ 0.8269 & (N_c \to \infty). \end{cases} \tag{6}$$

Equation (6) resolves the first puzzle cleanly: the naive scaling $|h_\rho^2 / h_\rho^0| \sim \sin^2\theta_W \approx 0.23$ cited in Gardner et al. (`arXiv:2605.07826`, Sec. 2.4; cf. `arXiv:1510.07598`) omits three multiplicative $\mathcal{O}(1)$ factors already present at the electroweak scale — the $Z/W$ denominator $(\frac{1}{2} - \frac{1}{3}s_w^2 - \frac{1}{3}\sin^2\theta_c)^{-1} = 2.463$ (giving $0.5064$), the DDH tensor-to-scalar Clebsch–Gordan normalization $\frac{2\sqrt{6}}{3} = 1.6330$, and the constructive-vs-destructive color-Fierz ratio $\frac{4/3}{5/6} = 1.6000$ — whose product is $5.73 \times \sin^2\theta_W = 1.3230$ (and $0.8269$ already at large $N_c$, consistent with Phillips–Samart–Schat `arXiv:1410.1157` Eq. (10) where $h_\rho^0, h_\rho^2 \sim \mathcal{O}(\sqrt{N_c})$).

To maintain complete transparency with respect to Gardner et al. (`arXiv:2605.07826`), we report all results below in **both** `WE-exact` and `GM-pub`.

---

## 2. Quantifying How LO and NLO Operator Mixing Change $|h_\rho^2 / h_\rho^0|$

### 2.1 Renormalization-Group Formalism and Two-Loop Scheme Covariance

The Wilson coefficients satisfy $\mu \frac{d}{d\mu}\vec{C}(\mu) = \gamma^T(\alpha_s)\,\vec{C}(\mu)$ with $\gamma(\alpha_s) = \frac{\alpha_s}{4\pi}\gamma^{(0)} + \left(\frac{\alpha_s}{4\pi}\right)^2\gamma^{(1)}$. Using the exact $8\times 8$ $Z^0$-sector matrices $\gamma_{0\oplus 2}^{(0)}(f, q)$ (`arXiv:2203.00033` Eq. (16)), $\gamma_{0\oplus 2}^{(1),\mathrm{HV}}(f, q)$ (`arXiv:2311.05086` Eq. (14)), and type-1 penguin threshold matrix $r_{p1}^{0\oplus 2}(f, q)$ (`arXiv:2311.05086` Eq. (23)), together with the $2\times 2$ $V_L\otimes V_L$ current–current block for $(\Theta_9, \Theta_{10})$ (identical to the $(\Theta_5, \Theta_6)$ current–current block):
$$\gamma_{cc}^{(0)} = \begin{pmatrix} -2 & 6 \\ 6 & -2 \end{pmatrix}, \qquad \gamma_{cc}^{(1),\mathrm{HV}}(f) = \begin{pmatrix} \frac{553}{6} - \frac{58}{9} f & \frac{95}{2} - 2f \\ \frac{95}{2} - 2f & \frac{553}{6} - \frac{58}{9} f \end{pmatrix}, \qquad \gamma_{cc}^{(1),\mathrm{NDR}}(f) = \begin{pmatrix} -\frac{21}{2} - \frac{2}{9} f & \frac{7}{2} + \frac{2}{3} f \\ \frac{7}{2} + \frac{2}{3} f & -\frac{21}{2} - \frac{2}{9} f \end{pmatrix}.$$

We verify three exact algebraic cross-checks (`verify_all.py` Check 2, all to $< 10^{-12}$):
1. **Row-sum match to Tiburzi (`arXiv:1207.4996`)**: The symmetric-color eigenvalue of $\gamma_{cc}$ matches the multiplicatively renormalized $\Delta I = 2$ anomalous dimension identically for $f \in \{3, 4, 5\}$:
   $$\gamma_+^{(0)} = +4, \qquad \gamma_+^{(1),\mathrm{HV}}(f) = \frac{419}{3} - \frac{76}{9} f, \qquad \gamma_+^{(1),\mathrm{NDR}}(f) = -7 + \frac{4}{9} f,$$
   while the antisymmetric-color eigenvalue is $\gamma_-^{(0)} = -8$, $\gamma_-^{(1),\mathrm{HV}}(f) = \frac{134}{3} - \frac{40}{9} f$, $\gamma_-^{(1),\mathrm{NDR}}(f) = -14 - \frac{8}{9} f$.
2. **Exact two-loop scheme covariance**: With the finite one-loop scheme-change matrix $\Delta r_{VLL} \equiv r_{\mathrm{HV}} - r_{\mathrm{NDR}} = \begin{pmatrix} 14/3 & 2 \\ 2 & 14/3 \end{pmatrix}$ (eigenvalues $\Delta r_+ = +20/3$, $\Delta r_- = +8/3$),
   $$\gamma_{cc}^{(1),\mathrm{HV}}(f) - \gamma_{cc}^{(1),\mathrm{NDR}}(f) = \big[\Delta r_{VLL},\, \gamma_{cc}^{(0)}\big] + 2\beta_0(f)\,\Delta r_{VLL}, \qquad \beta_0(f) = 11 - \frac{2}{3} f,$$
   holds identically for $f = 3, 4, 5$.
3. **Exact one-loop weak-scale matching** (`arXiv:1201.4852` Eq. (47); `arXiv:1207.4996` Eqs. (3)–(4); Buchalla–Buras–Lautenbacher `hep-ph/9512380` Eqs. (VI.5)):
   $$M_{\mathrm{HV}}^{VLL} = \begin{pmatrix} -13/2 & +7/2 \\ +7/2 & -13/2 \end{pmatrix} \;\; (B_+^{\mathrm{HV}} = -3,\; B_-^{\mathrm{HV}} = -10),$$
   $$M_{\mathrm{NDR}}^{VLL} = M_{\mathrm{HV}}^{VLL} + \Delta r_{VLL} = \begin{pmatrix} -11/6 & +11/2 \\ +11/2 & -11/6 \end{pmatrix} \;\; \left(B_+^{\mathrm{NDR}} = +\frac{11}{3},\; B_-^{\mathrm{NDR}} = -\frac{22}{3}\right),$$
   with the $Z^0$ sector carrying the additional electroweak mass-ratio logarithm $\gamma_{cc}^{(0)T} \ln(M_W / M_Z)$ when matched at $\mu_W = M_W$.

Using two-loop $\alpha_s(\mu)$ fixed by $\alpha_s(M_Z) = 0.117$ with continuous flavor thresholds at $m_b = 4.18\,\text{GeV}$ and $m_c = 1.27\,\text{GeV}$ yields $\alpha_s(m_b)/\alpha_s(M_W) = 1.8556$, $\alpha_s(2\,\text{GeV})/\alpha_s(m_b) = 1.3452$, and $\alpha_s(m_c)/\alpha_s(m_b) = 1.7492$, reproducing the quoted ratios $1.86$, $1.35$, and $1.75$ of `arXiv:2311.05086` and `arXiv:2605.07826`.

### 2.2 Exact Eigenbasis Mechanism of Operator Mixing

Setting $\xi_c = 1/3$ in Eqs. (4)–(5) and rewriting in terms of the color eigencombinations $C_\pm^{(Z)} \equiv C_5 \pm C_6$ and $C_\pm^{(W)} \equiv C_9 \pm C_{10}$ exposes the exact mechanism:
$$h_\rho^{2,\,(\mathrm{WE})} \propto \frac{4\sqrt{6}}{9} \left(2 C_+^{(Z)} - C_+^{(W)}\right) \qquad (\mathbf{100\%}\;\; C_+,\;\; \mathbf{0\%}\;\; C_-,\;\; \mathbf{0\%}\;\; \text{penguins}), \tag{7}$$
$$h_\rho^{0,\,(\mathrm{WE})} \propto \frac{1}{9}\left[ \underbrace{\left(C_+^{(Z)} + C_+^{(W)}\right)}_{\mathbf{40\%}\;\text{weight}\;(U_+)} + \frac{3}{2}\underbrace{\left(C_-^{(Z)} + C_-^{(W)}\right)}_{\mathbf{60\%}\;\text{weight}\;(U_-)} + \frac{3}{2} C_7 + \frac{9}{2} C_8 \right]. \tag{8}$$

**Theorem 2 (Analytical RG-mixing suppression law).** *In the fixed $I=0\oplus 2$ basis:*
1. *Switching off off-diagonal mixing ($\gamma_{ij} = 0$ for $i \neq j$) leaves $|h_\rho^2 / h_\rho^0|$ **identically unchanged** ($\Delta = 0.00\%$) at both LO and NLO, because $\gamma_{55}^{(0)} = \gamma_{99}^{(0)} = -2$ and $\gamma_{55}^{(1)} = \gamma_{99}^{(1)}$ rescale $C_5$ and $C_9$ by identical factors while generating zero $C_6, C_7, C_8, C_{10}$.*
2. *Turning on LO current–current color-rearrangement mixing suppresses $C_+$ by $U_+(\mu, M_W) = \prod_f (\alpha_s(\mu_1)/\alpha_s(\mu_2))^{-2/\beta_0(f)} = 0.7926$ (at $\mu = 2\,\text{GeV}, n_f = 4$) and enhances $C_-$ by $U_-(\mu, M_W) = \prod_f (\alpha_s(\mu_1)/\alpha_s(\mu_2))^{+4/\beta_0(f)} = 1.5918$. Consequently, $|h_\rho^2 / h_\rho^0|$ is **strictly reduced** by the exact closed-form factor*
   $$\mathcal{R}_{\mathrm{mix}}^{\mathrm{LO}}(\mu) = \frac{U_+(\mu, M_W)}{\frac{2}{5} U_+(\mu, M_W) + \frac{3}{5} U_-(\mu, M_W)} = \frac{1}{\frac{2}{5} + \frac{3}{5}\,[U_-(\mu, M_W)/U_+(\mu, M_W)]} = 0.62304 \quad (-37.7\%). \tag{9}$$

### 2.3 Controlled Switch Dissection at $\mu = 2.0\,\text{GeV}$ and Scale Scan $\mu \in [1.5, 4.0]\,\text{GeV}$

Table 1 (`verify_all.py` Check 3) isolates every perturbative and mixing ingredient between $\mu = M_W$ and $\mu = 2.0\,\text{GeV}$ (couplings shown in the $\gamma_5^{\mathrm{BD}}$ sign convention of `arXiv:2203.00033`–`2311.05086` for direct comparison with published tables, in units of $10^{-7}$; switching to the physically consistent $\gamma_5^{\mathrm{DDH}}$ convention of §3 simply negates both $h_\rho^0$ and $h_\rho^2$ simultaneously, leaving $|h_\rho^2/h_\rho^0|$ and $h_\rho^2/h_\rho^0 < 0$ identically unchanged):

| Switch | Description ($\mu = 2.0\,\text{GeV}$) | WE $h_\rho^0$ | WE $h_\rho^2$ | WE $\|h_\rho^2/h_\rho^0\|$ | WE $\Delta\%$ | GM $h_\rho^0$ | GM $h_\rho^2$ | GM $\|h_\rho^2/h_\rho^0\|$ | GM $\Delta\%$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | Tree ($\mu = M_W$, no QCD) | $-7.809$ | $+10.331$ | $1.3230$ | $0.0\%$ | $-7.981$ | $+13.287$ | $1.6648$ | $0.0\%$ |
| 1 | Diagonal-only LO (no mixing) | $-8.771$ | $+11.604$ | $1.3230$ | $0.0\%$ | $-8.965$ | $+14.924$ | $1.6648$ | $0.0\%$ |
| 2 | LO $cc$-mixing only (no penguins) | $-9.934$ | $+8.188$ | $0.8243$ | $-37.7\%$ | $-10.541$ | $+9.659$ | $0.9163$ | $-45.0\%$ |
| 3 | Full LO (2-loop $\alpha_s$, $n_f=4$) | $-9.726$ | $+8.188$ | $0.8420$ | $-36.4\%$ | $-10.391$ | $+9.292$ | $0.8942$ | $-46.3\%$ |
| 3b | Full LO (1-loop $\alpha_s$, $n_f=3$, `2203.00033`) | $-10.265$ | $+7.832$ | $0.7630$ | $-42.3\%$ | $-11.045$ | $+8.553$ | $0.7743$ | $-53.5\%$ |
| 4 | Diagonal-only NLO HV (no mixing) | $-8.096$ | $+10.710$ | $1.3230$ | $0.0\%$ | $-8.274$ | $+13.775$ | $1.6648$ | $0.0\%$ |
| 5 | Full consistent NLO HV (no $M_W$ match) | $-8.973$ | $+7.509$ | $0.8369$ | $-36.7\%$ | $-9.604$ | $+8.443$ | $0.8791$ | $-47.2\%$ |
| 6 | **Full consistent NLO HV ($+M_W$ HV match)** | $-8.275$ | $+7.343$ | **$0.8874$** | **$-32.9\%$** | $-8.837$ | $+8.333$ | **$0.9429$** | **$-43.4\%$** |
| 7 | **Full consistent NLO NDR ($+M_W$ NDR match)** | $-9.186$ | $+8.716$ | **$0.9488$** | **$-28.3\%$** | $-9.756$ | $+10.124$ | **$1.0377$** | **$-37.7\%$** |
| 8a | Hybrid NLO ($Z$ NLO HV, $W$ LO: `2311.05086`) | $-10.004$ | $+8.255$ | $0.8252$ | $-37.6\%$ | $-10.696$ | $+9.340$ | $0.8732$ | $-47.6\%$ |
| 8b | Hybrid NLO $+ Z$ HV $M_W$ match (`2605.07826`) | $-9.856$ | $+8.535$ | $0.8659$ | $-34.5\%$ | $-10.506$ | $+9.794$ | $0.9323$ | $-44.0\%$ |

Three quantitative features emerge directly from Table 1:
1. **NLO two-loop running shift (Switch 5 vs Switch 3)** is very small ($-0.6\%$ in `WE`, $-1.7\%$ in `GM`) because at $n_f = 4$ the HV NLO evolution coefficients $J_+^{\mathrm{HV}} = -4.875$ and $J_-^{\mathrm{HV}} = -4.570$ suppress $C_+$ and $C_-$ nearly equally.
2. **One-loop weak-scale HV matching (Switch 6 vs Switch 5)** raises $|h_\rho^2/h_\rho^0|$ by $+6.0\%$ (`WE`: $0.8369 \to 0.8874$) because $|B_-^{\mathrm{HV}}| = 10 > |B_+^{\mathrm{HV}}| = 3$ suppresses $C_-$ more strongly than $C_+$.
3. **Renormalization-scheme residual (HV $\to$ NDR, Switch 7 vs Switch 6)**: Because naive factorization fixes $\langle \rho N | \Theta_i(\mu) | N \rangle$ to scheme-independent constants, the $\mathcal{O}(\alpha_s(\mu))$ scheme shift $\Delta r_+ - \Delta r_- = \frac{20}{3} - \frac{8}{3} = +4$ enhances $C_+/C_-$ by $+4\frac{\alpha_s(2)}{4\pi} \approx +9.5\%$, shifting $|h_\rho^2 / h_\rho^0|$ upward by $+6.9\%$ (`WE`: $0.8874 \to 0.9488$; `GM`: $0.9429 \to 1.0377$).
4. **Hybrid-order effect in `2311.05086` / `2605.07826`**: Freezing the $W^\pm$ coefficients $(C_9, C_{10})$ at their LO values (`-16.2, +6.38` $\times \cos^2\theta_c$) while running $(C_1\dots C_8)$ at NLO reproduces `2311.05086` ($h_\rho^0 = -10.6, h_\rho^2 = +9.27, h_\omega^0 = +0.277$) and `2605.07826` ($h_\rho^0 = -10.5, h_\rho^2 = +9.59, h_\omega^0 = +0.274$). Consistently evolving $W^\pm$ at NLO shifts individual magnitudes by $\sim 12\%$, while preserving the qualitative reduction of $|h_\rho^2/h_\rho^0|$ from its weak-scale value.

Scanning the matching scale $\mu_{\mathrm{had}} \in [1.5, 4.0]\,\text{GeV}$ (consistent $n_f = 4$ NLO with weak-scale matching, `verify_all.py` Check 3) confirms **strictly monotonic suppression** as $\mu$ runs downward:

| $\mu_{\mathrm{had}}$ (GeV) | $\alpha_s(\mu)$ | HV (`WE`) | HV (`GM`) | NDR (`WE`) | NDR (`GM`) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $4.0$ | $0.2246$ | $1.0219$ | $1.1530$ | $1.0719$ | $1.2308$ |
| $3.0$ | $0.2495$ | $0.9705$ | $1.0722$ | $1.0246$ | $1.1559$ |
| $2.5$ | $0.2688$ | $0.9349$ | $1.0166$ | $0.9921$ | $1.1049$ |
| $2.0$ | $0.2977$ | $0.8874$ | $0.9429$ | $0.9488$ | $1.0377$ |
| $1.5$ | $0.3477$ | $0.8176$ | $0.8360$ | $0.8861$ | $0.9413$ |

---

## 3. Physically Consistent $\gamma_5^{\mathrm{DDH}}$ Matching and Contact Sign Stability ($C_0 < 0, C_1 < 0, C_3 > 0$)

### 3.1 Explicit Quark-to-Hadron-to-$NN$ $\gamma_5$-Convention Matching

Before substituting factorized vector-meson couplings into the DDH / chiral EFT resonance-saturation formulas (`arXiv:2605.07826` Eqs. (16)–(17); `arXiv:1404.1576` Eqs. (7), (11), (15); `arXiv:1303.4132` Eqs. (1), (16)–(18)), one must lock a single $\gamma_5$ convention across all three steps (quark weak Hamiltonian $\to$ meson–nucleon factorization $\to$ two-nucleon Born potential). We verify all three steps explicitly using exact $4\times 4$ Dirac spinors in `verify_all.py` Check 4:

1. **Step 1 — Quark-level weak Hamiltonian**: The physical Standard Model left-handed quark current is $J_L^\mu = \bar{q}\gamma^\mu(1 - \gamma_5^{\mathrm{BD}})q = \bar{q}\gamma^\mu(1 + \gamma_5^{\mathrm{DDH}})q$, where $\gamma_5^{\mathrm{BD}} = +i\gamma^0\gamma^1\gamma^2\gamma^3$ (used in `arXiv:2203.00033`–`2311.05086`) and $\gamma_5^{\mathrm{DDH}} = -i\gamma^0\gamma^1\gamma^2\gamma^3 = -\gamma_5^{\mathrm{BD}}$ (used in DDH 1980 and `arXiv:1303.4132` Eq. (1)). Rewriting the same physical parity-violating four-quark Hamiltonian $\mathcal{H}_{\mathrm{eff}}^{\mathrm{PV}}$ in terms of $\gamma_5^{\mathrm{DDH}}$ negates every $V \otimes A$ Wilson coefficient:
   $$\mathcal{H}_{\mathrm{eff}}^{\mathrm{PV}} = \frac{G_F s_w^2}{3\sqrt{2}}\sum_i C_i^{(\mathrm{BD})}(\bar{q}\gamma^\mu q)(\bar{q}\gamma_\mu \gamma_5^{\mathrm{BD}} q) = \frac{G_F s_w^2}{3\sqrt{2}}\sum_i \underbrace{\big(-C_i^{(\mathrm{BD})}\big)}_{C_i^{(\mathrm{DDH})}}(\bar{q}\gamma^\mu q)(\bar{q}\gamma_\mu \gamma_5^{\mathrm{DDH}} q). \tag{10a}$$
2. **Step 2 — Meson–nucleon factorization and VMD positivity**: The vector current $\bar{q}\gamma^\mu q$ is $\gamma_5$-independent, and vector-meson dominance fixes the product of the decay constant $\langle \rho^0 | (\bar{u}u - \bar{d}d)_V | 0 \rangle = \sqrt{2}f_\rho m_\rho \epsilon_\rho^{*\mu}$ and the strong $\rho NN$ coupling $g_\rho$ to be strictly positive: $\sqrt{2} f_\rho g_\rho / m_\rho = +1.0724 > 0$ (verified in Check 4). Meanwhile, the physical nucleon axial charge $g_A \approx +1.275$ is defined identically in both conventions via $\langle N' | \bar{q}\gamma^\mu \gamma_5^{\mathrm{conv}} q | N \rangle = +g_A \bar{u}_{N'}\gamma^\mu \gamma_5^{\mathrm{conv}} u_N$ (since both $\bar{q}\gamma^\mu\gamma_5 q$ and $\bar{u}\gamma^\mu\gamma_5 u$ flip sign together under $\gamma_5^{\mathrm{BD}} \to \gamma_5^{\mathrm{DDH}}$). Matching $\mathcal{H}_{\mathrm{eff}}^{\mathrm{PV}}$ onto $\mathcal{H}_{\mathrm{wk}}^\rho = \bar{N}[\dots]\gamma_\mu\gamma_5^{\mathrm{conv}} N$ therefore enforces
   $$h_V^{(\mathrm{DDH})} = -h_V^{(\mathrm{BD})} \qquad \text{for all factorized } V \in \{\rho, \omega\}, \tag{10b}$$
   yielding $h_\rho^{0,(\mathrm{DDH})} > 0$, $h_\rho^{2,(\mathrm{DDH})} < 0$, $h_\omega^{0,(\mathrm{DDH})} < 0$, and $h_\omega^{1,(\mathrm{DDH})} < 0$ (specifically, flipping `arXiv:2605.07826`'s $\gamma_5^{\mathrm{BD}}$ couplings gives $h_\rho^{0,(\mathrm{DDH})} = +10.5$, $h_\rho^{2,(\mathrm{DDH})} = -9.59$, $h_\omega^{0,(\mathrm{DDH})} = -0.274$, $h_\omega^{1,(\mathrm{DDH})} = -1.51 \times 10^{-7}$).
3. **Step 3 — Exact $4\times 4$ Dirac two-nucleon Born potential**: Evaluating the nonrelativistic reduction of one-$\rho$ exchange between the strong vertex $\bar{u}_1'(g_\rho \gamma^\mu + \frac{i g_\rho \kappa_V}{2 m_N}\sigma^{\mu\nu}q_\nu)u_1$ and the weak vertex $h_\rho \bar{u}_2'\gamma_\mu \gamma_5^{\mathrm{conv}} u_2$ (with $\vec{q} = \vec{p} - \vec{p}'$, `verify_all.py` Check 4, numerical residual $1.12 \times 10^{-13}$) yields:
   $$\frac{m_\rho^2}{g_\rho h_\rho}\,V_{\mathrm{Born}}^{\rho} = \begin{cases} -1.000000\,\dfrac{(\vec{\sigma}_1-\vec{\sigma}_2)\cdot(\vec{p}+\vec{p}')}{m_N} + 4.700000\,\dfrac{i(\vec{\sigma}_1\times\vec{\sigma}_2)\cdot\vec{q}}{m_N} & \text{in }\gamma_5^{\mathrm{DDH}} = -i\gamma^0\gamma^1\gamma^2\gamma^3, \\[8pt] +1.000000\,\dfrac{(\vec{\sigma}_1-\vec{\sigma}_2)\cdot(\vec{p}+\vec{p}')}{m_N} - 4.700000\,\dfrac{i(\vec{\sigma}_1\times\vec{\sigma}_2)\cdot\vec{q}}{m_N} & \text{in }\gamma_5^{\mathrm{BD}} = +i\gamma^0\gamma^1\gamma^2\gamma^3. \end{cases} \tag{10c}$$
   The standard DDH potential (`arXiv:1303.4132` Eq. (18)), chiral EFT matching (`arXiv:1404.1576` Eqs. (7), (11), (15)), and Eq. (17) of `arXiv:2605.07826` match the **first line** ($\gamma_5^{\mathrm{DDH}}$) exclusively.

**Conclusion of the convention audit**: **$\gamma_5^{\mathrm{DDH}}$ is the unique physically consistent convention for Eq. (17) of `arXiv:2605.07826`**. Inserting the consistently matched $\gamma_5^{\mathrm{DDH}}$ factorized couplings ($h_\rho^{0,(\mathrm{DDH})} > 0$, $h_\rho^{2,(\mathrm{DDH})} < 0$) into Eq. (17) gives the **physically consistent pure-factorization contact sign pattern $(C_0 < 0, C_1 < 0, C_3 > 0)$** (`(-3.945, -1.312, +1.007) x 10^-6` for the flipped `2605.07826` couplings; `(-3.70, -1.23, +0.90) x 10^-6` for `WE-exact` Switch 8b). The unflipped Table 2 signs `(+3.94, +1.31, -1.01) x 10^-6` printed in `arXiv:2605.07826` arise from inserting $\gamma_5^{\mathrm{BD}}$ couplings directly into the $\gamma_5^{\mathrm{DDH}}$ resonance-saturation equations without flipping sign (and are the exact negation of the consistent signs). Crucially, the **relative opposite-sign property** between $I=0$ and $I=2$ contacts ($C_0 C_3 < 0$, $C_1 C_3 < 0$) is strictly $\gamma_5$-convention independent! All contact signs, algebraic boundaries, deterministic box bounds, and Monte Carlo sampled fractions below are presented in the **physically consistent $\gamma_5^{\mathrm{DDH}}$ convention** (note that every sampled fraction for $(C_0 < 0, C_1 < 0, C_3 > 0)$ in consistent $\gamma_5^{\mathrm{DDH}}$ equals the corresponding fraction for $(C_0 > 0, C_1 > 0, C_3 < 0)$ in the unflipped `2605.07826` convention).

---

### 3.2 Exact Resonance-Saturation Formulas and Algebraic Sign-Flip Boundaries (Consistent $\gamma_5^{\mathrm{DDH}}$)

In the $\gamma_5^{\mathrm{DDH}}$ convention of `arXiv:2605.07826` Eqs. (16)–(17) and `arXiv:1404.1576` Eqs. (7), (15), integrating out $\rho$ and $\omega$ mesons (and optionally axial-vector $a_1(1260)$ mesons parametrized by $a_{1,\mathrm{frac}} \equiv \frac{g_{a_1} h_{a_1}^I / m_{a_1}^2}{g_\rho h_\rho^I / m_\rho^2}$ with weak-magnetism coupling $\kappa_V^{a_1} \in [0, \kappa_V]$) gives the exact $I = 0, 2$ chiral contact LECs (note that NLO two-pion exchange is purely $\Delta I = 1$ and contributes *only* to $C_2, C_4$, while neutral scalar $\sigma/f_0(500)$ exchange vanishes identically in PVTC by CP invariance / Barton's theorem):
$$\begin{aligned}
\frac{C_0}{F_\pi \Lambda_\chi^2} &= -\frac{1}{m_N}\left\{ \frac{g_\rho c_\rho}{m_\rho^2}\left[(1 + 2\kappa_V) + a_{1,\mathrm{frac}}(1 + 2\kappa_V^{a_1})\right] h_\rho^{0,(\mathrm{DDH})} + \frac{g_\omega c_\omega}{m_\omega^2} h_\omega^{0,(\mathrm{DDH})} \right\}, \\
\frac{C_1}{F_\pi \Lambda_\chi^2} &= +\frac{1}{m_N}\left\{ \frac{g_\rho c_\rho}{m_\rho^2}\left[(1 - \kappa_V) + a_{1,\mathrm{frac}}(1 - \kappa_V^{a_1})\right] h_\rho^{0,(\mathrm{DDH})} + \frac{g_\omega c_\omega}{m_\omega^2}(1 + \kappa_S) h_\omega^{0,(\mathrm{DDH})} \right\}, \\
\frac{C_3}{F_\pi \Lambda_\chi^2} &= -\frac{1}{m_N} \frac{g_\rho c_\rho}{\sqrt{6}\,m_\rho^2}\left[(2 + \kappa_V) + a_{1,\mathrm{frac}}(2 + \kappa_V^{a_1})\right] h_\rho^{2,(\mathrm{DDH})}.
\end{aligned} \tag{10}$$
(Check 2 of `verify_all.py` verifies both the exact reproduction of `arXiv:2605.07826` Table 2 with unflipped couplings `(+3.945, +1.312, -1.007)` vs published `(+3.94, +1.31, -1.01)` and DDH best `(+4.580, +1.163, +0.998)` vs `(+4.58, +1.16, +1.00)`, and the consistent $\gamma_5^{\mathrm{DDH}}$ pure-factorization values `(-3.945, -1.312, +1.007)` $\times 10^{-6}$.)

Equation (10) immediately reveals the structural origin of the signs and why $|C_3 / C_0| \approx 0.256$:
- Because $\kappa_V = 3.70 > 1$, the $\rho$-exchange prefactors in $C_0$ ($-(1 + 2\kappa_V) = -8.40$), $C_1$ ($1 - \kappa_V = -2.70$), and $C_3$ ($-(2+\kappa_V)/\sqrt{6} = -2.327$) are **all negative**. Hence consistent $h_\rho^{0,(\mathrm{DDH})} > 0$ drives both $C_0 < 0$ and $C_1 < 0$, while $h_\rho^{2,(\mathrm{DDH})} < 0$ (opposite in sign by Proposition 1) drives $C_3 > 0$.
- The contact magnitude ratio $|C_3 / C_0| \approx \frac{2 + \kappa_V}{\sqrt{6}(1 + 2\kappa_V)} |h_\rho^2 / h_\rho^0| = 0.277\,|h_\rho^2 / h_\rho^0|$ absorbs both the $1/\sqrt{6}$ CG factor and the magnetic enhancement $(1 + 2\kappa_V)/(2 + \kappa_V) = 1.474$, yielding $|C_3/C_0| = 0.256 \approx \sin^2\theta_W$ even though $|h_\rho^2 / h_\rho^0| = 0.913$.

Defining the positive resonance-matching ratio $R_{\omega/\rho} \equiv \frac{g_\omega m_\rho^2 c_\omega}{g_\rho m_\omega^2 c_\rho}$, the **exact closed-form sign-stability inequalities** (for $a_{1,\mathrm{frac}} = 0$, $g_{\rho,\omega} > 0$, $c_{\rho,\omega} > 0$, $\kappa_V > 1$, $1 + \kappa_S > 0$, and $h_\rho^{0,(\mathrm{DDH})} > 0$) are:
$$C_3 > 0 \iff h_\rho^{2,(\mathrm{DDH})} < 0, \qquad C_0 < 0 \iff \frac{h_\omega^{0,(\mathrm{DDH})}}{h_\rho^{0,(\mathrm{DDH})}} > -\frac{1 + 2\kappa_V}{R_{\omega/\rho}}, \qquad C_1 < 0 \iff \frac{h_\omega^{0,(\mathrm{DDH})}}{h_\rho^{0,(\mathrm{DDH})}} < +\frac{\kappa_V - 1}{(1 + \kappa_S)\,R_{\omega/\rho}}. \tag{11}$$

Table 2 (`verify_all.py` Check 5) evaluates these exact boundaries across all standard strong-interaction parameter sets (using consistent $\gamma_5^{\mathrm{DDH}}$ `WE-exact` Switch 8b couplings as benchmark):

| Strong-coupling set | $R_{\omega/\rho}$ | $C_0 < 0$ threshold ($h_\omega^0 / h_\rho^0 >$) | $C_1 < 0$ threshold ($h_\omega^0 / h_\rho^0 <$) | Consistent $(C_0, C_1, C_3)_{\mathrm{DDH}}$ ($10^{-6}$) |
| :--- | :---: | :---: | :---: | :---: |
| DDH / VMD (`2605.07826`) | $3.00$ | $-2.80$ | $+1.02$ | $(-3.70, -1.23, +0.90)$ |
| DDH + cutoffs ($\Lambda_\rho = 1.31, \Lambda_\omega = 1.50\,\text{GeV}$) | $3.83$ | $-2.19$ | $+0.80$ | $(-1.54, -0.52, +0.37)$ |
| CD-Bonn (`Carlson 2002` / `1303.4132`) | $4.89$ | $-2.70$ | $+1.04$ | $(-6.75, -2.70, +1.48)$ |
| Bonn-B / Dispersive ($\kappa_V = 6.60$) | $3.87$ | $-3.67$ | $+1.64$ | $(-6.94, -2.80, +1.50)$ |

Notice that moving from VMD ($\kappa_V = 3.70$) to Bonn/dispersive strong couplings ($\kappa_V = 6.1\text{--}6.6$) *widens* the stability window of $C_1 < 0$. Including axial-vector $a_1(1260)$ exchange ($a_{1,\mathrm{frac}} = 0.40 \approx m_\rho^2 / m_{a_1}^2$) reinforces $C_0 < 0$ and $C_3 > 0$ for any $\kappa_V^{a_1} \ge 0$, while for $\kappa_V^{a_1} = 0$ it acts destructively on $C_1$ (reducing $|C_1|$ by $14\%$, from $-1.23 \to -1.06$, because $1 - \kappa_V^{a_1} = +1$ opposes $1 - \kappa_V = -2.70$).

### 3.3 Color-Fierz Factorization Breaking, 10D Worst-Case Convex Box, and $10^6$-Draw Monte Carlo

1. **Exact color-Fierz ($\xi_c = 1/N_c^{\mathrm{eff}}$) sign-flip roots** at NLO HV ($\mu = 2\,\text{GeV}$, DDH strong couplings, `verify_all.py` Check 5):
   $$\xi_c^*(C_3 = 0) = -1.0000 \;\; (\text{exact zero of } 1 + \xi_c), \qquad \xi_c^*(C_1 = 0) = +1.1252, \qquad \xi_c^*(C_0 = 0) = +1.5757.$$
   Hence the entire physical color-Fierz interval $\xi_c \in [0, 2/3]$ (and even the expanded range $[-1/3, +1]$) lies strictly inside the consistent $(-, -, +)$ stability region.
2. **Deterministic 10D worst-case corner box** ($2^{10} = 1024$ corners across $\mu \in [1.5, 4.0]\,\text{GeV}$, scheme $\in \{\mathrm{HV}, \mathrm{NDR}\}$, $\xi_c \in [0, 2/3]$, $g_\rho \in [2.6, 3.4]$, $g_\omega \in [8.4, 16.0]$, $\kappa_V \in [3.70, 6.60]$, $\kappa_S \in [-0.30, 0.14]$, $\Lambda_\rho \in [1.2, 3.0]\,\text{GeV}$, $\Lambda_\omega \in [1.2, 3.0]\,\text{GeV}$, $a_{1,\mathrm{frac}} \in [0, 0.40]$ with worst-case $\kappa_V^{a_1} = 0$, consistent $\gamma_5^{\mathrm{DDH}}$ convention):
   $$\max C_0 = -0.7076 < 0, \qquad \min C_3 = +0.1688 > 0, \qquad \max C_1 = \begin{cases} -0.0641 < 0 & (\text{equal-cutoff sub-box } \Lambda_\rho = \Lambda_\omega \in [1.2, 3.0]\,\text{GeV}), \\ +0.1597 > 0 & (\text{full decoupled box, at } \Lambda_\rho = 1.2,\; \Lambda_\omega = 3.0\,\text{GeV}). \end{cases}$$
   **Exact deterministic scope**: $C_0 < 0$ and $C_3 > 0$ are **deterministically invariant across all 1024 corners** of the full 10D box, whereas $C_1 < 0$ is **deterministically invariant only on the equal-cutoff sub-box** ($\Lambda_\rho = \Lambda_\omega \in [1.2, 3.0]\,\text{GeV}$, 512 corners, $\max C_1 = -0.0641 < 0$) and **not** on the full decoupled-cutoff box, where $C_1$ crosses zero to $+0.1597$ at the extreme corner $(\Lambda_\rho = 1.2\,\text{GeV}, \Lambda_\omega = 3.0\,\text{GeV}, g_\omega/g_\rho = 6.15, \xi_c = 2/3, a_{1,\mathrm{frac}} = 0.40, \kappa_V^{a_1} = 0)$.
3. **$10^6$-draw correlated Monte Carlo sampled fractions** (`verify_all.py` Check 5, deterministic per-ensemble seeds `40112026..40112031`, in consistent $\gamma_5^{\mathrm{DDH}}$ convention). All percentages in Table 3 are **sampled fractions across $10^6$ draws under the stated priors** ($\mu \in [1.5, 4.0]\,\text{GeV}$ log-uniform, equal HV/NDR weights, $\xi_c \sim U[0, 2/3]$, strong couplings across DDH/CD-Bonn/Bonn-B ranges, $\Lambda_\rho, \Lambda_\omega \sim U[1.2, 3.0]\,\text{GeV}$ with positive correlation, $a_{1,\mathrm{frac}} \sim U[0, 0.40]$), **not** deterministic worst-case bounds:

| Uncertainty Ensemble ($10^6$ draws each, consistent $\gamma_5^{\mathrm{DDH}}$) | $f(C_0 < 0)$ | $f(C_1 < 0)$ | $f(C_3 > 0)$ | $f(\text{all 3})$ | $f(\text{opp. signs})$ | Mean $(C_0, C_1, C_3)$ ($10^{-6}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **L1**: LQCD charges $+ f_{\rho,\omega} + \mu \in [1.5,4]\,\text{GeV} + \{\mathrm{HV,NDR}\}$ (`WE`) | $100.00\%$ | $100.00\%$ | $100.00\%$ | **$100.00\%$** | $100.00\%$ | $(-3.33, -1.04, +0.88)$ |
| **L2**: L1 $+ \xi_c \in [0, 2/3] +$ full resonance matching $+ a_1 + 15\%$ residual (`WE`) | $100.00\%$ | $100.00\%$ | $100.00\%$ | **$100.00\%$** | $100.00\%$ | $(-3.72, -1.30, +0.93)$ |
| **L2g**: Same as L2 using `GM-pub` factorization | $100.00\%$ | $100.00\%$ | $100.00\%$ | **$100.00\%$** | $100.00\%$ | $(-3.94, -1.38, +1.08)$ |
| **L3A**: L2 $+ \mathcal{O}(1/N_c)$ non-fact. ($30\%$ on $h_\rho^0$, $20\%$ Pati–Woo on $h_\rho^2$, $\pm 2\times 10^{-7}$ on $h_\omega^0$) | $99.93\%$ | $98.77\%$ | $100.00\%$ | **$98.72\%$** | $98.72\%$ | $(-3.72, -1.30, +0.93)$ |
| **L3C**: L2 $+ 50\%$ non-fact. on all channels ($+ \pm 3\times 10^{-7}$ on $h_\omega^0$) | $97.42\%$ | $93.97\%$ | $97.72\%$ | **$90.49\%$** | $90.52\%$ | $(-3.72, -1.30, +0.93)$ |
| **L3B**: L2 $+$ DDH-scale $I=0$ non-fact. ($\sigma(h_\rho^{0,\mathrm{NF}}) = 10$, $\sigma(h_\omega^{0,\mathrm{NF}}) = 5$, $\times 10^{-7}$; Pati–Woo $25\%$ on $h_\rho^2$) | $80.39\%$ | $77.52\%$ | $100.00\%$ | **$72.05\%$** | $72.05\%$ | $(-3.72, -1.30, +0.93)$ |

**Stability hierarchy**: Across every regime, the sign-stability ordering is strictly
$$f(C_3 > 0) \;>\; f(C_0 < 0) \;>\; f(C_1 < 0).$$
$C_3 > 0$ is protected by single-resonance ($\rho$-only) matching and by the Pati–Woo theorem suppressing $\Delta I = 2$ baryon-pole / quark-model non-factorizable matrix elements; $C_0 < 0$ is protected by $1 + 2\kappa_V = 8.40$ unless $\mathcal{O}(100\%)$ non-factorizable $I=0$ contributions flip $h_\rho^{0,(\mathrm{DDH})}$ negative; and **$C_1 < 0$ is the single most fragile sign**, vulnerable both at extreme decoupled-cutoff corners ($\Lambda_\omega \gg \Lambda_\rho$) and whenever positive non-factorizable $h_\omega^{0,(\mathrm{DDH})}$ satisfies $h_\omega^{0,(\mathrm{DDH})} / h_\rho^{0,(\mathrm{DDH})} > +(\kappa_V - 1)/[(1+\kappa_S) R_{\omega/\rho}] \approx +1.02$.

---

## 4. DDH (1980) Reconciliation and Few-Nucleon Observable Cross-Checks

### 4.1 Reconciling Pure Factorization ($(-, -, +)$), `arXiv:2605.07826` Table 2 ($(+, +, -)$), and DDH (1980) ($(+, +, +)$)

Applying the explicit $\gamma_5^{\mathrm{DDH}}$ matching of §3.1 resolves simultaneously why `arXiv:2605.07826` Table 2 printed $(+3.94, +1.31, -1.01) \times 10^{-6}$ while DDH (1980) obtained $(+4.58, +1.16, +1.00) \times 10^{-6}$:
1. In the physically consistent $\gamma_5^{\mathrm{DDH}}$ convention, pure factorization yields
   $$h_\rho^{0,\mathrm{fact},(\mathrm{DDH})} \approx +8.3\text{ to }+10.5 \times 10^{-7},\quad h_\rho^{2,\mathrm{fact},(\mathrm{DDH})} \approx -7.3\text{ to }-9.6 \times 10^{-7},\quad h_\omega^{1,\mathrm{fact},(\mathrm{DDH})} \approx -1.5 \times 10^{-7},$$
   giving $(C_0, C_1, C_3)_{\mathrm{DDH}}^{\mathrm{fact}} = (-, -, +)$.
2. This matches **all three** classical features of DDH (1980) (`arXiv:1303.4132` Table 2):
   - $h_\rho^2(\mathrm{DDH}) = -9.5 \times 10^{-7}$ (narrow range $[-11.0, -7.6]$) agrees directly in both sign and magnitude with $h_\rho^{2,\mathrm{fact},(\mathrm{DDH})}$, because the Pati–Woo theorem suppresses non-factorizable baryon-pole contributions in $\Delta I = 2$ (hence $C_3 > 0$ in both consistent pure factorization and DDH!).
   - $h_\omega^1(\mathrm{DDH}) = -1.1 \times 10^{-7}$ (range $[-1.9, -0.8]$) agrees directly in sign and magnitude with $h_\omega^{1,\mathrm{fact},(\mathrm{DDH})} = -1.51 \times 10^{-7}$.
   - DDH's $h_\rho^0$ reasonable range $[-30.8, +11.4] \times 10^{-7}$ has its upper endpoint at $+11.4 \times 10^{-7} \approx h_\rho^{0,\mathrm{fact},(\mathrm{DDH})}$, while a large negative non-factorizable $SU(6)_w$ baryon-pole shift ($\sim -22 \times 10^{-7}$) flips $h_\rho^0$ from $+10.5$ to $-11.4 \times 10^{-7}$, converting the pure-factorization opposite-sign pattern $(C_0, C_1, C_3) = (-, -, +)$ into DDH's all-positive pattern $(+, +, +)$.
3. By contrast, `arXiv:2605.07826` Table 2 obtained $(+, +, -)$ because it inserted the $\gamma_5^{\mathrm{BD}}$ couplings directly into the $\gamma_5^{\mathrm{DDH}}$ Eq. (17) without applying the overall sign flip $h_V^{(\mathrm{DDH})} = -h_V^{(\mathrm{BD})}$.

Thus, **the relative opposite-sign pattern between $I=0$ and $I=2$ contacts ($C_0 C_3 < 0$, $C_1 C_3 < 0$) is a universal, $\gamma_5$-convention-independent consequence of pure factorization**, while in the physically consistent $\gamma_5^{\mathrm{DDH}}$ convention the pure-factorization signs are $(-, -, +)$ and turning them into DDH's all-positive $(+, +, +)$ requires $\mathcal{O}(100\%)$ negative non-factorizable $I=0$ dynamics reversing $h_\rho^{0,(\mathrm{DDH})}$.

### 4.2 Few-Nucleon Observable Cross-Checks (Consistent $\gamma_5^{\mathrm{DDH}}$ vs Unflipped `2605.07826`)

Using the chiral EFT few-nucleon relations in `arXiv:2605.07826` Secs. 2.2 and 2.4 (`verify_all.py` Check 6, retaining the physical $h_\pi^1 = +2.6 \times 10^{-7}$ and consistent $\gamma_5^{\mathrm{DDH}}$ vector couplings vs unflipped `2605.07826`):

| Prescription | $h_{\rho-\omega}$ ($10^{-7}$) | $C_{pp} = -C_0 + C_1 + C_2 - C_3$ ($10^{-6}$) | $A_L(\vec{n}\,^3\mathrm{He})$ ($10^{-8}$) | $d\phi/dz(\vec{n}p)$ ($10^{-6}\,\text{rad/m}$) |
| :--- | :---: | :---: | :---: | :---: |
| **Consistent NLO HV (`DDH`, `WE`, $2\,\text{GeV}$)** | **$+9.92$** | **$+0.22$** | **$-8.47$** | **$-0.46$** |
| **Consistent NLO NDR (`DDH`, `WE`, $2\,\text{GeV}$)** | **$+10.89$** | **$+0.35$** | **$-9.02$** | **$-0.58$** |
| **Consistent `2605` (DDH-flipped factorized)** | **$+11.91$** | **$+0.48$** | **$-9.62$** | **$-0.65$** |
| Unflipped `2605.07826` (Eq. (11), mixed $\gamma_5$) | $-11.91$ | $-2.13$ | $+2.85$ | $+1.19$ |
| DDH best (1980, incl. negative $I=0$ NF) | $-11.23$ | $-6.53$ | $-0.73$ | $+0.79$ |
| **Experiment** (`2605.07826`) | $-17.0 \pm 6.6$ | $-6.5 \pm 8$ | $+1.55 \pm 1.00$ | (future ESS) |

This table reveals an important physical conclusion that was obscured by the mixed $\gamma_5$ sign in `arXiv:2605.07826`: when the quark-to-hadron-to-$NN$ $\gamma_5^{\mathrm{DDH}}$ convention is matched consistently, **pure factorization predicts $h_{\rho-\omega} \approx +9.9\text{ to }+11.9 \times 10^{-7}$ and $A_L(\vec{n}\,^3\mathrm{He}) \approx -8.5\text{ to }-9.6 \times 10^{-8}$ — the opposite sign to experiment** ($h_{\rho-\omega} = (-17.0 \pm 6.6) \times 10^{-7}$, $A_L(\vec{n}\,^3\mathrm{He}) = (+1.55 \pm 1.00) \times 10^{-8}$)! That provides direct experimental evidence that large negative non-factorizable $I=0$ matrix elements (the exact physics responsible for flipping $h_\rho^{0,(\mathrm{DDH})}$ negative in DDH 1980 and driving our L3B ensemble's $28\%$ sign-flip rate) are essential in the $I = 0$ sector, whereas $C_3 > 0$ remains robustly positive in both consistent factorization and DDH.

---

## Verified Sources

- S. Gardner, J. Karthein, U.-G. Meißner, G. Muralidhara, P. Navratil, W. M. Snow, *Hadronic parity violation: successes, challenges, and future prospects*, https://arxiv.org/abs/2605.07826
- S. Gardner, G. Muralidhara, *QCD analysis of $\Delta S=0$ hadronic parity violation*, Phys. Lett. B 833 (2022) 137372, https://arxiv.org/abs/2203.00033
- S. Gardner, G. Muralidhara, *Towards a unified treatment of $\Delta S=0$ parity violation in low-energy nuclear processes*, Phys. Rev. C 107 (2023) 055501, https://arxiv.org/abs/2210.03567
- G. Muralidhara, S. Gardner, *$\Delta S=0$ hadronic parity violation in next-to-leading order QCD: Anomalous dimension matrices and their implications*, Phys. Lett. B 849 (2024) 138428, https://arxiv.org/abs/2311.05086
- B. C. Tiburzi, *Hadronic Parity Violation at Next-to-Leading Order*, Phys. Rev. D 85 (2012) 054020, https://arxiv.org/abs/1201.4852
- B. C. Tiburzi, *Isotensor Hadronic Parity Violation*, Phys. Rev. D 86 (2012) 097501, https://arxiv.org/abs/1207.4996
- G. Buchalla, A. J. Buras, M. E. Lautenbacher, *Weak decays beyond leading logarithms*, Rev. Mod. Phys. 68 (1996) 1125, https://arxiv.org/abs/hep-ph/9512380
- J. de Vries, N. Li, U.-G. Meißner, N. Kaiser, X.-H. Liu, S.-L. Zhu, *A study of the parity-odd nucleon-nucleon potential*, Eur. Phys. J. A 50 (2014) 108, https://arxiv.org/abs/1404.1576
- D. R. Phillips, D. Samart, C. Schat, *Parity-Violating Nucleon-Nucleon Force in the $1/N_c$ Expansion*, Phys. Rev. Lett. 114 (2015) 062301, https://arxiv.org/abs/1410.1157
- M. R. Schindler, R. P. Springer, J. Vanasse, *Large-$N_c$ limit reduces the number of independent few-body parity-violating low-energy constants in pionless effective field theory*, Phys. Rev. C 93 (2016) 025502, https://arxiv.org/abs/1510.07598
- W. C. Haxton, B. R. Holstein, *Hadronic Parity Violation*, Prog. Part. Nucl. Phys. 71 (2013) 185, https://arxiv.org/abs/1303.4132
- S. Gardner, W. C. Haxton, B. R. Holstein, *A New Paradigm for Hadronic Parity Nonconservation and Its Experimental Implications*, Ann. Rev. Nucl. Part. Sci. 67 (2017) 69, https://arxiv.org/abs/1704.02617
- M. R. Schindler, R. P. Springer, *The Theory of Parity Violation in Few-Nucleon Systems*, Prog. Part. Nucl. Phys. 72 (2013) 1, https://arxiv.org/abs/1305.4190
- J. de Vries, E. Epelbaum, L. Girlanda, A. Gnech, E. Mereghetti, M. Viviani, *Parity- and Time-Reversal-Violating Nuclear Forces*, Front. Phys. 8 (2020) 218, https://arxiv.org/abs/2001.09050
- S.-L. Zhu, C. M. Maekawa, B. R. Holstein, M. J. Ramsey-Musolf, U. van Kolck, *Nuclear parity-violation in effective field theory*, Nucl. Phys. A 748 (2005) 435, https://arxiv.org/abs/nucl-th/0407087
- U.-G. Meißner, H. Weigel, *The parity-violating pion-nucleon coupling constant from a realistic three flavor Skyrme model*, Phys. Lett. B 447 (1999) 1, https://arxiv.org/abs/nucl-th/9807038
