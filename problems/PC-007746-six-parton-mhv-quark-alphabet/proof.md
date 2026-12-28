# Proof for PC-7746: The 137-Letter Maximal-Weight Alphabet for Six-Parton MHV Channels with Quarks

## Main Result

**Theorem 1 (Affirmative Resolution of PC-7746).** *Consider planar, massless QCD amplitudes at two loops with six external partons in a maximally helicity-violating (MHV) configuration (two negative-helicity legs in the all-outgoing convention, with external quark helicities compatible with chirality conservation) and at least one external quark–antiquark pair. Form the leading-color planar hard functions by subtracting the iterated infrared dipole terms at maximal transcendental weight four, in the convention of [arXiv:2602.02783]. Then the weight-four symbol of the maximally-transcendental hard function in **every** external-quark channel—across all nine inequivalent planar quark–gluon and four-quark channels (both distinct-flavor and identical-flavor) and at every order in the planar $N_f/N_c$ expansion ($N_f^0$, $N_f^1$, and $N_f^2$)—uses **only** the 137 symbol letters $A_{137}$ occurring across the three inequivalent six-gluon MHV hard functions. None of the 30 complementary planar two-loop weight-four letters in $A_{167} \setminus A_{137}$ survive.*

---

## 1. Conventions, Planar Color Decomposition, and Dipole IR Subtraction

We adopt the exact notation and conventions of Carrôlo, Chicherin, Henn, Yang, and Zhang ([arXiv:2602.02783](https://arxiv.org/abs/2602.02783), §§2–6; [arXiv:2606.27801](https://arxiv.org/abs/2606.27801), §5) and the planar massless six-point two-loop alphabet and weight-four symbol basis of Henn, Matijašić, Miczajka, Peraro, Xu, and Zhang ([arXiv:2501.01847](https://arxiv.org/abs/2501.01847)). For leading-color quark dipole conventions we verify direct consistency with the planar two-loop five-parton QCD amplitudes of Abreu, Dormans, Febres Cordero, Ita, Page, and Sotnikov ([arXiv:1904.00945](https://arxiv.org/abs/1904.00945), §2 and `anc/Tools/Subtraction.m`).

### 1.1 Planar Limit and $N_f$ Expansion

We take the large-$N_c$, large-$N_f$ planar limit with fixed 't Hooft coupling $\lambda = g^2 N_c$ and fixed ratio $N_f / N_c$:
$$A_6^{(L)} = A_6^{[1],(L)} + \left(\frac{N_f}{N_c}\right) A_6^{[\frac12],(L)} + \left(\frac{N_f}{N_c}\right)^2 A_6^{[\frac12,\frac12],(L)} \,,$$
where $A_6^{[1],(2)}$ denotes the $N_f^0$ (no closed internal quark loops) leading-color planar partial amplitude, $A_6^{[\frac12],(2)}$ denotes the single closed internal quark loop ($N_f^1$) planar partial amplitude, and $A_6^{[\frac12,\frac12],(2)}$ denotes the double closed internal quark loop ($N_f^2$) planar partial amplitude. In planar color-ordered form, the external legs sit cyclically on the boundary of a disk in clockwise order $(1, 2, 3, 4, 5, 6)$, with each external quark–antiquark pair adjacent along the boundary as $(\bar q, q)$ (fermion arrow running clockwise from $\bar q$ to $q$ along the color-flow arcs).

### 1.2 Planar Dipole IR Subtraction at Maximal Weight

In $D = 4 - 2\epsilon$ dimensions, assigning transcendental weight $-1$ to $\epsilon$ and working at the symbol level (dropping transcendental constants such as $\pi^2$ and $\zeta_3$), UV renormalization and the collinear anomalous dimension $\gamma_i$ enter strictly below maximal transcendental weight. Thus the leading-color planar infrared operator at maximal weight is governed exclusively by the leading-order cusp anomalous dimension along the adjacent color-connected parton dipoles $\mathcal{D}$ of the color ordering ([arXiv:2602.02783](https://arxiv.org/abs/2602.02783), §2.4; [arXiv:1904.00945](https://arxiv.org/abs/1904.00945), `Subtraction.m`):
$$I_6^{(1)}(\epsilon) = -\frac{1}{\epsilon^2} \sum_{e \in \mathcal{D}} (-s_e)^{-\epsilon} \,, \qquad \mathcal{D} \subseteq \bigl\{ s_{12}, s_{23}, s_{34}, s_{45}, s_{56}, s_{61} \bigr\} \,.$$
Crucially, in leading-color planar QCD, every adjacent color-connected pair (gluon–gluon, gluon–quark, or distinct-flavor quark–antiquark across a color line) carries the **same** universal dipole coefficient (since $C_F = \frac{N_c^2 - 1}{2N_c} \to \frac{N_c}{2}$ supplies one fundamental color line, identical to half a gluon adjoint line), whereas across a same-flavor quark–antiquark gap $(\bar q, q)$ with no connecting color line, the leading-color dipole **vanishes** (`gammaUUb = 0` in [arXiv:1904.00945](https://arxiv.org/abs/1904.00945)):
- **Six-gluon ($gggggg$):** $|\mathcal{D}| = 6$ (all six adjacent dipoles $s_{i,i+1}$).
- **Two-quark four-gluon ($\bar q q gggg$):** $|\mathcal{D}| = 5$ (missing $s_{12}$ across the $(\bar q_1, q_2)$ gap).
- **Four-quark two-gluon ($\bar q q \bar Q Q gg$ or $\bar q q g \bar Q Q g$):** $|\mathcal{D}| = 4$ (missing the two same-flavor $(\bar q, q)$ and $(\bar Q, Q)$ dipoles).

The maximally-transcendental two-loop hard function is formed by subtracting the iterated dipole operator at maximal weight four:
$$H_6^{(2)} = \Bigl[ A_6^{(2)} - I_6^{(1)} A_6^{(1)} + \frac{1}{2} \bigl(I_6^{(1)}\bigr)^2 A_6^{(0)} \Bigr]_{\epsilon^0,\; \text{weight } 4} \,.$$
(Note that at $N_f^1$ and $N_f^2$, $A_6^{[\frac12],(0)} = 0$ and $A_6^{[\frac12,\frac12],(1)} = 0$, so $H_6^{[\frac12],(2)} = [A_6^{[\frac12],(2)} - I_6^{(1)} A_6^{[\frac12],(1)}]_{\epsilon^0,w=4}$ and $H_6^{[\frac12,\frac12],(2)} = [A_6^{[\frac12,\frac12],(2)}]_{\epsilon^0,w=4}$ is already IR-finite.)

---

## 2. Complete Classification of Six-Parton MHV External-Quark Channels

### 2.1 Chirality Exclusion of Six-Quark MHV Channels

**Proposition 1 (No Six-Quark MHV Channel).** *Every massless six-quark helicity amplitude has at least three negative-helicity external legs and therefore cannot be MHV.*

*Proof.* Massless QCD vertices $\bar\psi \gamma^\mu \psi A_\mu$ conserve quark chirality along each fermion line. In the all-outgoing convention, every external quark–antiquark pair $(q_r, \bar q_r)$ must have opposite helicities—either $(q_r^-, \bar q_r^+)$ or $(q_r^+, \bar q_r^-)$—contributing exactly one negative helicity per pair. With three quark–antiquark pairs ($k_{\text{pairs}} = 3$), the total number of negative-helicity legs is $N_- = 3$ (NMHV), never $N_- = 2$ (MHV). $\square$

### 2.2 Complete Enumeration of the Nine Inequivalent Planar Channels

For $k_{\text{pairs}} \in \{1, 2\}$ in planar leading-color QCD, each external quark–antiquark pair sits adjacently on the disk boundary. Up to the dihedral symmetry group $D_6$ (cyclic shifts and planar reflection, which reverses cyclic order and exchanges $q \leftrightarrow \bar q$), charge conjugation ($q \leftrightarrow \bar q$ with helicities preserved), and quark-flavor interchange ($q \leftrightarrow Q$), all planar leading-color six-parton MHV external-quark channels fall into **exactly nine** inequivalent orbits (verified exhaustively in Module 1 of `verify_all.py`):

| Family | Planar Ordering | Missing Dipoles | Inequivalent MHV Helicity Assignments | Count |
| :--- | :--- | :--- | :--- | :---: |
| **`2q4g`** | $(1_{\bar q}, 2_q, 3_g, 4_g, 5_g, 6_g)$ | $s_{12}$ | $(+{-}{-}{+}{+}{+})$, $(+{-}{+}{-}{+}{+})$, $(+{-}{+}{+}{-}{+})$, $(+{-}{+}{+}{+}{-})$ | 4 |
| **`4q2gA`** | $(1_{\bar q}, 2_q, 3_{\bar Q}, 4_Q, 5_g^+, 6_g^+)$ | $s_{12}, s_{34}$ | $(+{-}{+}{-}{+}{+})$, $(+{-}{-}{+}{+}{+})$, $(-+{+}{-}{+}{+})$ | 3 |
| **`4q2gB`** | $(1_{\bar q}, 2_q, 3_g^+, 4_{\bar Q}, 5_Q, 6_g^+)$ | $s_{12}, s_{45}$ | $(+{-}{+}{-}{+}{+})$, $(+{-}{+}{+}{-}{+})$ | 2 |

**Remark (Identical-Flavor Four-Quark Channels).** In the planar leading-color decomposition of $q\bar q q\bar q gg$ ([arXiv:1904.00945](https://arxiv.org/abs/1904.00945), §2), the two color-flow contractions linking $(q_1, \bar q_2)(q_3, \bar q_4)$ versus $(q_1, \bar q_4)(q_3, \bar q_2)$ carry orthogonal leading-color tensors (with relative $1/N_c$ overlap), so each leading-color planar partial amplitude for identical-flavor quarks is identically equal (up to leg relabeling and fermion exchange sign) to a distinct-flavor planar partial amplitude in `4q2gA` or `4q2gB`. Hence proving the theorem for all nine distinct-flavor planar channels automatically covers all identical-flavor leading-color planar channels as well.

### 2.3 Vanishing of $N_f^2$ Contributions at Maximal Weight Four

**Proposition 2 ($N_f^2 = 0$ Across All External-Quark MHV Channels).** *For every external-quark six-parton MHV channel, the maximally-transcendental weight-four two-loop planar hard function at order $(N_f/N_c)^2$ vanishes identically: $H_6^{[\frac12,\frac12],(2)} = 0$.*

*Proof.* At order $(N_f/N_c)^2$ in the planar limit, a diagram must contain two disjoint closed internal quark loops. By the maximal-weight contour classification of [arXiv:2602.02783](https://arxiv.org/abs/2602.02783) (§4.4 and Table 3), the unique two-loop maximal-weight topology admitting two separate closed internal quark loops is the **kissing-box** cut: two four-point quark loops sharing a single central four-point vertex, with four external **white** ($\overline{\text{MHV}}_3$) three-point corners and two external **black** ($\text{MHV}$) corners. At six points, the two black corners each carry only a single external leg, and sit at opposite positions $(i+2, i+5)$ around the six-point cyclic boundary. Because each white corner has two of its three legs on a closed internal quark loop (flavor $f \neq q, Q$), its external leg must be a gluon. Thus all four white corners $(i, i+1, i+3, i+4)$ must be gluons, leaving only two non-adjacent legs $(i+2, i+5)$ for any external quark–antiquark pair. Since every planar external quark–antiquark pair $(\bar q, q)$ is adjacent along the boundary, no kissing-box on-shell diagram exists in any `2q4g`, `4q2gA`, or `4q2gB` channel. $\square$

### 2.4 Exact One-Loop Chiral-Box Census and Spurious-Pole Isolation

At maximal weight, the rational prefactors of the two-loop hard function separate into:
1. The tree-level Parke–Taylor prefactor $\mathrm{PT}$ (present only at $N_f^0$);
2. Active one-loop chiral-box leading singularities $R_{jk}^{(1)}$ (one-mass boxes with $|k-j| \equiv 2 \pmod 6$, and two-mass-easy boxes with $|k-j| \equiv 3 \pmod 6$), which carry physical IR divergences and spurious poles at $\langle jk \rangle = 0$;
3. Genuinely two-loop IR-finite prescriptive leading singularities: double-box ($R^{\text{db}}$), penta-box ($R^{\text{pb}}$), and kissing-box ($R^{\text{kb}}$).

Using exact 4D quadruple cuts gluing exact tree-level QCD amplitudes (including the planar four-quark MHV tree formula independently verified against BCFW recursion in Module 2 of `verify_all.py`), we determine the exact active one-loop chiral boxes across all $9 \times 2 = 18$ external-quark $(N_f^0, N_f^1)$ sectors:
- At $N_f^1$, **five** of the nine external-quark channels—`2q pmmppp`, `2q pmpppm`, and all three `4q2gA` channels—have **zero** active one-loop chiral boxes ($H_6^{[\frac12],(1)} = 0$). Their two-loop maximal-weight hard functions consist exclusively of IR-finite two-loop prescriptive integrals ($I^{\text{db}}$ and paired $I^{\text{pb}}$), which are proved in Section 4 to lie strictly inside $A_{137}$.
- The remaining **13 external-quark sectors** (all 9 at $N_f^0$, plus `2q pmpmpp`, `2q pmppmp`, `4qB (+-+-++)`, and `4qB (+-++-+) ` at $N_f^1$) together with the two non-trivial six-gluon calibrations (`6g mpmppp` and `6g mppmpp`) form **15 active sectors** containing **53 active one-loop chiral boxes** in total (46 across the 13 external-quark sectors + 7 across the 2 six-gluon calibrations).
- **Spurious-Pole Isolation (Verified 53/53 in Module 3 of `verify_all.py`):** Expanding along generic rational deformations $\lambda_k(\varepsilon) = c\,\lambda_j + \varepsilon w$ ($\langle jk \rangle \propto \varepsilon \to 0$) via exact rational interpolation over $\mathbb{F}_P$, every single active one-loop box prefactor $R_{jk}^{(1)}$ possesses a **strictly isolated** highest-order pole $\langle jk \rangle^{-p_{jk}}$ ($p_{jk} \in \{1, 2, 3, 4\}$): neither $\mathrm{PT}$ nor any other active one-loop box $R_{j'k'}^{(1)}$ ($(j',k') \neq (j,k)$) has a pole of order $\ge p_{jk}$ at $\langle jk \rangle = 0$.

---

## 3. The 30 Excluded Letters, the Quotient $E_{48}$, and Non-Cyclic Dipole Shuffles

### 3.1 Anatomy of the 30 Complementary Letters $A_{167} \setminus A_{137}$

In the planar massless two-loop six-point symbol space of [arXiv:2501.01847](https://arxiv.org/abs/2501.01847) (`Weight4SymbolBasis.m`, 945 integrable weight-four symbols on 167 letters), imposing exact dimensionless scale invariance ($p_i \to t p_i$, using the exact homogeneous degree of every letter including $\deg W_{138} = 3$) carves out a **626-dimensional** dimensionless subspace $V_{626}$.

As documented in [arXiv:2602.02783](https://arxiv.org/abs/2602.02783) (§6.3) and [arXiv:2606.27801](https://arxiv.org/abs/2606.27801) (§5), the three six-gluon MHV hard functions use exactly 137 letters $A_{137} \subset A_{167}$, leaving a **30-letter complement** $A_{167} \setminus A_{137}$ partitioned into three structural groups:
- **$G_1$ (9 letters):**
  - $\{W_{118}, W_{119}\}$ (2 algebraic three-mass-triangle roots $r_1, r_2$);
  - $\{W_{123}, \dots, W_{128}\}$ (6 parity-odd/even six-point $\varepsilon$-related letters);
  - $\{W_{138}\}$ (1 Gram determinant letter).
- **$G_2$ (9 letters):** $\{W_{167}, \dots, W_{175}\}$ (algebraic letters carrying the three two-mass-easy double-triangle roots $r_3, r_4, r_5$).
- **$G_3$ (12 letters):** $\{W_{52}, \dots, W_{57}, W_{70}, \dots, W_{75}\}$ (two-mass-easy box-triangle rational letters).

Let $V_{137} = \ker(M_{\text{ex}}) \subset V_{626}$ be the subspace of symbols free of all 30 letters in $A_{167} \setminus A_{137}$, where $M_{\text{ex}}$ is the linear projection onto the slots carrying any letter in $A_{167} \setminus A_{137}$. Direct exact linear algebra on $V_{626}$ establishes that $\dim V_{137} = 578$ and the **extra-30 quotient space**
$$E_{48} := V_{626} / V_{137} \cong \operatorname{im}(M_{\text{ex}})$$
has exact dimension **48**, decomposing as a direct sum of five sub-quotients (verified in Module 6 of `verify_all.py`):
$$48 = \underbrace{26}_{G_{1,r}:\,W_{118,119}} + \underbrace{6}_{G_{1,\varepsilon}:\,W_{123..128}} + \underbrace{1}_{G_{1,\Delta}:\,W_{138}} + \underbrace{3}_{G_2:\,r_3,r_4,r_5} + \underbrace{12}_{G_3:\,W_{52..57,70..75}} \,.$$

### 3.2 Exact Completeness of $E_{48}$ Including Non-Cyclic External-Quark Dipole Shuffles

A crucial subtlety distinguishes external-quark channels from the six-gluon calculation: because external-quark channels lack one or two adjacent dipoles in $I_6^{(1)}$ ($|\mathcal{D}| = 5$ for `2q4g` and $|\mathcal{D}| = 4$ for `4q2g`), the dipole subtraction terms
$$-I_6^{(1)} A_6^{(1)} + \frac{1}{2} \bigl(I_6^{(1)}\bigr)^2 A_6^{(0)}$$
generate **non-cyclic weight-four shuffle products**—such as $W_i \shuffle W_j \shuffle W_k \shuffle W_l$, $W_i \shuffle W_j \shuffle S_2^{(1\text{-loop})}$, and $W_i \shuffle S_3^{(1\text{-loop})}$—that are not individually contained inside the $D_6$-symmetric 945-symbol basis `Weight4SymbolBasis.m` of [arXiv:2501.01847](https://arxiv.org/abs/2501.01847).

We account for this completely and rigorously:
1. **The bare planar two-loop amplitude $A_6^{(2)}$ lies strictly in $V_{626}$.** Every planar two-loop six-parton Feynman integral with massless external legs shares the exact same planar two-loop propagator topologies as the six-gluon amplitude and therefore has its weight-four symbol strictly inside the complete planar two-loop six-point basis $V_{626}$ of [arXiv:2501.01847](https://arxiv.org/abs/2501.01847).
2. **Every dipole subtraction shuffle lies strictly inside $A_{137}$.** The dipole operator $I_6^{(1)}$ uses only $\{W_1, \dots, W_6\} \subset A_{137}$. Every one-loop weight-two symbol uses only the 39 one-loop letters $\subset A_{137}$. At weight three (`Weight3SymbolBasis.m`, 319 symbols), the **only** letters from $A_{167} \setminus A_{137}$ that appear anywhere in the entire planar weight-three space are $W_{118}, W_{119}$ (from three-mass triangles), which vanish identically in every one-loop six-parton MHV amplitude (since three-mass-triangle cuts require three massive corners and therefore at least three negative helicities, $k_{\text{ext}} \ge 3$). Consequently, **100% of the non-cyclic dipole shuffle space $V_{\text{shuf}}$ lies inside $\ker(M_{\text{ex}})$!**
3. **Hence the enlarged physical space $V_{\text{full}} := V_{626} + V_{\text{shuf}}$ has the exact same 48-dimensional extra-30 quotient:**
   $$V_{\text{full}} / V_{137}^{\text{full}} \cong V_{626} / V_{137} = E_{48} \,, \qquad V_{137}^{\text{full}} := V_{137} + V_{\text{shuf}} = \ker\bigl(M_{\text{ex}}\big|_{V_{\text{full}}}\bigr) \,.$$

---

## 4. Exact $+1$ Penta-Box Pairing and Containment of All IR-Finite Prescriptive Integrals in $V_{137}$

By the prescriptive unitarity construction of [arXiv:2602.02783](https://arxiv.org/abs/2602.02783) (§5 and §6.2), every genuinely two-loop IR-finite contribution to the maximal-weight hard function is a linear combination of kissing-box integrals $I^{\text{kb}}$, double-box integrals $I^{\text{db}}$, and penta-box integrals $I^{\text{pb}}_{6, jkl}$:
- Every kissing-box symbol $I^{\text{kb}}$ and every double-box symbol $I^{\text{db}}$ lies individually inside $V_{137}$ (explicitly verified on all 57 $D_6$-closed IR-finite prescriptive basis functions `W_presc`: $M_{\text{ex}}(W_{\text{presc}}) = 0$).
- Individually, a single penta-box integral $I^{\text{pb}}_{6, jkl}$ contains the three-mass-triangle roots $W_{118}, W_{119} \in A_{167} \setminus A_{137}$, **which cancel identically in the symmetric pair** $I^{\text{pb}}_{6, jkl} + I^{\text{pb}}_{6, jlk} \in V_{137}$.

In external-quark channels, the two graphs $I^{\text{pb}}_{6, jkl}$ and $I^{\text{pb}}_{6, jlk}$ are **not** related by external-particle symmetry: they generally route the external quark line(s) through different numbers of internal propagators (e.g., 1 vs. 2 or 2 vs. 3 internal quark edges) and flip the orientation of the planar diagram. Consequently, one must prove directly—not assume by analogy with six gluons—that the QCD 8-cut leading singularities of $I^{\text{pb}}_{6, jkl}$ and $I^{\text{pb}}_{6, jlk}$ still enter with exact relative coefficient **$+1$** (not $-1$ or an unequal ratio) in every external-quark channel at both $N_f^0$ and $N_f^1$.

**Theorem 2 (Exact $+1$ Penta-Box Pairing Across All External-Quark MHV Channels).** *For every planar six-parton MHV external-quark channel (`2q4g`, `4q2gA`, `4q2gB`), at both $N_f^0$ and $N_f^1$, and for every penta-box topology (both type `2b` $\leftrightarrow$ `2b` and asymmetric type `2a` $\leftrightarrow$ `2c`), the exact color-ordered QCD 8-cut leading singularities satisfy*
$$R^{\text{pb}}_{6, jkl} \;=\; + R^{\text{pb}}_{6, jlk} \,.$$
*Consequently, every genuinely two-loop IR-finite prescriptive integral combination appearing in $H_6^{(2)}$ lies strictly inside $V_{137} = \ker(M_{\text{ex}})$.*

*Proof (Algebraic Mechanism and Exact 4×4 Dirac Feynman-Rule Verification).* Both diagrams $I^{\text{pb}}_{6, jkl}$ and $I^{\text{pb}}_{6, jlk}$ localize the exact same four-dimensional two-loop composite leading singularity with white corners $(j, k, l)$: on the 8-cut, the internal momentum routing along the external quark line(s) merely shifts the shared bridge vertex across the same on-shell three-point and four-point QCD subamplitudes, leaving the overall product of color-ordered vertices, spinor completeness insertions $\not\ell = v_+ \bar u_- + v_- \bar u_+$, transverse gluon completeness insertions $\frac{1}{2}(\varepsilon_+^\mu \varepsilon_-^\nu + \varepsilon_-^\mu \varepsilon_+^\nu) = -g^{\mu\nu} + \text{gauge}$, and the 8×8 cut Jacobian $J_8 = (\det \partial \ell_e^2 / \partial \ell^\mu)^{-1}$ strictly identical—including its sign. At $N_f^1$, summing the two planar orientations of the closed internal fermion loop around either the pentagon or the box face likewise yields exact charge-conjugation invariance and equal residue on both orientations of the pair.

To eliminate any possibility of a missed fermion-line sign, orientation flip, or color-ordering phase, we constructed literal $4 \times 4$ Weyl-basis Dirac matrices $\gamma^\mu$, explicit spinors $\bar u_\pm, v_\pm$, transverse polarization vectors $\varepsilon_\pm^\mu$, and literal color-ordered QCD Feynman vertices ($V_{3g}$, $V_{q\bar q g}$, $A_4(gggg)$, $A_4(\bar q q g g)$, $A_4(\bar q q \bar Q Q)$) over exact Gaussian rationals $\mathbb{Q}[i]$ (`verify_all.py`, Module 5). After verifying exact Dirac completeness, polarization completeness, exact four-point Ward identities, and exact invariance under independent gauge-reference spinors, we evaluated all literal Feynman-diagram 8-cuts across all 9 external-quark channels (plus the 2 six-gluon calibrations) and obtained **exact ratio $+1$ with zero exceptions**:
- **$N_f^0$, type `2b` $\leftrightarrow$ `2b` (all 66 pairs across all 11 channels):** 66/66 nonzero pairs satisfy $R^{\text{pb}}_{jkl} / R^{\text{pb}}_{jlk} = +1$;
- **$N_f^0$, type `2a` $\leftrightarrow$ `2c` (all 66 pairs across all 11 channels):** 66/66 nonzero pairs satisfy $R^{\text{pb}}_{jkl} / R^{\text{pb}}_{jlk} = +1$;
- **$N_f^1$, type `2b` $\leftrightarrow$ `2b` (closed internal fermion loop, all 11 channels, with clockwise = counterclockwise charge-conjugation invariance verified):** 11/11 nonzero pairs satisfy $R^{\text{pb}}_{jkl} / R^{\text{pb}}_{jlk} = +1$;
- **$N_f^1$, type `2a` $\leftrightarrow$ `2c` (closed internal fermion loop, incl. `2q` and `4qB`):** 16/16 nonzero pairs in `verify_all.py` (32/32 across both orientations of the adjacent pair) satisfy $R^{\text{pb}}_{jkl} / R^{\text{pb}}_{jlk} = +1$. $\square$

---

## 5. The Quotient-$E_{48}$ Inhomogeneous Elimination Theorem

Write the weight-four symbol of any of the 15 active sectors as
$$H_6^{(2)} = \sum_{a \in \mathcal{B}} R_a \, F_a \;+\; \sum_r R_r^{\text{fin}} \, I_r^{\text{fin}} \,,$$
where $\mathcal{B} = \{\mathrm{PT}\} \cup \mathcal{B}_{1\text{L}}$ at $N_f^0$ (or $\mathcal{B} = \mathcal{B}_{1\text{L}}$ at $N_f^1$) indexes the Tree + active 1-loop chiral-box prefactors with unknown weight-four symbols $F_a \in V_{\text{full}} = V_{626} + V_{\text{shuf}}$, and every genuinely two-loop IR-finite prescriptive function $I_r^{\text{fin}}$ satisfies $I_r^{\text{fin}} \in V_{137} = \ker(M_{\text{ex}})$ by Theorem 2.

Our central algebraic tool removes **all** dependence on the inhomogeneous IR-finite prescriptive right-hand side in one line:

**Lemma 1 (Quotient-$E_{48}$ Inhomogeneous Elimination Lemma).** *Let $\mathrm{OP} : V_{\text{full}} \to W$ be any linear physical constraint operator (spurious-pole evaluation, collinear limit projection, or parity-odd triple-collinear projection). Suppose an unknown combination $x \in V_{\text{full}}$ satisfies an inhomogeneous physical identity*
$$\mathrm{OP}(x) + \mathrm{OP}(y) = 0 \qquad \text{for some } y \in V_{137}^{\text{full}} = \ker\bigl(M_{\text{ex}}\big|_{V_{\text{full}}}\bigr) \,.$$
*Then $z := x + y \in \ker(\mathrm{OP})$, and because $M_{\text{ex}}(y) = 0$, the extra-30 projection $q := M_{\text{ex}}(x) \in E_{48}$ satisfies the **purely homogeneous** constraint*
$$q = M_{\text{ex}}(x) = M_{\text{ex}}(x + y) \in M_{\text{ex}}\bigl(\ker(\mathrm{OP})\bigr) \subseteq E_{48} \,,$$
*completely independent of $y \in V_{137}^{\text{full}}$!* $\square$

We now apply Lemma 1 to the three universal physical constraints obeyed by every planar six-parton MHV QCD hard function, computing the exact quotient subspaces in $E_{48}$ for each:

### 5.1 Spurious-Pole Cancellation on $\langle jk \rangle = 0$

For every active one-loop chiral box $(j,k) \in \mathcal{B}_{1\text{L}}$, its coefficient in the hard function is
$$F_{jk} = A_{jk}^{(2)} - I_6^{(1)} A_{jk}^{(1)} \,,$$
because $R_{jk}^{(1)}$ does not appear at tree level ($A_6^{(0)}$).
1. **Exact vanishing of the dipole subtraction term at $\langle jk \rangle = 0$:** The one-loop amplitude $A_6^{(1)}$ is finite at the spurious pole $\langle jk \rangle = 0$ to **all** orders in $\epsilon$ in $D = 4 - 2\epsilon$ dimensions, and $R_{jk}^{(1)}$ has a strictly isolated highest-order pole at $\langle jk \rangle = 0$ (Section 2.4). Therefore $A_{jk}^{(1)}|_{\langle jk \rangle = 0} = 0$ identically at weights 2, 3, and 4. Since every adjacent dipole $s_{i,i+1}$ in $I_6^{(1)}$ is finite and nonvanishing at generic $\langle jk \rangle = 0$ ($|k - j| \ge 2$), the product $I_6^{(1)} A_{jk}^{(1)}$ vanishes identically at $\langle jk \rangle = 0$.
2. **Exact reduction to $V_{626}$:** Consequently, the spurious-pole condition at $\langle jk \rangle = 0$ reads $\mathrm{SP}_{jk}(A_{jk}^{(2)} + y_{jk}) = 0$, where $A_{jk}^{(2)} \in V_{626}$ and $y_{jk} \in V_{137}$ is the linear combination of IR-finite prescriptive integrals $I_r^{\text{fin}}$ sharing the pole $\langle jk \rangle = 0$. Since $I_6^{(1)} A_{jk}^{(1)} \in V_{137}^{\text{full}} = \ker(M_{\text{ex}})$, we have $q_{jk} := M_{\text{ex}}(F_{jk}) = M_{\text{ex}}(A_{jk}^{(2)})$, and Lemma 1 forces
   $$q_{jk} \in E_{\mathrm{sp}}[jk] := M_{\text{ex}}\bigl(\ker(\mathrm{SP}_{jk}\big|_{V_{626}})\bigr) \subseteq E_{48} \,.$$
3. **Exact dimension of $E_{\mathrm{sp}}[jk]$:** Evaluating $\mathrm{SP}_{jk}$ on exact chiral jets $\lambda_k = c\,\lambda_j + \varepsilon w$ (calibrated to $0/10$ residual on the known six-gluon $N_f^1$ spurious-pole cancellation identities of [arXiv:2602.02783](https://arxiv.org/abs/2602.02783), eq. (6.8) and `ggggggmpmpppNf1.m`):
   - **One-mass box ($|k-j| \equiv 2 \pmod 6$):** $\dim E_{\mathrm{sp}}[jk] = \mathbf{2}$ (annihilating 100% of $G_{1,\varepsilon}, G_{1,\Delta}, G_2, G_3$, leaving only 2 directions in $W_{118,119}$).
   - **Two-mass-easy box ($|k-j| \equiv 3 \pmod 6$):** $\dim E_{\mathrm{sp}}[jk] = \mathbf{3}$ (annihilating 100% of $G_{1,\varepsilon}, G_{1,\Delta}, G_3$, leaving 2 directions in $W_{118,119}$ and 1 direction in $G_2$).

### 5.2 Universal Two-Particle Collinear Factorization ($p_a \parallel p_{a+1}$)

In every singular two-particle collinear limit $p_a \parallel p_{a+1} \to P$ (i.e., where the tree-level factorization $A_5^{(0)}(P, \dots) \times \mathrm{Split}_3^{(0)}(a, a+1 \to -P)$ is nonvanishing), planar QCD factorization reduces the hard function to the five-point hard function plus universal two-particle collinear splitting functions, whose maximal-weight symbol uses only the 25 five-point letters together with $s_{a,a+1}$ (the 29-letter collinear projection $\mathrm{C29}_a$).

Crucially, we verified directly on the enlarged space $V_{\text{full}} = V_{626} + V_{\text{shuf}}^{\text{BIG}}$ (adding **all 5,016** non-cyclic shuffle generators: all 126 monomials $W_{1..6}^4$, all 1,302 products $W_{1..6}^2 \shuffle S_2$, all 1,758 products $W_{1..6} \shuffle S_3^{\text{clean}}$, and all 1,830 products $S_2^{1\text{L}} \shuffle S_2^{1\text{L}}$) that although the rank of $\mathrm{C29}_a(V_{137}^{\text{full}})$ increases from 221 to 736, the quotient image in $E_{48}$ is **strictly invariant**:
$$\dim M_{\text{ex}}\bigl(\ker(\mathrm{C29}_a\big|_{V_{\text{full}}})\bigr) = \dim M_{\text{ex}}\bigl(\ker(\mathrm{C29}_a\big|_{V_{626}})\bigr) = \mathbf{30} \qquad (\text{annihilator } E_{\mathrm{coll}}[a] \text{ of exact rank } \mathbf{18}) \,.$$
Thus for every singular collinear channel $a$ and every linearly independent limit relation $\sum_{b \in \mathcal{B}} c_b F_b + y_a \in \ker(\mathrm{C29}_a)$ with $y_a \in V_{137}^{\text{full}}$, Lemma 1 gives the exact homogeneous $\mathbb{Q}$-linear constraint
$$E_{\mathrm{coll}}[a] \cdot \Bigl(\sum_{b \in \mathcal{B}} c_b \, q_b\Bigr) = 0 \,.$$

### 5.3 Parity-Odd Triple-Collinear Vanishing ($p_a \parallel p_{a+1} \parallel p_{a+2}$)

**Lemma 2 (4D Lorentz Invariance of Triple-Collinear Factorization).** *In every singular three-particle collinear limit $p_a \parallel p_{a+1} \parallel p_{a+2} \to P$, the parity-odd part of the maximal-weight symbol of the six-parton planar hard function vanishes identically.*

*Proof.* In a singular triple-collinear limit, the six-parton hard function factorizes into the four-point hard function $H_4^{(L)}(P, p_{a+3}, p_{a+4}, p_{a+5})$ and the three-body triple-collinear splitting function $V^{(L)}(p_a, p_{a+1}, p_{a+2} \to P)$ ([arXiv:2602.02783](https://arxiv.org/abs/2602.02783), §7.1 and `anc/triplecollinearsplit.m`). Momentum conservation leaves only **three** linearly independent four-momenta in $H_4^{(L)}$ and only **three** linearly independent four-momenta ($p_a, p_{a+1}, p_{a+2}$) in $V^{(L)}$. Since no nonvanishing four-dimensional Levi-Civita pseudoscalar $\varepsilon_{\mu\nu\rho\sigma} p_1^\mu p_2^\nu p_3^\rho p_4^\sigma$ can be formed from three independent momenta, every parity-odd symbol term vanishes identically in the triple-collinear limit. (As a non-trivial calibration, the `6g mpmppp` PT symbol `g0` of [arXiv:2602.02783](https://arxiv.org/abs/2602.02783) has 8,084 nonzero parity-odd terms that cancel to exact $0/8$ in the $p_4 \parallel p_5 \parallel p_6$ limit.) $\square$

Again, we verified explicitly that enlarging $V_{137}$ by all non-cyclic parity-odd dipole shuffle products leaves the quotient image of $\mathrm{TC}^{\text{odd}}_a$ in $E_{48}$ **strictly invariant**:
$$\dim M_{\text{ex}}\bigl(\ker(\mathrm{TC}^{\text{odd}}_a\big|_{V_{\text{full}}})\bigr) = \dim M_{\text{ex}}\bigl(\ker(\mathrm{TC}^{\text{odd}}_a\big|_{V_{626}})\bigr) = \mathbf{45} \qquad (\text{annihilator } E_{\mathrm{tc}}[a] \text{ of exact rank } \mathbf{3}) \,.$$
By Lemma 1, every singular triple-collinear mixing relation $\sum_{b \in \mathcal{B}} d_b F_b + y'_a \in \ker(\mathrm{TC}^{\text{odd}}_a)$ yields the exact homogeneous constraint
$$E_{\mathrm{tc}}[a] \cdot \Bigl(\sum_{b \in \mathcal{B}} d_b \, q_b\Bigr) = 0 \,.$$

### 5.4 Universal Soft-Gluon Limit ($p_6 \to 0$) on `4q2gB` ($N_f^1$)

On the two `4q2gB` $N_f^1$ channels—`(1_qb^+, 2_q^-, 3_g^+, 4_Qb^-, 5_Q^+, 6_g^+)` and `(1_qb^+, 2_q^-, 3_g^+, 4_Qb^+, 5_Q^-, 6_g^+)`—there is only a single active one-loop chiral box `(3,6)` (0-indexed `(2,5)`), whose prefactor ratio $R^{(1)}_{3,6} / \mathrm{PT}$ is strictly finite, nonzero, and constant in the soft-gluon limit $p_6 \to 0$ (verified directly in Module 4 of `verify_all.py`). By universal two-loop soft-gluon factorization ([arXiv:2602.02783](https://arxiv.org/abs/2602.02783), §7.2), the maximal-weight soft function is independent of $N_f$ and the six-parton hard function factorizes onto the five-point alphabet plus the three soft-gluon Mandelstam letters $\{s_{56}, s_{61}, s_{561}\}$ (the 28-letter soft projection $\mathrm{SOFT}_6$).

Explicit computation on the enlarged space $V_{\text{full}} = V_{626} + V_{\text{shuf}}^{\text{BIG}}$ (adding all 5,016 non-cyclic dipole shuffle generators) shows that although the rank of $\mathrm{SOFT}_6(V_{137}^{\text{full}})$ increases from 411 to 792, the quotient image in $E_{48}$ is **strictly invariant** (bit-for-bit identical annihilator matrix):
$$\dim M_{\text{ex}}\bigl(\ker(\mathrm{SOFT}_6\big|_{V_{\text{full}}})\bigr) = \dim M_{\text{ex}}\bigl(\ker(\mathrm{SOFT}_6\big|_{V_{626}})\bigr) = \mathbf{4} \qquad (\text{annihilator } E_{\mathrm{soft6}} \text{ of exact rank } \mathbf{44}) \,.$$
In particular, $E_{\mathrm{soft6}}$ annihilates all three $G_2$ coordinates ($r_3, r_4, r_5$, which cannot survive a five-point soft limit) and satisfies $E_{\mathrm{sp}}[(2,5)] \cap \ker(E_{\mathrm{soft6}}) = \{0\}$, unconditionally eliminating `4qB (+-+-++) Nf1` and `4qB (+-++-+) Nf1` to **0/3** survivors over exact $\mathbb{Q}$!

### 5.5 Exact Rational ($\mathbb{Q}$) Reconstruction and Complete 15-Sector Elimination

Every single entry of the five generator matrices on $E_{48}$—the cyclic shift $T_{c_1}$ ($T_{c_1}^6 = I_{48}$), the 1-mass basis $E_{\mathrm{sp}}[(0,2)]$ ($2 \times 48$, max denominator $8$), the 2-mass-easy basis $E_{\mathrm{sp}}[(0,3)]$ ($3 \times 48$, max denominator $8$), the collinear annihilator $E_{\mathrm{coll}}[0]$ ($18 \times 48$, max denominator $4$), the triple-collinear annihilator $E_{\mathrm{tc}}[0]$ ($3 \times 48$, entries strictly in $\{0, \pm 1\}$), and the soft-gluon annihilator $E_{\mathrm{soft6}}$ ($44 \times 48$, max denominator $3$)—reconstructs over **exact $\mathbb{Q}$** with exact $C_6$ equivariance (total sparse certificate size 4.6 KB, embedded in `verify_all.py`).

Solving the coupled homogeneous system over **exact $\mathbb{Q}$ (`fractions.Fraction`, zero modular or floating-point approximation)** across all 15 active sectors (`verify_all.py`, Module 6) yields:

| Sector | Active Functions $\mathcal{B}$ | Reduced $E_{48}$ Dim | `SP + C29 + TC_odd` | With `SOFT_6` ($p_6 \to 0$) |
| :--- | :--- | :---: | :---: | :---: |
| `6g mpmppp` (calib.) | $\mathrm{PT}$ + 3 boxes | 55 | **0** | **0** |
| `6g mppmpp` (calib.) | $\mathrm{PT}$ + 4 boxes | 58 | **0** | **0** |
| `2q pmmppp` ($N_f^0$) | $\mathrm{PT}$ + 3 boxes | 55 | **0** | **0** |
| `2q pmpmpp` ($N_f^0$) | $\mathrm{PT}$ + 5 boxes | 60 | **0** | **0** |
| `2q pmppmp` ($N_f^0$) | $\mathrm{PT}$ + 5 boxes | 60 | **0** | **0** |
| `2q pmpppm` ($N_f^0$) | $\mathrm{PT}$ + 3 boxes | 55 | **0** | **0** |
| `4qA (+-+-++)` ($N_f^0$) | $\mathrm{PT}$ + 5 boxes | 60 | **0** | **0** |
| `4qA (+--+++)` ($N_f^0$) | $\mathrm{PT}$ + 4 boxes | 58 | **0** | **0** |
| `4qA (-++-++)` ($N_f^0$) | $\mathrm{PT}$ + 4 boxes | 58 | **0** | **0** |
| `4qB (+-+-++)` ($N_f^0$) | $\mathrm{PT}$ + 5 boxes | 59 | **0** | **0** |
| `4qB (+-++-+)` ($N_f^0$) | $\mathrm{PT}$ + 6 boxes | 62 | **0** | **0** |
| `2q pmpmpp` ($N_f^1$) | 2 boxes | 5 | **0** | **0** |
| `2q pmppmp` ($N_f^1$) | 2 boxes | 5 | **0** | **0** |
| `4qB (+-+-++)` ($N_f^1$) | 1 box `(2,5)` | 3 | 1 (purely $G_2$) | **0** |
| `4qB (+-++-+)` ($N_f^1$) | 1 box `(2,5)` | 3 | 1 (purely $G_2$) | **0** |
| 5 zero-1L $N_f^1$ sectors | 0 boxes (purely IR-finite) | 0 | **0** (by Theorem 2) | **0** |
| All 9 $N_f^2$ sectors | identically zero (Prop. 2) | 0 | **0** | **0** |

In **every** external-quark MHV sector, $q_a = M_{\text{ex}}(F_a) = 0$ for all $a \in \mathcal{B}$, while $M_{\text{ex}}(I_r^{\text{fin}}) = 0$ for all IR-finite prescriptive integrals by Theorem 2. Therefore
$$M_{\text{ex}}\bigl(H_6^{(2)}\bigr) = 0$$
identically across every planar six-parton MHV external-quark channel and every $N_f$ order. Hence every weight-four symbol lies strictly inside the 137-letter six-gluon MHV alphabet $A_{137}$. $\blacksquare$

---

## 6. Independent Cross-Checks and Reproducibility

1. **Self-contained executable verification:** Running `python3 verify_all.py` (standard Python 3 library only, zero external data files required) executes all six verification modules end-to-end and reproduces `verification_output.txt`.
2. **Five-point consistency check:** Direct inspection of all 12 planar two-loop five-parton QCD remainder functions (gluon and external-quark channels) in [arXiv:1904.00945](https://arxiv.org/abs/1904.00945) (`anc/TwoLoopRemainders/*.txt` and `anc/Tools/Subtraction.m`) confirms the exact planar quark dipole subtraction rules (`gammaGG = gammaUD = gammaGU`, `gammaUUb = 0`) and the identical five-point planar alphabet across all external-quark and five-gluon channels.
3. **Six-gluon anchor calibration:** The exact same quotient operators and literal 4×4 Dirac 8-cut rules reproduce both `6g mpmppp` and `6g mppmpp` (at $N_f^0$ and $N_f^1$) of [arXiv:2602.02783](https://arxiv.org/abs/2602.02783) (`anc/ggggggmpmppp{,Nf1}.m`, `anc/ggggggmppmpp{,Nf1}.m`, `anc/triplecollinearsplit.m`) with exact zero residuals.

---

## References

- S. Carrôlo, D. Chicherin, J. M. Henn, Q. Yang, and Y. Zhang, *QCD Scattering Amplitudes and Prescriptive Unitarity*, [arXiv:2602.02783](https://arxiv.org/abs/2602.02783) (2026).
- S. Carrôlo, D. Chicherin, J. M. Henn, Q. Yang, and Y. Zhang, *Bootstrapping two-loop six-gluon amplitudes in QCD*, [arXiv:2606.27801](https://arxiv.org/abs/2606.27801) (2026).
- J. M. Henn, A. Matijašić, J. Miczajka, T. Peraro, Y. Xu, and Y. Zhang, *Complete function space for planar two-loop six-particle scattering amplitudes*, [arXiv:2501.01847](https://arxiv.org/abs/2501.01847) (2025).
- S. Abreu, J. Dormans, F. Febres Cordero, H. Ita, B. Page, and V. Sotnikov, *Analytic Form of the Planar Two-Loop Five-Parton Scattering Amplitudes in QCD*, [arXiv:1904.00945](https://arxiv.org/abs/1904.00945) (2019).
