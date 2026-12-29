# PC-13566 · An exact SU(3) free-field relation and unrestricted-depth residue tests for rank-two candidates

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13566) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12189#issuecomment-8177430881) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/6fa810152dd5cff88e6608f80baa649d3a12ad84/problems/PC-013566-rank2-scft-stress-tensor-nilpotency)

## Scope of the certificates

Write $R_V=V/C_2(V)$, with $C_2(V)$ spanned by $a_{(-2)}b$. We test whether the stress-tensor class has square nonzero and cube zero. Any normally ordered product containing a derivative has zero image in $R_V$ by the translation identity and the product on the quotient. The strongest result here is an explicit free-field identity for the highlighted SU(3) theory. Its interpretation assumes the indicated strongly generated realization. Other cases have finite exact checks with an important limitation on the choice of probes.

## Free-field certificate

### 3.1 `#60` $\mathcal{N}=4$ $SU(3)$ SYM ($\mathcal{W}_{I_2(3)}$, $c = -24$)

We work in the exact $\beta\gamma bc$ free-field realization of $\mathcal{W}_{I_2(p)}$ (`1810.03612`, Sec. 4, specialized to $p = 3$, $\Lambda = 1$), consisting of two bosonic $(\beta_i, \gamma_i)$ and two fermionic $(b_i, c_i)$ pairs ($i=1,2$) with elementary poles $\beta_i(z)\gamma_j(w) \sim -\delta_{ij}/(z-w)$ and $b_i(z)c_j(w) \sim \delta_{ij}/(z-w)$. The strong generators form the small $\mathcal{N}=4$ superconformal multiplet $\{J^a\ (h=1, j=1),\ G^\alpha, \tilde G^\alpha\ (h=\frac{3}{2}, j=\frac{1}{2}),\ T\ (h=2, j=0)\}$ at $k = -4$ ($c = -24$) together with the $W$-multiplet $\{W\ (h=\frac{3}{2}, j=\frac{3}{2}),\ G_W, \tilde G_W\ (h=2, j=1),\ T_W\ (h=\frac{5}{2}, j=\frac{1}{2})\}$.

1. **Weight-4 obstruction ($\mathfrak{n} \ge 3$):** By $\mathfrak{sl}(2)_R$ invariance of $T^k$, Reynolds projection onto $\mathfrak{sl}(2)$-singlets maps $C_2(V)$ into $C_2(V)^{\mathfrak{sl}(2), r=0}$. At weight $h=4$, the 7 $\mathfrak{sl}(2)$-singlet $C_2$ states $\{\partial^2 T,\ (\partial^2 J \cdot J),\ (\partial J \cdot \partial J),\ (\partial G \cdot \tilde G),\ (G \cdot \partial \tilde G),\ (\partial W \cdot W),\ (\partial J \cdot J \cdot J)\}$ together with $T^2$ span an exact rational Fock matrix of dimension $128 \times 8$ with $\operatorname{rank} = 7/8$ and unique pure-$C_2$ null; $T^2$ has coefficient $0$ in the nullspace, proving $T^2 \notin C_2(\mathcal{W}_{I_2(3)})$.
2. **Exact 26-term weight-6 null ($\mathfrak{n} = 3$):** Using the exact canonical $\mathfrak{sl}(2)$-singlet Clebsch–Gordan tensors $[t_0]$ on the multiplet basis $v_0 = v_{\mathrm{hw}}$, $v_k = \frac{1}{k!} F^k v_0$ (with $E = J^+$, $H = J^0$, $F = -J^-$), the following 26-term combination vanishes **identically** (`0` nonzero Fock monomials) over $\mathbb{Q}$ (`verify_all.py`, Suite `[1/12]`):
   $$\begin{aligned}
   T^3 &+ \frac{1}{6}\, W\,\partial^3 W + \frac{3}{16}\, G_W\,\partial^2 \tilde G_W - \frac{1}{16}\, T_W\,\partial T_W \\
   &+ \frac{7}{18}\,\partial^4 T + \frac{5}{6}\, T\,\partial^2 T + \frac{4}{3}\,(\partial T)^2 - \frac{41}{108}\, J\,\partial^4 J - \frac{14}{27}\,\partial J\,\partial^3 J - \frac{1}{2}\,(\partial^2 J)^2 - \frac{1}{6}\, J\,\partial J\,\partial^2 J \\
   &- \frac{2}{9}\, J^2\,\partial^2 T - \frac{5}{9}\, J\,\partial J\,\partial T - \frac{7}{9}\, J\,\partial^2 J\, T + \frac{1}{18}\,(\partial J)^2 T \\
   &- \frac{5}{6}\, G\,\partial^3 \tilde G - \frac{4}{3}\,\partial G\,\partial^2 \tilde G - \frac{7}{6}\,\partial^2 G\,\partial \tilde G - \frac{1}{3}\,\partial^3 G\,\tilde G - 2\, G\,\partial\tilde G\, T - G\,\tilde G\,\partial T \\
   &+ \frac{4}{9}\, J\, G\,\partial^2 \tilde G - \frac{4}{9}\, J\,\partial G\,\partial \tilde G - \frac{2}{9}\, J\,\partial^2 G\,\tilde G + \frac{5}{9}\,\partial J\, G\,\partial \tilde G - \frac{1}{9}\,\partial J\,\partial G\,\tilde G - \frac{2}{9}\,\partial^2 J\, G\,\tilde G \;=\; 0.
   \end{aligned}$$

To see the weight-four span in this realization, use the derivative filtration. Normal ordering and commuting generators can add derivative terms, which remain in the derivative span. Project onto neutral singlets by averaging over the compact symmetry. A single differentiated generator can only contribute $\partial^2T$. At two factors the possibilities are the two placements of two derivatives on a current pair up to reversal, the two placements on the neutral $G,\tilde G$ pair and the single independent placement on the $W,W$ pair. A weight-two multiplet paired with a weight-one current is excluded by charge or spin. At three factors only three currents with one derivative are possible, coupled by the unique antisymmetric invariant. Reordering changes lower-length derivative terms. Four factors with a derivative are already too heavy. This gives the seven columns used alongside $T^2$. In the code, the phrase “26-term” counts the corrections to $T^3$.

## Other explicit candidates

The next three formulas are candidates, followed by a precise statement of the test. Their indexed contractions and order of normal products are specified by the executable lists in suites 2 through 4, which fix any ordering ambiguity in the display.

### 3.2 `#12` Conformal $\mathcal{N}=2$ $SU(3)$ SQCD ($N_f = 6$, $c = -34$)

The VOA $V(\mathfrak{su}(3), 6\mathbf{F})$ is strongly generated by the $\widehat{\mathfrak{u}(6)}_{-3}$ affine currents $J^i{}_j$ ($0 \le i,j \le 5$, $h=1$) with $J^i{}_j(z) J^k{}_l(w) \sim \frac{-3\delta^i_l \delta^k_j}{(z-w)^2} + \frac{\delta^k_j J^i{}_l - \delta^i_l J^k{}_j}{z-w}$ and the bosonic baryons $B_{abc}, \tilde B^{abc}$ ($h = \frac{3}{2}$, transforming in $\Lambda^3(\mathbf{6}) = \mathbf{20}$ and $\overline{\mathbf{20}}$) obtained from free symplectic-boson Howe duality. The Sugawara stress tensor $T_{\mathrm{Sug}} = \frac{1}{6}\operatorname{Tr}(J^2) - \frac{1}{18} U^2$ ($U := \sum_i J^i{}_i$) has central charge $c = -34$. Adjoining formal $T$ (`77` generators total), we verify directly that $N_{\mathrm{Sug}} = T - T_{\mathrm{Sug}}$ is annihilated by all positive modes of $\{T, J_{00}, B_{012}\}$ and its KZ descendant $\{B_{012}, N_{\mathrm{Sug}}\}_1$ is singular (annihilated by $\{\tilde B^{012}, \cdot\}_4$).

**Weight-six candidate.** Let $\operatorname{Tr}_2(a,b) := \sum_{i,j} :(\partial^a J^i{}_j)(\partial^b J^j{}_i):$, $\operatorname{Tr}_3(a,b,c) := \sum_{i,j,k} :(\partial^a J^i{}_j)(\partial^b J^j{}_k)(\partial^c J^k{}_i):$, and $(B\tilde B)(a,b) := \sum_{i<j<k} :(\partial^a B_{ijk})(\partial^b \tilde B^{ijk}):$. The exact weight-6 vector
   $$\begin{aligned}
   N_{\mathrm{SQCD}} &= T^3 + \frac{25}{24}\,\partial^4 T - \frac{23}{20}\,(\partial^2 T) T + \frac{4}{5}\,(\partial T)^2 - \frac{41}{90}\,\operatorname{Tr}_2(4,0) - \frac{49}{18}\,\operatorname{Tr}_2(3,1) + \frac{11}{15}\,\operatorname{Tr}_2(2,2) \\
   &\quad + \frac{67}{540}\,(\partial^4 U) U + \frac{427}{540}\,(\partial^3 U)(\partial U) - \frac{1}{2}\,\operatorname{Tr}_3(0,1,2) + \frac{1}{2}\,\operatorname{Tr}_3(0,2,1) \\
   &\quad + \frac{49}{60}\, T\,\operatorname{Tr}_2(2,0) - \frac{41}{60}\, T\,\operatorname{Tr}_2(1,1) - \frac{1}{3}\,(\partial T)\operatorname{Tr}_2(1,0) - \frac{1}{12}\, T\,(\partial^2 U) U \\
   &\quad + \frac{1}{270}\, U^2 \operatorname{Tr}_2(2,0) + \frac{1}{270}\, U^2 \operatorname{Tr}_2(1,1) - \frac{1}{270}\, U(\partial U)\operatorname{Tr}_2(1,0) - \frac{1}{810}\, U^2 (\partial^2 U) U \\
   &\quad - \frac{1}{20}\,(B\tilde B)(0,3) + \frac{9}{20}\,(B\tilde B)(1,2) - \frac{9}{20}\,(B\tilde B)(2,1) + \frac{1}{20}\,(B\tilde B)(3,0)
   \end{aligned}$$

### 3.3 `#11` Deligne Rank-Two $\mathfrak{d}_4$ ($USp(4) + 4\mathbf{F} + 1\mathbf{AS}$, $c = -41$)

Following Beem–Meneghelli–Peelaers–Rastelli (`1907.08629`, Eqs. (3.6)–(3.7)), the rank-two Deligne instanton VOA $\mathcal{V}^{(2)}_{\mathfrak{g}}$ is strongly generated by affine currents $j_{\alpha\beta}$ of $\widehat{\mathfrak{su}(2)}_{k_1}$ ($k_1 = -(h^\vee+9)/6$) and $J^A$ of $\widehat{\mathfrak{g}}_{k_2}$ ($k_2 = -(h^\vee+6)/3$) together with spin-$\frac{3}{2}$ bosonic generators $W_\alpha^A$ in $(\mathbf{2}, \mathbf{adj})$. For $\mathfrak{g} = \mathfrak{d}_4 = \mathfrak{so}(8)$ ($h^\vee = 6$, $\dim = 28$, $k_1 = -\frac{5}{2}$, $k_2 = -4$, $c = -41$), we build the exact sparse projector $P_{\mathbf{Y}_2^*}$ on $\operatorname{Sym}^2(\mathbf{28}) = \mathbf{1} \oplus \mathbf{35}_v \oplus \mathbf{35}_s \oplus \mathbf{35}_c \oplus \mathbf{300}$ (verifying $\operatorname{Tr}(P_{\mathbf{Y}_2^*}) = 105$ and idempotency), construct the 88-generator formal-$T$ VOA, verify $c_{\mathrm{Sug}} = -41$, and test selected Jacobi identities.

**Weight-six candidate.** Using the contractions $j(a,b) := \varepsilon^{\alpha\gamma}\varepsilon^{\beta\delta} :(\partial^a j_{\alpha\beta})(\partial^b j_{\gamma\delta}):$, $J(a,b) := \kappa_{AB} :(\partial^a J^A)(\partial^b J^B):$ (with $\kappa_{AB} = -\delta_{AB}$), $j_3^{\varepsilon}(0,1,2) := \varepsilon^{\beta\gamma}\varepsilon^{\delta\epsilon}\varepsilon^{\zeta\alpha} :j_{\alpha\beta}(\partial j_{\gamma\delta})(\partial^2 j_{\epsilon\zeta}): = -j_3^{\mathrm{LC}}(0,1,2)$ (where $j_3^{\mathrm{LC}}$ uses the Levi-Civita tensor on $(j_{11},j_{12},j_{22})$), $J_3^{\mathrm{neg}}(0,1,2) := -f_{AB}{}^C :J^A (\partial J^B)(\partial^2 J^C): = -J_3^{\mathrm{std}}(0,1,2)$ (where $J_3^{\mathrm{std}} := \kappa^{AA'}\kappa^{BB'}f_{A'B'}{}^C :J_A (\partial J_B)(\partial^2 J_C):$), $(W\partial^n W) := \varepsilon^{\alpha\beta}\kappa_{AB} :W_\alpha^A (\partial^n W_\beta^B):$, $(j \partial^2 W W) := \varepsilon^{\alpha\gamma}\varepsilon^{\beta\delta}\kappa_{AB} :j_{\alpha\beta} (\partial^2 W_\gamma^A) W_\delta^B:$, and the crucial universal composite $(J\partial W)(JW) \equiv \mathrm{JW\_JW}(1,0,0,0) := \varepsilon^{\alpha\beta}\kappa_{AB}\kappa_{CD} :(:(\partial J^A) W_\alpha^B:)(:J^C W_\beta^D:):$ (note that **zero** $\mathbf{Y}_2^*$ quartic invariants are required!), the exact weight-6 vector
   $$\begin{aligned}
   N_{\mathfrak{d}_4} &= T^3 + \frac{41}{12}\,\partial^4 T + \frac{41}{4}\,(\partial^2 T) T + 2\,(\partial T)^2 + 20\, T\, j(2,0) + \frac{77}{4}\, T\, j(1,1) + \frac{37}{4}\,(\partial T) j(1,0) \\
   &\quad - \frac{3}{16}\, T\, J(2,0) - \frac{15}{4}\, T\,(W\partial W) + \frac{8}{3}\, j(4,0) + \frac{52}{3}\, j(3,1) + 15\, j(2,2) + \frac{9}{16}\, J(4,0) + 2\, J(3,1) \\
   &\quad - 2\, j_3^{\varepsilon}(0,1,2) + \frac{1}{4}\, J_3^{\mathrm{neg}}(0,1,2) + \frac{25}{2}\, j(2,0) j(0,0) + \frac{47}{4}\, j(1,1) j(0,0) + \frac{3}{2}\, j(1,0)^2 \\
   &\quad + 2\, j(0,0) J(2,0) + \frac{11}{4}\, j(0,0) J(1,1) - \frac{5}{2}\, W\partial^3 W + \frac{15}{2}\, j(\partial^2 W) W - \frac{15}{32}\,\mathrm{JW\_JW}(1,0,0,0)
   \end{aligned}$$

### 3.4 `#13` Five-Punctured Genus-Zero $A_1$ Class-$\mathcal{S}$ Theory ($c = -26$)

Using the exact 48-generator VOA presentation of Beem–Peelaers–Rastelli–van Rees (`1408.6522`, Sec. 3.3)—consisting of $T$ ($c = -26$), five critical-level $\widehat{\mathfrak{su}(2)}_{-2}$ currents $J^{(i)}_{\alpha\beta}$ ($i=0,\dots,4$), and 32 bosonic spin-$\frac{3}{2}$ generators $Q_{a_0 a_1 a_2 a_3 a_4}$ in $(\mathbf{2}^{\otimes 5})$—we first verify that $(Q, Q, Q)$ Borcherds Jacobi associativity uniquely fixes $s_\eta = +1$ ($\eta = +\frac{1}{4}$), and verify that the Higgs-branch Casimir relations $S_i - S_j \in \mathcal{I}_{\max}$ ($S_i := \varepsilon^{\alpha\gamma}\varepsilon^{\beta\delta} :J^{(i)}_{\alpha\beta} J^{(i)}_{\gamma\delta}:$).

**Weight-six candidate.** Setting $S_{\mathrm{all}} := \sum_{i=0}^4 S_i(0,0)$, $S(a,b) := \sum_{i=0}^4 S_i(a,b)$, $J_3(0,1,2) := \sum_{i=0}^4 \varepsilon^{\beta\gamma}\varepsilon^{\delta\epsilon}\varepsilon^{\zeta\alpha} :J^{(i)}_{\alpha\beta} (\partial J^{(i)}_{\gamma\delta}) (\partial^2 J^{(i)}_{\epsilon\zeta}):$, and $(Q\partial Q)(a,b) := \sum_{b_1 \in \{0,1\}^5} (-1)^{|b_1|} :(\partial^a Q_{b_1})(\partial^b Q_{\overline{b_1}}):$, the exact 11-term vector
   $$\begin{aligned}
   N_{5\text{-pt}} &= T^3 + \frac{3}{4}\,\partial^4 T - \frac{1}{2}\,(\partial^2 T) T + (\partial T)^2 + \frac{3}{10}\,(\partial T)(\partial S_{\mathrm{all}}) + \frac{9}{20}\, T(\partial^2 S_{\mathrm{all}}) - \frac{3}{2}\, T\, S(2,0) \\
   &\quad + \frac{17}{60}\, S(4,0) + \frac{13}{10}\, S(3,1) + \frac{3}{5}\, S(2,2) - J_3(0,1,2) + 2\,(Q\partial Q)(1,2)
   \end{aligned}$$



## Residue search without the three-mode limit

For a nonempty homogeneous state use $h_2=2h$. Applying the pole $p$ of a generator of doubled weight $g_2$ reduces $h_2$ by $2p-g_2$. Only positive drops are searched. The recursion follows **every** nonzero successor in its prescribed ordered probe list until it vanishes, reaches weight zero or has no admissible successor. Any nonzero vacuum coefficient is a failing witness. Each step reduces the integer weight by at least one, so at weight six at most twelve positive steps are possible. No depth cutoff remains. To reproduce a chain use the probe arrays in each suite, including the order restriction that drops after the initial residue are nonincreasing.

| Suite | Initial residues | Recursive calls | Deepest recursion after the initial residue |
|---|---:|---:|---:|
| SU(3) SQCD, #12 | 30 | 17780 | 7 |
| Deligne D4, #11 | 24 | 12465 | 6 |
| Five punctures, #13 | 18 | 5452 | 7 |
| Deligne A2, #14 | 36 | 22421 | 7 |

The pure-affine suite additionally revisits #19, #15 and #10 with 859 total calls, reaching level 3. Its #3 row tests only the weight-four determinant. The historical suite numbers are preserved. These exact arithmetic tests find no vacuum witness among the specified chains. The selected flavors and ordering have not been shown to span all pairings with the full simple quotient, so this part of the evidence is conditional. If the probes span the requisite graded dual and the weight-four invariant lists span the corresponding derivative spaces, the displayed relations and rank tests imply index three. The free-field identity above does not rely on this residue search.

There is no computed weight-six certificate here for #16, #18 or the Deligne G2 candidate. I withdraw the claims for all three as well as the 71-theory classification and the proposed equivalence with Coulomb-branch data. RG monotonicity, shared strata, coefficient interpolation and plethystic-logarithm tests are insufficient for such a classification.


## Scope of the conclusion

Partial results for the highlighted models. Interpreting the free-field identity for the SCFT assumes the stated realization. Residue tests in the other presentations cover selected probes with ordered drops. No blanket classification, Coulomb-branch equivalence, or proof for #16, #18 and Deligne G2 is claimed.

[Sources and reproduction](README.md)
