# Higher-Multiplicity Tree-Level Obstruction for Non-String Exponential Four-Point Amplitudes in 4D $`\mathcal{N}=8`$ Supergravity (`PC-004387`)

## Summary of Main Result

Consider the product-reconstructed four-point amplitudes of four-dimensional $`\mathcal{N}=8`$ supergravity solving the six-scalar parity master equation of Huang, Wan, Wang, and Zhou (`arXiv:2610.02124`) and Berman et al. (`arXiv:2607.14230`):

$$
A_4^S(s,t,u) = \frac{\kappa^2}{stu} \prod_{\sigma_j \in S} \frac{(\sigma_j + s)(\sigma_j + t)(\sigma_j + u)}{(\sigma_j - s)(\sigma_j - t)(\sigma_j - u)}, \qquad s + t + u = 0,
$$

where $`S = \{\sigma_1 < \sigma_2 < \dots\} \subset (0, \infty)`$ is a locally finite set of distinct positive mass-squared levels satisfying the forward sum-rule convergence condition $`\sum_{\sigma_j \in S} \sigma_j^{-3} < \infty`$. In particular, the one-level benchmark ($`S = \{\sigma\}`$) is the infinite-spin-tower (IST) amplitude

$$
A_4^{\mathrm{one}}(s,t,u) = \frac{\kappa^2}{stu} + \frac{2\kappa^2}{(\sigma - s)(\sigma - t)(\sigma - u)}.
$$

**Main Theorem (Complete Classification of Meromorphic Higher-Point Tree-Level Completions).**
*Allowing unbounded spin and arbitrary spectral degeneracy at each massive level $`\sigma_j \in S`$, **no non-string massive member** ($`S \neq \emptyset`$, $`S \neq \sigma_1 \mathbb{Z}_{>0}`$) of the product family $`A_4^S`$ admits a meromorphic tree-level extension to generic five-point or six-point kinematics satisfying crossing, $`\mathcal{N}=8`$ supersymmetry, massless factorization, and consistent massive-pole factorization over positive-norm states. The **only** surviving members are:*
1. *Pure two-derivative $`\mathcal{N}=8`$ supergravity ($`S = \emptyset`$), and*
2. *The closed superstring Virasoro–Shapiro amplitude ($`S = \sigma_1 \mathbb{Z}_{>0}`$, $`\alpha' = \sigma_1^{-1}`$).*

We establish this in four complementary theorems, all verified computationally in the standalone pure-Python-stdlib verifier `verify_all.py`:

- **Theorem 1 (Invisibility to the Collinear Master Equation & All Massless-Factorization EFT Checks):**
  1. At all multiplicities $`n \ge 4`$ and to all orders in $`s/\sigma_1`$, substituting the single-valued odd zeta generators $`\zeta_{2k+1} \mapsto \sum_{\sigma_j \in S} (\sigma_1/\sigma_j)^{2k+1}`$ in the closed superstring single-valued expansion $`\mathrm{sv}(F_n)`$ preserves crossing, $`\mathcal{N}=8`$ supersymmetry, the six-scalar parity projection, and all massless factorization identities.
  2. Explicitly at five points for the one-level benchmark $`A_4^{\mathrm{one}}`$, we construct over exact $`\mathbb{Q}`$ a **two-parameter rational five-point MHV superamplitude** $`\mathcal{M}_5^{\mathrm{1-level}}(c_5, c_6)`$ with denominator $`D_{10} = \prod_{1 \le i < j \le 5} (\sigma - s_{ij})`$ that satisfies exact $`S_5`$ crossing, $`\mathcal{N}=8`$ SUSY, all 10 massless pole factorizations onto $`A_4^{\mathrm{one}}`$, exact leading Weinberg ($`S^{(0)}`$) and subleading Cachazo–Strominger ($`S^{(1)}`$) soft graviton theorems, and exact cancellation of all unphysical holomorphic spinor poles $`\langle 1a \rangle = 0, \langle 2a \rangle = 0`$ on $`s_{12} = \sigma`$. Yet for every $`(c_5, c_6) \in \mathbb{C}^2`$, it fails massive-pole factorization via a non-vanishing overlapping double pole at $`(s_{12}=\sigma, s_{15}=\sigma)`$.
- **Theorem 2 (Model-Independent 5-Point & Direct 6-Point Full-Factorization Obstruction — Shift Closure $`S + \sigma_1 \subset S`$):**
  For any nonempty $`S`$, the overlapping four-point double residue satisfies

  ```math
  \operatorname{Res}_{t=\sigma_b}\operatorname{Res}_{s=\sigma_1} A_4^S(s,t,u) \neq 0 \iff \sigma_1 + \sigma_b \notin S.
  ```

  Whenever $`\sigma_1 + \sigma_b \notin S`$ (which holds for $`S = \{\sigma\}`$, every finite $`N`$-level product, and every non-shift-closed infinite spectrum), any meromorphic five-point extension $`\mathcal{M}_5`$—and independently any meromorphic six-point extension $`\mathcal{M}_6`$, using *only* the six-point massless 3-particle pole $`s_{123}=0`$ and massive 2-particle pole $`s_{12}=\sigma_1`$—exhibits **two equivalent physical obstructions**:
  1. **Physical-Region Resonance Blowup & Loss of $`L^2(S^2)`$ Partial-Wave Unitarity:** On the on-shell resonance $`s_{12} = \sigma_1`$ in the real physical $`2 \to 3`$ scattering process $`3 + 4 \to \Phi(12) + 5`$ for $`s_{34} > \sigma_1 + \sigma_b`$ (resp. physical $`2 \to 4`$ process $`4 + 5 \to \Phi(12) + 3 + 6`$ for $`s_{456} > \sigma_1 + \sigma_b`$), the crossed massive pole $`s_{15} = \sigma_b`$ (resp. $`s_{13} = \sigma_b`$) enters the interior of the real decay sphere $`\hat{n} \in S^2`$ at the real angle $`\cos\theta = 1 - \frac{2\sigma_b}{s_{34} - \sigma_1} \in (-1, 1)`$ (resp. $`1 - \frac{2\sigma_b}{s_{456} - \sigma_1} \in (-1, 1)`$), causing non-integrable divergence on $`S^2`$ and infinite $`L^2`$ resonance-production weight.
  2. **Picard–Lefschetz Unphysical Branch Cut at $`s_{34} = \sigma_1 + \sigma_b \notin S`$ (resp. $`s_{456} = \sigma_1 + \sigma_b \notin S`$):** Projecting $`\operatorname{Res}_{s_{12}=\sigma_1} \mathcal{M}_5`$ (resp. $`\mathcal{M}_6`$) onto individual massive spin-$`(J, M)`$ channels $`\sum_\alpha g_{J,\alpha}\mathcal{M}_4(\bar{\Phi}_{J,\alpha}^{(M)}; 3^+,4^+,5^+)`$ (resp. $`\mathcal{M}_5(\bar{\Phi}_{J,\alpha}^{(M)}; 3^+,4^+,5^+,6^-)`$) produces an unphysical logarithmic branch point at the non-spectrum point $`\sigma_1 + \sigma_b \notin S`$ via endpoint pinch at $`z = \mp 1`$. Demanding single-valuedness for all $`(J, M)`$ forces the overlapping double residue to vanish identically on the irreducible double-pole hypersurface, contradicting its strictly nonzero massless-factorization residue at $`s_{34} = 0`$ (resp. $`s_{123} = 0`$).
  Hence full higher-point factorization forces additive shift closure $`S + \sigma_1 \subset S`$ *without assuming finite spin at four points*.
- **Theorem 3 (Weierstrass Gamma-Shift Collapse & Quantitative Spin-2 Ghost Theorem):**
  For any nonempty locally finite $`S`$ with $`S + \sigma_1 \subset S`$ and $`\sum_{x\in S} x^{-3} < \infty`$, the minimal-generator set $`G = S \setminus (S + \sigma_1) = \{\sigma_1\} \cup G'`$ partitions $`S`$ into pairwise disjoint progressions $`g + \sigma_1 \mathbb{Z}_{\ge 0}`$. The exact Weierstrass–Gamma identity collapses the lowest massive residue to

  ```math
  \lim_{s\to \sigma_1} (\sigma_1 - s) A_4^S(s,t,u) = \frac{\kappa^2}{\sigma_1^2} \, W(z^2), \qquad W(z^2) \equiv \prod_{g \in G'} \left(1 + \frac{1 - z^2}{4\alpha_g(\alpha_g - 1)}\right), \qquad \alpha_g = \frac{g}{\sigma_1} > 1.
  ```

  Whenever $`G' \neq \emptyset`$, letting $`\alpha_* = \min_{g \in G'} \alpha_g > 1`$, the spin-2 Legendre partial-wave coefficient at $`s = \sigma_1`$ obeys the exact universal negative upper bound

  ```math
  c_2(S) = 5 \int_0^1 \left(\frac{3}{2} z^2 - \frac{1}{2}\right)\bigl(W(z^2) - W(1/3)\bigr)\,dz \le -\frac{1}{6\alpha_*(\alpha_* - 1)} < 0,
  ```

  proving the unavoidable existence of a massive spin-2 ghost at $`m^2 = \sigma_1`$. Therefore $`G' = \emptyset`$ and $`S = \sigma_1 \mathbb{Z}_{>0}`$.
- **Theorem 4 (Analysis of Non-Meromorphic Spin-Resummation Escape Hatches):**
  Dropping physical-pole meromorphy of $`\mathcal{M}_5`$ and attempting to construct $`\operatorname{Res}_{s_{12}=\sigma} \mathcal{M}_5`$ directly by summing meromorphic fixed-spin subamplitudes $`\mathcal{M}_4(\bar{\Phi}_J; 3^+,4^+,5^+)`$ also breaks down inside the real physical $`2 \to 3`$ scattering region:
  - Local derivative vertices carrying $`(p_5^\perp)^{\otimes J} \propto r_5^J Y_J(\hat{k}_5)`$ ($`r_5 = (\sigma - s_{34})/\sigma`$) yield $`\sum_{J \text{ even}} c_J r_5^J P_J(z_5)`$, whose Bernstein-ellipse convergence radius $`|r_5| < \rho = 3 + 2\sqrt{2}`$ is violated inside physical $`3 + 4 \to \Phi(12) + 5`$ scattering for $`s_{34} > (4 + 2\sqrt{2})\sigma \approx 6.8284\,\sigma`$ (and $`s_{34} < -(2 + 2\sqrt{2})\sigma \approx -4.8284\,\sigma`$ in $`3 + 5 \to \Phi(12) + 4`$).
  - Keeping $`P_J(z_5)`$ without $`r_5^J`$ introduces non-simple poles $`1/(\sigma - s_{34})^J`$ of unbounded order at $`s_{34} = \sigma`$ and produces an unphysical non-Mandelstam pole on $`s_{25} + s_{34} = \sigma`$ traversing physical $`2 \to 3`$ phase space.

---

## 1. Setup, Conventions, and Exact Four-Point Double-Residue Criterion

We work in 4D Minkowski signature $`(+,-,-,-)`$ with all external momenta $`p_i`$ outgoing ($`p_i^2 = 0`$, $`\sum_{i=1}^n p_i = 0`$) and Mandelstam invariants $`s_{ij} = (p_i + p_j)^2 = 2 p_i \cdot p_j`$, $`s_{ijk} = (p_i + p_j + p_k)^2`$. At four points, $`s = s_{12}`$, $`t = s_{23}`$, $`u = s_{13}`$ satisfy $`s + t + u = 0`$, and the superamplitude is

$$
\mathcal{M}_4^S(1,2,3,4) = \delta^{(16)}(Q)\, A_4^S(s,t,u), \qquad M_4^S(1^-, 2^-, 3^+, 4^+) = \langle 12\rangle^4 [34]^4 A_4^S(s,t,u),
$$

with $`A_4^S(s,t,u) = \frac{\kappa^2}{stu} B_4^S(s,t,u)`$ and

$$
B_4^S(s,t,u) = \prod_{x \in S} \frac{(x+s)(x+t)(x+u)}{(x-s)(x-t)(x-u)}.
$$

**Lemma 1.1 (Absolute Convergence and Exact Double-Residue Criterion).**
*Let $`S = \{\sigma_1 < \sigma_2 < \dots\} \subset (0,\infty)`$ be locally finite with $`\sum_{x\in S} x^{-3} < \infty`$. Then:*
1. *The infinite product $`B_4^S(s,t,u)`$ converges absolutely and uniformly on compact subsets of $`\mathbb{C}^2 \setminus \bigcup_{x\in S}\{s=x,\ t=x,\ u=x\}`$ to a meromorphic function with simple poles only on $`\{s, t, u\} \cap S \neq \emptyset`$.*
2. *For any $`\sigma_a, \sigma_b \in S`$, the overlapping double residue*

   ```math
   \mathcal{D}_S(\sigma_a, \sigma_b) \equiv \lim_{t \to \sigma_b} (\sigma_b - t) \lim_{s \to \sigma_a} (\sigma_a - s)\, A_4^S(s, t, -s-t)
   ```

   *is given by the absolutely convergent product*

   ```math
   \mathcal{D}_S(\sigma_a, \sigma_b) = \frac{-4\kappa^2}{\sigma_a + \sigma_b} \left(\prod_{x \in S \setminus \{\sigma_a\}} \frac{x + \sigma_a}{x - \sigma_a}\right) \left(\prod_{x \in S \setminus \{\sigma_b\}} \frac{x + \sigma_b}{x - \sigma_b}\right) \left(\prod_{x \in S} \frac{x - (\sigma_a + \sigma_b)}{x + (\sigma_a + \sigma_b)}\right),
   ```

   *and therefore satisfies the exact equivalence*

   ```math
   \mathcal{D}_S(\sigma_a, \sigma_b) \neq 0 \iff \sigma_a + \sigma_b \notin S.
   ```

*Proof.* On $`s+t+u=0`$, the elementary identity $`(x+s)(x+t)(x+u) - (x-s)(x-t)(x-u) = 2stu`$ gives

$$
\frac{(x+s)(x+t)(x+u)}{(x-s)(x-t)(x-u)} = 1 + \frac{2stu}{(x-s)(x-t)(x-u)} = 1 + O(x^{-3})
$$

uniformly on compact sets away from $`s, t, u \in S`$. Since $`\sum_{x \in S} x^{-3} < \infty`$, the product converges absolutely and vanishes if and only if one of its factors vanishes. Taking $`s \to \sigma_a`$, $`t \to \sigma_b`$ fixes $`u = -\sigma_a - \sigma_b < 0`$. Every factor $`x + \sigma_a > 0`$, $`x + \sigma_b > 0`$, $`x + \sigma_a + \sigma_b > 0`$ is strictly positive, and all denominator factors $`x - \sigma_a`$ ($`x \neq \sigma_a`$) and $`x - \sigma_b`$ ($`x \neq \sigma_b`$) are nonzero because elements of $`S`$ are distinct. The factor $`x + u = x - (\sigma_a + \sigma_b)`$ vanishes for some $`x \in S`$ if and only if $`\sigma_a + \sigma_b \in S`$. $`\square`$

For the one-level benchmark $`S = \{\sigma\}`$ ($`\kappa = 1`$), $`\mathcal{D}_{\{\sigma\}}(\sigma, \sigma) = \frac{2}{3\sigma} \neq 0`$, and the single-pole residue is

$$
\lim_{s\to \sigma} (\sigma - s)\, A_4^{\mathrm{one}}(s,t,u) = \frac{2}{(\sigma-t)(\sigma-u)} = \frac{8}{\sigma^2(9 - z^2)} = \frac{8}{\sigma^2} \sum_{J \in 2\mathbb{Z}_{\ge 0}} \frac{2J+1}{3}\, Q_J(3)\, P_J(z),
$$

where $`z = 1 + 2t/\sigma = \cos\theta_s \in [-1, 1]`$ and $`Q_J(3) > 0`$ are Legendre functions of the second kind. Thus $`A_4^{\mathrm{one}}`$ is fully positive-norm unitary at four points (Stage 1 of `verify_all.py`).

---

## 2. Theorem 1: Invisibility to the Collinear Master Equation & Exact Rational 5-Point One-Level Construction

### 2.1 All-Order Motivic / Single-Valued Universality at Massless Poles

Let $`\mathcal{M}_n^{\mathrm{VS}}`$ denote the $`n`$-point tree-level closed superstring superamplitude in 4D $`\mathcal{N}=8`$ supergravity. By the KLT / single-valued representation (`arXiv:2607.14230`, Sec. 5.3.1 & Appendix E), $`\mathcal{M}_n^{\mathrm{VS}} = (\mathbf{A}_n^{\mathrm{YM}})^T S_0\, \mathrm{sv}(F_n)\, \mathbf{A}_n^{\mathrm{YM}}`$, where the low-energy expansion of $`\mathrm{sv}(F_n)`$ has rational kinematic matrix coefficients multiplying single-valued multiple zeta values (which contain only odd Riemann zeta values $`\zeta_{2k+1}`$ at depth 1, and irreducible single-valued MZVs starting at weight 11 / $`\mathcal{O}(s^{12})`$).

Every tree-level massless factorization identity on a pole $`s_I = 0`$, every $`S_n`$ crossing identity, every $`\mathcal{N}=8`$ supersymmetry Ward identity, and the six-scalar parity projection hold identically at each order in $`s_{ij}`$ as algebraic identities among the formal motivic single-valued generators. Consequently, specializing the algebraically independent odd single-zeta generators via the $`\mathbb{Q}`$-algebra homomorphism

$$
\phi_S : \zeta_{2k+1} \longmapsto \sum_{\sigma_j \in S} \left(\frac{\sigma_1}{\sigma_j}\right)^{2k+1} \qquad (k \ge 1)
$$

(with higher-depth motivic generators mapped consistently, e.g., to $`0`$) maps $`A_4^{\mathrm{VS}}`$ identically to $`A_4^S`$ at low energy and produces formal all-order $`n`$-point low-energy series $`\mathcal{M}_n^{\mathrm{EFT}, S}`$ satisfying crossing, $`\mathcal{N}=8`$ SUSY, the six-scalar parity projection, and all massless factorization conditions at every multiplicity $`n \ge 4`$. Hence **no purely perturbative EFT constraint or massless-factorization relation (including the six-point collinear master equation) can obstruct $`A_4^{\mathrm{one}}`$ or any $`A_4^S`$**.

### 2.2 Explicit Exact Rational 5-Point MHV Amplitude for the One-Level Benchmark

Setting $`\sigma = \kappa = 1`$, the general five-point MHV superamplitude in 4D $`\mathcal{N}=8`$ supergravity (`arXiv:2607.14230`, Eq. (A.1)) is

$$
\mathcal{M}_5^{\mathrm{MHV}}(1,2,3,4,5) = -\frac{V_5(s) + \epsilon[1234]\, Q_5(s)}{\prod_{1 \le i < j \le 5} \langle ij\rangle}\, \delta^{(16)}(\widetilde{Q}),
$$

where $`Q_5(s)`$ is $`S_5`$-symmetric and $`V_5(s)`$ is $`S_5`$-antisymmetric in the five independent cyclic Mandelstam invariants $`(x_0, x_1, x_2, x_3, x_4) = (s_{12}, s_{23}, s_{34}, s_{45}, s_{15})`$, and $`\epsilon[1234] = \pm \mathrm{tr}_5(1234)`$ satisfies the exact Gram determinant identity on $`s_{15} = 0`$:

$$
\det(s_{ab})_{1 \le a,b \le 4}\big|_{s_{15}=0} = E_{15}(s)^2, \qquad E_{15}(s) \equiv s_{12} s_{24} - s_{13} s_{34},
$$

where $`E_{15}`$ transforms with the exact permutation sign under $`S_2(\{1,5\}) \times S_3(\{2,3,4\})`$ (in the convention $`s_{ij} = \langle ij\rangle [ij]`$ and $`\mathrm{tr}_5(1234) = \langle 12\rangle[23]\langle 34\rangle[41] - [12]\langle 23\rangle[34]\langle 41\rangle`$, holomorphic collinearity $`\langle 15\rangle = 0`$ gives $`\mathrm{tr}_5(1234) = -E_{15}(s)`$, so $`G_5 = V_5 - \mathrm{tr}_5 Q_5`$).

To extend $`B_4^{\mathrm{one}}(s,t,u) = 1 + \frac{2stu}{(1-s)(1-t)(1-u)}`$ with poles only on $`s_{ij} \in \{0, 1\}`$, we set

$$
Q_5(s) = 1 + \frac{N_Q(s)}{D_{10}(s)}, \qquad V_5(s) = \frac{N_V(s)}{D_{10}(s)}, \qquad D_{10}(s) = \prod_{1 \le i < j \le 5} (1 - s_{ij}).
$$

Massless factorization on $`s_{15} = 0`$ (which enforces all 10 massless poles by $`S_5`$ symmetry) reduces after multiplying by $`D_{10}|_{s_{15}=0}`$ to the polynomial equation

$$
\bigl(N_V(s) + E_{15}(s)\, N_Q(s)\bigr)\Big|_{s_{15}=0} = 2 E_{15}(s)\, s_{23} s_{24} s_{34} \prod_{a \in \{2,3,4\}} (1 - s_{1a})(1 - s_{a5}).
$$

This decouples cleanly by homogeneous degree $`r \in \{0, 1, \dots, 6\}`$, with $`\deg N_Q^{(3+r)} = 3+r`$ and $`\deg N_V^{(5+r)} = 5+r`$. Solving all 7 degrees exactly over $`\mathbb{Q}`$ (Stage 2 of `verify_all.py`) gives:

| Degree index $`r`$ | $`\deg N_Q`$ | $`\deg N_V`$ | $`\dim \mathrm{Sym}`$ | $`\dim \mathrm{Anti}`$ | Free params | Structural remarks |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 0 | 3 | 5 | 1 | 2 | 0 | Unique (`Q` coeff $`1/36`$; `V` coeffs $`1/10, 1/10`$) |
| 1 | 4 | 6 | 2 | 2 | 0 | Identically zero ($`N_Q^{(4)} = N_V^{(6)} = 0`$) |
| 2 | 5 | 7 | 2 | 3 | 0 | Unique |
| 3 | 6 | 8 | 5 | 4 | 0 | Unique ($`N_V^{(8)} = 0`$) |
| 4 | 7 | 9 | 4 | 8 | 0 | Unique |
| 5 | 8 | 10 | 8 | 8 | 1 ($`c_5`$) | Matches first free parameter in `2607.14230` Table 4 |
| 6 | 9 | 11 | 9 | 13 | 1 ($`c_6`$) | Particular solution has $`N_Q^{(9)} = 0`$ |

**Exact Verified Properties of $`\mathcal{M}_5^{\mathrm{1-level}}(c_5, c_6)`$ (Stages 2–3 of `verify_all.py`):**
1. **Exact $`S_5`$ crossing and all 10 massless poles:** Certified over exact `Fraction` for arbitrary rational $`(c_5, c_6)`$.
2. **Exact Weinberg $`S^{(0)}`$ and Cachazo–Strominger $`S^{(1)}`$ soft graviton theorems:** Under the exact momentum-conserving holomorphic soft shift $`\lambda_5 \to t \lambda_5`$, $`\tilde\lambda_1 \to \tilde\lambda_1 - t \frac{\langle 25\rangle}{\langle 21\rangle}\tilde\lambda_5`$, $`\tilde\lambda_2 \to \tilde\lambda_2 - t \frac{\langle 15\rangle}{\langle 12\rangle}\tilde\lambda_5`$, both the $`O(t^{-3})`$ leading soft pole $`S^{(0)} M_4^{\mathrm{one}}`$ and the $`O(t^{-2})`$ subleading soft pole $`S^{(1)} M_4^{\mathrm{one}}`$ hold *identically* and are independent of $`(c_5, c_6)`$ (as is $`S^{(2)}`$).
3. **Exact cancellation of spurious massless poles on $`s_{12} = 1`$:** As $`\langle 13\rangle \to 0`$ with $`[13] \neq 0`$ on $`s_{12} = 1`$, $`\operatorname{Res}_{s_{12}=1} \mathcal{M}_5^{\mathrm{1-level}}`$ remains finite (`3.852241e-04`).
4. **Failure of massive-pole factorization for all $`(c_5, c_6) \in \mathbb{C}^2`$:** Evaluating $`N_Q`$ on three rational points of the overlapping double-pole hypersurface $`\{s_{12}=1, s_{15}=1\}`$ yields a $`3 \times 3`$ exact `Fraction` matrix `[base, d5, d6]` with **strictly nonzero determinant**, proving that no choice of $`(c_5, c_6) \in \mathbb{C}^2`$ cancels the overlapping double pole at $`(s_{12}=1, s_{15}=1)`$.

---

## 3. Theorem 2: Model-Independent Higher-Point Full-Factorization Obstruction

We now prove that the failure exhibited by $`\mathcal{M}_5^{\mathrm{1-level}}`$ is **completely model-independent**: it is an unavoidable obstruction for *every* meromorphic five-point or six-point completion of any product amplitude $`A_4^S`$ that is not closed under $`+ \sigma_1`$.

### 3.1 Precise Hypotheses of Tree-Level Factorization

Let $`S = \{\sigma_1 < \sigma_2 < \dots\} \subset (0, \infty)`$ be locally finite with $`\sum_{x\in S} x^{-3} < \infty`$, and suppose $`A_4^S`$ extends to a family of tree-level superamplitudes $`\{\mathcal{M}_n\}`$ ($`n \ge 4`$) obeying:
- **(H1) Physical-Pole Meromorphy:** As a tree-level amplitude in a theory with discrete spectrum $`\{0\} \cup S`$, $`\mathcal{M}_5`$ (resp. $`\mathcal{M}_6`$) is meromorphic on the 4D complex kinematic manifold with poles located solely on the physical single-channel threshold hyperplanes $`s_I \in \{0\} \cup S`$, and at most simple poles in each single channel $`s_I`$.
- **(H2) Massless Factorization:** On every massless pole $`s_{ij} = 0`$ of $`\mathcal{M}_5`$ (resp. $`s_{ijk} = 0`$ of $`\mathcal{M}_6`$), $`\mathcal{M}_5`$ (resp. $`\mathcal{M}_6`$) factorizes onto the lower-point amplitudes $`\mathcal{M}_3 \times \mathcal{M}_4^S`$ (resp. $`\mathcal{M}_4^S \times \mathcal{M}_4^S`$).
- **(H3) Consistent Massive-Pole Factorization (Unbounded Spin & Arbitrary Degeneracy Allowed):** On the lowest massive pole $`s_{12} = \sigma_1`$, $`\mathcal{M}_5(1^-, 2^-, 3^+, 4^+, 5^+)`$ (resp. $`\mathcal{M}_6(1^-, 2^-, 3^+, 4^+, 5^+, 6^-)`$) factorizes over positive-norm massive $`\mathcal{N}=8`$ supermultiplets $`\{\Phi_{J,\alpha}\}`$ at mass $`m^2 = \sigma_1`$ ($`J \in 2\mathbb{Z}_{\ge 0}`$, arbitrary multiplicity $`\alpha`$):

  ```math
  \frac{1}{\langle 12\rangle^4} \operatorname{Res}_{s_{12}=\sigma_1} \mathcal{M}_n(1^-, 2^-, \mathbf{X}) = \sum_{J \in 2\mathbb{Z}_{\ge 0}} \sum_{M=-J}^J Y_{J,M}(\hat{n}) \sum_\alpha g_{J,\alpha} \, \mathcal{M}_{n-1}\!\left(\bar{\Phi}_{J,\alpha}^{(M)}; \mathbf{X}\right),
  ```

  where $`\hat{n} \in S^2`$ is the decay direction of $`p_1`$ in the rest frame of $`P_{12} = (\sqrt{\sigma_1}, \vec{0})`$, and either:
  - **(H3a — Tree-Level Meromorphy of Fixed-Spin Subamplitudes):** For each $`(J, M)`$, the spin-projected tree-level subamplitude $`A_{J,M}(\mathbf{X}) \equiv \sum_\alpha g_{J,\alpha} \mathcal{M}_{n-1}(\bar{\Phi}_{J,\alpha}^{(M)}; \mathbf{X})`$ is meromorphic on the $`(n-1)`$-point massive-massless kinematic space with poles only at physical channels $`s_K \in \{0\} \cup S`$ (in particular, single-valued / free of branch points at any non-spectrum point $`\sigma_1 + \sigma_b \notin S`$); **or**
  - **(H3b — Physical-Angle $`L^2(S^2)`$ Unitarity):** In the real physical resonance-production region $`3 + 4 \to \Phi(12) + 5`$ (for $`n=5`$) or $`4 + 5 \to \Phi(12) + 3 + 6`$ (for $`n=6`$), the on-shell production-and-decay residue is square-integrable on the physical decay sphere $`\hat{n} \in S^2`$ for generic energies $`s_{34} > \sigma_1`$ (resp. $`s_{456} > \sigma_1`$).

### 3.2 Proof at Five Points ($`n = 5`$)

Suppose there exists $`\sigma_b \in S`$ such that $`\sigma_1 + \sigma_b \notin S`$. Define the little-group-neutral function on $`s_{12} = \sigma_1`$:

$$
F_5(z, \phi; s_{34}, s_{45}) \equiv \frac{1}{\langle 12\rangle^4} \operatorname{Res}_{s_{12}=\sigma_1} \mathcal{M}_5(1^-, 2^-, 3^+, 4^+, 5^+).
$$

Work in the rest frame of $`P_{12} = p_1 + p_2 = (\sqrt{\sigma_1}, \vec{0})`$ with outgoing momenta $`p_1 = \frac{\sqrt{\sigma_1}}{2}(1, \hat{n})`$, $`p_2 = \frac{\sqrt{\sigma_1}}{2}(1, -\hat{n})`$, and align $`p_5`$ along $`+\hat{z}`$ with $`p_3, p_4`$ in the $`x`$-$`z`$ plane. Since $`(P_{12} + p_5)^2 = s_{34}`$, the energy of leg $`5`$ is $`E_5 = (s_{34} - \sigma_1)/(2\sqrt{\sigma_1})`$, so writing $`z = \hat{n} \cdot \hat{k}_5`$:

$$
s_{15} = 2 p_1 \cdot p_5 = \frac{s_{34} - \sigma_1}{2}(1 - z), \qquad s_{25} = \frac{s_{34} - \sigma_1}{2}(1 + z).
$$

Hence the crossed massive poles $`s_{15} = \sigma_b`$ and $`s_{25} = \sigma_b`$ lie at the $`\phi`$-independent locations

$$
z = z_*(s_{34}) \equiv 1 - \frac{2\sigma_b}{s_{34} - \sigma_1}, \qquad z = -z_*(s_{34}),
$$

respectively.

**Step 1 (Transverse Triple Residue from Massless Factorization).**
In the five independent Mandelstam coordinates $`(x_0, x_1, x_2, x_3, x_4) = (s_{12}, s_{23}, s_{34}, s_{45}, s_{15})`$, the three hyperplanes $`x_0 = \sigma_1`$, $`x_2 = 0`$, $`x_4 = \sigma_b`$ are coordinate hyperplanes and intersect transversely. By (H2) on $`s_{34} = 0`$,

$$
\operatorname{Res}_{s_{34}=0} \frac{\mathcal{M}_5(1^-, 2^-, 3^+, 4^+, 5^+)}{\langle 12\rangle^4} = \kappa \frac{[34]^6}{[P_{34}3]^2[P_{34}4]^2} [5 P_{34}]^4 \, A_4^S(s_{12}, s_{15}, s_{25}) = \kappa \frac{\sigma_1^4 [34]^2}{\langle 53\rangle^2 \langle 54\rangle^2} \, A_4^S(s_{12}, s_{15}, s_{25}).
$$

Taking the iterated residues at $`s_{12} = \sigma_1`$ and $`s_{15} = \sigma_b`$ and applying Lemma 1.1 yields

$$
\operatorname{Res}_{s_{15}=\sigma_b} \operatorname{Res}_{s_{34}=0} \operatorname{Res}_{s_{12}=\sigma_1} \frac{\mathcal{M}_5}{\langle 12\rangle^4} = \kappa \frac{\sigma_1^4 [34]^2}{\langle 53\rangle^2 \langle 54\rangle^2} \, \mathcal{D}_S(\sigma_1, \sigma_b) \neq 0,
$$

since $`\sigma_1 + \sigma_b \notin S`$.

**Step 2 (Endpoint Pinch & Picard–Lefschetz Monodromy at $`s_{34} = \sigma_1 + \sigma_b \notin S`$).**
Fix $`s_{45} \in \mathbb{C}`$ generically so that neither $`s_{45}`$ nor $`s_{35} = \sigma_1 - s_{34} - s_{45}`$ lies near $`\sigma_1 + \sigma_c`$ for any $`\sigma_c \in S`$ when $`s_{34}`$ is in a small neighborhood $`U`$ of $`\sigma_1 + \sigma_b`$. (Such $`s_{45}`$ exists because $`S`$ is countable and locally finite.) Moreover, on $`s_{12} = \sigma_1`$, all overlapping massless poles $`s_{1a} = 0, s_{2a} = 0`$ ($`a \in \{3,4,5\}`$) have zero residue because $`\operatorname{Res}_{s_{1a}=0} \mathcal{M}_5 = \mathcal{M}_3(1,a;P_{1a}) \mathcal{M}_4^S(-P_{1a},2,b,c)`$ has no pole at $`s_{12} = \sigma_1`$. Therefore, for $`s_{34} \in U`$, the *only* singularities of $`F_5(z, \phi; s_{34}, s_{45})`$ near $`z \in [-1, 1]`$ are the simple poles at $`z = z_*(s_{34}) \to -1`$ and $`z = -z_*(s_{34}) \to +1`$.

Notice that as $`s_{34}`$ moves from the physical decay triangle ($`0 < s_{34} < \sigma_1`$, where $`z_* > 1`$) around $`\sigma_1`$ to $`s_{34} = \sigma_1 + \sigma_b`$, the poles $`\pm z_*(s_{34})`$ remain strictly outside $`[-1, 1]`$ until they pinch the endpoints $`z = \mp 1`$ simultaneously at $`s_{34} = \sigma_1 + \sigma_b`$. For every spherical harmonic $`Y_{J,M}(\hat{n}) = c_{JM} (1 - z^2)^{|M|/2} P_J^{|M|}(z) e^{iM\phi}`$ ($`J \in 2\mathbb{Z}_{\ge 0}`$, $`|M| \le J`$), define the $`M`$-th azimuthal Fourier coefficient of the residue at $`z = z_*`$:

$$
R_M(s_{34}, s_{45}) \equiv \frac{1}{2\pi} \int_0^{2\pi} d\phi \, e^{-iM\phi} \operatorname{Res}_{z = z_*(s_{34})} F_5(z, \phi; s_{34}, s_{45}).
$$

Because $`F_5`$ is even under $`1 \leftrightarrow 2`$ ($`z \to -z, \phi \to \phi + \pi`$) and $`Y_{J,M}(-\hat{n}) = (-1)^J Y_{J,M}(\hat{n}) = +Y_{J,M}(\hat{n})`$ for even $`J`$, the residues at $`+z_*`$ and $`-z_*`$ add constructively:

$$
A_{J,M}(s_{34}, s_{45}) = \int_{S^2} \frac{d\Omega_{\hat{n}}}{4\pi} Y_{J,M}^*(\hat{n})\, F_5(\hat{n}) = -c_{JM}(1 - z_*^2)^{|M|/2} P_J^{|M|}(z_*)\, R_M(s_{34}, s_{45}) \log\!\left(\frac{\sigma_1 + \sigma_b - s_{34}}{\sigma_b}\right) + \text{holomorphic at } \sigma_1 + \sigma_b.
$$

(Here $`\frac{z_* - 1}{z_* + 1} = \frac{-\sigma_b}{s_{34} - (\sigma_1 + \sigma_b)}`$.) Under (H3a), $`A_{J,M}`$ is single-valued at the non-spectrum point $`s_{34} = \sigma_1 + \sigma_b \notin S`$, so its monodromy around $`\sigma_1 + \sigma_b`$ must vanish identically. Since $`(1-z_*^2)^{|M|/2} P_J^{|M|}(z_*) \not\equiv 0`$ on $`U`$, we obtain $`R_M(s_{34}, s_{45}) \equiv 0`$ on $`U`$ for every $`M \in \mathbb{Z}`$.

By completeness of $`\{e^{iM\phi}\}_{M\in\mathbb{Z}}`$ on $`S^1`$, the pointwise double residue $`\operatorname{Res}_{s_{15}=\sigma_b}\operatorname{Res}_{s_{12}=\sigma_1} \mathcal{M}_5`$ vanishes for all $`\phi \in [0, 2\pi]`$ and all $`(s_{34}, s_{45})`$ in an open set $`U \times V \subset \mathbb{C}^2`$. Under reflection $`\phi \to -\phi`$, all 10 Mandelstam invariants $`s_{ij}`$ remain unchanged while $`\mathrm{tr}_5(1234) \to -\mathrm{tr}_5(1234)`$ flips sign. Hence **both** single-valued meromorphic functions $`\operatorname{Res}_{s_{15}=\sigma_b}\operatorname{Res}_{s_{12}=\sigma_1} Q_5(s)`$ and $`\operatorname{Res}_{s_{15}=\sigma_b}\operatorname{Res}_{s_{12}=\sigma_1} V_5(s)`$ vanish on the determining set $`U \times V \times \{\cos\phi \in [-1,1]\} \subset \mathbb{C}^3`$ of the hyperplane $`\{x_0 = \sigma_1, x_4 = \sigma_b\} \cong \mathbb{C}^3`$. By the identity theorem for meromorphic functions on $`\mathbb{C}^3`$, both vanish identically everywhere on $`\{s_{12} = \sigma_1, s_{15} = \sigma_b\}`$—directly contradicting Step 1!

**Step 3 (Alternative Proof under (H3b) — Real Physical-Region Blowup).**
For real $`s_{34} > \sigma_1 + \sigma_b`$ and $`s_{45}, s_{35} < 0`$ ($`s_{34}+s_{45}+s_{35} = \sigma_1`$), the momenta $`(p_3, p_4)`$ are real incoming positive-energy null vectors and $`(p_1, p_2, p_5)`$ are real outgoing positive-energy null vectors (physical $`2 \to 3`$ resonance production $`3 + 4 \to \Phi(12) + 5`$), and $`z_* = 1 - \frac{2\sigma_b}{s_{34}-\sigma_1} \in (-1, 1)`$ lies on the real physical decay sphere $`S^2`$. Since $`\operatorname{Res}_{s_{15}=\sigma_b}\operatorname{Res}_{s_{12}=\sigma_1}\mathcal{M}_5 \not\equiv 0`$ by Step 1, its residue is generically nonzero on the real circle $`z = z_*`$ on $`S^2`$. Thus $`F_5`$ diverges as $`(z - z_*)^{-1}`$ on a codimension-1 circle of real physical angles (and as $`z^{-2}`$ at $`s_{34} = \sigma_1 + 2\sigma_b`$, where $`z_* = -z_* = 0`$), giving $`\int_{S^2} d\Omega_{\hat{n}} |F_5|^2 = +\infty`$ and violating (H3b).

On our explicit rational amplitude $`\mathcal{M}_5^{\mathrm{1-level}}`$, Stage 3 of `verify_all.py` directly certifies both Step 2 (Cauchy-deformed contour discontinuity at $`s_{34} = 2.20`$: `+0.8009451638i` vs Picard–Lefschetz `+0.8009451654i`, relative error $`1.96 \times 10^{-9}`$; contour homotopy error $`6.48 \times 10^{-13}`$; zero discontinuity below threshold at $`s_{34} = 1.5`$) and Step 3 (real $`2 \to 3`$ blowup at $`s_{34}=3`$ with $`1/z^2`$ ratio `100.040` and at $`s_{34}=2.5`$ with $`1/(z-z_*)`$ ratio `9.996`).

### 3.3 Direct Proof at Six Points ($`n = 6`$, Independent of $`\mathcal{M}_5`$)

To show directly that the obstruction operates at six points using **only** the massless 3-particle channel $`s_{123} = 0`$ (the very channel probed by the collinear master equation) and the massive 2-particle channel $`s_{12} = \sigma_1`$, consider the NMHV six-graviton component $`\mathcal{M}_6(1^-, 2^-, 3^+, 4^+, 5^+, 6^-)`$.

1. **Single-term massless 3-particle factorization on $`s_{123} = 0`$:** Because $`(1^-, 2^-, 3^+)`$ carries total $`\mathcal{N}=8`$ Grassmann degree 16, only the single internal helicity $`(P_{123}^+, -P_{123}^-)`$ contributes on $`s_{123} = 0`$:

   ```math
   \operatorname{Res}_{s_{123}=0} \frac{\mathcal{M}_6(1^-, 2^-, 3^+, 4^+, 5^+, 6^-)}{\langle 12\rangle^4} = [3|p_4+p_5|6\rangle^4 [45]^4 \, A_4^S(s_{45}, s_{46}, s_{56}) \, A_4^S(s_{12}, s_{13}, s_{23}).
   ```

   Crucially, the prefactor $`[3|p_4+p_5|6\rangle^4 [45]^4 A_4^S(s_{45}, s_{46}, s_{56})`$ is **100% independent of $`(p_1, p_2)`$**.
2. **Transversality and non-vanishing triple residue:** In the rest frame of $`P_{12} = (\sqrt{\sigma_1}, \vec{0})`$, writing $`u = 2\sqrt{\sigma_1} E_3 = s_{123} - s_{12}`$ and $`z_3 = \hat{n} \cdot \hat{k}_3`$, we have $`s_{123} = s_{456} = s_{12} + u`$ and $`s_{13} = \frac{u}{2}(1 - z_3)`$, $`s_{23} = \frac{u}{2}(1 + z_3)`$. The Jacobian determinant $`\det \frac{\partial(s_{12}, s_{123}, s_{13})}{\partial(s_{12}, u, z_3)} = -\frac{u}{2} = +\frac{\sigma_1}{2} \neq 0`$ at $`(s_{12}=\sigma_1, s_{123}=0, s_{13}=\sigma_b)`$ proves full-rank transversality in 4D kinematics (Stage 4 of `verify_all.py`). Hence the three residues commute, yielding a strictly nonzero triple residue whenever $`\sigma_1 + \sigma_b \notin S`$ (Stage 4: `9.792690e-01 > 0`).
3. **Irreducibility, Picard–Lefschetz pinch, and physical $`2 \to 4`$ blowup:** On $`s_{12} = \sigma_1`$, the pole $`s_{13} = \sigma_b`$ lies at $`z_3 = 1 - \frac{2\sigma_b}{s_{456} - \sigma_1}`$, which pinches $`z_3 = -1`$ at the non-spectrum threshold $`s_{456} = \sigma_1 + \sigma_b \notin S`$ and enters the interior of the physical decay sphere $`S^2`$ for all $`s_{456} > \sigma_1 + \sigma_b`$ in physical $`2 \to 4`$ scattering $`4 + 5 \to \Phi(12) + 3 + 6`$. (Stage 4 explicitly constructs real null positive-energy 4D momenta at $`s_{45} = 5\sigma_1`$, $`s_{12} = \sigma_1`$, $`s_{456} = 3\sigma_1`$ where $`s_{13} = s_{23} = \sigma_1`$ simultaneously at $`\cos\theta_{13} = 0`$.) The complex 4D double-pole locus $`\mathcal{V}_6 = \{s_{12}=\sigma_1, s_{13}=\sigma_b\} \subset \mathcal{K}_6^{(4D)}`$ is a smooth $`\mathbb{C}^*`$-bundle (parameterized by $`w = e^{i\phi}`$) over the irreducible rational base of 4-particle massive-massless kinematics $`(p_3,p_4,p_5,p_6)`$ with $`(p_3+p_4+p_5+p_6)^2 = \sigma_1`$, hence irreducible. Vanishing of the Picard–Lefschetz monodromy at $`s_{456} = \sigma_1 + \sigma_b \notin S`$ for all $`(J, M)`$ forces $`\operatorname{Res}_{s_{13}=\sigma_b}\operatorname{Res}_{s_{12}=\sigma_1} \mathcal{M}_6 \equiv 0`$ on $`\mathcal{V}_6`$, contradicting its nonzero residue at $`s_{123} = 0`$.

Therefore, **Theorem 2** forces additive shift closure:

$$
\forall\, \sigma_b \in S, \qquad \sigma_1 + \sigma_b \in S \qquad (\text{i.e., } S + \sigma_1 \subset S). \qquad \square
$$

---

## 4. Theorem 3: Weierstrass Gamma-Shift Collapse & Quantitative Spin-2 Ghost Theorem

Assume $`S \neq \emptyset`$ is locally finite, satisfies $`\sum_{x\in S} x^{-3} < \infty`$, and satisfies the shift-closure condition $`S + \sigma_1 \subset S`$ forced by Theorem 2.

Define the minimal-generator set $`G \equiv S \setminus (S + \sigma_1)`$. Clearly $`\sigma_1 = \min S \in G`$, so write $`G = \{\sigma_1\} \cup G'`$ with every $`g \in G'`$ satisfying $`\alpha_g \equiv g/\sigma_1 > 1`$. Since $`S`$ is locally finite, if $`G' \neq \emptyset`$ then $`\alpha_* \equiv \min_{g \in G'} \alpha_g > 1`$ is attained.

**Lemma 4.1 (Disjoint Coset Partition & Convergence).**
*Every $`x \in S`$ decomposes uniquely as $`x = g + n\sigma_1`$ with $`g \in G`$ and $`n \in \mathbb{Z}_{\ge 0}`$, so $`S = \bigsqcup_{g \in G} (g + \sigma_1 \mathbb{Z}_{\ge 0})`$. Moreover, $`\sum_{g \in G'} \frac{1}{\alpha_g(\alpha_g - 1)} < \infty`$.*

*Proof.* For any $`x \in S`$, repeatedly subtracting $`\sigma_1`$ while remaining in $`S`$ terminates in finitely many steps (since $`S \subset [\sigma_1, \infty)`$) at some $`g \in S \setminus (S + \sigma_1) = G`$. If $`g_1 + n_1 \sigma_1 = g_2 + n_2 \sigma_1`$ with $`n_1 > n_2`$, then $`g_2 = g_1 + (n_1 - n_2)\sigma_1 \in S + \sigma_1`$, contradicting $`g_2 \in G`$; hence $`n_1 = n_2`$ and $`g_1 = g_2`$. For convergence, each progression satisfies $`\sum_{n=0}^\infty (\alpha_g + n)^{-3} > \int_0^\infty (\alpha_g + y)^{-3} dy = \frac{1}{2\alpha_g^2}`$, while $`\frac{1}{\alpha_g(\alpha_g - 1)} \le \frac{\alpha_*}{\alpha_* - 1} \frac{1}{\alpha_g^2}`$. Summing over disjoint progressions yields

$$
\sum_{g \in G'} \frac{1}{\alpha_g(\alpha_g - 1)} \le \frac{2\alpha_*}{\alpha_* - 1} \sigma_1^3 \sum_{x \in S} x^{-3} < \infty. \qquad \square
$$

**Proof of Theorem 3 (Exact Gamma Collapse and Spin-2 Ghost Bound).**
Set $`\hat{s} = s/\sigma_1`$, $`\hat{t} = t/\sigma_1`$, $`\hat{u} = u/\sigma_1`$ ($`\hat{s} + \hat{t} + \hat{u} = 0`$). By Weierstrass's infinite product for $`\Gamma(z)`$ (all exponential factors $`e^{2\gamma(\hat{s}+\hat{t}+\hat{u})}`$ and $`e^{-2(\hat{s}+\hat{t}+\hat{u})/n}`$ cancel identically on $`\hat{s}+\hat{t}+\hat{u}=0`$), each progression $`g + \sigma_1 \mathbb{Z}_{\ge 0}`$ evaluates exactly to

$$
\prod_{n=0}^\infty \frac{(\alpha_g + n + \hat{s})(\alpha_g + n + \hat{t})(\alpha_g + n + \hat{u})}{(\alpha_g + n - \hat{s})(\alpha_g + n - \hat{t})(\alpha_g + n - \hat{u})} = \frac{\Gamma(\alpha_g - \hat{s})\Gamma(\alpha_g - \hat{t})\Gamma(\alpha_g - \hat{u})}{\Gamma(\alpha_g + \hat{s})\Gamma(\alpha_g + \hat{t})\Gamma(\alpha_g + \hat{u})}.
$$

Taking $`\lim_{s\to \sigma_1} (\sigma_1 - s) A_4^S(s,t,u)`$ with $`\hat{s} = 1`$, $`\hat{t} = -\frac{1}{2}(1-z)`$, $`\hat{u} = -\frac{1}{2}(1+z)`$:
- The principal progression $`g = \sigma_1`$ ($`\alpha_g = 1`$) gives $`\lim_{\hat{s}\to 1}(1-\hat{s})\frac{\kappa^2}{\sigma_1^2 \hat{s}\hat{t}\hat{u}} \frac{\Gamma(1-\hat{s})\Gamma(1-\hat{t})\Gamma(1-\hat{u})}{\Gamma(1+\hat{s})\Gamma(1+\hat{t})\Gamma(1+\hat{u})} = +\frac{\kappa^2}{\sigma_1^2}`$ (pure spin-0 constant!).
- Every extra generator $`g \in G'`$ ($`\alpha_g > 1`$) collapses via $`\Gamma(w+1) = w\Gamma(w)`$ to

  ```math
  w_g(z^2) \equiv \frac{\Gamma(\alpha_g - 1)\Gamma(\alpha_g - \hat{t})\Gamma(\alpha_g + 1 + \hat{t})}{\Gamma(\alpha_g + 1)\Gamma(\alpha_g + \hat{t})\Gamma(\alpha_g - 1 - \hat{t})} = \frac{(\alpha_g + \hat{t})(\alpha_g - 1 - \hat{t})}{\alpha_g(\alpha_g - 1)} = 1 + \frac{1 - z^2}{4\alpha_g(\alpha_g - 1)}.
  ```

By Lemma 4.1, $`W(z^2) \equiv \prod_{g \in G'} w_g(z^2)`$ converges uniformly on $`z \in [-1, 1]`$.

Now suppose $`G' \neq \emptyset`$, and factor out the minimal extra generator $`g_*`$ ($`\alpha_* = g_*/\sigma_1 > 1`$):

$$
W(z^2) = w_*(z^2) \, W_{\mathrm{rest}}(z^2), \qquad w_*(z^2) = 1 + \frac{1 - z^2}{4\alpha_*(\alpha_* - 1)}, \qquad W_{\mathrm{rest}}(z^2) = \prod_{g \in G'\setminus\{g_*\}} w_g(z^2).
$$

On $`z \in [0, 1]`$, both $`w_*(z^2)`$ and $`W_{\mathrm{rest}}(z^2)`$ are $`\ge 1`$ and non-increasing in $`z^2`$. Therefore:
- On $`z^2 \in [0, 1/3]`$: $`W(z^2) - W(1/3) \ge W_{\mathrm{rest}}(1/3)\bigl(w_*(z^2) - w_*(1/3)\bigr) \ge w_*(z^2) - w_*(1/3) \ge 0`$, while $`P_2(z) = \frac{3}{2}z^2 - \frac{1}{2} \le 0`$.
- On $`z^2 \in [1/3, 1]`$: $`W(z^2) - W(1/3) \le W_{\mathrm{rest}}(1/3)\bigl(w_*(z^2) - w_*(1/3)\bigr) \le w_*(z^2) - w_*(1/3) \le 0`$, while $`P_2(z) = \frac{3}{2}z^2 - \frac{1}{2} \ge 0`$.

In both intervals, $`P_2(z)\bigl(W(z^2) - W(1/3)\bigr) \le P_2(z)\bigl(w_*(z^2) - w_*(1/3)\bigr) \le 0`$ pointwise! Using $`\int_0^1 P_2(z)\,dz = 0`$ and $`1 - z^2 = \frac{2}{3}P_0(z) - \frac{2}{3}P_2(z)`$, the normalized spin-2 partial-wave coefficient at $`s = \sigma_1`$ obeys

$$
c_2(S) \equiv \frac{5}{2} \int_{-1}^1 P_2(z)\, W(z^2)\,dz = 5 \int_0^1 P_2(z)\bigl(W(z^2) - W(1/3)\bigr)\,dz \le 5 \int_0^1 P_2(z)\, w_*(z^2)\,dz = -\frac{1}{6\alpha_*(\alpha_* - 1)} < 0.
$$

This proves an unavoidable negative-norm spin-2 ghost at $`m^2 = \sigma_1`$ (verified over exact `Fraction` for polynomial offset sets and numerically for infinite $`G' = \{k\sqrt{2}\}`$ in Stage 5 of `verify_all.py`). Hence $`G' = \emptyset`$, forcing $`S = \sigma_1 \mathbb{Z}_{>0}`$, i.e. $`A_4^S = A_4^{\mathrm{VS}}`$. $`\square`$

---

## 5. Theorem 4: Analysis of Non-Meromorphic Spin-Resummation Escape Hatches

Finally, we check what happens if one drops hypothesis (H1) (physical-pole meromorphy of $`\mathcal{M}_5`$) and attempts to define $`\operatorname{Res}_{s_{12}=\sigma} \mathcal{M}_5`$ for $`A_4^{\mathrm{one}}`$ directly as an infinite sum of meromorphic fixed-spin subamplitudes $`\mathcal{M}_4(\bar{\Phi}_J; 3^+, 4^+, 5^+)`$ whose $`s_{34} = 0`$ residue reproduces $`\sum_{J \in 2\mathbb{Z}_{\ge 0}} c_J P_J(z_5) = \frac{1}{9 - z_5^2}`$ (with $`c_J = \frac{2J+1}{3} Q_J(3)`$):

1. **Local derivative vertices (polynomial in $`p_5^\perp`$):** In the rest frame of $`P_{12}`$, $`|p_5^\perp| = E_5 = \frac{\sigma - s_{34}}{2\sqrt{\sigma}}`$, so contracting a spin-$`J`$ tensor locally with $`(p_5^\perp)^{\otimes J}`$ without introducing unphysical poles of order $`J`$ at $`s_{34} = \sigma`$ multiplies $`P_J(z_5)`$ by $`r_5^J`$, where $`r_5 \equiv (\sigma - s_{34})/\sigma`$. By the Bernstein-ellipse asymptotics of $`Q_J(3)`$ (verified to $`J=50`$ in Stage 6 of `verify_all.py`),

   ```math
   c_J \sim \mathrm{const}\cdot \sqrt{J}\, \rho^{-J}, \qquad \rho = 3 + 2\sqrt{2} \approx 5.82842712.
   ```

   Consequently, $`\sum_{J \in 2\mathbb{Z}_{\ge 0}} c_J r_5^J P_J(z_5)`$ converges only for $`|r_5| < \rho`$ and diverges exponentially (hitting a square-root branch singularity at $`z_5 = \pm 1`$) right inside the **real physical $`2 \to 3`$ scattering region** $`3 + 4 \to \Phi(12) + 5`$ for $`s_{34} > (4 + 2\sqrt{2})\sigma \approx 6.8284\,\sigma`$ (and inside physical $`3 + 5 \to \Phi(12) + 4`$ for $`s_{34} < -(2 + 2\sqrt{2})\sigma \approx -4.8284\,\sigma`$).
2. **Non-local fixed-$`z_5`$ vertices (omitting $`r_5^J`$):** Keeping $`P_J(z_5) = P_J\bigl((s_{25}-s_{15})/(\sigma-s_{34})\bigr)`$ introduces non-simple poles $`1/(\sigma - s_{34})^J`$ of arbitrarily high order $`J`$ at $`s_{34} = \sigma`$, and its resummed pole $`z_5 = 3`$ lies on the non-Mandelstam hyperplane $`s_{25} + s_{34} = \sigma`$, which passes directly through physical $`2 \to 3`$ kinematics away from all physical thresholds $`s_{ij} \in \{0, \sigma\}`$ (Stage 6).
3. **Scope remark:** Introducing super-exponential entire damping factors (such as $`e^{-\lambda_J s_{34}^2}`$) in each spin-$`J`$ subamplitude would violate tree-level meromorphy and polynomial/Regge boundedness by creating essential singularities at infinity and non-meromorphic boundaries in the summed amplitude. Within the class of meromorphic tree-level amplitudes with physical poles in $`\{0\} \cup S`$ (and consistent positive-norm massive factorization), the obstruction in Theorems 2–3 is complete.

---

## 6. Verified Sources Used

All references below were opened and checked directly:
1. Y.-t. Huang, S.-L. Wan, Z.-H. Wang, and S.-Y. Zhou, *Infrared Consistency and the Uniqueness of String Amplitudes*, `arXiv:2610.02124` (Oct 2026) — six-scalar parity master equation, exponential ansatz (Eq. 97), one-level IST (Eq. 105), finite-spin uniqueness (Sec. 4.5), and open higher-point problem (Sec. 5).
2. J. Berman, S. Caron-Huot, A. V. Chandra, H. Elvang, A. Herderschee, L. L. Lin, and R. Morales, *Gravitational Effective Theories with Maximal Supersymmetry and a Peculiar Parity*, `arXiv:2607.14230` (Nov 2026) — 5-point MHV ansatz & Table 4 (Appendix A), IST & $`N`$-level generalized spin towers (Sec. 5.3), closed-string KLT & single-valued expansion (Appendix E).
3. N. Arkani-Hamed, T.-C. Huang, and Y.-t. Huang, *Scattering Amplitudes For All Masses and Spins*, `arXiv:1709.04891` (Sep 2017) — massive higher-spin Compton scattering & the infinite-spin loophole (Sec. 5.2–5.3).
4. F. Calisto and C. Cheung, *An Ultraviolet Finite Theory of Scalars*, `arXiv:2606.26450` (Jun 2026) — non-gravitational scalar IST model and nonlocal quartic interactions.
5. N. Arkani-Hamed, C. Cheung, C. Figueiredo, and G. N. Remmen, *Multiparticle Factorization and the Rigidity of String Theory*, `arXiv:2312.07652` (Dec 2023) — higher-point factorization constraints.
6. I. Basile, G. N. Remmen, and G. Staudt, *Higher-Spin and Higher-Point Constraints on Stringy Amplitudes*, `arXiv:2603.04485` (Mar 2026) — degeneracy-independent multipositivity constraints.
7. L.-Y. Chiang, Y.-t. Huang, and H.-C. Weng, *Cornering the Heterotic String: Higher-Point Consistency of Gauge Theory and Gravity*, `arXiv:2610.12318` (Oct 2026) — heterotic/IST unitarity analysis.
