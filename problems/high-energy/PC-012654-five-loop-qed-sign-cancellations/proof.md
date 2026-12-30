# PC-12654 · Subgraph-specific subtraction shifts and a conditional three-loop cancellation minimum

**Partial result.** The multiloop subtraction constants require subgraph labels. Formula (14) is a numerical hypothesis and the old Theorem 3 and unconditional off-shell bound are withdrawn. The general sign problem is unresolved.

I distinguish changed subgraph operations, give all three reference amplitudes with their source, and replace the grid minimum by a global candidate calculation for the surrogate.

## 1. Problem Formulation and Exact Definitions

In perturbative quantum electrodynamics, the universal mass-independent five-loop coefficient $A_1^{(10)}$ of the electron anomalous magnetic moment $a_e = (g - 2)/2 = \sum_{n=1}^\infty A_1^{(2n)}(\alpha/\pi)^n + \cdots$ receives contributions from 5,536 undirected five-loop vertex graphs (3,213 without lepton loops in Set V, and 2,323 with lepton loops in Sets I–IV and VI), partitioned into 95 gauge-invariant classes (`arXiv:2404.00649`, Table 8).

In Volkov's point-by-point subtraction method (`arXiv:1705.05800`, `arXiv:1807.05281`, `arXiv:1909.08015`, `arXiv:2308.11560`, `arXiv:2404.00649`), all ultraviolet (UV) and infrared (IR) subdivergences are subtracted in Feynman-parameter space prior to integration using a modified BPHZ forest operator $\mathcal{R}_G^{\mathrm{new}}$ in Feynman gauge ($\xi = 1$). Every individual graph $G$ is thereby assigned a finite numerical value $a_G$.

### 1.1 Volkov's Subtraction Operators (Eqs. (6)–(7) of `arXiv:2404.00649`)

For any proper UV-divergent subgraph $g \subsetneq G$, Volkov distinguishes two classes of subgraphs (`arXiv:2308.11560`, Sec. II; `arXiv:2404.00649`, Sec. II):

1. **Infrared-divergent vertex subgraphs** $g \in \mathrm{infragr}[G]$ (subgraphs containing the external photon vertex that remain connected to the rest of $G$ only by two lepton lines): these receive the standard on-shell Dirac-form-factor subtraction $L_g$, extracting $F_1(0)\gamma_\mu$ (carrying an explicit IR divergence in Feynman gauge that cancels the IR divergence of the outer loop in which $g$ is embedded).
2. **Non-infrared UV-divergent subgraphs** (all lepton self-energy subgraphs $\Sigma$ and all internal vertex subgraphs $\Gamma \notin \mathrm{infragr}[G]$): these receive the **IR-finite** linear subtraction operator $U$ defined by eqs. (6)–(7) of `arXiv:2404.00649`. Writing
   $$\Gamma_\mu(p, 0) = a(p^2)\gamma_\mu + b(p^2)p_\mu + c(p^2)\slashed{p}p_\mu + d(p^2)(\slashed{p}\gamma_\mu - \gamma_\mu\slashed{p}), \qquad \Sigma(p) = r(p^2) + s(p^2)\slashed{p},$$
   Volkov defines, for an arbitrary real subtraction point $M^2$,
   $$(U\Gamma)_\mu(p, q) = a(M^2)\gamma_\mu, \qquad (U\Sigma)(p) = r(m^2) + m\,s(m^2) + s(M^2)(\slashed{p} - m). \tag{1}$$

Whenever $\Gamma_\mu(p, 0) = -e\,\partial\Sigma(p)/\partial p^\mu$, one has $a(p^2) = -e\,s(p^2)$ and therefore $(U\Gamma)_\mu(p, 0) = -e\,\partial(U\Sigma)(p)/\partial p^\mu$ for **every** $M^2$. By Volkov's combinatorial equivalence theorem (`arXiv:2308.11560`), all terms involving $U$ cancel identically when summed over each on-shell equivalence subset (and over each gauge-invariant class), so the sum reproduces standard on-shell QED renormalization independently of $M^2$.

- In `arXiv:1807.05281` (2–4 loops) and `arXiv:1909.08015` (5-loop Set V), Volkov used $M^2 = +m^2$.
- In `arXiv:2202.03642` and `arXiv:2404.00649`, Volkov shifted the intermediate subtraction point to $M^2 = -m^2$, observing that this reduced the five-loop Set V oscillations by $\approx 1.5\times$ ($\sum|a_i| = 17{,}490.5 \to 11{,}872.6$, ratio $1.473\times$; $\sum\int|I_i|dz = 24{,}986.9 \to 16{,}646.1$, ratio $1.501\times$), while large alternating-sign cancellations persist ($\sum|a_i| = 11{,}872.6$ vs. $+6.857$, a $1{,}731\times$ cancellation).

---

## 2. Theorem 1 (Proved): Exact One-Loop $R_\xi$ Spectral Structure and Unsubtracted On-Shell IR Logarithms

Work in units of $\alpha/\pi$ with electron mass $m = 1$, $z \equiv p^2$, $\delta \equiv 1 - z$, in general covariant $R_\xi$ gauge with photon propagator $D_{\mu\nu}(k; \xi) = \frac{-i}{k^2}\bigl[g_{\mu\nu} + (\xi - 1)\frac{k_\mu k_\nu}{k^2}\bigr]$ ($\xi = 1$ Feynman, $\xi = 0$ Landau, $\xi = 3$ Yennie). Write the bare one-loop self-energy in the Volkov basis as $\Sigma_1(p; \xi) = R_1(z; \xi) + s_1(z; \xi)(\slashed{p} - 1)$ with $R_1(z;\xi) \equiv r_1(z;\xi) + s_1(z;\xi)$.

**Theorem 1 (Exact Volkov-Subtracted One-Loop Self-Energy, $\Delta_s(-1;\xi) = \xi/2$, and IR–UV Duality).**
*For every covariant gauge parameter $\xi \in \mathbb{R}$ and every real subtraction point $\rho = M^2/m^2 \le 1$, the Volkov-subtracted one-loop self-energy $\Sigma_{\mathrm{sub}}(p; M^2, \xi) \equiv (1 - U)\Sigma_1(p; \xi) = R_{\mathrm{sub}}(z; \xi) + S_{\mathrm{sub}}(z; M^2, \xi)(\slashed{p} - 1)$ (in the convention where the single-insertion dressed propagator is $S^{(1)}(p) = S_0(p)\Sigma_{\mathrm{sub}}(p)S_0(p)$ with $S_0(p) = (\slashed{p}+1)/(z-1)$) has the exact analytic form for $z \in \mathbb{C}\setminus[1,\infty)$:*
$$R_{\mathrm{sub}}(z; \xi) = \frac{z - 1}{4z^2}\Big[\xi\big(z + \ln(1 - z)\big) - 3z\ln(1 - z)\Big], \qquad S_{\mathrm{sub}}(z; M^2, \xi) = \frac{\xi(z - 1)}{4z^2}\Big[z + (z + 1)\ln(1 - z)\Big] - \Delta_s(\rho; \xi), \tag{2}$$
*where the exact one-loop subtraction-point shift function $\Delta_s(\rho; \xi) \equiv s_1(\rho m^2; \xi) - s_1(m^2; \xi)$ is*
$$\Delta_s(\rho; \xi) = \frac{\xi(\rho - 1)}{4\rho^2}\Big[\rho + (\rho + 1)\ln(1 - \rho)\Big], \tag{3}$$
*obeying $S_{\mathrm{sub}}(z; M^2, 0) \equiv 0$, $\Delta_s(\rho; 0) \equiv 0$, and the exact values*
$$\Delta_s(1; \xi) = 0, \qquad \Delta_s(0; \xi) = \frac{3\xi}{8}, \qquad \Delta_s(-1; \xi) = \frac{\xi}{2}, \qquad \Delta_s(\rho; \xi) \underset{\rho\to -\infty}{=} \frac{\xi}{4}\ln(-\rho) + \frac{\xi}{4} + O(\rho^{-1}). \tag{4}$$
*Consequently, the dressed propagator decomposes identically as*
$$S^{(1)}(p) = W_\Sigma(z; M^2, \xi)\,S_0(p) + \frac{R_{\mathrm{sub}}(z; \xi)}{z - 1}, \qquad W_\Sigma(z; M^2, \xi) \equiv \frac{2R_{\mathrm{sub}}(z; \xi)}{z - 1} + S_{\mathrm{sub}}(z; M^2, \xi), \tag{5}$$
*whose on-shell ($\delta = 1 - z \to 0^+$) and ultraviolet ($z \to -\infty$) asymptotics are:*
$$W_\Sigma(1 - \delta; M^2, \xi) = \frac{3 - \xi}{2}\ln\frac{1}{\delta} + \frac{\xi}{2} - \Delta_s(\rho; \xi) + O(\delta\ln\delta), \qquad W_\Sigma(z; M^2, \xi) \underset{z\to -\infty}{=} \frac{\xi}{4}\ln(-z) + \frac{\xi}{4} - \Delta_s(\rho; \xi) + O\!\left(\frac{\ln(-z)}{z}\right). \tag{6}$$
*By the exact differential Ward–Takahashi identity $(1-U)\Gamma_{1\mu}(p,0) = -e\,\partial[(1-U)\Sigma_1(p)]/\partial p^\mu$, the corresponding Volkov-subtracted one-loop non-infrared vertex carries the exact opposite on-shell coefficient $W_\Gamma(1-\delta; M^2, \xi) = -W_\Sigma(1-\delta; M^2, \xi)$. Moreover, the on-shell IR logarithm coefficient $c_{\mathrm{IR}}(\xi) = \frac{3-\xi}{2}$ and the UV wave-function logarithm coefficient $c_{\mathrm{UV}}(\xi) = \frac{\xi}{4}$ satisfy the $\xi$-invariant sum rule*
$$c_{\mathrm{IR}}(\xi) + 2\,c_{\mathrm{UV}}(\xi) = \frac{3}{2} \qquad \forall \xi \in \mathbb{R}. \tag{7}$$

**Proof.**
In dimensional regularization ($d = 4 - 2\varepsilon$), Feynman parameterization yields the Källén–Lehmann spectral densities along the cut $z = s + i0$ ($s > 1$): $\rho_R(s; \xi) = (3s - \xi)/(4s^2)$ and $\rho_S(s; \xi) = -\xi(s+1)/(4s^2)$. The longitudinal $\partial_\xi$ derivative follows identically from the algebraic Ward identity $\slashed{k}S_0(p+k)\slashed{k} = \slashed{k} - (\slashed{p}-1) + (\slashed{p}-1)S_0(p+k)(\slashed{p}-1)$: the Feynman-parameter integral $J(p) = \int \frac{d^4k}{i\pi^2}\frac{\slashed{p}+\slashed{k}+1}{(k^2-\lambda^2)^2((p+k)^2-1)}$ has IR pole $\frac{\slashed{p}+1}{z-1}\ln\lambda^{-2}$ canceling $-(\slashed{p}-1)\ln\lambda^{-2}$ and finite parts $J_c^{\mathrm{fin}}(z) = \frac{(z+1)\ln(1-z)}{z(z-1)}$, $J_p^{\mathrm{fin}}(z) = \frac{z^2\ln(1-z)-z^2+z+\ln(1-z)}{z^2(z-1)}$; multiplying by $\frac{1}{4}(\slashed{p}-1)(\cdots)(\slashed{p}-1)$ reproduces $\partial_\xi R_{\mathrm{sub}}$ and $\partial_\xi S_{\mathrm{sub}}$ identically (verified symbolically in Suite 1 of `verify_all.py`). Evaluating the once-subtracted dispersion integrals $I_1(z) = -\frac{\ln(1-z)}{z}$ and $I_2(z) = \frac{-\ln(1-z)-z}{z^2}$ yields (2)–(3). At $\rho = -1$, $(\rho+1)\ln(1-\rho) = 0$, giving the exact rational value $\Delta_s(-1; \xi) = +\xi/2$. Using $(\slashed{p}+1)(\slashed{p}-1) = z-1$ and $(\slashed{p}+1)^2 = 2(\slashed{p}+1) + (z-1)$ yields (5), and expanding as $\delta \to 0^+$ and $z \to -\infty$ establishes (6)–(7). $\square$

In Feynman gauge ($\xi = 1$), shifting $M^2 = +m^2 \to -m^2$ cancels the threshold constant $+\frac{1}{2}$ in $W_\Sigma(\delta; +m^2) = \ln(1/\delta) + \frac{1}{2}$ identically to $W_\Sigma(\delta; -m^2) = \ln(1/\delta) + 0$, while leaving the $\ln(1/\delta)$ IR logarithm untouched.

---

## 3. Theorem 2 (Proved): Exact Two-Loop $R_\xi$ Benchmarks and Soft-$\delta$ Pure-SE-Chain Induction

### 3.1 Exact Two-Loop Amplitudes in Classes $(1,1,0)$ and $(2,0,0)$

**Theorem 2 (Exact Two-Loop $R_\xi$ Amplitudes and Pure 1-Loop SE-Chain Soft-$\delta$ Asymptotics).**
1. *(Exact 2-loop Class $(1,1,0)$)* For 2-loop Graph 2 (`2; 1-5, 3-4`, single Volkov-subtracted self-energy on one leg, multiplicity 2) with internal self-energy gauge parameter $\xi$ and arbitrary $M^2 \le m^2$,
   $$a_2^{(2)}(\xi; M^2) = \frac{3}{8} - \frac{3 - \xi}{2}\left(\frac{5}{12} + \frac{\pi^2}{18}\right) - \Delta_s\!\left(\frac{M^2}{m^2}; \xi\right). \tag{8}$$
   In Feynman gauge ($\xi = 1$) at $M^2 = +m^2$,
   $$a_2^{(2)}(1; +m^2) = -\frac{1}{24} - \frac{\pi^2}{18} = -0.589978022283, \qquad a_1^{(2)}(1; +m^2) = -\frac{55}{24} + \frac{\pi^2}{18} + \frac{\pi^2}{3}\ln 2 - \frac{1}{2}\zeta(3) = -0.064020941345, \tag{9}$$
   where the $\mp\frac{\pi^2}{18}$ IR-double-logarithm terms have opposite signs and cancel identically in the Class $(1,1,0)$ sum $a_1^{(2)} + a_2^{(2)} = -\frac{7}{3} + \frac{\pi^2}{3}\ln 2 - \frac{1}{2}\zeta(3) = -0.6539989636$. *(Note: even at 2 loops, while the $+\frac{\pi^2}{18} = +0.5483$ IR piece of Graph 1 ($\mathrm{cr}=1$) has the sign $+(-1)^{\mathrm{cr}-1} = +1$ opposite to Graph 2, its non-IR constant $-0.6123$ outweighs $+\frac{\pi^2}{18}$, making the total amplitude $a_1^{(2)}(+m^2) = -0.0640 < 0$ violate $-(-1)^{\mathrm{cr}}$!)*
2. *(Exact 2-loop Class $(2,0,0)$ in general $R_\xi$ gauge)* In the $M^2$-independent Class $(2,0,0) = \{\text{Graph 4 (planar ladder, }n_{vI}=1\text{)}, \text{Graph 3 (crossed ladder, }n_{vI}=0\text{)}\}$, where no $U$-operator appears, the on-shell-subtracted planar ladder $a_4^{(2)}(\xi)$ is individually IR-finite for every $\xi$ and equals the exact quadratic polynomial
   $$a_4^{(2)}(\xi) = \left(\frac{11}{48} + \frac{\pi^2}{18}\right) - \left(\frac{1}{3} + \frac{\pi^2}{36}\right)(\xi - 1) + \frac{1}{16}(\xi - 1)^2 = \frac{\xi^2}{16} - \frac{11}{24}\xi + \frac{5}{8} + \frac{3 - \xi}{36}\pi^2, \tag{10}$$
   with $a_3^{(2)}(\xi) = \bigl(\frac{19}{48} + \frac{5\pi^2}{12} - \frac{5}{6}\pi^2\ln 2 + \frac{5}{4}\zeta(3)\bigr) - a_4^{(2)}(\xi)$. Thus Graph 4's Feynman-gauge $+\frac{\pi^2}{18}$ carries the same $(3-\xi)$ on-shell IR double-log factor as Graph 2 and vanishes identically in Yennie gauge $\xi = 3$ ($a_4^{(2)}(3) = -\frac{3}{16}$, reducing Class $(2,0,0)$ cancellation from $8.34\times$ at $\xi=0$ and $4.02\times$ at $\xi=1$ to $2.21\times$ at $\xi=3$).
3. *(Exact dressed Schwinger kernel and soft-$\delta$ induction for pure 1-loop SE chains)* For a one-loop outer photon spanning the external vertex with arbitrary dressed fermion propagators $S_{\mathrm{L,R}}(p) = \frac{1}{2\pi i}\oint_{\mathcal{C}}\frac{dz}{z-p^2}[a_{\mathrm{L,R}}(z) + b_{\mathrm{L,R}}(z)\slashed{p}]$, exact Dirac algebra in Feynman parameters $x_1 = u(1-v)$, $x_2 = uv$, $x_3 = 1-u$ gives the $v$-independent numerator
   $$F_{2,\mathrm{num}}(u; a_{\mathrm{L}}, b_{\mathrm{L}}; a_{\mathrm{R}}, b_{\mathrm{R}}) = (1 - u)\Big[(a_{\mathrm{L}} - b_{\mathrm{L}})b_{\mathrm{R}} + b_{\mathrm{L}}(a_{\mathrm{R}} - b_{\mathrm{R}}) + u\,b_{\mathrm{L}}b_{\mathrm{R}}\Big], \tag{11}$$
   with closed-form $v$-integral $\int_0^1 \frac{dv}{u+(1-v)(z_1-1)+v(z_2-1)} = \frac{\ln(u+z_1-1) - \ln(u+z_2-1)}{z_1 - z_2}$. For an $n$-fold pure 1-loop self-energy chain $S^{(n)}(p) = S_0(p)[\Sigma_{\mathrm{sub}}(p)S_0(p)]^n = a_n(z) + b_n(z)\slashed{p}$ ($n \ge 1$), exact $2\times 2$ induction in the basis $\{S_0(p), \mathbf{1}\}$ yields, as $\delta = 1 - z \to 0^+$ (for $\xi < 3$):
   $$b_n(1-\delta) = -\frac{1}{\delta}\left(\frac{3-\xi}{2}\ln\frac{1}{\delta}\right)^n\big(1 + O(\ln^{-1}\delta^{-1})\big), \qquad a_n(1-\delta) - b_n(1-\delta) = \frac{1}{2}\left(\frac{3-\xi}{2}\ln\frac{1}{\delta}\right)^n\big(1 + O(\ln^{-1}\delta^{-1})\big). \tag{12}$$
   Whereas bare propagators ($a_0 = b_0$) cancel $(a_{\mathrm{L}} - b_{\mathrm{L}})b_{\mathrm{R}} + b_{\mathrm{L}}(a_{\mathrm{R}} - b_{\mathrm{R}}) \equiv 0$, any pure 1-loop SE chain ($n \ge 1, \xi < 3$) breaks this chiral cancellation at the on-shell pole $\delta \to 0^+$ by $O\bigl((\frac{3-\xi}{2}\ln\frac{1}{\delta})^n\bigr)$—strictly establishing the leading soft-$\delta$ behavior of the dressed propagators for pure 1-loop SE chains. *(We do **not** claim an analytical all-loops proof of amplitude growth or uniform negative definiteness of the full $u \in [0,1]$ integral across arbitrary multi-loop QED topologies; UV $u \sim O(1)$ contributions can compete and flip signs, as seen explicitly in `2L #2` at $\xi = 3$ and `3L #8` at large $\Delta_s$.)*

**Proof.**
Part 1 follows directly by substituting Theorem 1's spectral densities into the 1-loop Schwinger kernel (11) with $a_{\mathrm{R}} = b_{\mathrm{R}} = 1/(z_2 - 1)$ and integrating over $y = 1/s \in (0, 1)$. For Part 2, decomposing both photon propagators in Graph 4 as $D_{\mu\nu}^F + \lambda D_{\mu\nu}^L$ ($\lambda = \xi - 1$) yields four pieces:
- $(F, F) = \frac{11}{48} + \frac{\pi^2}{18}$;
- $(L, L)$ (coeff. of $\lambda^2$): applying on-shell and off-shell Ward identities cancels $L_{g_1}$, eliminates pure-$F_1(0)$ terms, and reduces the remaining term to the massless tensor bubble $\int\frac{d^4k_1}{i\pi^2}\frac{k_{1\alpha}k_{1\beta}}{(k_1^2-\lambda_{\mathrm{IR}}^2)^2((l-k_1)^2-\lambda_{\mathrm{IR}}^2)^2} = A(l^2)g_{\alpha\beta} + B(l^2)l_\alpha l_\beta$ with $A(l^2) \to \frac{1}{2l^2}$, yielding $\frac{1}{4}\cdot\frac{1}{2}\cdot F_2^{(1)}(0) = +\frac{1}{16}$;
- $(F, L)$: the 4-term inner Ward identity gives $-\frac{1}{8}\ln\lambda_{\mathrm{IR}}^{-2} - \frac{1}{48} - \frac{\pi^2}{36}$ (Terms 2+3: $+\frac{7}{24}-\frac{\pi^2}{36}$; Term 4: $-\frac{5}{16}$);
- $(L, F)$: its IR divergence $+\frac{1}{8}\ln\lambda_{\mathrm{IR}}^{-2}$ cancels $(F, L)$ inside Graph 4 alone, with finite part $-\frac{5}{16}$ (verified independently by direct 4D Euclidean quadrature in Suite 2 of `verify_all.py`), giving $c_1 = -\frac{1}{48} - \frac{\pi^2}{36} - \frac{5}{16} = -\frac{1}{3} - \frac{\pi^2}{36}$.

For Part 3, right-multiplication by $\Sigma_{\mathrm{sub}} S_0$ acts in the basis $\{S_0(p), \mathbf{1}\}$ via the exact $2\times 2$ matrix
$$M(z) = \begin{pmatrix} W_\Sigma(z) & R_{\mathrm{sub}}(z) \\ \dfrac{R_{\mathrm{sub}}(z)}{z-1} & S_{\mathrm{sub}}(z) \end{pmatrix}. \tag{13}$$
As $\delta = 1 - z \to 0^+$ with $\xi < 3$, $W_\Sigma \sim \frac{3-\xi}{2}\ln\delta^{-1}$, $\frac{R_{\mathrm{sub}}}{z-1} \sim \frac{3-\xi}{4}\ln\delta^{-1}$, $S_{\mathrm{sub}} = O(1)$, and $R_{\mathrm{sub}} = O(\delta\ln\delta)$. By induction on $n \ge 1$, the first column of $M(z)^n$ has entries $W_\Sigma(z)^n(1 + O(\ln^{-1}\delta^{-1}))$ and $\frac{R_{\mathrm{sub}}(z)}{z-1}W_\Sigma(z)^{n-1}(1 + O(\ln^{-1}\delta^{-1}))$, which yields (12) immediately since $S_0(p) = -\frac{1}{\delta}(1 + \slashed{p})$ (verified symbolically in Suite 1 of `verify_all.py`). $\square$

---


## 4. Subgraph dependence and a conditional optimization

The earlier Theorem 3 is withdrawn. In particular the following are not asserted to be graph identities just because they pass numerical tests. For each prepared self-energy subgraph H the local shift in $U$ is
$$\Delta_H^S(\slashed p-m),\quad \Delta_H^S=s_H(\rho m^2)-s_H(m^2),$$
and for a vertex H it is $\Delta_H^V\gamma_\mu$ with $\Delta_H^V=a_H(\rho m^2)-a_H(m^2)$. Signs reverse for $1-U$. The mass term in (1) is unchanged. The two shifts are related by the displayed Ward identity only when its hypotheses hold, for instance for an appropriate sum of insertions with consistent charge normalization. Individual vertices at the same loop order need not share any subtraction function. In a fixed regulated forest term, expanding each occurrence as its reference operation plus its difference gives a sum over subsets of the changed occurrences by distributivity. In nested forests the inputs themselves can be contracted or previously subtracted graphs, so labels must retain that context. This observation alone does not prove the finiteness of each expanded coefficient upon regulator removal.

**Numerical hypothesis (14).** Let $x=\Delta_s\ge0$ and $A,B$ be the Feynman-gauge reference two-loop numbers $a_1,a_2$ in Section 3. Write
$$
p_{21}=c_{21}+Ax+x^2/2,\quad
p_{22}=c_{22}+(B-A)x-x^2,\quad
p_{23}=c_{23}-Bx+x^2/2.
$$
The test is conditional on these trial shifts. The sum is constant by cancellation of both coefficients. That necessary check cannot establish diagram-by-diagram validity. The respective central inputs are **−2.908437(22), +6.533883(31), −3.204367(20)** at $+m^2$, from [Volkov, Table VI, rows 21–23](https://arxiv.org/pdf/1807.05281#page=28). They are Monte Carlo estimates.

**Conditional minimum replacing (15).** For these trial polynomials the minimum of $\sum|p_i|$ on the nonnegative half-line is found by testing zero, nonnegative real roots of the polynomials and nonnegative stationary points of all eight signed sums. Indeed the objective diverges at infinity and is one signed sum on each open sign interval. Constant pieces are accounted for by endpoints. Including additional stationary points outside their sign intervals is harmless when the actual absolute objective is evaluated. The earlier grid gave 1.2129. The candidate calculation gives about **1.212623 at 2.306660**, for the displayed central inputs. For fixed A,B a perturbation of the three constants changes the minimum by at most the sum of absolute perturbations, by the triangle inequality uniformly in x in both directions. Taking each perturbation no larger than the corresponding reported uncertainty gives 0.000073 as a sensitivity scale, not a guaranteed confidence bound. Neither the Monte Carlo data nor the unproved shift ansatz imply an exact off-shell obstruction. Other three-loop shifts and Ward combinations in the test script are numerical diagnostics only.

## 5. First-Principles Numerical Evaluations and Empirical Observations (2–5 Loops)

All statements in this section are **explicit numerical evaluations** on listed graphs or **empirical statistical observations** on Volkov's published datasets (`arXiv:1807.05281`, `arXiv:1909.08015`, `arXiv:2202.03642`, `arXiv:2404.00649`), strictly distinguished from the proved theorems of Sections 2–4.

### 5.1 Explicit Evaluation of Eight Pure Self-Energy Chains (2–5 Loops)

Deforming the Cauchy contour $\mathcal{C}$ in Theorem 2.3 at each $u \in (0,1)$ to the vertical line $z(t) = (1 - u/2) + i(u/2)\sinh t$ evaluates all 8 pure 1-loop self-energy chain graphs across 2–5 loops from first principles with zero free parameters (Suite 3 of `verify_all.py`):

| Graph $(n_1, n_2)$ | Mult. | First-principles ($+m^2$) | Volkov (`1807.05281` / `1909.08015`) | Rel. diff. | First-principles ($-m^2$) | Ratio $+m^2/-m^2$ | Landau $\xi=0$ ($+m^2$) | Yennie $\xi=3$ ($-m^2$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `2L #2` $(1,0)$ | 2 | $-0.58998$ | $-0.58998(1)$ | $5.1\times 10^{-6}$ | $-1.08998$ | **$0.541\times$** | $-1.0725$ | $-1.1250$ |
| `3L #8` $(2,0)$ | 2 | $-2.12326$ | $-2.12328(27)$ | $1.2\times 10^{-5}$ | $-1.28328^*$ | $1.655\times$ | $-1.4511$ | $-0.5928$ |
| `3L #23` $(1,1)$ | 1 | $-3.20431$ | $-3.20437(20)$ | $1.7\times 10^{-5}$ | $-2.78432$ | $1.151\times$ | $-4.1848$ | $-0.7890$ |
| `4L #60` $(3,0)$ | 2 | $-3.83221$ | $-3.83273(45)$ | $1.4\times 10^{-4}$ | $-1.21481$ | $3.155\times$ | $-1.8181$ | $-3.5015$ |
| `4L #166` $(2,1)$ | 2 | $-17.48367$ | $-17.4838(13)$ | $7.6\times 10^{-6}$ | $-10.58090$ | $1.652\times$ | $-28.4818$ | $-3.1920$ |
| `5L #602` $(4,0)$ | 2 | $-6.10524$ | $-6.110$ | $7.8\times 10^{-4}$ | $-1.26822$ | **$4.814\times$** | $-3.6741$ | $-10.7104$ |
| `5L #1546` $(3,1)$ | 2 | $-54.86745$ | $-54.870$ | $4.6\times 10^{-5}$ | $-32.76727$ | $1.674\times$ | $-144.3580$ | $-11.6085$ |
| `5L #2874` $(2,2)$ | 1 | $-28.84114$ | $-28.840$ | $4.0\times 10^{-5}$ | $-14.91386$ | $1.934\times$ | $-73.4814$ | $-5.8598$ |

$^*$Compare Volkov's published $M^2 = -m^2$ value for `3L #8` in `arXiv:2202.03642` Table 1: $-1.2838(17)$ ($0.31\sigma$).

**Numerical observations on these 8 evaluated graphs:**
1. **Two-sided vs. one-sided enhancement:** At 5 loops ($M^2 = +m^2$), the two-sided chains `5L #1546` $(3,1)$ ($-54.87$, mult. 2) and `5L #2874` $(2,2)$ ($-28.84$, mult. 1) are $9.0\times$ and $9.5\times$ larger per orientation than the one-sided chain `5L #602` $(4,0)$ ($-6.11$, mult. 2), reflecting the direct product $(a_{n_1}-b_{n_1})b_{n_2}$ in (11) when both legs carry on-shell poles.
2. **IR–UV gauge trade-off (illustrating Theorem 1, eq. (7)):** On these 8 chains, Landau gauge ($\xi=0$, $c_{\mathrm{UV}}=0, c_{\mathrm{IR}}=\frac32$) amplifies two-sided IR chains (`5L #1546 = -144.36`), whereas Yennie gauge at $M^2 = -m^2$ ($\xi=3, \Delta_s = \frac32$, $c_{\mathrm{IR}}=0, c_{\mathrm{UV}}=\frac34$) shrinks two-sided chains by $4.7\times$ (`#1546 -> -11.61`) while amplifying the one-sided UV chain `5L #602` by $8.4\times$ (`-1.27 -> -10.71`).
3. **Bipolar $L^1$ integrand floor on `3L #23`:** At $M^2 = -1000\,m^2$ ($\Delta_s = 1.9774$), the signed integral of `3L #23` nearly vanishes ($a_{23}(-1000) = -0.0825$), yet its $L^1$ integrand norm remains $\int_0^1 |I_{23}(u; -1000)|\,du = 1.2131$ ($14.7\times$ intra-graph cancellation between the negative small-$u$ IR spike and the positive $u \sim O(1)$ UV plateau).
4. **Wide scatter of individual $+m^2/-m^2$ ratios:** Across these 8 graphs, the exact $+m^2/-m^2$ magnitude ratio ranges from **`0.541×`** (`2L #2`, where $|a_2|$ actually *increases* at $M^2 = -m^2$) up to **`4.814×`** (`5L #602`), demonstrating that individual graphs do **not** follow a uniform geometric $1.17^r$ law (see Section 5.4 below).

### 5.2 Empirical Three-Tier Cancellation Hierarchy and UV-Subgraph Localization (Volkov Set V)

Across Volkov's published datasets (`arXiv:1807.05281`, `arXiv:1909.08015` ancillary files of 3,213 Set V graphs and 807 on-shell subsets, and `arXiv:2404.00649` Table 8), the five-loop Set V cancellation decomposes empirically into three tiers:

1. **Tier 1 (Individual graphs $\to$ 807 $M^2$-invariant on-shell subsets $S_k$, canceling all $U$-terms):**
   $$\sum_{i=1}^{3213}|a_i(+m^2)| = 17{,}490.48 \;\xrightarrow{M^2=+m^2\to -m^2}\; 11{,}872.6 \;\xrightarrow{\text{cancel }U}\; \sum_{k=1}^{807}|S_k| = 998.84 \quad (17.5\times\text{ drop from }+m^2).$$
2. **Tier 2 (807 $M^2$-invariant on-shell subsets $\to$ 9 gauge-invariant classes $C=(k,m,m')$):**
   $$\sum_{k=1}^{807}|S_k| = 998.84 \;\longrightarrow\; \sum_{C=1}^{9}|a_C| = 15.49 \quad (64.5\times\text{ drop}).$$
3. **Tier 3 (9 classes $\to$ total Set V):** $15.49 \to +6.824$ ($2.3\times$; $+6.857$ at $M^2=-m^2$).

Furthermore, partitioning all 3,213 graphs at $M^2 = +m^2$ by their count $n_{\mathrm{uv}}$ of proper 1PI UV-divergent subgraphs shows that the 372 primitive graphs ($n_{\mathrm{uv}} = 0$, strictly $M^2$-invariant) contribute only $\sum|a_i| = 165.73$ (**$0.95\%$** of $17{,}490.48$, $\mathrm{mean}|a_i| = 0.446$), while **$99.05\%$** comes from graphs with $n_{\mathrm{uv}} \ge 1$ (peaking at $\mathrm{mean}|a_i| = 15.40$ for $n_{\mathrm{uv}} = 5$).

**Empirical $(-1)^{n_{vI}}$ observation in Class `(5,0,0)` and the 807 on-shell subsets (NOT proved at all loops):** Grouping Volkov's 5-loop $M^2$-invariant Class `V(9) = (5,0,0)` by the number $n_{vI}$ of proper nested $\mathrm{infragr}[G]$ vertex subgraphs and the 807 on-shell subsets by $\max_{G\in S_k} n_{vI}(G)$ displays exact alternating sector sums $(-1)^{n_{vI}}$ at 5 loops:
- Class `(5,0,0)` ($n_{vI} = 0,1,2,3,4$): $+4.798, -22.322, +44.210, -37.257, +11.660$ (sum $+1.090$).
- 807 on-shell subsets ($\max n_{vI} = 0,1,2,3,4$): $+17.755, -41.120, +62.673, -44.144, +11.660$ (sum $+6.824$).
While the 2-loop Class $(2,0,0)$ mechanism is proved in Theorem 2.2 (where $a_4^{(2)}(1) = \frac{11}{48}+\frac{\pi^2}{18} > 0$ has $n_{vI}=1$ and opposite sign to $a_3^{(2)}(1) = -0.4676$), the extension of $(-1)^{n_{vI}}$ cancellation to 5 loops is recorded here strictly as an **empirical observation** on Volkov's dataset; an analytical all-loops proof remains open.

### 5.3 Real Verified Domain of the Crossing Sign Pattern $\operatorname{sgn}(a_G) = -(-1)^{\mathrm{cr}(G)}$ (and Account of $k \ge 2$ Classes)

We **withdraw** any general claim that $\operatorname{sgn}(a_G) = -(-1)^{\mathrm{cr}(G)}$ holds across five-loop QED. Evaluating $\mathrm{cr}(G)$ (the chord-crossing count of Volkov's graph code) directly across all 3,213 graphs in Volkov's `arXiv:1909.08015` ancillary files (`class_*_aver.txt`, verified in Suite 5 of `verify_all.py`) yields its exact empirical domain:

| Class | $(k, m, m')$ | $N$ | Match $-(-1)^{\mathrm{cr}}$ (all graphs) | Match $-(-1)^{\mathrm{cr}}$ (top 20% by $|a_i|$) | Share of $\sum|a_i|$ matching $-(-1)^{\mathrm{cr}}$ | Dominant sign of top-20% graphs |
|---|---|---:|---:|---:|---:|---|
| `V(1)` | $(1,4,0)$ | 706 | **55.95%** (395/706) | 92.91% (131/141) | 78.96% | $-(-1)^{\mathrm{cr}}$ |
| `V(2)` | $(1,3,1)$ | 148 | **71.62%** (106/148) | 100.00% (29/29) | 94.36% | $-(-1)^{\mathrm{cr}}$ |
| `V(3)` | $(1,2,2)$ | 55 | **83.64%** (46/55) | 100.00% (11/11) | 95.56% | $-(-1)^{\mathrm{cr}}$ |
| `V(4)` | $(2,3,0)$ | 706 | **51.56%** (364/706) | 29.79% (42/141) | 24.22% | **Opposite: $+(-1)^{\mathrm{cr}}$** (70.2% of top 20%) |
| `V(5)` | $(2,2,1)$ | 370 | **60.27%** (223/370) | 48.65% (36/74) | 64.53% | Mixed (inner-loop $-(-1)^{\mathrm{cr}}$; outer-loop reversed) |
| `V(6)` | $(3,2,0)$ | 558 | **40.50%** (226/558) | 10.81% (12/111) | 14.24% | **Opposite: $+(-1)^{\mathrm{cr}}$** (89.2% of top 20%) |
| `V(7)` | $(3,1,1)$ | 261 | **39.85%** (104/261) | 25.00% (13/52) | 27.90% | **Opposite: $+(-1)^{\mathrm{cr}}$** (75.0% of top 20%) |
| `V(8)` | $(4,1,0)$ | 336 | **36.90%** (124/336) | 22.39% (15/67) | 13.39% | **Opposite: $+(-1)^{\mathrm{cr}}$** (77.6% of top 20%) |
| `V(9)` | $(5,0,0)$ | 73 | **38.36%** (28/73) | 14.29% (2/14) | 14.60% | **Opposite: $+(-1)^{\mathrm{cr}}$** (85.7% of top 20%) |
| **Total** | **Set V** | **3,213** | **50.30%** (1,616/3,213) | — | **51.86%** | **Fails globally ($\approx 50\%$)** |

**Interpretation of both the $k=1$ partial tendency and the $k \ge 2$ reversal:**
1. **Why it is only partial even inside $k = 1$ classes (56.0%, 71.6%, 83.6%):** Although Theorem 1 guarantees exact opposite leading on-shell IR logs $W_\Gamma = -W_\Sigma$ when sliding a photon endpoint across a self-energy (shifting $\mathrm{cr}$ by $\pm 1$), subleading non-logarithmic constants frequently flip the sign of smaller-amplitude graphs—just as happens analytically already at 2 loops in Graph 1 (Theorem 2.1). Thus $-(-1)^{\mathrm{cr}}$ correlates strongly only with the **IR-log-dominated large-$|a_i|$ tail** of the $k=1$ classes (92.9%–100.0% in the top 20%, and 79.0%–95.6% weighted by $|a_i|$), NOT across all graphs of those classes.
2. **Why it fails across the $k \ge 2$ classes (giving 50.3% overall):** When $k \ge 2$ photons span the external vertex, nested $\mathrm{infragr}[G]$ vertex subtractions ($-L_g$) introduce additional minus signs. Empirically, in `V(4) = (2,3,0)`, `V(6) = (3,2,0)`, `V(8) = (4,1,0)`, and `V(9) = (5,0,0)`, the largest-magnitude graphs overwhelmingly carry the **opposite** sign $+(-1)^{\mathrm{cr}}$ (all 8/8 largest graphs in `V(6)`, `V(8)`, `V(9)`, e.g., `#2042 (+54.94, cr=2)`, `#2104 (+45.02, cr=0)`, `#2814 (+56.72, cr=2)`, `#2822 (+36.33, cr=0)`, `#3212 (-19.31, cr=1)`, `#3213 (+11.66, cr=0)`), because outer-loop radiative insertions multiply the subtracted inner vertex $-L_g$ (and in `V(9)` the $n_{vI}=4$ planar ladder `#3213` is positive $+11.660$). In `V(5) = (2,2,1)`, the largest inner-loop Ward multiplet (`#2486, #2471, #2487, #2472`: $-68.56 + 71.73 + 81.36 - 85.04 = -0.52$, $595\times$ cancellation) follows $-(-1)^{\mathrm{cr}}$ while outer-loop insertions flip sign, yielding 48.7% in the top 20%. A general proved sign formula accounting for arbitrary $k \ge 2$ topologies and subleading constants remains an **open problem**.

### 5.4 Empirical Class-Sum $M^2$-Shift Scaling and Rough `~1.17` Heuristic (Not a Theorem)

Comparing Volkov's `arXiv:1909.08015` ($M^2 = +m^2$) with `arXiv:2404.00649` Table 8 ($M^2 = -m^2$) across all 9 Set V classes ordered by $r = m + m' = 5 - k$:

| Class | $(k, m, m')$ | $r$ | $N$ | $\sum|a_i|(+m^2)$ | $\sum|a_i|(-m^2)$ | Ratio | $\sum\int|I_i|(+m^2)$ | $\sum\int|I_i|(-m^2)$ | Ratio |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `V(9)` | $(5,0,0)$ | $0$ | 73 | $137.05$ | $137.5$ | $0.997$ | $209.8$ | $200.4$ | $1.047$ |
| `V(8)` | $(4,1,0)$ | $1$ | 336 | $1{,}199.31$ | $1{,}028.0$ | $1.167$ | $1{,}758.2$ | $1{,}460.4$ | $1.204$ |
| `V(6)` | $(3,2,0)$ | $2$ | 558 | $2{,}593.49$ | $1{,}948.0$ | $1.331$ | $3{,}783.4$ | $2{,}780.9$ | $1.360$ |
| `V(7)` | $(3,1,1)$ | $2$ | 261 | $1{,}437.32$ | $1{,}062.3$ | $1.353$ | $2{,}013.9$ | $1{,}493.4$ | $1.349$ |
| `V(4)` | $(2,3,0)$ | $3$ | 706 | $3{,}076.79$ | $2{,}029.2$ | $1.516$ | $4{,}871.0$ | $3{,}126.1$ | $1.558$ |
| `V(5)` | $(2,2,1)$ | $3$ | 370 | $3{,}318.12$ | $2{,}253.3$ | $1.473$ | $4{,}563.6$ | $3{,}060.7$ | $1.491$ |
| `V(1)` | $(1,4,0)$ | $4$ | 706 | $1{,}219.78$ | $599.3$ | $2.035$ | $2{,}521.8$ | $1{,}208.7$ | $2.086$ |
| `V(2)` | $(1,3,1)$ | $4$ | 148 | $3{,}170.14$ | $2{,}077.2$ | $1.526$ | $3{,}749.9$ | $2{,}454.3$ | $1.528$ |
| `V(3)` | $(1,2,2)$ | $4$ | 55 | $1{,}338.48$ | $737.9$ | $1.814$ | $1{,}515.3$ | $861.2$ | $1.759$ |
| **Set V** | **Total** | — | **3,213** | **$17{,}490.48$** | **$11{,}872.6$** | **$1.473$** | **$24{,}986.9$** | **$16{,}646.1$** | **$1.501$** |

**Explicit heuristic disclaimer (withdrawing former Theorem 4.2):** Theorem 1 proves that shifting $M^2 = +m^2 \to -m^2$ removes the additive $+\frac{1}{2}$ threshold constant in $W_\Sigma(\delta; M^2) = \ln(1/\delta) + \frac{1}{2} - \Delta_s(\rho)$ while leaving $\ln(1/\delta)$ intact, which explains qualitatively why class-sum reduction ratios increase monotonically with $r = m + m'$ (from `0.997×` at $r=0$ to `1.53–2.04×` at $r=4$, totaling `1.473×` in $\sum|a_i|$ and `1.501×` in $\sum\int|I_i|dz$). Approximating the class-averaged reduction per insertion as $\sim 1.17$ (corresponding to an uncomputed effective scale $\langle\ln(1/\delta)\rangle \sim 3.0$) is strictly a **rough empirical heuristic** for the aggregated Set V class sums—**not** a derived theorem or a graph-by-graph scaling law! As our own Section 5.1 table proves explicitly, individual graphs vary widely from `0.541×` (`2L #2`) to `4.814×` (`5L #602`) and do **not** follow $1.17^r$.

### 5.5 Lepton-Loop Sets (Sets I–IV and VI of `arXiv:2404.00649` Table 8)

Empirically, at $M^2 = -m^2$, $\mathrm{mean}|a_i|$ spans $151\times$ across the six five-loop sets: Set I (pure vacuum-polarization chains, $N=77$: $\mathrm{mean}|a_i| = 0.025$, $\max|a_i| = 0.12$) $<$ Set IV ($0.182$) $<$ Set II ($0.319$) $<$ Set III ($0.504$) $<$ Set VI (light-by-light plus radiative dressings, $1.213$, $\max|a_i| = 12.1$) $<$ Set V ($3.695$, $\max|a_i| = 58.7$). This contrast is consistent with Theorem 1: transverse vacuum-polarization insertions are IR-finite at $q^2 \to 0$ and introduce no unsubtracted on-shell IR logarithm, whereas radiative lepton-line dressings in Sets II, III, V, and VI carry $W_\Sigma$ and $W_\Gamma$.

---

## Verified References

1. S. Volkov, *Calculation of the total five-loop QED contribution to the electron magnetic moment*, https://arxiv.org/abs/2404.00649 (2024).
2. S. Volkov, *A flexible method of numerical calculation of QED contributions to the anomalous magnetic moments of leptons*, https://arxiv.org/abs/2308.11560 (2023).
3. S. Volkov, *Calculating the five-loop QED contribution to the electron anomalous magnetic moment: Graphs without lepton loops*, https://arxiv.org/abs/1909.08015 (2019), including ancillary dataset `class_*_aver.txt` and `sets_for_comparison_aver.txt`.
4. S. Volkov, *Calculation of the five-loop QED contribution to the electron anomalous magnetic moment* (ACAT 2021), https://arxiv.org/abs/2202.03642 (2022).
5. S. Volkov, *Numerical calculation of high-order QED contributions to the electron anomalous magnetic moment*, https://arxiv.org/abs/1807.05281 (2018).
6. S. Volkov, *New method of computing the contributions of graphs without lepton loops to the electron anomalous magnetic moment in QED*, https://arxiv.org/abs/1705.05800 (2017).
7. S. Volkov, *Calculation of the five-loop QED contribution to the electron anomalous magnetic moment: Status and prospects* (FFK 2021), https://arxiv.org/abs/2111.00291 (2021).

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012654/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13169#issuecomment-8205209054) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/742804f4b21ad992f095488dc696275cc28d233f/problems/high-energy/PC-012654-five-loop-qed-sign-cancellations) · [Sources and checks](README.md)
