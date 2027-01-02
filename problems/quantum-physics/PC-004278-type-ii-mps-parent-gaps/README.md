# PC-4278: Bulk Gaps of Genuine Type II Matrix Product Ground-State Parents

Complete analytical and computational study of the bulk spectral gap structure of translation-invariant, finite-range, genuinely Type II ground-state parent Hamiltonians for injective and block-injective matrix product states (MPS) on periodic 1D chains.

## Main Results

1. **Exact Tensor Obstruction & Degeneracy Floor (Theorem 1, Lemma 2.1):**
   - Every genuine Type II ground-state parent $H_L = \sum_j h_j \succeq 0$ has locally frustrated (indefinite) terms in every bounded-range Hermitian decomposition.
   - Every finite-range TI Hermitian parent of a block-injective MPS $A = \bigoplus_{\alpha=1}^\Lambda A_\alpha$ annihilates all $\Lambda$ injective components, forcing $\dim \ker(H_L) \ge \Lambda$ (a unique ground state is possible iff $A$ is injective, $\Lambda = 1$).
   - Type II parents exist iff $\mathcal{N}(A) = \sum_{\alpha,\beta} \mathcal{D}_{\alpha\beta} - (2\Lambda - k) > 0$, which we prove is equivalent to either some block having nonzero correlation length ($\mathcal{D}_{\alpha\alpha} \ge 2$) or some pair of distinct blocks being locally non-orthogonal ($k < \Lambda$). Zero-correlation-length injective MPS (product, cluster, FDQC) and locally orthogonal superpositions thereof (GHZ) admit no Type II parents.

2. **Universal Mobile-Composite-Vacancy Theorem — No Zero Letters Needed (Theorem 2, Prop. 3.1, Cor. 3.5):**
   - Every tensor with $q \ge \chi + 1$ automatically admits a nilpotent physical direction $(A^{[v_*]})^k = 0$ ($1 \le k \le \chi$).
   - Using boundary-diagonal telescoping operators $X_{1:r-1}$ preserving $\Omega_{\mathrm{no}\text{-}1^k}$, a $|0^k\rangle$-bridge open-segment lower bound, composite vacancy rods $v = 1^k 0^s$, and an iterated 1D discrete Dirichlet Poincaré bound on $K^{(p)}(\theta) = \sum_j D_j^{(p)}(\theta)^\dagger D_j^{(p)}(\theta) \succeq 0$, we prove that for every injective MPS with $\mathcal{N}(A) > 0$ and a nilpotent physical direction (including all $q \ge \chi + 1$, full-rank spin-1 AKLT across all 9 Type II classes, and full-rank qubit Fibonacci/PXP MPS across all 3 Type II classes), **every** nontrivial Type II class $[H_{\mathrm{II}}] \neq 0$ simultaneously realizes:
     - gapped parents ($\Delta_L \ge \gamma > 0$),
     - gapless parents with **unique** ground state ($\dim \ker = 1$) and exact gap $[2 - 2\cos(\operatorname{dist}(L\theta, 2\pi\mathbb{Z})/L)]^p$ for every $p \ge 1$ and irrational $\theta/(2\pi)$ (covering every even power $L^{-2p}$ and arbitrarily fast Liouville subsequences), and
     - gapless parents with **2D** ground space ($\theta = 0$) and exact two-sided gap $\Theta(L^{-2p})$ above the full ground space.

3. **Exact Solvable Free-Fermion Qubit Block-Injective Family — No Zero Letters, No Nilpotent Direction (Theorem 3, Lemma 4.2):**
   - For all non-orthogonal 2-block product MPS $|\psi_L(\theta)\rangle = |u(\theta)^L\rangle + |v(\theta)^L\rangle$ ($\langle u | v \rangle = c = \cos\theta \in (0, 1)$, $q = 2$, $\Lambda = 2$, $k = 1$, $\mathcal{N} = 1$), $H_0(\theta)$ and $H_{\mathrm{DM}} = \sum_j (X_j Y_{j+1} - Y_j X_{j+1})$ commute and diagonalize via Jordan–Wigner with square-root-free dispersion $\varepsilon_0(k) = 1 - \alpha\cos k$ ($\alpha = \frac{2c}{1+c^2} = \cos k_*(\theta)$) and exact critical coupling $M_c(\theta) = \frac{4(1+c^2)}{1-c^2}$.
   - At $M = M_c(\theta)$, $H_L(M_c)$ is strictly 2-local, genuinely Type II, positive semidefinite for all $L \ge 2$, with exact 2D ground space $\operatorname{span}\{|u^L\rangle, |v^L\rangle\}$ and exact two-sided gap $\Delta_L = \Theta(L^{-2})$.
   - Proving the exact WGM Type II invariant $\mathcal{I}_{\mathrm{WGM}}(H_g) = -\frac{1}{2}\operatorname{Im}(g(-i\ln c))$ yields explicit $(p + O(1))$-local genuinely Type II qubit realizations achieving exact two-sided $\Delta_L = \Theta(L^{-2p})$ for every $p \ge 1$ (avoiding the accidental Type I collapse caused by multiplying by $1 - \alpha\cos k$).

4. **Universal Orthogonal-Sector Reduction for Residual $2 \le q \le \chi$ Tensors (Theorems 4–5):**
   - Establishes exact kernel splitting $\ker(H_0^{\mathcal{W}}) = \mathcal{G}_A(L) \oplus \mathcal{K}_L$, summation-by-parts $H_{\mathrm{II}}^{\mathrm{rep}} = \sum_j [\widetilde{X}_j, P^{\mathcal{W}}_j - P^{\mathcal{W}}_{j-1}]$, an explicit 1-site TI 2-loop clock MPS $B$ with $(T_{A,B})^{2m+1} = 0$ and gapless $O(L^{-2})$ uncle branch in $\mathcal{K}_L$, and reduces gapless existence in the residual no-nilpotent-direction regime to the relative form bound against $H_0^{\mathcal{W}}$ (numerically verified at $M_0 \approx 1.1$ for a generic complex $q = 2, \chi = 2$ MPS).

## Files

- `proof.md` — Complete self-contained mathematical proof (Theorems 1–5, Lemmas 2.1, 3.2–3.4, 4.2, Propositions 3.1, 4.1, Corollary 3.5).
- `verify_all.py` — Standalone Python (`numpy`, `scipy`) verification script checking all algebraic identities, WGM Type II invariants, boundary-diagonal class surjectivity, full $3^7 = 2187$ spin-1 AKLT exact diagonalization, hard-rod Dirichlet Poincaré bounds, and generic $q = 2, \chi = 2$ orthogonal-sector form bounds.
- `verification_output.txt` — Exact verbatim output from running `python3 verify_all.py`.
- `log.md` — Chronological research and verification log.

## Reproduction

```bash
python3 verify_all.py
```

Expected final line: `ALL CHECKS PASSED`.
