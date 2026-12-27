# Research & Verification Log — PC-011362

## 1. Source Inspection and Exact Formulation
- Opened and analyzed the primary arXiv sources:
  - `https://arxiv.org/abs/2607.01219` (Abreu–Macarini 2026): confirmed the exact statement of conditions (F) and (NF), the convention $\HC_*(M)=SH^{+,S^1}_*(W;\Lambda)$ over the rational universal Novikov field, and the open problem in Section 5, Case (PM), Eq. (16): *"The isomorphism (16) should be true without any assumption on $B$, but it is not known so far."*
  - `https://arxiv.org/abs/2611.13119` (Dong Xie 2026): inspected the Morse–Bott contact DGA calculation and the $b_j(B)b_{j+2\sigma c_B-1}(B)=0$ algebraic collapse criterion.
  - `https://arxiv.org/abs/1106.3975` (Ritter 2014): verified Theorem `c1=0 implies SH=0` for negative line bundles and negative vector bundles with $c_1(TW)=0$.
  - `https://arxiv.org/abs/1310.0343` (Kwon–van Koert 2016), `https://arxiv.org/abs/1703.04054` (Ginzburg–Gürel–Macarini 2018), `https://arxiv.org/abs/1503.01443` (Gutt 2017), `https://arxiv.org/abs/1212.3731` (Bourgeois–Oancea 2017), `https://arxiv.org/abs/1802.01534` (McLean–Ritter 2023), `https://arxiv.org/abs/1804.08013` and `https://arxiv.org/abs/1804.08014` (Diogo–Lisi 2018/2019), `https://arxiv.org/abs/1710.02936` and `https://arxiv.org/abs/1907.09510` (Zhou 2017/2019).

## 2. Counterexample Exploration vs. General Proof Discovery
- Tested potential counterexamples across three concrete geometric families with $H_{\mathrm{odd}}(B;\mathbb{Q})\neq 0$ and $\Delta'\le n$:
  1. Canonical bundle fillings $W = D(K_B)$ ($\lambda=1,\Delta'=2\le n$) for Fano manifolds such as the smooth quartic $3$-fold $X_4\subset\mathbb{CP}^4$ ($b_3=60$), $X_{2,3}\subset\mathbb{CP}^5$ ($b_3=40$), $X_{2,2,2}\subset\mathbb{CP}^6$ ($b_3=28$), and sextic $5$-fold $X_6\subset\mathbb{CP}^6$ ($b_5=13020$): Ritter's $SH^*(W)=0$ plus Bourgeois–Oancea's tautological sequence matched the shifted-base formula identically in every degree $k$.
  2. Negative rank-$r$ vector bundle fillings $W = D(E)\to Z$ with $c_1(E)=-c_1(TZ)$, $B=\mathbb{P}(E)$, $\lambda=r$, $\Delta'=2r\le n=d_Z+r-1$ (e.g., $B=X_3\times\mathbb{CP}^1$, $n=4, \Delta'=4, N_B=2>1, b_3=b_5=10$): Ritter's vanishing theorem + Leray–Hirsch + Poincaré duality again matched the shifted-base formula identically in every degree $k$.
  3. Divisor complement $W=\mathbb{CP}^8\setminus X_3$ ($n=7, \lambda=2, \Delta'=4\le 7, N_B=6>1, b_7=170$, where $b_4 b_7=170\neq 0$): combining Diogo–Lisi's cone formula for $SH^+_*(W)$ with the Bourgeois–Oancea Gysin sequence forced the potential odd-shift differentials $d^1:H_4\to H_7$ and $d^1:H_7\to H_{10}$ to vanish identically.
- This pattern pointed directly to the universal mechanism: in the Borel $S^1$-equivariant Floer multicomplex, lifting a single residual $\omega$-compatible $J_B$ on $B$ and combining SFT neck-stretching (fixing $\widehat{\Omega}$ and $H_0$) with the pearl-chain evaluation transversality bound $D(A,p,q)\ge 2$ ($A\neq 0$) yields the Master Index Equation
  $$1 - 2j = (i(\widetilde{p})-i(\widetilde{q})) + D(A,p,q) + \sum_{r=1}^k m_r\Delta'.$$
- This simultaneously eliminates all higher operations $\varphi_j$ ($j\ge 2$), restricts $\varphi_1$ to the local diagonal BV operator $\pm m T^{\alpha_{p,m}}\widehat{p}_m$, and forces all $m_+>m_-$ terms in $\varphi_0$ into the strictly lower-triangular $\widecheck{C}\to\widehat{C}$ block $\Delta$.

## 3. Resolution of Subtle Technical Points
- **All free homotopy classes and integrality of $\lambda$:** Integral Gysin exact sequences show $\lambda\in\mathbb{Z}_{\ge 1}$, $[F]=0\in H_1(M;\mathbb{Q})$, $\Delta'=2\lambda$, and goodness of all perturbed fiber orbits without assuming $\pi_1(M)\to\pi_1(W)$ is injective.
- **Sign conventions:** Verified every Floer, Hamiltonian, action, Conley–Zehnder, and gradient-flow sign from first principles ($\iota_{X_H}\widehat{\Omega}=-dH$, $\mathcal{A}_H=\int x^*\lambda-\int H\,dt$, $H=H_0-\delta_1\chi g$, $\mu_{\mathrm{CZ}}(\widecheck{p}_m)=m\Delta'-n+\mathrm{ind}_g(p)$), and showed that $(d_X)^2=0$ forces $M^{-1}\Delta$ to commute with $d_{\widecheck{}}$ independently of all orientation signs $\epsilon_{p,m}\in\{\pm 1\}$.
- **Non-exact strong fillings over the universal Novikov field $\Lambda$:** Established uniform $\varepsilon_0$-interleaving along neck-stretching (zero energy loss for pure $J$-homotopies) and small $H$-deformations, yielding a uniform bound $L_1+2\varepsilon_0$ on all finite bar lengths via elementary Smith Normal Form over the valuation ring $\Lambda_0$. Constructed the explicit $R_E$-linear chain maps $\Phi,\Pi$ and integral homotopy $h'=T^{\alpha_{\max}}h$ satisfying $d_X h'+h' d_X = T^{\alpha_{\max}}(\mathrm{id}-\Phi\circ\Pi)$, proving $\dim_\Lambda HC_{k_0}(M)=\sum_{m\ge 1}b_{k_0-m\Delta'+n}(B)$ from $T^\eta\cdot H_{k_0}(X_*)\cong T^\eta\cdot H_{k_0}(A_*)$.

## 4. Computational Verification
- Built pure standard-library verification script `verify_all.py` using exact rational (`fractions.Fraction`) and truncated Novikov ring $\mathbb{Q}[T]/(T^E)$ arithmetic.
- Executed all 5 suites cleanly with 0 errors:
  - Suite 1: Exhaustive Master Index Inequality check (filling & symplectization $N_B\ge 2$ regimes).
  - Suite 2: Exact Borel complex, $(d^{S^1})^2=0$, chain maps $\Phi,\Pi$, exact homotopy $d^{S^1}h+hd^{S^1}=\mathrm{id}-\Phi\circ\Pi$, and direct linear algebra Betti check on two non-lacunary models with $d_B\neq 0$, nonzero odd homology, classical + quantum + Case-2 augmentation $\Delta$.
  - Suite 3: Exact truncated Novikov ring $\mathbb{Q}[T]/(T^{30})$ verification of the integral homotopy $d_X h'+h' d_X=T^{\alpha_{\max}}(\mathrm{id}-\Phi\circ\Pi)$ and exact Smith Normal Form invariant valuation counts.
  - Suite 4: Exact cross-checks across Families 1, 2, and 3 ($X_4, X_{2,3}, X_{2,2,2}, X_6, X_3\times\mathbb{CP}^1, \mathbb{P}(\mathcal{O}(-1)^2\oplus\mathcal{O}(-2)), \mathbb{CP}^8\setminus X_3$).
  - Suite 5: Stabilization bounds, periodicity, mean Euler characteristic, and Abreu–Macarini Eq. (17) $r_M$ formula verification.
