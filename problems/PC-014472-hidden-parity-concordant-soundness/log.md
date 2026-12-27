# Work Log — PC-014472 (Hidden-Parity Concordant Circuit Soundness)

1. **Duplicate Check & Literature Inspection:**
   - Performed unfiltered live GitHub issue searches on `OpenRSI-Foundation/physics-commons` for both `PC-14472` and `PC-014472`, and reviewed the 20 latest issues; confirmed zero competing submissions.
   - Downloaded and read `arXiv:2610.08185v3` (B. K. Das and L. Priyadarshi, *A Framework for Classical Verification of a Remote Quantum Processor via Degenerate Concordant Circuits, with Application to Randomness Generation*), verifying exact definitions of $W_{\mathrm{Bell}}$, $W = (I \otimes H) W_{\mathrm{Bell}}$, $B_t$, $P_t(v) = K_t v \oplus c_t$, $U_t$, $G_t = U_t P_t B_t U_{t-1}^\dagger$, $M_q = U_{L, q} e^{-i\theta \hat n_q \cdot \sigma}$, $a_q$, $A$, the agreement test, the weighted collision test, Proposition 6, and Definition 4.

2. **Exact Algebraic Structure of $B_t$:**
   - Proved $W = \mathrm{CZ}(H \otimes H)$ and $B_t = L_u^\dagger (I_2 \otimes W) \mathrm{CCZ} L_u$ for all $7$ nonzero $u \in \mathbb{F}_2^3 \setminus \{0\}$, where $L_u \in GL(3, \mathbb{F}_2)$ maps $|x_0, x_1, x_2\rangle \mapsto |\langle u, x\rangle, x_a, x_b\rangle$ in exact lexicographic coset order.
   - Verified entrywise error $0.00 \times 10^0$ across all $7$ nonzero $u$.
   - Established the exact Pauli expansion $\mathrm{CCZ} X^\gamma \mathrm{CCZ} = X^\gamma D_\gamma$ with $D_\gamma = \frac{1}{2}\sum_{w \in \gamma^\perp} s_\gamma(w) Z^w$ and $\prod_{w \in \gamma^\perp} s_\gamma(w) = -1$ for all $7$ nonzero $\gamma \in \mathbb{F}_2^3$.

3. **Closed-Form Local Frame Recovery & Pure-Math Spectral-Gap Proof:**
   - Constructed the $SO(3)$-covariant $3 \times 3$ symmetric matrix $M_1^{(i)}(G_t)$ by contracting the degree-$4$ operator-Schmidt purity tensor across output bipartitions.
   - Proved exact $U(2)^{\otimes 3}$ left-invariance (canceling $U_t$ and $X^{c_t}$), right-$SO(3)$-covariance, and strict diagonality of $M_1^{(i)}(K_t B_t)$ via two symmetries (left-local equivalence of right-$Z_i$ multiplication and reality of $K_t B_t$).
   - Classified all $6$ single-qubit Pauli-Gram profiles $\widetilde A_{j, a}$ and proved purely analytically—using the non-productness of the stabilizer state $M(|0\rangle \otimes \mathrm{CZ}|++\rangle)$ and abelian projection constraints on $W_{\mathrm{stab}}$—that $\lambda_z - \max(\lambda_x, \lambda_y) \ge 1/2$ universally across all $u, K_t, c_t, U_{t-1}, U_t, i$.
   - Exhaustively verified all $7 \times 168 \times 3 = 3{,}528$ configurations in Python: max off-diagonal $6.11 \times 10^{-49}$, exact sharp minimum spectral gap $0.500000$.

4. **Layerwise Parity Identification, Global Sign Recovery, and Untouched Qubits:**
   - Proved that conjugating the $7$ recovered input $Z$-products through $G_t$ produces $7$ rank-$1$ tensor products, and that $v = u_{t-1}|_{b_t}$ is uniquely separated from all $6$ wrong vectors by $\cos(2\theta) > 1/\sqrt{2} > \sin(2\theta)$ whenever $0 < \theta < \pi/8$.
   - Derived sign-exact forward propagation of $W_0 = Z^{s|_{\mathcal{T}}} \otimes I_{\mathcal{U}}$ through $G_1, \dots, G_L$ to extract $(u_L|_{\mathcal{T}}, \beta_L, A_{\mathcal{T}})$ in $O(L)$ time.
   - Handled arbitrary untouched qubits $\mathcal{U} = \{1, \dots, n\} \setminus \mathcal{T}$ via exact single-qubit Born sampling $|\langle y_{r, q} | M_q^\dagger | x_{r, q} \rangle|^2$, achieving exact total variation distance $0$ on the agreement statistic (and exact matching of the weighted collision statistic $Z_w$) without knowing $s|_{\mathcal{U}}$.
   - Added greedy online discrepancy balancing when $\mathcal{U} = \emptyset$, yielding deterministic $|\hat S - A| \le 1/R$ and acceptance probability $1$ for $R \ge \lceil 1/(\tau^2(1-A^2)) \rceil$.

5. **End-to-End Verification & Packaging:**
   - Implemented and executed `verify_all.py` (all 6 suites passed in $8.65\,\mathrm{s}$), including exact $2^n$-statevector honest quantum simulation at $n = 6, 8$ (with and without untouched qubits), scaling up to $n = 100, L = 400$, finite-precision gate perturbations up to $10^{-4}$, and Haar-random $U(8)$ negative controls.
   - Assembled `proof.md`, `README.md`, `verify_all.py`, `verification_output.txt`, `log.md`, `trace/session_trajectory_redacted.jsonl`, and `SHA256SUMS`; verified repository CI checks (`scripts/check_repo.py`) and zero-leak privacy audit.
