# Research and Verification Log (`PC-005161`)

## 1. Problem Framing and Literature Audit
- Opened and read the LaTeX source of Ho–Mori–Abanin–Dalla Torre (`arXiv:2212.00041`) to lock the exact setup: periodic $k$-local Hermitian lattice Hamiltonian $H(t) = \sum_{|X|\le k} h_X(t)$ ($H(t+T) = H(t)$, $T = 2\pi/\Omega$), local interaction norm $\Lambda = \max_{t\in[0,T]} \max_i \sum_{X:|X|\le k,\, i\in X} \|h_X(t)\|$, baseline Theorems 1–2, and the open problem in Section 7 asking whether multiple conservation laws can strengthen rigorous Floquet prethermalization bounds.
- Opened and read the foundational rigorous proofs in Mori–Kuwahara–Saito (`arXiv:1509.03968`, including Supplementary Material, locking the exact baseline exponent $c_{\mathrm{MKS}} = \frac{\ln 2}{16\pi k}$), Kuwahara–Mori–Saito (`arXiv:1508.05797`), and Abanin–De Roeck–Ho–Huveneers (`arXiv:1509.05386`, `arXiv:1510.03405`), plus metadata/abstracts of Ho–De Roeck (`arXiv:2011.14583`) and Sala–Rakovszky–Verresen–Knap–Pollmann (`arXiv:1904.04266`).

## 2. Elimination of Non-Genuine Mechanisms
Before constructing the theorem, we explicitly tested and rejected five non-genuine / cheating mechanisms:
1. Adding commuting terms $\sum_a \mu_a Q_a$ to inflate $\Lambda$ without affecting dynamics.
2. Grouping $M$ decoupled or weakly coupled sites into a single super-site to inflate $\Lambda$ by $M$.
3. Including $O(\Omega)$ static fields $\Omega Q_a$ outside $\Lambda$ (violating fixed $\Lambda \ll \Omega$).
4. Using dynamical time-glide symmetries $P^\dagger H(t) P = H(t + T/p)$ ($P^p = I$): explicit computation in Sambe space showed the minimum quasienergy gap between $P$-sectors scales as $\frac{2\pi/p}{2\pi/(p\Omega)} = \Omega$, so the $p$ factors cancel unless the drive already oscillated at frequency $p\Omega$.
5. Restricting to integrable or strongly fragmented Krylov sectors with $O(1)$ energy bandwidth (unable to absorb energy).

## 3. Core Mathematical Discovery: Algebraic Charge-Forcing + Two-Parameter Active-Support Renormalization
- **Algebraic Charge-Forcing (Lemma 1):** On a lattice with non-degenerate local charge operators $q_i$ defining Abelian subalgebras $\mathcal{C}_i = \{A : [A, q_i] = 0\}$ and $\mathcal{D}_S = \bigotimes_{i \in S} \mathcal{C}_i$:
  - In **Class I** ($M$ sublattice charges $Q_a = \sum_{i\in\Gamma_a} q_i$), every rainbow interaction $h_X(t)$ ($|X \cap \Gamma_a| \le 1$ $\forall a$, which for $k=2$ is every inter-sublattice bond) is algebraically forced into $\mathcal{D}_X$.
  - In **Class II** ($M$ multipole charges $Q_r = \sum_x x^r q_x$, $0 \le r \le M-1$), Vandermonde full-column-rank invertibility forces every $h_X(t)$ with $|X| \le M$ (hence every term of diameter $\le M-1$) into $\mathcal{D}_X$.
  - In **Class III** (quasi-conserved charges), adding arbitrary charge-breaking $k$-local terms of norm $\eta \Lambda$ simply shifts $\epsilon \mapsto \epsilon_{\mathrm{sym}} + \eta$.
- **Active-Support Commutator Algebra (Lemma 2):** For $\mathcal{A}(A; S) = \mathcal{B}_A \otimes \mathcal{D}_{S \setminus A}$, $[Z_1, Z_2] = 0$ whenever $(S_1 \cap A_2) \cup (A_1 \cap S_2) = \emptyset$, and $[Z_1, Z_2] \in \mathcal{A}(A_1 \cup A_2; S_1 \cup S_2)$. In particular, commutators with strictly $k$-local diagonal $D$ ($A_1 = \emptyset$) do **not** enlarge active support.
- **Two-Parameter Active-Support ADHH Proof (Lemma 3 & Theorem 1):** Defining $\|Z\|_{\kappa, \mu} = \max_i \sum_{A\subset S,\, i\in S} e^{\kappa|S| + \mu|A|} \sup_t \|Z_{A,S}(t)\|$ and shrinking $(\kappa_j, \mu_j)$ uniformly over $n_*$ steps (eliminating all $\log^3(\Omega/\Lambda)$ losses while eliminating $D_{\mathrm{osc}}(t)$ exactly in Step 0), we proved that $\|[D_{\mathrm{stat}}, W]\|_{\kappa', \mu'}$ depends only on $1/\delta\mu$ (never $1/\delta\kappa$). Balancing $\kappa_0 = v/k$ and $\mu_0 = u/k \sim \frac{1}{k}\ln(1/\epsilon)$ yields the explicit rigorous exponent
  $$c(\epsilon) = \frac{7}{32\pi e k \, H_*(\epsilon, C_0)} = \frac{7}{32\pi e k}\ln\!\left(\frac{1}{\epsilon}\right)(1 - o(1)),$$
  strictly surpassing $c_{\mathrm{MKS}}$ for $\epsilon \le 10^{-3}$ and growing unboundedly as $\Theta(\ln M)$ (uniform/power-law $M$-sublattice) or linearly as $\Theta(\mu M)$ (exponential envelope $M$-sublattice and $M$-multipole classes) uniformly in $N$ at fixed $(\Omega, \Lambda, k)$.

## 4. Verification and Iterative Refinements
- Caught and corrected three subtle details during proof and verification auditing:
  1. Corrected factor-of-2 counting in the general two-parameter commutator bound Lemma 3(1) ($\frac{4}{e}$ instead of $\frac{2}{e}$) and verified the $4 \times 2 \times 2 \times 2 = 32$ coefficient in $C_{\mathrm{drift}}$.
  2. In exact ED of Class I ($k=2$ qubit chain), initially observed accidental $\mathbb{Z}_2$ spin-flip degeneracies depressing $\langle r \rangle$; adding tiny zero-charge-projection site fields ($\sum_{i\in\Gamma_a} h_i = 0$, strictly counted in $\Lambda = 1$) lifted the degeneracy and confirmed Wigner-Dyson level repulsion ($\langle r \rangle \approx 0.40\text{--}0.54$) alongside genuine heating and $> 2000\times$ heating suppression from $M=1$ to $M=4$ at fixed $N=12, k=2, \Lambda=1, \Omega=2.5$.
  3. In exact ED of Class II ($M=2$ dipole-conserving chain), 4-site diameter-3 moves alone exhibited strong Hilbert-space fragmentation (`dim = 20` on $N = 12$, consistent with `arXiv:1904.04266`); adding $k=4$ diameter-4 dipole moves $|01\cdot 10\rangle \leftrightarrow |10\cdot 01\rangle$ restored weak fragmentation (`dim = 151/169` on $N = 14$), confirming strong energy absorption at $\Omega = 0.8$ and rapid suppression at larger $\Omega$.
- All five modules of `verify_all.py` pass cleanly with exit code `0` (`verification_output.txt`).
