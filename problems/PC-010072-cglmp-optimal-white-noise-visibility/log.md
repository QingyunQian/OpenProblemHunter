# Work Log — PC-010072

## Timeline of Discovery and Verification

1. **Literature & Problem Review:**
   - Checked `OpenRSI-Foundation/physics-commons` for existing submissions on `PC-10072` / `PC-010072` (none found).
   - Opened arXiv:quant-ph/0504166 (Krüger & Werner 2005) and the `IQOQI-OQP-27` theorem files (`README.md`, `clauses/LEDGER.md`, `clauses/noise-dkz-threshold/THEOREM.md`, `clauses/noise-covariant/THEOREM.md`, `clauses/noise-complete-vn/THEOREM.md`, `clauses/noise-literal/THEOREM.md`).
   - Noted two structural anchors:
     - Every uniform-marginal $(2,2,d,d)$ correlation satisfies $v_c \ge 1/2$ (two-model mixture).
     - The DKZ visibility threshold $v_c(\mathrm{DKZ}_d) = 2/I_{\mathrm{ME}}(d)$ stays bounded away from $1/2$, converging to $\pi^2/(16 G) \approx 0.67344$ as $d \to \infty$.

2. **Discovery of Concentration-of-Measure Counterexamples:**
   - Analyzed $k$-fold parallel tensor products of qubit measurements on $|\Phi_{2^k}\rangle = |\Phi_2\rangle^{\otimes k}$, where the Born table depends only on the Hamming distance $d_H(a, b)$ and concentrates around $\operatorname{Bin}(k, p_{xy})$ while white noise concentrates around $\operatorname{Bin}(k, 1/2)$.
   - First tested a single-threshold asymmetric Hamming-distance triangle inequality $B \le 2$ with $\phi_1 + \phi_2 + \phi_3 = \pi/2$, which achieved $v_c \to 2/3 \approx 0.66667 < 0.67344$ (beating DKZ at $k = 200$, $v_c \le 0.67302$).
   - Improved to the symmetric two-threshold Bell inequality $B_{k,t,s} = \sum_{x,y}(\Pr[N_{xy}\le t] + \Pr[N_{xy}\le s]) \le 6$ ($3t + s < k$) on standard $\mathrm{CHSH}^{\otimes k}$, proving $v_c(\mathrm{CHSH}^{\otimes k}) \to 1/2$ exponentially fast (beating DKZ at $k = 555$ with $v_c \le 0.67330$, reaching $0.60446$ at $k = 1000$, $0.53870$ at $k = 2000$, and $0.50288$ at $k = 5000$).
   - Observed that lifting to a direct sum of $q$ identical $\mathrm{CHSH}^{\otimes k}$ blocks with off-block weight $c$ drives $B(u) \to 4c$ algebraically without needing $s > k/2$, dramatically reducing the counterexample dimension. Solving the exact finite-$q$ symmetric LP over all realizable 4-tuples $(N_1, N_2, N_3, N_4)$ identified the optimal integer weights $g = (6, 6, 4, 2, 0, 0, 0, 0)$ ($c = 3, L = 18$) at $k = 7$ ($M = 128$), yielding:
     - Concrete counterexample at $d = 1408 = 11 \times 128$ with exact $\mathbb{Q}(\sqrt{2})$ bound $v_c \le 0.67292565 < 0.673 < \pi^2/(16 G)$.
     - Universal disproof for **every integer $d \ge 5760$** via $d = 128 q + r$ ($0 \le r < 128$) with identity basis on $\mathbb{C}^r$.
     - Exact all-$d$ asymptotic theorem $\lim_{d\to\infty} v_c^*(d) = 1/2$ via $k(d) = \lfloor \frac{1}{2}\log_2 d \rfloor$.

3. **Self-Contained Elementary Lower Bound on $v_c(\mathrm{DKZ}_d)$:**
   - To eliminate all reliance on external theorem repositories, constructed an explicit four-family closed-form covariant local hidden-variable model on $\mathcal{H}_d = \{n_1+n_2+n_3+n_4 \equiv d-1 \pmod d\}$ (Blocks $C_0, C_m, C_{\mathrm{mid}}, B(R), A$), proving purely analytically that
     $$v_c(\mathrm{DKZ}_d) \ge \frac{1}{2 - 4 S(d)} > \frac{\pi^2}{16 G} \approx 0.6734426260$$
     for every $d \ge 3$ (via the partial-fraction expansion of $\csc^2(\pi x)$ and Catalan's constant identity).

4. **Verification Suite (`verify_all.py`):**
   - Implemented 7 independent verification modules covering exact rational enclosures of $\pi, G, \pi^2/(16G)$, verbatim DKZ basis checks and full $d^4$-strategy LHV reconstruction ($d = 3, \dots, 8$) plus link-law checks up to $d = 5760$, Haar-random Lemma 1 checks, exact $\mathbb{Q}(\sqrt{2})$ and direct $1408 \times 1408$ matrix Born-rule checks at $d = 1408$, exact $\mathbb{Q}(\sqrt{2})$ certification of all $d \ge 5760$, exact $\mathbb{Z}[\sqrt{2}]$ certification of pure $\mathrm{CHSH}^{\otimes k}$ up to $k = 5000$, and negative/tamper controls.
   - All 7 modules passed cleanly with zero discrepancies.
