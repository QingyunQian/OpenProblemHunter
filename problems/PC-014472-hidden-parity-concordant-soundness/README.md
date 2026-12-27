# PC-014472 — Refutation of Agreement-Only Soundness for the Hidden-Parity Concordant Circuit

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

## Summary

We answer Physics Commons problem **PC-14472** (`PC-014472`, *Agreement-only soundness for the hidden-parity concordant circuit*, based on B. K. Das and L. Priyadarshi, [arXiv:2610.08185v3](https://arxiv.org/abs/2610.08185)) in the **negative (No)**.

For every even $n \ge 6$ with $0 < \theta < \pi/8$ (which holds deterministically for all sufficiently large $n$ since $\theta = \Theta(1/\sqrt{n}) \to 0$) and every valid compiled circuit instance $\{G_t, b_t\}_{t=1}^L$ and tilted basis $M$, we give an explicit classical decompilation and sampling algorithm running in time $O(L + R n) = O(R n) = \mathrm{poly}(n)$ whose empirical agreement statistic $\hat S$ has the **exact same probability distribution** (total variation distance $0$) as the honest quantum device—even when an arbitrary subset of qubits is left untouched by the circuit. Consequently, the acceptance-probability gap is **identically zero** (and when all qubits are touched, a greedy discrepancy-balancing variant achieves acceptance probability $1$ for all $R \ge \lceil 1/(\tau^2(1-A^2)) \rceil$). Furthermore, the same i.i.d. classical server simultaneously reproduces the honest weighted collision statistic $Z_w$ of `arXiv:2610.08185v3`, refuting the secret-hiding property (Definition 4) for the explicit Appendix C construction.

### Mechanism of the Proof

1. **Exact Clifford–$\mathrm{CCZ}$ factorization:** Every three-qubit sector unitary satisfies $B_t = L_u^\dagger (I_2 \otimes W) \mathrm{CCZ} L_u$ where $W = \mathrm{CZ}(H \otimes H)$ and $L_u \in GL(3, \mathbb{F}_2)$ maps each coset in lexicographic order.
2. **Single-gate local $Z$-frame recovery with universal spectral gap $\ge 1/2$:** For each gate $G_t$ and local input slot $i \in \{0, 1, 2\}$, an explicit $3 \times 3$ real symmetric matrix $M_1^{(i)}(G_t)$ built from output operator-Schmidt Gram matrices is left-$U(2)^{\otimes 3}$-invariant (canceling both $U_t$ and the affine shift $c_t$), right-$SO(3)$-covariant, strictly diagonal in the secret input basis $U_{t-1, (b_t)_i}$, and satisfies $\lambda_z - \max(\lambda_x, \lambda_y) \ge 1/2$ across all $(u, K_t, c_t, i)$—proved purely analytically via stabilizer non-productness of $M(|0\rangle \otimes \mathrm{CZ}|++\rangle)$.
3. **Deterministic layerwise parity identification:** Conjugating the $7$ recovered input $Z$-products through $G_t$ yields $7$ exact rank-$1$ tensor products; $v = u_{t-1}|_{b_t}$ is the unique vector producing a pure $Z$-product in $U_t$, separated from all $6$ wrong vectors by $\cos(2\theta) > 1/\sqrt{2} > \sin(2\theta)$ against the next gate's recovered input $Z$-axis or $M_q Z M_q^\dagger$.
4. **Sign-exact forward propagation and untouched-qubit Born simulation:** Forward-propagating $Z^{s|_{\mathcal{T}}} \otimes I_{\mathcal{U}}$ through $G_1, \dots, G_L$ in $O(L)$ time yields $u_L|_{\mathcal{T}}$, $\beta_L$, and $A_{\mathcal{T}}$ exactly; on untouched qubits $\mathcal{U}$, exact single-qubit Born sampling $|\langle y_{r, q} | M_q^\dagger | x_{r, q} \rangle|^2$ supplies the exact missing visibility factor $A_{\mathcal{U}}$ without knowing $s|_{\mathcal{U}}$.

## Contents

- [proof.md](proof.md) — Complete, self-contained analytical proof (Lemmas 1–5, Theorem 1, Corollaries 1–2).
- [verify_all.py](verify_all.py) — Standalone Python/NumPy/SciPy verification script (6 test suites: exact algebra, exhaustive $3{,}528$-case spectral gap, exhaustive $1{,}176$-case sector separation, full $2^n$-statevector honest quantum vs classical Monte Carlo, large-$n$ scaling up to $n = 100$ with untouched qubits and noise, and Haar-random negative controls).
- [verification_output.txt](verification_output.txt) — Complete stdout output from running `verify_all.py`.
- [log.md](log.md) — Chronological research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Redacted structured session trajectory.
- [SHA256SUMS](SHA256SUMS) — SHA-256 integrity manifest for all files in this directory.

## Reproduction

Requires Python 3.10+, NumPy, and SciPy:

```sh
shasum -a 256 -c SHA256SUMS
python3 verify_all.py
```

## License

Text and data are released under CC BY 4.0; code (`verify_all.py`) is released under Apache-2.0.
