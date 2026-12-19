# Quantum LDPC Stabilizer Codes at the Pauli Hashing Bound (`op_4830398d0c2feb5f`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_4830398d0c2feb5f`**: classifying the single-qubit memoryless Pauli channels $\Lambda_{\mathbf{p}}$ over which uniformly bounded-weight, bounded-degree quantum LDPC stabilizer codes can reliably attain (or surpass) the exact unassisted Pauli hashing rate $R_{\mathrm{hash}}(\mathbf{p}) = \max\{0, 1 - H(\mathbf{p})\}$.

## Problem Summary

For a probability vector $\mathbf{p} = (p_I, p_X, p_Y, p_Z) \in \Delta_3$, define the single-qubit memoryless Pauli channel
$$\Lambda_{\mathbf{p}}(\rho) := \sum_{P \in \{I, X, Y, Z\}} p_P P \rho P, \qquad R_{\mathrm{hash}}(\mathbf{p}) := \max\{0,\, 1 - H(\mathbf{p})\},$$
where $H(\mathbf{p}) := -\sum_P p_P \log_2 p_P$. A sequence of qubit Pauli stabilizer codes $\{[[n, k_n]]\}$ ($n \to \infty$, CSS or non-CSS, possibly degenerate) is uniformly $(w, v)$-LDPC if there exist constants $w, v \in \mathbb{N}$ independent of $n$ such that every code admits a stabilizer generating set in which each generator acts nontrivially on at most $w$ qubits and each physical qubit participates in at most $v$ generators.

- **Open question:** For which Pauli probability vectors $\mathbf{p} \in \Delta_3$ do there exist constants $w, v$ (which may depend on $\mathbf{p}$), a uniformly $(w, v)$-LDPC stabilizer code family $\{[[n, k_n]]\}$, isometric stabilizer encodings $\mathcal{E}_n$, and unassisted CPTP decoders $\mathcal{D}_n$ such that
  $$\liminf_{n \to \infty} \frac{k_n}{n} \ge R_{\mathrm{hash}}(\mathbf{p}) \qquad \text{and} \qquad F_e\!\left(2^{-k_n} I_{2^{k_n}},\, \mathcal{D}_n \circ \Lambda_{\mathbf{p}}^{\otimes n} \circ \mathcal{E}_n\right) \longrightarrow 1?$$
- **Known boundary structure:**
  - *Impossibility on single-Pauli (dephasing) edges:* For $\mathbf{p} = (1-q, 0, 0, q)$ with $0 < q < 1/2$ (and Clifford-equivalent bit-flip / $Y$-flip channels), fixed maximum generator weight $w$ enforces $R \le 1 - h_2(q)/h_w < 1 - h_2(q) = R_{\mathrm{hash}}(\mathbf{p})$, accounting for arbitrary non-CSS stabilizer degeneracy (`Guo 2026`, QOP `#41` item E).
  - *Attainment where finite-block degeneracy beats hashing:* Besides the trivial $R_{\mathrm{hash}}(\mathbf{p}) = 0$ region, wherever a finite-block degenerate inner stabilizer code achieves coherent-information rate strictly exceeding $R_{\mathrm{hash}}(\mathbf{p}) > 0$—such as the 5-qubit repetition code on depolarizing noise for $p \in (0.1891460254, 0.1892896249)$—concatenation with Leverrier–Zémor quantum Tanner outer codes yields uniformly bounded-weight/bounded-degree qLDPC stabilizer codes surpassing $R_{\mathrm{hash}}(\mathbf{p})$.
  - *Open interior:* Across low-noise interior Pauli channels (such as depolarizing noise $\mathbf{p} = (1-p, p/3, p/3, p/3)$ for $p \in (0, 0.188)$), where no degenerate scheme is known to exceed $R_{\mathrm{hash}}(\mathbf{p})$, exact attainment vs. a strict fixed-weight penalty remains open.

## Files

- `verify.py`: Pure Python 3 standard library calibration and symplectic stabilizer/Pauli verifier (`0.2101 s` runtime) with `--check-json` mode.
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and benchmark suite:
```bash
python3 verify.py
```

Check a candidate stabilizer code parity-check pair `(HX, HZ)` (and optional `p_vec`):
```bash
python3 verify.py --check-json candidate.json
```
