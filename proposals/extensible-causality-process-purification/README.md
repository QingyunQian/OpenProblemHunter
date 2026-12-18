# Proposal: Extensible Causality and Process Purification

Lightweight calibration and candidate-screening package accompanying the OpenRSI Physics Commons `[New problem]` proposal asking whether every finite-dimensional extensibly causal process matrix is purifiable ($\mathrm{EC}_N \subseteq \mathrm{Pur}_N$).

## Contents

- `issue.md` — Formatted Physics Commons `[New problem]` proposal draft (12-heading schema).
- `title.txt` — Exact proposed GitHub issue title.
- `verify.py` — Standalone Python 3 verification and candidate-screening script (`numpy`). Verifies:
  1. **Pure and purifiable benchmark processes** (`arXiv:1611.08535v4` Def. 1–2, Thm. 1, Sec. 6): definite-order channel $|w_{\mathrm{channel}}\rangle\langle w_{\mathrm{channel}}|$, bipartite quantum SWITCH $|w_{\mathrm{switch}}\rangle\langle w_{\mathrm{switch}}|$ (unitarity of $U_{\mathrm{switch}} \in U(16)$, preservation of random local unitaries, and causally separable marginal $\operatorname{Tr}_F$), and the tripartite deterministic process $|w_{\mathrm{det}}\rangle\langle w_{\mathrm{det}}|$ ($U_{\mathrm{det}} \in U(64)$, $L_V^{(3)}$ validity, and deterministic winning probability $1 > 3/4$ on the tripartite causal game, witnessing $\mathrm{Pur}_3 \not\subseteq \mathrm{EC}_3$).
  2. **The Araújo–Feix–Navascués–Brukner purifiability invariant $d_{\max}(W)$** (`arXiv:1611.08535v4` Sec. 4–5): exact reproduction of $\operatorname{rank}=8, d_{\max}=5$ for $W_{\mathrm{OCB}}$ (certified non-purifiable), $\operatorname{rank}=11, d_{\max}=10$ for $W_{\max}$ (certified non-purifiable), $\operatorname{rank}=12, d_{\max}=17$ for $W_{\mathrm{opt}}$ (inconclusive), and $\operatorname{rank}=16, d_{\max}=41$ for $(1-\kappa)W_{\mathrm{opt}} + \kappa \mathbb{I}^\circ$ at $\kappa = 10^{-3}$ (inconclusive).
  3. **Causal model vs. causal nonseparability of $W_{\mathrm{opt}}$** (`arXiv:1604.03391`): explicit convex decomposition of $W_{\mathrm{opt}}^{T_B}$ into $A \prec B$ and $B \prec A$ causally ordered processes, and verification via the analytic causal witness $S_W$ that $R_r(W_{\mathrm{opt}}) = 4/\sqrt{3} - 2 \approx 0.309401$, so $(1-\kappa)W_{\mathrm{opt}} + \kappa \mathbb{I}^\circ$ remains causally nonseparable (and hence non-purifiable for trivial $P,F$ by `arXiv:2003.05682v5` Corollary 1 and `arXiv:2002.12157`) for all $\kappa < (4 - 2\sqrt{3})/(4 - \sqrt{3}) \approx 0.236292$.
  4. **Negative controls** rejecting signaling-loop operators ($L_V(W) \ne W$), non-PSD operators, and rank-1 non-unitary isometric processes.
  5. **`--check-npz <file.npz>` screening mode** (with positive and negative self-tests) validating process-matrix constraints, $d_{\max}(W)$ obstruction, causal-witness nonseparability certificates, and explicit rank-1 unitary purifications $S$.
- `verification_output.txt` — Verbatim stdout of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl` — Redacted research and verification trajectory.
- `SHA256SUMS` — SHA-256 digests of `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.

## Reproduction

```bash
python3 -B verify.py
# Optional candidate screening (expects 'W', optional 'dims', 'S', 'dims_S', 'witness'):
python3 -B verify.py --check-npz candidate.npz
```

## Primary References

- O. Oreshkov and C. Giarmatzi, *Causal and causally separable processes*, New J. Phys. **18**, 093020 (2016), https://arxiv.org/abs/1506.05449.
- A. Feix, M. Araújo, and Č. Brukner, *Causally nonseparable processes admitting a causal model*, New J. Phys. **18**, 083040 (2016), https://arxiv.org/abs/1604.03391.
- M. Araújo, A. Feix, M. Navascués, and Č. Brukner, *A purification postulate for quantum mechanics with indefinite causal order*, Quantum **1**, 10 (2017), https://arxiv.org/abs/1611.08535.
- J. Barrett, R. Lorenz, and O. Oreshkov, *Cyclic quantum causal models*, https://arxiv.org/abs/2002.12157.
- W. Yokojima, M. T. Quintino, A. Soeda, and M. Murao, *Consequences of preserving reversibility in quantum superchannels*, Quantum **5**, 441 (2021), https://arxiv.org/abs/2003.05682.
- W. Wei and S. Pang, *Extensibly causally separable processes admit realizations as quantum circuits with classical control of causal order*, https://arxiv.org/abs/2609.18559.
- QIQCOP Zoo catalog pointer: `op_a9d8fc135ea71ca1`, https://qiqc-op.com/problem/op_a9d8fc135ea71ca1/.
