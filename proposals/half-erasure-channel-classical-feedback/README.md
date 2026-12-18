# Classical-Feedback-Assisted Quantum Capacity of the Half-Erasure Channel (`op_b65f246b98a6caf5`)

This directory contains a Physics Commons `[New problem]` proposal and reproducible calibration/verification suite for **QIQCOP `op_b65f246b98a6caf5`**: determining the exact feedback-assisted quantum transmission capacity $Q_{\leftarrow}(\mathcal{E}_{1/2})$ of the $50\%$ qubit erasure channel $\mathcal{E}_{1/2}$ when Bob may send unlimited noiseless classical feedback to Alice, while Alice and Bob share no prior entanglement and have no auxiliary forward classical channel.

## Problem Summary

Let $V : \mathbb{C}^2 \to \mathbb{C}^3$ be the isometric embedding $V|j\rangle = |j\rangle$ for $j \in \{0, 1\}$, and let $|e\rangle \in \mathbb{C}^3$ be the orthogonal erasure flag. The half-erasure channel $\mathcal{E}_{1/2} : \mathcal{L}(\mathbb{C}^2) \to \mathcal{L}(\mathbb{C}^3)$ acts on any operator $X$ as
$$\mathcal{E}_{1/2}(X) = \frac{1}{2} V X V^\dagger + \frac{1}{2}\operatorname{Tr}(X)\,|e\rangle\langle e|.$$
In an $n$-use adaptive feedback protocol transmitting $k_n$ logical qubits ($d_n = 2^{k_n}$) from Alice to Bob, Bob may maintain quantum memory, perform arbitrary quantum instruments on his accumulated systems, and send the resulting classical outcomes back to Alice over a noiseless backward classical channel; Alice may condition each subsequent channel input on all previously received feedback and her local quantum memory. With $\mathcal{T}_n$ the effective channel from Alice's input register $S$ to Bob's decoded register $\widehat{S}$ and $\Phi_{ZS}$ the maximally entangled reference-input projector, the entanglement infidelity is $\varepsilon_n = 1 - \operatorname{Tr}\bigl(\Phi_{Z\widehat{S}}(\operatorname{id}_Z \otimes \mathcal{T}_n)(\Phi_{ZS})\bigr)$, and $Q_{\leftarrow}(\mathcal{E}_{1/2})$ is the supremum of rates $r$ achievable with $\lim_{n\to\infty}\varepsilon_n = 0$ and $\liminf_{n\to\infty} k_n/n \ge r$.

- **Unassisted and forward-assisted baseline:** Because $\mathcal{E}_{1/2}$ is self-complementary ($\mathcal{E}_{1/2}^c = \mathcal{E}_{1/2}$) and hence antidegradable, no-cloning forces $Q(\mathcal{E}_{1/2}) = Q_{\rightarrow}(\mathcal{E}_{1/2}) = 0$ (`quant-ph/9701015`). Moreover, the reverse coherent information is negative at $p = 1/2$: $I_r(\mathcal{E}_{1/2}) = 1 - \frac{1}{2} - h_2(\frac{1}{2}) = -\frac{1}{2}$.
- **Best published bounds (Leung, Lim, and Shor, 2009, `arXiv:0710.5943`):**
  $$\frac{1}{4} \;\le\; Q_{\leftarrow}(\mathcal{E}_{1/2}) \;\le\; \frac{1}{3}.$$
  Coherent teleportation with automatic-repeat-request (ARQ) feedback (and coherent superdense coding with ARQ, both crossing at $p = 1/2$) achieves $1/4$ qubit per channel use, strictly improving the earlier $1/6$ entanglement-distribution-plus-teleportation baseline (`(1-p)/3`). An Azuma–Hoeffding martingale converse on the mutual information carried by delivered versus erased transmissions yields $Q_{\leftarrow}(\mathcal{E}_{1/2}) \le 1/3$.
- **Separation from two-way LOCC and entanglement distribution:** Allowing forward classical communication yields $Q_{\leftrightarrow}(\mathcal{E}_{1/2}) = E_{\leftarrow}(\mathcal{E}_{1/2}) = 1/2$ (`quant-ph/9701015`, `arXiv:0808.0210`, `arXiv:1510.08863`), which is strictly above $1/3$.

## Files

- `verify.py`: Self-contained Python 3 (`numpy`, `scipy`) verification and candidate-checking suite (`< 0.1 s`).
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and primary-source audit trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons `[New problem]` title and 12-heading issue body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the built-in self-tests:
```bash
python3 -B verify.py
```

Validate a claimed rate or finite-block CPTP effective channel in JSON format:
```bash
python3 -B verify.py --check-json candidate.json
```
