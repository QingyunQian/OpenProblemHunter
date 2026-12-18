# Unrestricted Quantum Time–Space Tradeoff for Collision Finding (`op_0ff53a57552ddd7f`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_0ff53a57552ddd7f`**: determining whether every unrestricted quantum collision-finding algorithm satisfies the optimal time–space tradeoff $T^2 S = \Omega(N \log N)$.

## Problem Summary

Let $f : [N] \to [N]$ be drawn uniformly at random and accessed via a coherent value oracle $\mathcal{O}_f |x, y\rangle = |x, (y + f(x)) \bmod N\rangle$. A quantum algorithm (possibly using intermediate measurements) makes $T$ oracle queries, retains at most $S$ qubits of total workspace at every step (counting all quantum registers and any classical data retained for later use, while excluding external oracle storage), and must output distinct $x, x' \in [N]$ with $f(x) = f(x')$ with probability at least $2/3$.

- **Best known upper bounds:** The Brassard–Høyer–Tapp (BHT) algorithm (`quant-ph/9705002`) with table size $1 \le r \le N^{1/3}$ achieves $T = O(r + \sqrt{N/r})$ and $S = O(r \log N)$, yielding $T^2 S = O(N \log N)$ across the entire interpolation from memoryless Grover search ($S = O(\log N)$, $T = \Theta(\sqrt{N})$) to query-optimal BHT ($T = O(N^{1/3})$, $S = O(N^{1/3} \log N)$). Reducing quantum memory to $O(\log N)$ while keeping classical memory (QRACM) yields $T = \widetilde{O}(N^{2/5})$ and $S_{\mathrm{classical}} = \widetilde{O}(N^{1/5}\log N)$ (Chailloux–Naya-Plasencia–Schrottenloher 2017, `eprint:2017/847`), which still satisfies $T^2 S = \widetilde{O}(N \log N)$ when total retained storage $S$ counts classical memory.
- **Best known unrestricted lower bounds:** $T = \Omega(N^{1/3})$ without space constraints (Aaronson–Shi 2004 for $2$-to-$1$ functions; Zhandry 2015, `arXiv:1312.1027`, Theorem 1.1 for random functions), and $T^3 S = \Omega(K^3 N)$ for finding $K$ disjoint collision pairs (Hamoudi–Magniez 2023, `arXiv:2002.08944v5`, Theorem 6.1), which at $K = 1$ gives only $T^3 S = \Omega(N)$—weaker than $T = \Omega(N^{1/3})$ whenever $S = \Omega(\log N)$ and far short of $T^2 S = \Omega(N \log N)$.
- **Label-symmetric resolution and barrier:** Magniez and Zur (`arXiv:2609.10808v2`, Theorem 4.19 & Section 5.3) proved $T = \Omega(N^{1/3})$ and $T^2 S = \Omega(N \log N)$ (with explicit bound $T^2 S \ge \frac{N \log_2 N}{108}$) for **label-symmetric** quantum algorithms, leaving the unrestricted case open in Section 1.4. Ding and Zhandry (`arXiv:2611.00609v1`, Sections 4–5) gave an elementary proof of the label-symmetric quantum tradeoff via Compressed Oracle Duality and proved a classical label-symmetric bound $TS = \Omega(N \log N)$, which unrestricted classical algorithms such as Pollard's rho / van Oorschot–Wiener beat with $TS = O(\sqrt{N}\log N)$ by breaking label symmetry.
- **Open question:** Does $T^2 S = \Omega(N \log N)$ hold for *every* unrestricted quantum collision-finding algorithm, or can label-asymmetric quantum algorithms achieve $T^2 S = o(N \log N)$?

## Files

- `verify.py`: Deterministic pure Python 3 standard library calibration and verification suite (`< 0.5 s`).
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft GitHub issue title and 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and verification suite:
```bash
python3 -B verify.py
```
