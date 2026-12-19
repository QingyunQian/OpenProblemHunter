# Bidirectional Classical-Communication Cost of Bipartite Channel Simulation (`op_6006e574028a48fd`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_6006e574028a48fd`**: determining the asymptotic exact and vanishing-error bidirectional classical-communication costs of simulating a general finite-dimensional bipartite quantum channel with non-signalling assistance.

## Problem Summary

Let $\mathcal{N} \in \mathrm{CPTP}(A_0 B_0 \to A_1 B_1)$ be a finite-dimensional bipartite quantum channel shared between Alice ($A_0, A_1$) and Bob ($B_0, B_1$). Using the symmetric bidirectional classical noiseless swap channel $\Upsilon_m$ transmitting one $m$-ary classical message simultaneously in each direction ($\log_2 m$ bits from Alice to Bob and $\log_2 m$ bits from Bob to Alice) together with arbitrary non-signalling bipartite superchannels $\Theta$ (Zhu–Zhao–Wang `IEEE Trans. Inf. Theory` **71**, 6041–6060, 2025, `arXiv:2408.02506v2`, Definitions 3, 9, and 10), define the one-shot $\varepsilon$-error cost
$$S^{(1)}_{\leftrightarrow,\varepsilon}(\mathcal{N}) := \log_2 \inf\Bigl\{m \in \mathbb{N} : \inf_{\Theta} \tfrac{1}{2}\|\Theta(\Upsilon_m) - \mathcal{N}\|_\diamond \le \varepsilon\Bigr\}$$
and its asymptotic exact and vanishing-error rates $S_{\leftrightarrow,0}(\mathcal{N}) := \lim_{n\to\infty}\frac{1}{n}S^{(1)}_{\leftrightarrow,0}(\mathcal{N}^{\otimes n})$ and $S_{\leftrightarrow}(\mathcal{N}) := \lim_{\varepsilon\downarrow 0}\limsup_{n\to\infty}\frac{1}{n}S^{(1)}_{\leftrightarrow,\varepsilon}(\mathcal{N}^{\otimes n})$.

- **Open question:** Determine exact characterizations (and whether single-letter formulas exist) for $S_{\leftrightarrow,0}(\mathcal{N})$ and $S_{\leftrightarrow}(\mathcal{N})$ for general bipartite quantum channels. In particular, does $S_{\leftrightarrow,0}(\mathcal{N})$ equal the regularized bidirectional max-relative entropy $\lim_{n\to\infty}\frac{1}{n}\mathfrak{D}^{\leftrightarrow}_{\max}(\mathcal{N}^{\otimes n})$, is $\mathfrak{D}^{\leftrightarrow}_{\max}$ additive under tensor products, and is there an achievability theorem matching the known smooth-max or relative-entropy converses for $S_{\leftrightarrow}(\mathcal{N})$?
- **Best known results:**
  - *Point-to-point & one-way bipartite benchmarks:* The entanglement-assisted quantum reverse Shannon theorem settles point-to-point channel simulation (`BDHSW14`, `BCR11`), and Zhu–Zhao–Wang (`ZZW25`, Theorems 6, 11, and 12) completely determine the asymptotic exact *one-way* cost of a bipartite channel as the additive quantity $S_{\to,0}(\mathcal{N}) = \mathfrak{D}^{\to}_{\max}(\mathcal{N})$.
  - *Bidirectional converses and one-shot SDP (`ZZW25`, Theorems 7, 10, 14, and 15):* In the bidirectional setting, only a one-shot exact SDP (`Theorem 10`), the one-shot converse $S^{(1)}_{\leftrightarrow,\varepsilon}(\mathcal{N}) \ge \mathfrak{D}^{\leftrightarrow,\varepsilon}_{\max}(\mathcal{N})$ (`Theorem 7`), the additive single-letter exact lower bound $S_{\leftrightarrow,0}(\mathcal{N}) \ge -\min\{H_{\min}(A|B)_{\mathcal{N}}, H_{\min}(B|A)_{\mathcal{N}}\}$ (`Theorem 14`), subadditivity of $\mathfrak{D}^{\leftrightarrow}_{\max}$ (`Lemma 5`), and the regularized relative-entropy converse $S_{\leftrightarrow}(\mathcal{N}) \ge \lim_{n\to\infty}\frac{1}{n}\mathfrak{D}^{\leftrightarrow}(\mathcal{N}^{\otimes n})$ (`Theorem 15`) are known. No general bidirectional achievability bound or additivity proof for $\mathfrak{D}^{\leftrightarrow}_{\max}$ is known.

## Files

- `verify.py`: Deterministic NumPy/SciPy calibration and primal-dual certificate suite (`0.1964 s` runtime).
- `verification_output.txt`: Verbatim output of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and verification suite:
```bash
python3 -W error -B verify.py
```
