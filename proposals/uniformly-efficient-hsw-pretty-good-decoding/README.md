# Uniformly Efficient HSW Pretty-Good Decoding (`op_2c9c3abb0983004c`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_2c9c3abb0983004c`**: determining whether Holevo–Schumacher–Westmoreland (HSW) codebooks operating at every rate below their ensemble Holevo information can be paired with uniform polynomial-cost quantum circuits approximating the canonical typical-projector square-root (pretty-good) measurement.

## Problem Summary

Fix an efficiently implementable finite-dimensional memoryless quantum channel $\mathcal{N}: \mathcal{L}(\mathcal{H}_A) \to \mathcal{L}(\mathcal{H}_B)$ and an efficiently preparable finite input ensemble $\{p(x), \phi_x^A\}_{x \in \mathcal{X}}$ with positive Holevo information $\chi(\mathcal{N}, p) := I(X; B)_\omega > 0$, where $\omega_{XB} := \sum_x p(x) |x\rangle\!\langle x|_X \otimes \mathcal{N}(\phi_x^A)$ and $\bar{\rho}^B := \sum_x p(x) \mathcal{N}(\phi_x^A)$. For any fixed rate $0 < R < \chi(\mathcal{N}, p)$ and sufficiently small typicality parameter $\delta > 0$, a length-$n$ codebook $\{x^n(m)\}_{m=1}^{M_n}$ ($n^{-1}\log_2 M_n \to R$) defines channel output states $\rho_m^{B^n} := \bigotimes_{i=1}^n \mathcal{N}(\phi_{x_i(m)}^A)$, HSW detection operators $\Gamma_{m,n} := \Pi_{\bar{\rho}, \delta}^{(n)} \Pi_{m, \delta}^{(n)} \Pi_{\bar{\rho}, \delta}^{(n)}$, aggregate operator $G_n := \sum_{m=1}^{M_n} \Gamma_{m,n}$, and the square-root (pretty-good) POVM
$$\Lambda_{m,n} := G_n^{-1/2} \Gamma_{m,n} G_n^{-1/2} \quad (1 \le m \le M_n), \qquad \Lambda_{0,n} := I_{B^n} - \sum_{m=1}^{M_n} \Lambda_{m,n},$$
using the Moore–Penrose inverse square root on $\operatorname{supp}(G_n)$.

- **Open question:** Under a uniform polynomial-size coherent access model $(C_n, O_n, U_{\Gamma,n})$ (providing codeword lookup, coherent codeword-state purification, and controlled block encoding of $\Gamma_{m,n}$, together with their inverses), can succinct codebook families and uniform quantum decoder circuits realizing POVMs $\{\widetilde{\Lambda}_{j,n}\}_{j=0}^{M_n}$ be constructed for every such instance with gate and oracle complexity $\operatorname{poly}(n, \log M_n, \log(1/\varepsilon))$ so that the message-averaged total variation error satisfies $\Delta_n := \frac{1}{2M_n}\sum_{m=1}^{M_n}\sum_{j=0}^{M_n} |\operatorname{Tr}[(\widetilde{\Lambda}_{j,n} - \Lambda_{j,n})\rho_m^{B^n}]| \le \varepsilon$ for every $\varepsilon \in (0, 1/2)$ (preserving vanishing average decoding error for $\varepsilon = \varepsilon_n \to 0$), or is this uniform target impossible?
- **Key context:**
  - *Textbook open problem:* Wilde (*Quantum Information Theory*, 2nd ed., 2017, Section 20.3) highlights the absence of any known efficient implementation of the collective HSW square-root measurement and notes that sequential typicality testing inspects exponentially many codewords in the worst case.
  - *Generic Petz/PGM algorithm & black-box lower bound:* Gilyén, Lloyd, Marvian, Quek, and Wilde (`PRL 128, 220502`, 2022, Theorem 1 & Eq. (21)) implement general Petz recovery channels and PGMs via QSVT and oblivious amplitude amplification, with complexity scaling with $\sqrt{d_E \kappa}$ (where $d_E = M_n = 2^{\Theta(n)}$ in PGM specialization) and prove an unstructured-search black-box lower bound $\Omega(d_E^{1/2-\alpha}\kappa_{\mathcal{N}(\sigma)}^\alpha)$ for $\alpha \in [0, 1/2]$. Neither resolves HSW decoding with succinct memoryless-channel structure.
  - *Recent hybrid pseudoinverse circuits:* Behera, Granda Arango, Sergioli, and Giuntini (`arXiv:2606.13150v1`, 2026) formulate a support-aware, threshold-regularized Moore–Penrose pseudoinverse PGM using classical spectral preprocessing and small-scale circuit simulations, leaving asymptotic $\operatorname{poly}(n, \log M_n, \log(1/\varepsilon))$ HSW decoding open.

## Files

- `verify.py`: Pure Python 3 standard-library calibration and verification suite (`0.0741 s` runtime) plus `--check-json` candidate POVM verifier.
- `verification_output.txt`: Clean stdout of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and verification suite:
```bash
python3 -W error -B verify.py
```

Check a finite-dimensional candidate POVM approximation against the exact HSW square-root measurement:
```bash
python3 -W error -B verify.py --check-json candidate.json
```
