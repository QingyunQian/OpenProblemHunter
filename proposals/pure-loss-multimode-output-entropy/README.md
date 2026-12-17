# Multimode Constrained Minimum Output Entropy of a Pure-Loss Bosonic Channel (Strong Conjecture 2)

Supporting Fock-space calibration and counterexample-checking code for the Physics Commons problem proposal on Guha–Shapiro–Erkmen Strong Conjecture 2: whether every $n$-mode bosonic state $\rho_{B^n}$ with fixed von Neumann entropy $S(\rho_{B^n}) = n\, g(K)$ passed through $n$ parallel pure-loss channels $\mathcal{E}_\tau^{\otimes n}$ of transmissivity $\tau \in (0, 1)$ obeys $S(\mathcal{E}_\tau^{\otimes n}(\rho_{B^n})) \ge n\, g(\tau K)$.

## Quick start

```bash
python3 verify.py
```

Running `verify.py` executes five calibrations in under 0.05 seconds:

1. **Exact Fock-space pure-loss channel & thermal covariance:** Constructs exact Kraus operators $A_k(\tau)$ on $\operatorname{span}\{|0\rangle, \ldots, |N_{\max}\rangle\}$, verifying exact trace preservation ($\sim 10^{-15}$) and thermal covariance $\mathcal{E}_\tau(\omega_K) = \omega_{\tau K}$ ($\sim 10^{-17}$).
2. **One-mode theorem calibration (De Palma–Trevisan–Giovannetti `arXiv:1605.00441`, Thm. 1):** Tests diverse non-Gaussian 1-mode states (Fock mixtures, parity/cat mixtures, random mixed states), confirming strictly positive margins above $g(\tau K)$.
3. **Two-mode ($n = 2$) calibrations:** Verifies thermal-product attainment, correlated product-basis-diagonal states (De Palma–Trevisan–Giovannetti `arXiv:1705.00499`, Thm. 11), and entangled non-Gaussian two-mode mixed states (Bell mixtures, 2-photon NOON mixtures, random entangled states).
4. **Universal multimode lower-bound comparison:** Numerically verifies the strict hierarchy across $(\tau, K) \in \{0.2, 0.5, 0.8\} \times \{0.2, 0.5, 1.0, 2.0\}$:
   $$\text{qEPI (Falco–De Palma 2025, Thm. III.18)} < \text{De Palma 2019 (Thm. 6)} < \text{Thermal conjecture } g(\tau K),$$
   with exact coincidence at $K = 0$.
5. **Negative controls:** Confirms that omitting the input-entropy constraint trivially beats $n\, g(\tau K)$ and verifies strict convexity of $x \mapsto g(\tau g^{-1}(x))$ via unequal-temperature thermal products $\omega_{K_1} \otimes \omega_{K_2}$.

## Checking a candidate finite-Fock-cutoff counterexample

Because $\mathcal{E}_\tau^{\otimes n}$ strictly preserves every finite photon-number subspace $\operatorname{span}\{|0\rangle, \ldots, |N_{\max}\rangle\}^{\otimes n}$, any finite-cutoff state can be evaluated with **zero** truncation error! Supply a `.npz` archive containing `rho`, `n_modes`, `n_max`, and `tau`:

```bash
python3 verify.py --check-npz candidate_2mode_state.npz
```

## Primary references

- S. Guha, J. H. Shapiro, and B. I. Erkmen, *Classical capacity of bosonic broadcast communication and a new minimum output entropy conjecture*, Phys. Rev. A **76**, 032303 (2007), `arXiv:0706.3416`.
- G. De Palma, D. Trevisan, and V. Giovannetti, *Gaussian states minimize the output entropy of the one-mode quantum attenuator*, IEEE Trans. Inf. Theory **63**, 728–737 (2017), `arXiv:1605.00441`.
- G. De Palma, D. Trevisan, and V. Giovannetti, *Multimode Gaussian optimizers for the Wehrl entropy and quantum Gaussian channels*, `arXiv:1705.00499` (May 2017).
- G. De Palma, *New lower bounds to the output entropy of multi-mode quantum Gaussian channels*, IEEE Trans. Inf. Theory **65**, 5959–5968 (2019), `arXiv:1805.12469`.
- A. Falco and G. De Palma, *The multimode conditional quantum entropy power inequality and the squashed entanglement of the multimode extreme bosonic Gaussian channels*, IEEE Trans. Inf. Theory **71**, 6075–6104 (2025), `arXiv:2410.14472v2`.
- Catalog pointer: QIQCOP Zoo record `op_3cd14aef409b226b`, https://qiqc-op.com/problem/op_3cd14aef409b226b/.

## Files

- `verify.py` — standalone calibration and candidate-state checker
- `verification_output.txt` — exact stdout of `python3 verify.py`
- `issue_draft.md` — full Physics Commons problem proposal
- `title.txt` — proposed GitHub issue title
