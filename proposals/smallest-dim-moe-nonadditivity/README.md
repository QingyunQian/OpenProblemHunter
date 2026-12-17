# Proposal: Smallest Output Dimension Violating Minimum Output von Neumann Entropy Additivity

Calibration and exact-certificate verification package accompanying the Physics Commons problem proposal on determining the smallest output Hilbert-space dimension $d_{\min} \in \{2, \dots, 182\}$ for which a pair of finite-dimensional quantum channels violates additivity of the minimum output von Neumann entropy ($p = 1$).

## Contents

- `verify.py` — Standalone Python 3 (`numpy`, `mpmath`) verification and witness-checking script. Independently certifies in 50-digit `mpmath` arithmetic the October 2026 rational certificate of Leung, Lovitz, Nechita, and Wu (`arXiv:2607.15210v2`, Proposition 6.1 and Appendix C, Lemmas C.1–C.2) proving $d_{\min} \le 182$; verifies the Belinschi–Collins–Nechita (`arXiv:1305.1567`, Proposition 2.1(5) and Theorem 6.3) threshold at $k = 183$ (and $k = 276$ at $t = 1/2$, approaching $-\ln 2$); builds the explicit $4 \to 3$ CHLMW channel pair (`arXiv:2608.17376v2`, Section 2 and Appendix A) confirming its exact rational spectrum $\{51,51,39,39,36,36,35,35,0\}/322$ (rank $8 < 9$) and small-$p$ Rényi violation at $p = 1/22$ alongside non-violation at $p = 1$; runs negative controls ($d = 1$ trace channel, King's $d = 2$ unital qubit additivity, and non-CPTP rejection); and exposes `--check-channels <json>` for testing candidate finite-dimensional channel pairs.
- `verification_output.txt` — Exact verbatim output of running `python3 verify.py`.
- `title.txt` — Proposed issue title.
- `issue_draft.md` — Full Physics Commons `[New problem]` issue text.

## Reproduction

```bash
python3 verify.py
```

To test a candidate pair of channels and bipartite input state stored in JSON (`{"kraus_phi": [...], "kraus_psi": [...], "rho_ab": [...]}`):

```bash
python3 verify.py --check-channels candidate.json
```

## Primary References

- M. B. Hastings, *Superadditivity of communication capacity using entangled inputs*, Nature Physics **5**, 255–257 (2009), [arXiv:0809.3972](https://arxiv.org/abs/0809.3972).
- S. T. Belinschi, B. Collins, and I. Nechita, *Almost one bit violation for the additivity of the minimum output entropy*, Commun. Math. Phys. **341**, 885–909 (2016), [arXiv:1305.1567](https://arxiv.org/abs/1305.1567).
- D. Leung, B. Lovitz, I. Nechita, and P. Wu, *Counterexamples to additivity of minimum output $p$-Rényi entropy of quantum channels for all $p \ge 0$*, preprint (updated October 5, 2026), [arXiv:2607.15210v2](https://arxiv.org/abs/2607.15210).
- A. Krohn-Grimberghe, *Exact certification of a positive-order Rényi additivity violation for an explicit channel pair*, preprint (August 2026), [arXiv:2608.17376v2](https://arxiv.org/abs/2608.17376).
- C. King, *Additivity for unital qubit channels*, J. Math. Phys. **43**, 4641–4653 (2002), [arXiv:quant-ph/0103156](https://arxiv.org/abs/quant-ph/0103156).
- B. Lovitz and P. Wu, *Superadditivity of classical communication over quantum channels via random and deterministic permutations*, preprint (updated October 5, 2026), [arXiv:2608.25961v2](https://arxiv.org/abs/2608.25961).
- G. Zhen, C. Zhu, R. Chen, and X. Wang, *Deterministic minimum-output-entropy nonadditivity via Haagerup's inequality and near-free permutation representations*, preprint (August 2026), [arXiv:2608.31081v1](https://arxiv.org/abs/2608.31081).
- H. Derksen and B. Lovitz, *Constructive counterexamples to the additivity of minimum output Rényi entropy of quantum channels for all $p > 1$*, preprint (January 2026), [arXiv:2510.07547v2](https://arxiv.org/abs/2510.07547).
- Catalog pointer: QIQCOP Zoo record `op_e724615844c52297` (https://qiqc-op.com/problem/op_e724615844c52297/).
