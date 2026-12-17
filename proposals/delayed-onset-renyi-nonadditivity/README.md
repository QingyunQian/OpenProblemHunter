# Delayed-Onset Additivity Violation ($m \ge 3$) for Minimum Output Rényi Entropy at Order $p \ge 1$

Supporting calibration and candidate-screening code for the Physics Commons problem proposal asking whether there exist a Rényi order $p \in [1, \infty]$, an integer $m \ge 3$, and a finite-dimensional quantum channel $\Phi$ satisfying $S_{p,\min}(\Phi^{\otimes n}) = n\, S_{p,\min}(\Phi)$ for all $1 \le n < m$ together with $S_{p,\min}(\Phi^{\otimes m}) < m\, S_{p,\min}(\Phi)$.

## Quick start

```bash
python3 verify.py
```

Running `verify.py` executes four calibrations in under 0.05 seconds:

1. **Werner–Holevo qutrit counterexample (`quant-ph/0203003`, Eqs. (6)–(7)):** Verifies CPTP of $\mathcal{W}_3(\rho) = \frac{1}{2}(\operatorname{Tr}(\rho)I_3 - \rho^T)$, $S_{p,\min}(\mathcal{W}_3) = 1$ bit for all $p \ge 1$, exact 2-copy maximally entangled spectrum $\{(1/3)^{\times 1}, (1/12)^{\times 8}\}$, exact crossover $p_0 = 4.782311240$, and $p \to \infty$ gap $\log_2(4/3)$ (illustrating an $m = 2$, non-delayed violation).
2. **Derksen–Lovitz explicit self-channel counterexamples (`arXiv:2510.07547v2`, Thm. 2.4 & Rem. 2.5):** Verifies the exact combinatorial inequality $\dim(U)/n^2 > (\varepsilon^p + (1-\varepsilon)^p)^{2/p}$ and certified two-copy entropy gap across all five Remark 2.5 benchmark orders ($p \in \{2, 1.5, 1.25, 1.125, 1.0625\}$), confirming immediate $m = 2$ violation.
3. **Contrast with the $0 < p \ll 1$ rank-drop channel (Zhang, `doi:10.5281/zenodo.23032999`, Sept 2026, Def. 4 & Prop. 7):** Constructs the explicit 6-Kraus channel $\Psi : M_4 \to M_3$, verifies the exact 3-copy GHZ rank drop ($\operatorname{rank} \Psi^{\otimes 3}(|\varphi\rangle\langle\varphi|) = 26 < 27$ with exact orthogonality to $\sum_{k=0}^2 |kkk\rangle$), and demonstrates that while $S_p(\Psi^{\otimes 3}(|\varphi\rangle\langle\varphi|)) < 3\log_2 3$ at $p = 0.001$, the same input gives strictly *larger* entropy than $3\, S_{p,\min}(\Psi)$ at $p = 1$ and $p = 2$, confirming why the $p \ge 1$ question remains open.
4. **Negative controls (King `quant-ph/0204172`, Thm. 3):** Verifies exact additivity at $n = 1, 2, 3$ across $p \in \{1, 2, 5\}$ for both the non-EB qubit depolarizing channel $\mathcal{D}_{0.30}$ and the entanglement-breaking channel $\mathcal{D}_{2/3}$.

## Screening a candidate delayed-onset construction

To check a candidate `.npz` file containing `kraus`, `p` ($\ge 1$), `m` ($\ge 3$), certified 1-copy lower bound `L1`, and $m$-copy pure witness `psi_m`:

```bash
python3 verify.py --check-npz candidate_delayed.npz
```

## Primary references

- M. B. Ruskai, *Some open problems in quantum information theory*, `arXiv:0708.1902` (2007; Problem 19, p. 16).
- R. F. Werner and A. S. Holevo, *Counterexample to an additivity conjecture for output purity of quantum channels*, J. Math. Phys. **43**, 4353–4357 (2002), `arXiv:quant-ph/0203003`.
- M. B. Hastings, *Superadditivity of communication capacity using entangled inputs*, Nature Physics **5**, 255–257 (2009), `arXiv:0809.3972`.
- H. Derksen and B. Lovitz, *Constructive counterexamples to the additivity of minimum output Rényi entropy of quantum channels for all $p > 1$*, `arXiv:2510.07547` (v2, January 2026).
- D. Leung, B. Lovitz, I. Nechita, and P. Wu, *Counterexamples to additivity of minimum output $p$-Rényi entropy of quantum channels for all $p \ge 0$*, `arXiv:2607.15210` (July 2026).
- G. Zhen, C. Zhu, R. Chen, and X. Wang, *Almost one bit violation of minimum-output Rényi entropy additivity simultaneously at all orders*, `arXiv:2609.18747` (September 2026).
- L. Shou and A. V. Gorshkov, *A constructive violation of additivity of minimum output von Neumann entropy*, `arXiv:2609.23946` (September 2026).
- Y. Zhang, *Additivity of minimum output Rényi entropy can fail first at three copies*, `doi:10.5281/zenodo.23032999` (September 2026; unrefereed working manuscript covering $0 < p \ll 1$, $m = 3$ only).
- Catalog pointer: QIQCOP Zoo record `op_c0b1045a614d2353`, https://qiqc-op.com/problem/op_c0b1045a614d2353/.

## Files

- `verify.py` — standalone calibration and candidate-screening script
- `verification_output.txt` — exact stdout of `python3 verify.py`
- `issue_draft.md` — full Physics Commons problem proposal
- `title.txt` — proposed GitHub issue title
