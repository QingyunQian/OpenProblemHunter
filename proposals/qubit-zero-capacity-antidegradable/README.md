# Does Zero Quantum or Private Capacity Imply Antidegradability for Qubit Channels?

Supporting calibration and witness-verification code for the Physics Commons problem proposal asking whether every single-qubit channel $\mathcal{N} : M_2(\mathbb{C}) \to M_2(\mathbb{C})$ satisfying $Q(\mathcal{N}) = 0$ (or $P(\mathcal{N}) = 0$) must be antidegradable.

## Quick start

```bash
python3 verify.py
```

Running `verify.py` executes four calibrations in under 0.05 seconds:

1. **Choi-rank-2 qubit dichotomy (Wolf–Pérez-García `quant-ph/0607070`; Cubitt–Ruskai–Smith `0802.1360`, Thms. 5 & 19):** Verifies across representative $(u, v)$ channels that every qubit channel with at most two Kraus operators is explicitly degradable or antidegradable to machine precision ($\sim 10^{-16}$).
2. **Unital (Pauli) qubit antidegradability criterion (Cubitt–Ruskai–Smith `0802.1360`, Thm. 7):** Verifies exact antidegradability of the qubit depolarizing channel $\mathcal{D}_p$ iff $p \ge 1/3$ ($q = 3p/4 \ge 1/4$), evaluates coherent information $I_c(I/2, \mathcal{D}_p)$, and tests asymmetric Pauli channels on both sides of the boundary.
3. **Exact qutrit ($d = 3$) separation benchmark (Zhu–Wang `arXiv:2607.24693v3`, Sec. 3, Eqs. (6)–(10), Prop. S16):** Constructs $\Lambda(X) = \frac{1}{2}X + \frac{1}{4}(\operatorname{Tr}(X)I_3 - X^T)$, verifies CPTP and NPT partial-transpose spectrum $\{(1/4)^{\times 5}, 0, (-1/12)^{\times 3}\}$, verifies non-positivity of $\mathcal{J}$ ($\mathcal{J}(|0\rangle\langle 0|) = \operatorname{diag}(1, -1, 2, 2)/3$), verifies complete observable shadowing and the exact outer-defect Kraus factorization $\Delta_{\mathcal{J}}(\tau) = \frac{2}{9}\sum_{\mu=0}^2 G_\mu \tau G_\mu^\dagger$ to $\sim 10^{-16}$ (certifying $Q(\Lambda) = P(\Lambda) = 0$), and checks an explicit analytic weak-duality SDP witness $(Z, H)$ with objective $-3/4 < 0$ proving $\Lambda$ is not antidegradable.
4. **Negative controls:** Certifies non-antidegradability of degradable amplitude damping ($\gamma = 0.25$), rejects a bogus dual witness on antidegradable amplitude damping ($\gamma = 0.75$), and verifies Remark S10 of Zhu–Wang (`2607.24693v3`) showing that unbiased linear inversion on $\mathrm{AD}_{0.25}$ fails complete positivity of $\Delta_{\mathcal{J}}$ ($\lambda_{\min} = -5.0 < 0$).

## Checking a candidate qubit counterexample

To verify a candidate qubit channel (`kraus` of shape `(k, 2, 2)`, non-antidegradability dual `Z_dual`, `H_dual`, and complete observable shadow map `J_shadow`) stored in a NumPy `.npz` archive:

```bash
python3 verify.py --check-npz candidate_qubit_counterexample.npz
```

## Primary references

- M. M. Wolf and D. Pérez-García, *Quantum capacities of channels with small environment*, Phys. Rev. A **75**, 012303 (2007), `arXiv:quant-ph/0607070`.
- T. S. Cubitt, M. B. Ruskai, and G. Smith, *The structure of degradable quantum channels*, J. Math. Phys. **49**, 102104 (2008), `arXiv:0802.1360`.
- C. Zhu and X. Wang, *Quantum incapacity from observable shadows*, `arXiv:2607.24693` (v3, October 2026).
- C. Zhu and X. Wang, *Private communication via zero-private-capacity quantum channels*, `arXiv:2609.10520` (September 2026).
- Uthirakalyani G, P. Halder, and D. Elkouss, *Private communication from Pauli channels with no privacy*, `arXiv:2609.20133` (September 2026).
- Catalog pointer: QIQCOP Zoo record `op_c8cdad6043806a55`, https://qiqc-op.com/problem/op_c8cdad6043806a55/.

## Files

- `verify.py` — standalone calibration and witness-verification script
- `verification_output.txt` — exact stdout of `python3 verify.py`
- `issue_draft.md` — full Physics Commons problem proposal
- `title.txt` — proposed GitHub issue title
