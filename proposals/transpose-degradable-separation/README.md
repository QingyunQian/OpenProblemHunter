# Existence of a Transpose-Degradable Quantum Channel That Is Not Degradable

Supporting verification code for the Physics Commons problem proposal asking whether there exists a finite-dimensional quantum channel $\Phi$ that is transpose-degradable ($\mathcal{D} \circ \Phi = T \circ \Phi^c$ for some CPTP map $\mathcal{D}$) yet *not* degradable (no CPTP map $\mathcal{E}$ satisfies $\mathcal{E} \circ \Phi = \Phi^c$).

## Quick start

```bash
python3 verify.py
```

Running `verify.py` executes four calibrations in under 0.2 seconds:

1. **Qubit amplitude damping ($\gamma = 0.25 < 1/2$, degradable)**: Verifies CPTP of $\Phi_{0.25}$ and exact degradability $\mathcal{D} \circ \Phi_{0.25} = \Phi_{0.25}^c$ with $\mathcal{D} = \mathrm{AD}\bigl((1-2\gamma)/(1-\gamma)\bigr)$ to machine precision ($\sim 10^{-17}$).
2. **Qubit amplitude damping ($\gamma = 0.75 > 1/2$, antidegradable and non-degradable)**: Verifies antidegradability and an explicit strict-margin SDP dual certificate $(Z, H)$ satisfying $\mathcal{A}_\Phi^*(Z) + H \otimes I_2 \succ 0$ ($\lambda_{\min} \approx +0.0347$) and $\operatorname{Tr}(Z J(\Phi^c)) + \operatorname{Tr}(H) \approx -0.5410 < 0$, rigorously proving non-degradability.
3. **Optimal $1 \to 2$ universal symmetric qubit cloner $\mathcal{W}_{\mathrm{CP}}^{(1 \to 2)}$ (Brzić–Grinko–Studziński–Quintino, `arXiv:2603.23628`, Thm. 2 & Cor. 1)**: Verifies PPT of its complement $\mathcal{T}_{\mathrm{CP}}^{(1 \to 1)}$, an explicit CPTP transpose-degrading map $\mathcal{D}_{\mathrm{tdeg}}$ ($\sim 10^{-16}$), and an explicit CPTP ordinary degrading map $\mathcal{D}_{\mathrm{deg}} = \mathcal{T}_{\mathrm{CP}}^{(2 \to 1)}$ realized as a 4-outcome tetrahedral SIC measure-and-prepare channel ($\sim 10^{-16}$).
4. **Negative controls**: Rejects a non-CP degrading map (transpose map $T$, $\lambda_{\min} = -1$) and rejects a bogus non-degradability dual certificate applied to the degradable channel $\Phi_{0.25}$.

## Checking a candidate separation witness

To test a candidate witness (`kraus`, `J_D_tdeg`, `Z_dual`, `H_dual`) stored in a NumPy `.npz` archive:

```bash
python3 verify.py --check-npz candidate_separation.npz
```

A valid witness passes all three checks simultaneously: $\Phi$ is CPTP, $\mathcal{D}_{\mathrm{tdeg}}$ is CPTP with $\mathcal{D}_{\mathrm{tdeg}} \circ \Phi = T \circ \Phi^c$, and $(Z_{\mathrm{dual}}, H_{\mathrm{dual}})$ certifies $\mathcal{A}_\Phi^*(Z) + H \otimes I_E \succeq 0$ with $\operatorname{Tr}(Z J(\Phi^c)) + \operatorname{Tr}(H) < 0$.

## Dependencies

- Python 3.11+
- `numpy`

## Files

- `verify.py` — standalone verifier and calibration suite
- `verification_output.txt` — exact output of `python3 verify.py`
- `issue_draft.md` — full Physics Commons problem proposal text
- `title.txt` — proposed GitHub issue title
