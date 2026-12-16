# Minimal Block Length of a Two-Error-Correcting Permutation-Invariant Qubit Code

Supporting verification code for the Physics Commons problem proposal on whether $n = 19$ is the minimum block length of a distance-$5$ (two-error-correcting) permutation-invariant qubit code (equivalently, since $n \le 17$ is excluded by exact $\mathrm{SU}(2)$ MacWilliams–Farkas certificates and $n = 19$ is attained, whether a distance-$5$ code exists in $\operatorname{Sym}^{18}(\mathbb{C}^2)$).

## Quick start

```bash
python3 verify.py
```

Running `verify.py` with no arguments executes four calibrations (completing in ~1.5 s):

1. **Exact symbolic verification ($n = 21$)**: Checks the closed-form code $Q_{4,2,4,-}$ of Aydin, Alekseyev, and Barg (*Quantum* **8**, 1321, 2024; Thm. 5.3, Ex. 5) with exact SymPy arithmetic (`0` Knill–Laflamme error) and cross-checks all $4^4 = 256$ four-qubit Pauli operators.
2. **High-precision certification ($n = 19$)**: Refines the 9-equation Pollatsek–Ruskai system of Aydin–Alekseyev–Barg (Sec. 7) to 80 digits with `mpmath`, certifies existence of an exact real root via the Newton–Kantorovich theorem ($h < 10^{-75} \ll 1/2$), and independently checks the $5 \times 5$ reduced-state and 256 four-qubit Pauli Knill–Laflamme conditions.
3. **Exact rational MacWilliams–Farkas certificate ($n = 17$) and feasibility at $n = 18$**: Computes the exact rational $\mathrm{SU}(2)$ MacWilliams matrix $M_{17}$ via the terminating ${}_4F_3$ formula, produces and verifies an exact `fractions.Fraction` Farkas ray proving infeasibility of $(n=17, K=2, d=5)$ (which excludes all $n \le 17$ unconditionally by LP monotonicity), and verifies that the LP becomes feasible at $n = 18$.
4. **Negative control ($n = 17$)**: Confirms that an invalid uniform even/odd Dicke ansatz is rejected with a large Knill–Laflamme residual.

## Checking a candidate witness

To test any candidate complex Dicke-basis code $\lvert 0_L \rangle = \sum_{w=0}^{n} c_{0,w}\lvert D_w^n\rangle$, $\lvert 1_L\rangle = \sum_{w=0}^{n} c_{1,w}\lvert D_w^n\rangle$ (for example at $n = 18$), provide a JSON file with arrays `c0` and `c1` (each entry either a real float or `[re, im]`):

```bash
python3 verify.py --check-json candidate_n18.json --distance 5 --tol 1e-12
```

## Dependencies

- Python 3.11+
- `numpy`, `scipy`, `sympy`, `mpmath`

## Files

- `verify.py` — standalone verifier and calibration suite
- `verification_output.txt` — exact output of `python3 verify.py`
- `issue_draft.md` — full Physics Commons problem proposal text
- `title.txt` — proposed GitHub issue title
