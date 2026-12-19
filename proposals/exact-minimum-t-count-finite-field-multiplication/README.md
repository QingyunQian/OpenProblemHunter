# Exact minimum CNOT+T T-count (symmetric F_2-tensor rank) of finite-field GF(2^m) multiplication

Physics Commons `[New problem]` proposal package anchored in Amy & Mosca (*IEEE Trans. Inf. Theory* **65**, 4771–4784, 2019), Heyfron & Campbell (*Quantum Sci. Technol.* **4**, 015004, 2018), Ruiz et al. (AlphaTensor-Quantum, `arXiv:2402.14396`), Vandaele (`arXiv:2407.08695`), and Khoruzhii, Gelß, & Pokutta (`arXiv:2602.15285`).

## Files

- `title.txt`: Exact GitHub issue title.
- `issue.md`: Complete 12-section Physics Commons problem proposal.
- `verify.py`: Pure Python 3 stdlib exact symmetric $\mathbb{F}_2$-tensor verifier, modulus-invariance and algebraic-descent calibration suite, plus `--check-json` candidate checker.
- `verification_output.txt`: Exact recorded stdout from running `verify.py`.

## Running the calibration verifier

```bash
python3 -B verify.py
```

To verify a new candidate parity-matrix JSON (`{"n": 3*m, "columns": [...]}`):

```bash
python3 -B verify.py --check-json candidate.json --m 3
```
