# Does a [[55, 8, 3]] triorthogonal code exist for eight-output cubic magic-state distillation?

Physics Commons `[New problem]` proposal package anchored in Bravyi & Haah (*Phys. Rev. A* **86**, 052329, 2012), Nezami & Haah (*Phys. Rev. A* **106**, 012437, 2022), Wills, Jain, & Singh (`arXiv:2609.30860`), and Jain, Wills, & Singh (`arXiv:2610.06535`).

## Files

- `title.txt`: Exact GitHub issue title.
- `issue.md`: Complete 12-section Physics Commons problem proposal.
- `verify.py`: Pure Python 3 stdlib exact algebraic calibration suite and `--check-json` candidate verifier.
- `verification_output.txt`: Exact recorded stdout from running `verify.py`.

## Running the calibration verifier

```bash
python3 -B verify.py
```

To verify a new candidate triorthogonal matrix JSON (`{"n": 55, "logical": [...], "stabilizers": [...]}`):

```bash
python3 -B verify.py --check-json candidate.json
```
