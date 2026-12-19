# What is the minimum CNOT count of a two-flag fault-tolerant parity-check circuit for weight-w stabilizers?

Physics Commons `[New problem]` proposal package anchored in Chao & Reichardt (*Phys. Rev. Lett.* **121**, 050502, 2018; *PRX Quantum* **1**, 010302, 2020) and Chamberland & Beverland (*Quantum* **2**, 53, 2018, Section 3.3 and Section 5).

## Files

- `title.txt`: Exact GitHub issue title.
- `issue.md`: Complete 12-section Physics Commons problem proposal.
- `verify.py`: Pure Python 3 stdlib exact stabilizer Choi-state and exhaustive 2-flag Pauli-frame verifier, plus `--check-json` candidate checker.
- `verification_output.txt`: Exact recorded stdout from running `verify.py`.

## Running the calibration verifier

```bash
python3 -B verify.py
```

To verify a new candidate 2-flag circuit JSON for weight `w`:

```bash
python3 -B verify.py --check-json candidate.json --w 12 --t 2
```
