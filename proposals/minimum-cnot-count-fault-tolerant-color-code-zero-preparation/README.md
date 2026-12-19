# What is the minimum CNOT count for two-fault-tolerant preparation of logical zero in the [[17, 1, 5]] and [[19, 1, 5]] color codes?

Physics Commons `[New problem]` proposal package anchored in Goto (*Sci. Rep.* **6**, 19578, 2016), Chamberland & Cross (*Quantum* **3**, 143, 2019), Peham et al. (*PRX Quantum* **6**, 020330, 2025), Forlivesi & Amaro (`arXiv:2508.14200`), Criger et al. (`arXiv:2607.22498`), and Schmid & Wille (`arXiv:2611.25107`).

## Files

- `title.txt`: Exact GitHub issue title.
- `issue.md`: Complete 12-section Physics Commons problem proposal.
- `verify.py`: Pure Python 3 stdlib exact CSS distance, affine-sign stabilizer, and exhaustive 2-fault Pauli-frame verifier, plus `--check-json` candidate checker.
- `verification_output.txt`: Exact recorded stdout from running `verify.py`.

## Running the calibration verifier

```bash
python3 -B verify.py
```

To verify a new candidate 2-FT circuit JSON for `color17` or `color19`:

```bash
python3 -B verify.py --check-json candidate.json --code color17
```
