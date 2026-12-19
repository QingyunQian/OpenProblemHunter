# Minimum Single-Qubit Pauli Measurement Settings for $k$-Body Quantum Overlapping Tomography

This proposal formalizes the open measurement-scheduling optimality problem for $k$-body quantum overlapping tomography using single-qubit Pauli product settings ($\phi_k(n) = \mathrm{CAN}(k, n, 3)$), anchored in Cotler & Wilczek (*PRL* **124**, 100401, 2020), Bonet-Monroig, Babbush, & O'Brien (*PRX* **10**, 031064, 2020), Huang, Kueng, & Preskill (*Nature Phys.* **16**, 1050, 2020), Zhao, Rubin, & Miyake (*PRL* **127**, 110504, 2021), Wu, Sun, Huang, & Yuan (*Quantum* **7**, 896, 2023), Hansenne et al. (*PRL* **135**, 060801, 2025), Gargano, Körner, & Vaccaro (*Graphs Comb.* **9**, 31, 1993), Sarkar & Colbourn (*SIAM J. Discrete Math.* **31**, 1277, 2017), and Kokkala et al. (*J. Comb. Des.* **28**, 5, 2020).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full Physics Commons `[New problem]` submission formatted to `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library Pauli covering-array verifier, optimal finite construction checks, and asymptotic/finite bound calibration (`< 0.01 s` runtime).
- `verification_output.txt` — Recorded stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```

To verify a candidate Pauli measurement schedule JSON (`{"settings": ["XYZX...", ...]}`) at strength `k`:

```bash
python3 -W error -B verify.py --check-json candidate.json --strength 3
```
