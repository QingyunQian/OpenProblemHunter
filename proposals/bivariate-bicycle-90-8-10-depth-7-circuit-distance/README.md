# Depth-7 One-Ancilla Circuit Distance of the `[[90, 8, 10]]` Bivariate Bicycle Code

This proposal formalizes the open fault-tolerant scheduling question for Bravyi et al.'s `[[90, 8, 10]]` bivariate bicycle code (`Nature` 627, 778, 2024; `arXiv:2308.07915`): given that depth-6 schedules are impossible (`arXiv:2609.40319`) and all $8{,}496$ valid uniform depth-7 schedules have certified circuit distance $\le 9$ (`arXiv:2611.08247`), does any **nonuniform** valid depth-7 one-ancilla syndrome schedule achieve the full code distance $d_{\mathrm{circ}} = 10$?

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full Physics Commons `[New problem]` submission formatted to `submit-problem.yml`.
- `verify.py` — Independent Python + NumPy calibration and schedule-validation script (`< 1s` runtime).
- `verification_output.txt` — Recorded stdout from running `verify.py`.

## Running the verification suite

```bash
python3 verify.py
```

To validate a candidate depth-7 schedule JSON file (`{"instance": "bb90-d7", "sx": [...], "sz": [...]}`):

```bash
python3 verify.py --check-json candidate_schedule.json
```
