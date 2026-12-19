# Positive-Threshold 2D Geometrically Local Quantum Subsystem Codes Beyond $kd^2 = O(n)$

This proposal formalizes Bravyi's open problem (*Phys. Rev. A* **83**, 012320, 2011, Section IX; Yoder *Phys. Rev. A* **99**, 052333, 2019, Section V) asking whether any family of 2D geometrically local quantum subsystem codes with a strictly positive asymptotic i.i.d. error threshold can exceed the 2D stabilizer bound $k d^2 = O(n)$ (and up to Bravyi's subsystem bound $k d = O(n)$), along with intermediate stabilizer-weight tradeoffs and generalized 3D Bacon–Shor scaling, anchored in Bacon (*PRA* 2006), Bravyi–Terhal (*NJP* 2009), Bombín (*PRA* 2010), Bravyi–Poulin–Terhal (*PRL* 2010), Pastawski et al. (*QIC* 2010), Bravyi (*PRA* 2011), Suchara–Bravyi–Terhal (*JPA* 2011), Yoder (*PRA* 2019), Li–Yoder (`arXiv:2002.06257`), and Baspin–Krishna (*PRL* 2022).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact $\mathbb{F}_2$ symplectic calibration verifying standard Bacon–Shor codes ($L = 3, 4, 5$), an explicit $[[28, 3, 4]]$ cyclic simplex-code Bravyi–Bacon–Shor code with $kd^2/n = 1.714 > 1$ and $w_S = 12$, Yoder's gauge-fixing of $[[9, 1, 3]]$ Bacon–Shor to the rotated surface code, stabilizer-weight syndrome saturation, and anticommuting negative controls (`< 0.02 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
