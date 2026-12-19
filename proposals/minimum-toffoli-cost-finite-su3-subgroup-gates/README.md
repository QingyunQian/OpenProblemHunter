# Minimum Toffoli Cost of Crystal-Like Finite $\mathrm{SU}(3)$ Subgroup Lattice-QCD Gates (`crystalsu3`)

This directory contains a Physics Commons `[New problem]` proposal and exact cyclotomic + bit-sliced verification suite for determining the minimum Toffoli-gate complexity $12 M + 6 I$ (first-order $3+1\text{D}$ Kogut–Susskind Trotter cost per link per time step) of the reversible multiplication ($|g\rangle|h\rangle \mapsto |g\rangle|gh\rangle$) and inversion ($|g\rangle \mapsto |g^{-1}\rangle$) primitive gates for the two largest crystal-like finite subgroups of $\mathrm{SU}(3)$ containing the center $\mathbb{Z}_3$: $\Sigma(216\times 3)$ (order $648$) and $\Sigma(360\times 3) \cong 3.A_6$ (the Valentiner group, order $1{,}080$).

## Problem Summary

In discrete-subgroup digitization of $\mathrm{SU}(3)$ lattice QCD on quantum computers (Lamm–Lawrence–Yamauchi *Phys. Rev. D* **100**, 034518, 2019; Alexandru et al. *Phys. Rev. D* **100**, 114501, 2019), only four crystal-like subgroups contain the center $\mathbb{Z}_3$: $\Sigma(36\times 3)$, $\Sigma(72\times 3)$, $\Sigma(216\times 3)$, and $\Sigma(360\times 3)$. In November 2026, Gustafson, Lamm, Murairi, and Osorio Perez (`arXiv:2611.08161`) published primitive gate circuits for $\Sigma(216\times 3)$ ($2{,}548$ $T$ gates for multiplication and $2{,}065$ $T$ gates for inversion, corresponding at $7T/\mathrm{Toffoli}$ to $M=364, I=295$ and $12M+6I = 6{,}138$ Toffolis per link per step), leaving $\Sigma(360\times 3)$ as the final and largest unconstructed subgroup in the $\mathrm{SU}(3)$ discrete tower.

- **Open question:** Over all injective $11$-qubit binary encodings of $G \in \{\Sigma(216\times 3), \Sigma(360\times 3)\}$ and all exact reversible circuits over $\{X, \mathrm{CX}, \mathrm{CCX}\}$ plus measurement-assisted clean-ancilla uncomputation ($\mathrm{MX}, \mathrm{RZ}, \mathrm{PZ}, \mathrm{PCZ}$ with input-independent phase signs), determine the minimum Toffoli cost $12 M + 6 I$ (and matching lower bounds) for left multiplication and inversion.
- **Best known result (checked December 19, 2026):**
  - $\Sigma(216\times 3)$ ($648$ elements): published `arXiv:2611.08161` reports $6{,}138$ Toffolis ($364\text{ mul} + 295\text{ inv}$); live QArena record (`https://qarena.ai/b/crystalsu3/`, `christopherhamilton_r`, Dec 2, 2026) reaches **$852$ Toffolis** ($M = 57, I = 28$, $4{,}776$ weighted ops, $3$ ancillas).
  - $\Sigma(360\times 3)$ ($1{,}080$ elements): no published circuits in the literature; QArena table-lookup baseline is $166{,}176$ Toffolis; live QArena record (`shunyaekam` / `christopherhamilton_r`, Dec 18, 2026, via the $\mathrm{SL}(3, \mathbb{F}_4)$ hyperoval-stabilizer representation + deferred measured uncomputation) reaches **$2{,}658$ Toffolis** ($M = 168, I = 107$, $21{,}066$ weighted ops, $22$ ancillas). No nontrivial matching lower bound is known for either group.

## Files

- `verify.py`: Pure Python 3 standard-library exact cyclotomic construction of $\Sigma(216\times 3)$ in $\mathbb{Z}[\zeta_9]/3$ and $\Sigma(360\times 3)$ in $\mathbb{Z}[\zeta_{15}]/2$, $\mathrm{Stab}_{\mathrm{SL}(3,4)}(\mathcal{H})$ isomorphism check, full bit-sliced verifier supporting `{X, CX, CCX, MX, RZ, PZ, PCZ}` with phase-sign tracking, self-contained verified $\Sigma(216\times 3)$ circuits ($1{,}500$ unitary / $1{,}236$ measured Toffolis on $1$ ancilla), and `--check-json` candidate verifier.
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic cyclotomic and bit-sliced verification suite:
```bash
python3 -B verify.py
```

Verify a candidate JSON circuit file for `sigma360x3` or `sigma216x3`:
```bash
python3 -B verify.py --check-json candidate.json --group sigma360x3
```
