# Superactivation of Bipartite Classical Secret-Key Rates (`op_2778126c209a3d49`)

This directory contains a Physics Commons `[New problem]` proposal and reproducible calibration/validator suite for **QIQCOP `op_2778126c209a3d49`**: whether there exist two finite-alphabet bipartite classical sources $p_{ABE}$ and $q_{A'B'E'}$, each individually having zero asymptotic secret-key rate under unrestricted local randomness and unlimited authenticated two-way public discussion, whose independent product $p \otimes q$ yields a strictly positive classical secret-key rate:
$$K_{\mathrm{cl}}(p) = K_{\mathrm{cl}}(q) = 0, \qquad K_{\mathrm{cl}}(p \otimes q) > 0.$$

Unlike quantum secret-key superactivation (`op_3be0df761e83d438`, Physics Commons issue `#1990`), Eve receives **only** the specified classical random variables $E^n$ (respectively $(EE')^n$) together with the complete public transcript; she does **not** hold a quantum purification.

## Summary of Current Knowledge (Checked through December 2026)

- **Existence of bipartite bound information (Pauwels, Gisin, and Renner, 2026):** In `arXiv:2607.25838v2` (*Phys. Rev. Lett.*, published online 7 Dec 2026, `doi:10.1103/7b2s-gxy3`), Pauwels, Gisin, and Renner settle Gisin and Wolf's 2000 conjecture (`arXiv:quant-ph/0005042`) by constructing an explicit binary–binary–ternary bound-information source $p_\star$ ($A,B \in \{0,1\}$, $E \in \{0,1,\bot\}$) and an embedding two-parameter family satisfying
  $$K_{\mathrm{cl}}(p_\star) = 0 < I(A; B \downarrow\downarrow E)_{p_\star} \le I(A; B \downarrow E)_{p_\star} \le I_{\mathrm{form}}(p_\star).$$
  The zero-key converse uses the Körner–Marton less-noisy channel order and Proposition 1 of Gohari, Günlü, and Kramer (2020, `arXiv:1709.05174v7`), while $I(A; B \downarrow E)_{p_\star} \approx 0.000967$ bits $> 0$ follows from rank-one determinant rigidity $\det(aA+bB) = ab/36$ and non-degradability $r_1 - r_0 = 6/5 > 1$. Their Outlook explicitly flags bipartite activation as open and proposes $p_\star$ and its two-parameter family as concrete test resources.
- **Closure of the less-noisy-separable class $\mathcal{C}_{\mathrm{ln}}$:** Let $\mathcal{C}_{\mathrm{ln}}$ denote the set of sources admitting an auxiliary separator $J$ ($A \perp B \mid J$) dominated in the less-noisy order ($P_{E|AB} \succeq_{\mathrm{ln}} P_{J|AB}$). By tensorization of the less-noisy order for independent product channels together with Gohari–Günlü–Kramer Proposition 1, if $p, q \in \mathcal{C}_{\mathrm{ln}}$, then $p \otimes q \in \mathcal{C}_{\mathrm{ln}}$ and $K_{\mathrm{cl}}(p \otimes q) = 0$. Consequently, no pair of sources from the Pauwels–Gisin–Renner two-parameter family (nor $p_\star$ combined with any $I(\downarrow)=0$ source or with Correia's December 2026 ternary unique-information counterexamples, `doi:10.5281/zenodo.24991410`) can exhibit superactivation.
- **Protocol-level classical activation evidence (Prettico and Acín, 2013):** In `arXiv:1203.1445` (*Quantum Inf. Comput.* **13**, 245–265), Prettico and Acín build classical distributions from qutrit Werner and symmetric-activator states ($d=3$) for which advantage distillation fails individually ($p \le 3/5$, $q \le 1/5$) while a filtered combined advantage-distillation protocol yields positive key for $p > p_c \approx 0.5136$ at $q = 1/5$; however, individual zero-key converses against arbitrary public-discussion protocols remain unproved.
- **Multipartite vs. bipartite contrast & late-2026 QKD bound-secrecy results:** Multipartite bound information and its superactivation exist for $\ge 3$ honest parties (`arXiv:quant-ph/0311064`, `arXiv:1011.2120`), relying on bipartition cuts across honest parties that have no two-party analogue. Recent preprints by Sun, Bhatti, and Elkouss (`arXiv:2611.37185v2`) and Mishra and Senthilkumar (`arXiv:2612.06566`) determine exact classical-postprocessing thresholds for *quantum-side-information* (ccq) sources in QKD, leaving classical product superactivation open.

## Files

- `README.md` — proposal overview, conventions, and reproduction instructions
- `verify.py` — self-contained Python 3 (`numpy`, `scipy`) calibration suite and candidate-witness validator (`~1.35 s`)
- `verification_output.txt` — verbatim stdout of `python3 -B verify.py`
- `trace/session_trajectory_redacted.jsonl` — redacted literature-audit and verification trajectory
- `SHA256SUMS` — SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`
- `title.txt` — proposed Physics Commons GitHub issue title
- `issue.md` — Physics Commons submission draft matching `.github/ISSUE_TEMPLATE/submit-problem.yml`

## Usage

Run the built-in calibration and boundary suite:
```bash
python3 -B verify.py
```

Validate a candidate positive-rate GGK witness (`ggk_source`) or candidate superactivation pair (`superactivation_pair`) in JSON or NPZ format:
```bash
python3 -B verify.py --check-json candidate.json
python3 -B verify.py --check-npz candidate.npz
```
