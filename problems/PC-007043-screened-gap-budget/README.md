# When does error cancellation yield accurate fundamental gaps in HSE06?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-7043](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7043) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

**Strictly conditional on the uncorrected tabulated experimental references of Marques et al. Table I**, no common range loss yields the signs of both Ge ($+0.03\text{ eV}$) and GaAs ($-0.05\text{ eV}$). This is **not** an unconditional static-lattice sign obstruction: applying the experimental zero-point renormalizations in Table 1 of Miglio et al., *npj Comput. Mater.* 6, 167 (2020), `arXiv:2011.12765` ($-52\text{ meV}$ for Ge, $-60\text{ meV}$ for GaAs), shifts the static-lattice errors to $-0.022\text{ eV}$ and $-0.110\text{ eV}$ (both negative, so any common loss $c_* > 1.05\text{ eV}$ gives correct signs for all nine rows). The in-sample minimax magnitude obstruction for a common material-independent loss persists: `0.72 eV` worst error uncorrected (at $c_* = 0.38\text{ eV}$) and `0.75 eV` worst error after the Ge/GaAs ZPR shifts (at $c_* = 0.41\text{ eV}$).

The leading term misses the GaAs, MgO and LiF errors by about 0.26, 0.33 and 1.18 eV respectively. The apparent success on Si, SiC and AlP rests on cancellation with an uncontrolled reference residual. No independent reference-error or finite-range certificate is available here for these solids. Their material-specific mechanism remains unresolved.

## Sources and relation to previous results

No earlier submission found. The dielectric comparison and benchmark gaps are taken from the cited literature. My addition is a projector-based leading range correction with a response bound and an explicit test of the signed compensation criterion.

- A. Miglio, V. Brousseau-Couture, E. Godbout, G. Antonius, Y.-H. Chan, S. G. Louie, M. Côté, M. Giantomassi, and X. Gonze, *Predominance of non-adiabatic effects in zero-point renormalization of the electronic band gap*, *npj Comput. Mater.* 6, 167 (2020), https://arxiv.org/abs/2011.12765 (Table 1 experimental ZPR: $-52\text{ meV}$ for Ge, $-60\text{ meV}$ for GaAs).
- [GKS and the total-energy gap](https://arxiv.org/abs/1608.06715), [dielectric mixing and Table I](https://arxiv.org/pdf/1009.4303), [dielectric range separation](https://arxiv.org/abs/1605.02812), [alternative references and zero-point shifts, Table II](https://arxiv.org/pdf/1901.00824), [HSE parameter convention](https://fhi-aims.org/uploads/manual/Ch3/S3.html).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
