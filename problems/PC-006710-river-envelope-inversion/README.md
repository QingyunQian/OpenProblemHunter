# Separating past uplift and rainfall from river topography

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-6710](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6710) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Solution within the stated model

I characterize the inverse set by path action inequalities and contacts. For uniform uplift, topography samples one envelope in erosional time. Tributaries extend the sampled range. Even a known calendar leaves uplift freedom at strictly inactive ages. I give sharp counts of independent measurements for a finite knot model and resolution bounds under dating or integral errors.

The last section constructs the least compatible signed history and gives sharp ranges for every cumulative age and every bin increment from interval-valued data, conditional on rate bounds, uniform forcing, a fixed horizon and known initial contribution or outlet control. Two continuous examples and a separate rational exhaustive test illustrate the distinction between the two exponents.

The boundary-value lemma treats both viscosity branches, outlet and initial data, and the record horizon. Each point uses its own downstream path for patterned uplift. I spell out the roles of dated markers, erosion averages, cooling kernels and varying drainage area. The exact characterization assumes detachment-limited monotone evolution with specified base level. The finite measurement counts are conditional on the stated parametrization and active set. No finite universal sampling rate is claimed.

## Sources and relation to previous results

No earlier solution found. I use the standard forward characteristic method to describe the full inverse contact class and separate calendar ambiguity from information lost at shocks.

[Stream-power characteristics](https://agupubs.onlinelibrary.wiley.com/doi/10.1002/jgrf.20031), [linear inversion](https://agupubs.onlinelibrary.wiley.com/doi/10.1002/2014JF003079). Uses Hopf–Lax evolution.

[Royden and Perron (2013)](https://doi.org/10.1002/jgrf.20031) on loss of slope patches and [Goren (2016)](https://doi.org/10.1002/2016GL070451) on climatic and tectonic forcing.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
