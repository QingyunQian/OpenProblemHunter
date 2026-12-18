# Bias from evolving black-hole mass features in spectral-siren cosmology

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-11761](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11761) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I characterize equality of latent siren intensities under joint redshift and mass transport, evaluate an exact biased flat-cosmology fit and give a nuisance-projection test for retaining precision, including a 100000-event information example.

The example is a phenomenological population stress test, not an ET likelihood forecast. Rate freedom, selection and identifiability assumptions are explicit.

## Sources and relation to previous results

No earlier issue found. I combine an exact detector-law equivalence and its converse with a two-parameter bias example and a quantitative criterion for acceptable nuisance information loss.

[ET mock challenge](https://arxiv.org/abs/2602.17756), [spectral sirens](https://doi.org/10.1103/PhysRevLett.129.061102), [synthetic calibration](https://arxiv.org/abs/2603.15332).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An exact spectral-siren transport degeneracy and a precision-loss criterion. Evolution degeneracies, explicit parametric bias and conditions for flexible inference to retain accuracy. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
