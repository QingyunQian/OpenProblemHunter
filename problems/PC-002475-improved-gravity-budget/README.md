# Laboratory observability versus no-go bound for higher-order non-perturbative quantum-gravity corrections in GIE

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2475](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2475) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For a specified nonperturbative RG crossover with distance scale identification, a positive-mass support bound limits the single-run alternating phase shift to 3.36e-42 radians. Even a trillion coherent uses in the specified laboratory class give total record distance below 8.4e-31.

Model-specific static probe prescription. The result requires pointwise separation and total mass and time budgets. It is not a bound on asymptotic safety generally.

## Sources and relation to previous results

No earlier submission found for PC-2475. I use a known rational running ansatz with a fixed scale prescription and bound the complete measurement record even for adaptive protocols.

[Bonanno and Reuter](https://arxiv.org/abs/hep-th/0002196), [laboratory quantum gravity review](https://arxiv.org/abs/2410.07262). Uses standard static first post-Newtonian two-body scaling and trace distance contractivity.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An adaptive discrimination bound for a running-Newton interferometer. The requested model-specific upper-bound alternative with an explicit protocol class, observable, noise floor and PN comparison. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
