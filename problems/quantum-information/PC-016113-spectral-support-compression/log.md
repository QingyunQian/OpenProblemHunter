# Work log for PC-16113

The compression uses a scalar background plus a sum of exceptional projectors. The complement is checked for every signed shift. The finite formula is eliminated with the spectrum as free variables, so the input-size exponent remains uniform. Integrating product projectors on the smaller factors gives an explicit rounding tolerance.

Run `python3 verify.py`. A separate qubit criterion gives 4,500 shifted comparisons. Three rational tests check support compression. The general complexity bounds follow from the analytic argument.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
