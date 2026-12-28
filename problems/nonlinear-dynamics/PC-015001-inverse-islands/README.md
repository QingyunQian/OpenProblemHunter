# An explicit uniform rate for critical return divisors with arbitrary preperiods

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-15001](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15001) · full solution

For the normalized divisors in PC-15001 one can take r(n,m) = 1/log(log(n+exp(e))) and a fixed C² norm, with e here denoting Euler's number. I prove a stronger inverse power of log(n+2), with the exponent allowed to depend on the family and compact support. All estimates are uniform over 0 ≤ m < n.

I obtain quantitative inverse-target estimates outside a controlled exceptional layer, freeze short and long periods at different scales, retain multiplicities on inverse islands, then propagate a one-sided estimate by smoothing potentials.

The universal rate is deliberately slow. The constants are local to the family and compact set. The script checks the scale comparisons, while the current estimates are proved in the manuscript.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.
