# Zero-area fixed sets for arbitrary finite words of analytic positive-curvature outer billiards

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-8383](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8383) · partial result

For real-analytic strictly convex plane tables of everywhere positive curvature, the fixed points of any finite composition using the same supporting side have area zero. Tables may be different, repeated and arbitrarily placed.

The argument treats every legal component, including bounded ones. On a boundary arc the leading square-root slips at successive contacts have one sign. Thus no component can be fixed identically. Analyticity then rules out positive area.

The final continuation step uses analyticity. The general smooth case and vanishing curvature are open.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.
