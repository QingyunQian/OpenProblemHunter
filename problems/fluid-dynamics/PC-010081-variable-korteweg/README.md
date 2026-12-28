# Near-plane-wave growth for a residual class of genuinely variable Euler–Korteweg dispersions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-10081](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10081) · partial result

For each background m and positive c, a residual class of smooth positive A(r)=√(r k(r)) with A(m)=c/2 and all higher derivatives zero there is nowhere locally constant and admits arbitrary H^s amplification with arbitrarily small Wiener distance to the plane-wave orbit. A single law works for all d≥2, s>1 and integer carriers.

This establishes existence with genuinely varying principal symbol. A weighted difference estimate gives finite-time openness in the coefficient. Baire intersection then retains all amplification scales without leaving any constant interval. Choosing c≠1 even makes the capillarity correction nonzero at m.

Genericity is relative to the fixed infinite jet. Laws with prescribed nonflat jet remain open.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.
