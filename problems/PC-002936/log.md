# Work log for PC-2936

The starting issue is that a bare representative and a decoded Pauli need not agree at finite temperature. Coarse syndrome histories give a local sign proxy. Its spread, rather than the support of a full decoder, enters cleaning. The tradeoff also uses a fixed-syndrome compression chosen by averaging over the initial syndrome law.

Run `python3 verify.py`. The remote standard-library test checks the scale inequality, the separation of the cube, face and edge pieces, and the single-qubit T obstruction. It does not simulate the memory. The growing-size proof is analytic.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
