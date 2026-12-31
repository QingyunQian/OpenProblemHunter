# Research record for PC-7282

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Derived an endpoint basis for all charge sectors in a class of multiplicity-free braided theories. Proved closure of the stabilizer cone under adaptive operations and constructed Clifford operations using charge parities. Checked two-block Pauli commutators and corrected teleportation branches. Removed the previous unbounded hierarchy and its numerical checks from the claimed result.

* 2026-12-31T07:30:01Z to 2026-12-31T07:30:02Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T07:30:21Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007282/)

[1] Bravyi and Kitaev, [Universal quantum computation with ideal Clifford gates and noisy ancillas](https://arxiv.org/abs/quant-ph/0403025), p. 1. For braid density versus adaptive universality see also [TQC 2025, article 5](https://drops.dagstuhl.de/storage/00lipics/lipics-vol350-tqc2025/LIPIcs.TQC.2025.5/LIPIcs.TQC.2025.5.pdf).

[2] [Implementing arbitrary phase gates with Ising anyons](https://arxiv.org/abs/0911.2691) for the familiar Ising setting. For generalized Tambara–Yamagami fusion rules see [Liptrap](https://arxiv.org/abs/1002.3166).

## Scope

The hypotheses are sufficient. No converse or general classification is claimed. C and U denote the two operational properties only. The result assumes fixed encodings as accuracy improves and charges leakage as error.

## Revision following review

[Original session and changes](trace/session.md)

I withdraw the full-solution claim. The revised title, result and §1 give only the sufficient fusion-rule theorem proved in §§3–4. Section 2 uses C and U solely as names for the two operational properties. The previous unbounded search and fourth-moment discussion have been removed, along with the associated numerical check. They did not classify the theories. The revised verifier covers only the endpoint Pauli algebra and Clifford teleportation. No converse to the fusion-rule hypotheses or general decision procedure is claimed.
