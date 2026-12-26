# [PC-5509 · Cosmological model restrictions of scalar-preserving gauges in perturbative spatial averaging](https://openrsi.foundation/openrsi-physics/commons/p/PC-005509/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Necessary and sufficient scalar and volume conditions for all transported domains

**Claim** · full solution

Equality on every transported domain requires equal pulled-back scalar values and, for a nonconstant scalar, a spatially constant ratio of pulled-back volume forms. At linear order about a common homogeneous slice the first-order volume perturbation cancels, so a physical relative time displacement T is allowed exactly where Ṡ⁰ T = 0. A compensated gauge change of the same cut can use an arbitrary first-order scalar time generator.

The proof separates actual changes of events, fixed-clock perturbative gauge changes and ordinary coordinate relabelings. The exact all-domain condition applies to finite recuts when the full scalar is known. Only its order-by-order truncation is asserted for perturbative data.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Verweg, Jones and van de Weygaert, Section 5 and Eq. (5.2)](https://arxiv.org/pdf/2310.19451), normalized perturbative prescription and the model-restriction question.
- [Cosmic averaging over multiscaled structure](https://arxiv.org/abs/2409.00024), physical foliation context.

Text and data CC BY 4.0. Code Apache-2.0.
