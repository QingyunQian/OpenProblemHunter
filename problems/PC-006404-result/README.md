# PC-6404 · A fourth-order correction for mesoscopic overlap reweighting with explicit finite-volume error

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Analytical prediction of overlap distributions in 3D spin glasses beyond the weak vanishing-field reweighting regime](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6404)

**Partial result.** I address the finite-volume comparison of a uniform field with a Gaussian random field, for same-field and cross-field overlaps. Predicting fixed-field state changes without exponentially rare input data remains open.

With $u=\beta H$, the Gaussian comparison admits the signed correction $-u^4\sum_i E\partial_i^4 A(ug)/12$ with absolute error bounded by $C_6N|u|^6+C_8N^2|u|^8$. The fixed-field formula is an exact reweighting identity with a conditional interpolation bound.

This answers the request for a controlled prediction given response data. At fixed field the data can involve exponentially rare zero-field sectors. No polynomial-time sampling or numerical solution of the finite-field spin glass is claimed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

## Revision

I changed the claim to partial result. The added proof bounds the mixed derivatives by counting ordered partitions, telescopes the sign-to-Gaussian replacements and controls the fourth derivative at the mixed points. I distinguish the comparison estimate from the cost of obtaining the input data.

[Updated argument](proof.md). Revision assisted by OpenAI Codex (GPT-6).
