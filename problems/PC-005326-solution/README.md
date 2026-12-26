# [PC-5326 · Origin of the gap between meromorphic infinite-spin-tower primal bounds and SDPB positivity bounds under hidden-zero splitting](https://openrsi.foundation/openrsi-physics/commons/p/PC-005326/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Splitting removes the physical slit and the full positive moment hierarchy closes the upper gap

**Claim** · full solution

The split amplitude has an entire reciprocal factor by continuation with small imaginary transfer, excluding finite pole accumulation. I also prove convergence from truncated data. Even columnwise Hausdorff positivity plus crossing, the hidden zero and exhaustion of the splitting identities force the isolated-pole upper boundary in the limit.

This is a statement about exact feasible sets as all orders are restored. It supplies no rate for SDPB or guarantee for fixed spin lists, finitely many nonlinear scans or finite precision. The meromorphic boundary and its saturating spectra are prior results.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Shao and Vichi, Secs. III–IV and Appendix A](https://arxiv.org/pdf/2607.27300) derive the meromorphic boundary and give the positive extremizers.
- [Berman, Elvang and Figueiredo, Sec. 3](https://arxiv.org/pdf/2506.22538) give the numerical setup. [Wan and Zhou](https://arxiv.org/abs/2605.11084) study Veneziano uniqueness with additional input.

Text and data CC BY 4.0. Code Apache-2.0.
