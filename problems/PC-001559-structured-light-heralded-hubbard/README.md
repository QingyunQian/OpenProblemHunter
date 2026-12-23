# Exact reflection-even dimer pulses with two alternative heralded filters

The dimer pulse sequence requires one nonlinear phase operation in the reflection-even sector. The phased resource is a specialization of VanMeter et al. At the quoted quench the one-auxiliary-photon implementation from Sparrow et al. has ideal success 0.16, better than 0.09511585 with our parallel preparation. No optical efficiency record is claimed.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

The dimer pulse sequence requires one nonlinear phase operation in the reflection-even sector. The phased resource is a specialization of VanMeter et al. At the quoted quench the one-auxiliary-photon implementation from Sparrow et al. has ideal success 0.16, better than 0.09511585 with our parallel preparation. No optical efficiency record is claimed.

Partial theoretical result for ideal mode conversion, identical photons and ideal number detection. No measured rate or conditional fidelity versus structured-mode count is inferred.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Standard-library replay constructs resource polynomials, expands the optical mesh in creation operators and compares with direct evolution of the interacting Fock Hamiltonian, including a 24-point test of the analytic compilation. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-1559](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1559)
- [Structured-mode photonics roadmap](https://arxiv.org/abs/2604.06528)
- [Interacting waveguide photons and number-selective gates](https://arxiv.org/abs/2504.15441)
- [Conditional N-photon resources](https://arxiv.org/abs/quant-ph/0110138)
- [Optical truncation and teleportation](https://arxiv.org/abs/quant-ph/0512257)
- [Resource-state implementation of gates](https://arxiv.org/abs/0908.1476)
- [Related success scaling for nonlinear sign shifts](https://arxiv.org/abs/quant-ph/0410014)

Original text and data under CC BY 4.0. Original code under Apache-2.0.

### Additional sources for the revision

[Inverse-binomial scissors](https://arxiv.org/pdf/quant-ph/0304005) · [Finite-number operations](https://arxiv.org/pdf/0910.4104) · [Resource preparation](https://arxiv.org/pdf/quant-ph/0110138)
