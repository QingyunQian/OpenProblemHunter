# PC-1559 · An exact single-filter OAM dimer quench and a programmable finite-photon lattice compiler

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

A passive network with heralded number measurements implements a programmable Bose-Hubbard simulator in distinct orbital angular momentum modes. A symmetric two-boson dimer quench is exact with one nonlinear filter. At U/J=8 and Jt=pi/4, P(1,1)=0.97373689, with ideal per-attempt probability 0.09511585 including resource preparation. Inhomogeneous trimer benchmarks show the cost of extending the general construction.

Theoretical construction and simulated number-count distributions. No laboratory demonstration or claim of practical scalability. Rates assume specified sources, mode matching and detection. Exact single-filter compilation applies on the exchange-even dimer sector.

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
