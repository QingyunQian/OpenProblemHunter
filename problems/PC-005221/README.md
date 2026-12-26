# PC-5221 · A two-gate lower bound on every larger multiple of three and exact minima through 128

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5221) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

I prove that m_L ≥ 2 whenever 3 divides L and L > 3, characterize zero-gate lengths, and give further parity and common-divisor restrictions. Exact search gives m_L ≤ 2 through L=128, attaining the lower bound on all those multiples of three.

The search extends the supplied examples through length 18 and proves minimality per length. It checks period and irreducibility for the circuit polynomial and gives the first successful gate tuple in lexicographic order.

## Reproduction

Run `python3 -B verify.py` using Python 3.8+ with SymPy 1.14.0. Compare [all lines](trace/check.txt). The second run uses optimized Python, with explicit exceptions rather than removable assertions.

The universal constant bound and the conjecture m_L ≤ 2 at all lengths are still open.

## Sources

[Original Singer-cycle brickwork construction](https://arxiv.org/abs/2611.22391).
