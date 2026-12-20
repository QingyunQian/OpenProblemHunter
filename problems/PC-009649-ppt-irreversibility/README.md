# PC-9649 · Sharp leading PPT irreversibility gap for arbitrary orthogonal noise in every fixed dimension

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For $\rho=(1-q)\Phi_d+q\sigma$ with $\sigma\Phi_d=0$, the vanishing-error PPT cost minus the PPT distillation rate is $\tfrac12 q\log_2(1/q)+O_d(q)$ uniformly in the noise state. In particular every such mixed state is strictly irreversible for sufficiently small positive $q$. An explicit entropy criterion also detects some states with coherences.

This is a sufficient condition and a sharp asymptotic family. It leaves the classification of general mixed NPT states open. The earlier two-qubit argument is cited explicitly.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The verifier uses rational logarithm bounds for strict gaps and checks the positive block and partial transposes on a nonnormal example. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-9649](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9649)
- [Qian and Yu, PC-90454 proof, Sections 2–4](https://github.com/QingyunQian/OpenProblemHunter/blob/777df7d1b944481e5f48c8a156a8696d8876ce9d/problems/PC-090454-ppt-spectrum/proof.md)
- [On PPT entanglement distillation](https://arxiv.org/abs/2610.12454)
- [All about entanglement cost](https://arxiv.org/abs/2612.27193)
- [Devetak and Winter, hashing inequality](https://arxiv.org/abs/quant-ph/0306078)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
