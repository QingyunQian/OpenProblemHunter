# PC-9471 · A positive pair spectrum for position-only irreversibility in a weakly active dilute gas

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For fixed finite periodic volume the stationary position-only KL rate has a $v^4\lambda^2$ coefficient given by a positive Fourier sum over unordered pairs, with $\lambda$ the force amplitude. In the thermodynamic limit of this coefficient the rate per particle scales linearly in density with an explicit rotational persistence filter.

The time limit is first. The derivatives at zero speed and force precede the large-box limit. We do not claim a uniform expansion at fixed nonzero speed or a hard-core limit.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. A rational check compares the resolvent spectrum with the time-integrated Brownian covariance and independently checks pair counting. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-9471](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9471)
- [Thermodynamic nature of irreversibility in active matter](https://arxiv.org/abs/2308.03625)
- [Quo vadis, stochastic thermodynamics?](https://arxiv.org/abs/2604.26601)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
