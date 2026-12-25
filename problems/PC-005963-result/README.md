# PC-5963 · A loss and readout bound proves twisting optimal at high transmission for four electrons

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Optimal phase sensitivity and loss tolerance of hybrid one-axis-twisting and QND free-electron spin squeezing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5963)

**Partial result**. Four electrons with independent transmission and symmetric bit errors, all preparation records kept, path counts and a calibrated phase readout. I give an exact high-transmission optimum over continuous rotations and twist, and separate finite-library comparisons at lower transmission.

At 1% bit error and transmission $`T\ge0.86`$, the maximum joint Fisher information for twisting alone and for the hybrid family including the option to omit QND is exactly $`16T^4(0.98)^8`$, for every photon efficiency. A nonzero pointer coupling in the specified device is strictly suboptimal. This upper bound allows arbitrary four-qubit probe states. At $`T=\eta=0.9`$ the optimum is 8.930970. Only in the capped comparison grid does active feedback win, with 6.682171 versus 6.580246. There it also wins at $`\eta=0.86`$. The previously reported efficiency boundary is withdrawn.

The short-pulse limits were numerical restrictions with no demonstrated hardware basis. The refined crossover and transmission thresholds concern only that finite grid. The continuous optimum at lower transmissions, including the exact unrestricted shot-noise onset, remains open here. The high-transmission theorem concerns local information for independent path-blind losses and a noisy path-count readout.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
