# PC-90153 · How many system sizes exceed the depth-one QAOA limit?

**Qingyun Qian** · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

**Main result.** At any depth-one thermodynamic optimum for the ordered Gaussian model with repetitions, let $t=4\gamma_*^2\sim\log q$. As the integer order $q$ grows, the largest size beating the limiting energy is asymptotic to $2q/t^2$. The number of such sizes is asymptotic to $4q/(3\pi t^{5/2})$. For all sufficiently large orders the finite energy is strictly lower for every $n\ge q$.

[**Read the size theorem and proof**](submission/sizes.md) · [Poisson representation and explicit counterexample](submission/proof.md) · [Diagnostics for the size law](submission/size_controls.py) · [Output](size_controls_output.txt)

**Earlier work.** [Zhang and Cui, #2035](https://github.com/OpenRSI-Foundation/physics-commons/issues/2035) already give the following counterexample and an infinite family. I found [their proof](https://github.com/DelicateNorman/pc-90153/blob/2288ff9e6e4f333c9d845723521d15fda1b1e45f/proof.md) during the pre-submission search after preparing the example. The new results here locate the violating sizes, count them, determine the maximal gap and bound the sign for all larger sizes. I do not claim priority for the example.

At depth 1, order 100,000,000 and size 120,000, a global thermodynamic optimizer gives a finite-size expected energy density more than 0.0000000003 above its infinite-size value. The positive gap is proved analytically. The same method gives infinitely many counterexamples. The size can be smaller than the interaction order because the model explicitly includes ordered tuples with repetitions.

[Rational checks](submission/check.py) · [Output](check_output.txt) · [Small-size controls](submission/controls.py) · [Control output](controls_output.txt) · [Work log](log.md)

The method introduces a Poisson number of independent batches of parity flips to evaluate the Gaussian attenuation factor. When the number is zero, the energy reduces to a sine of the odd occupancy count. A second-moment bound suffices. No simulation of the large Hamiltonian and no numerical optimizer are needed.

## Reproduce

From this directory with CPython 3.12, standard library only, run

~~~sh
python3 -I submission/check.py
python3 -I submission/controls.py
python3 -I submission/size_controls.py
~~~

The first program checks rational comparisons in the proof. The second is a floating-point diagnostic for the energy identity, independent of the strict inequalities. The third compares large-size slopes with the proposal’s exact first derivative and checks ten inner-region signs using the two Poisson sectors. For zero updates it uses the signed first moment and the second-order Taylor bound recorded in the code. Its floating-point error estimates bound analytic approximations only, with no allowance for roundoff. The official task uses expert review. None of these programs is an official checker or a formalization of the analytic steps.

## Sources

- [Zhang and Cui, #2035](https://github.com/OpenRSI-Foundation/physics-commons/issues/2035) and [their proof](https://github.com/DelicateNorman/pc-90153/blob/2288ff9e6e4f333c9d845723521d15fda1b1e45f/proof.md) for the overlapping example and family.

- [Physics Commons proposal #1756](https://github.com/OpenRSI-Foundation/physics-commons/issues/1756) by Xinglang Zhang and Zhiqing Cui and [their notes, fixed revision](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/6a9e9aca95d0d7fcb07c6bc106178c30889755ea/qaoa/README.md). Sections 1–3 supply the starting identity, global-angle characterization and fixed-order comparison.
- [Khan, Boulebnane, Larson and Shaydulin, arXiv:2612.19258v1](https://arxiv.org/pdf/2612.19258v1), model, depth-one formula and finite-size conjecture in §IV A.

OpenAI Codex assisted with discovery, derivation, checks and writing. The [research event record](trace/events.jsonl) is a redacted reconstruction from observed commands, outputs and file timestamps. It is not a raw session export.

Text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is released under [Apache 2.0](https://www.apache.org/licenses/LICENSE-2.0).
