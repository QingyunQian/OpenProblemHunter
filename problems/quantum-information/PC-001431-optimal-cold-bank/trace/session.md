# Research session excerpts for PC-1431

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

A backward target vector lets every possible direction and every injection time share a scalar comparison. A parity-adjusted helper jump keeps the stipulated baths tensor-local.

## Earlier working manuscript

## Passive cooling with many lossy helper modes
The plant is a thermal qubit. Use a fermionic representation of auxiliary modes, with dissipators acting on the helper tensor factor only. Back propagate the target row to express its occupation as an initial term and a bath integral. A ratio inequality for the norm of the entire helper column should control every possible time-dependent passive routing strategy.

## Recorded events in the coordinating session

**2027-01-01 03:46:36 UTC** · Problem and sources

    Read PC-001431 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/71.json. Optimal coherent feedback protocols in the good-control regime with a damped auxiliary

**2027-01-01 03:46:38 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-1431 and PC-001431. Search hits by issue number: 14789, 8968, 8998, 8973.

**2027-01-01 04:09:49 UTC** · Literature and priority check

    quantum cooling damped auxiliary optimal control qubit thermal finite time coherent swap upper bound exact | Sources requested https://arxiv.org/abs/1304.0819 https://arxiv.org/abs/1205.3456 | Document searches

**2027-01-01 04:14:00 UTC** · Working manuscript

    Saved preliminary definitions and a working result for comparison with the final theorem.

**2027-01-01 04:21:07 UTC** · Remote CPU check

    Ran cold_bank.py with Python 3. Output
    full 8-dimensional density vs covariance, max error 6.941731994460721e-17
    loss 0.000  stop 1.55597082  ground 0.945405949
    loss 0.050  stop 1.56830123  ground 0.945346351
    loss 0.400  stop 1.66191356  ground 0.944911312
    loss 1.000  stop 1.86010649  ground 0.944083925
    loss 3.000  stop 3.00000000  ground 0.939363173
    loss 4.060  stop 3.00000000  ground 0.927030211
    loss 6.000  stop 3.00000000  ground 0.897054392
    loss 10.000  stop 3.00000000  ground 0.844028075


**2027-01-01 04:21:43 UTC** · Manuscript review

    Compared the eight-level master equation to the covariance integral for a detuned mixed helper bank, including parity factors. Checked the first-zero formula at critical damping and the strict-loss argument beyond the earlier stop.

## Revision · 2027-01-01 06:00:50 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17778#issuecomment-8273408010)

Restricted the optimum to passive quadratic controls in every summary. Explained the even-parity counterexample mechanism and the collective fermionic jump convention.

Exact control over the passive quadratic class for a thermal qubit and a cold fermionic bank. Optimality with general bounded interactions remains open.
