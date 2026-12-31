# Research session excerpts for PC-91651

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The finite-degree argument separates a general strict-improvement theorem from a small explicit extension of the previous witness. A positive atomic measure would violate an ordinary differential equation order bound. The resulting strict inequalities can be passed back to finite spin uniformly over the rescaled spectrum.

## Contributing session

2026-12-31 22:14 UTC | Read PC-091651 in the official data/commons/p/4582.json and the problem statement in #16463. A search across issue states located the proposal.
2026-12-31 22:18 UTC | Reviewed the lower-bound literature from the proposal and searched for stronger distance bounds. Read Xiang's oscillator paper, especially equations (5)–(7). Identified its 11/20 coefficient as the stronger baseline.
2026-12-31 22:20 UTC | Reviewed the spin recurrence and the transfer to Laguerre moments. Checked normalization by tracing with swap. Studied the obstruction to an atomic measure annihilating all odd Laguerre moments.
2026-12-31 22:21 UTC | Read the K2_deg7_11_over_20 witness and conventions at xccElephant/pi-qec-general-t-lean commit badf19b11dc53a2062c3274abf009cddf9062432. Checked the rational endpoint interval and derivative estimate by hand. Used the source sign certificate as a prior result.
2026-12-31 22:22 UTC | Repeated the all-state issue search. Derived the finite order bound by annihilating one exponential sum and changing variables. Checked the compact separation argument and the endpoint at infinity.
2026-12-31 22:23 UTC | Wrote the proof and reviewed the degree count, the scalar-compression rule for spin tensors, the strict finite-spin transfer, the endpoint recurrence and interval signs. The sharp asymptotic coefficient remains open.

## Recorded events in the coordinating session

**2026-12-31 22:23:44 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/458.json and the proposed manuscript.

**2026-12-31 22:23:46 UTC** · Prior submissions

    GitHub issue search in all states for PC-91651 and PC-091651. Results by number: 16463.

**2026-12-31 22:23:46 UTC** · Literature search

    spherical design Majorana anticoherent spin Xiang Laguerre lower bound 11/5 240/109

**2026-12-31 22:33:51 UTC** · Correction

    The source shard for PC-091651 is data/commons/p/4582.json. Checked the statement there after correcting a truncated shard number in the initial lookup.

**2026-12-31 22:34:12 UTC** · Manuscript review

    Checked the odd-moment order after the change of variables and the order lost to the first differential operator. Both compactified evaluation vectors have the same last-coordinate sign. The spin recurrence uses the inverse-rank norm squared for E_j, and 2d(d+1)/n gives the factor eight in the liminf. In the rational interval step the derivative upper bounds sum to less than 0.39, and 0.39/330 is less than 1/800. The global sign at degree seven is an input from Xiang’s published certificate, not a new computer verification.
