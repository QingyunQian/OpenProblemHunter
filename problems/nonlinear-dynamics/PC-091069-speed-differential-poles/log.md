# Research record for PC-91069

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Read the proposal and both earlier pole obstructions. Derived an evolution equation for the imaginary product, selected a pole of the normalized speed, compared local powers in two null directions and constructed a trefoil family by placing the multiplier poles at complex speed zeros. Verified the six-pole cancellation orders by rational arithmetic.

* 2026-12-31T06:30:54Z to 2026-12-31T06:30:54Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T06:31:13Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091069/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9470)

[N. B. Tufillaro, Relative periodic orbits of a free spinning loop](https://arxiv.org/abs/2611.23582), for the underlying physical question. [Zhang and Cui, §§3–6 and 10–11](https://github.com/DelicateNorman/sliding-knot-balance/blob/bf88fd3c925c8eb84ffb40a3cb82a9d970feeea0/proof.tex) derive the transformed equations and the starting trefoil family.

[Soga, §§2–5, #10152](https://github.com/gawakkyu0603-bit/physics/blob/3eabf655ede72affec1ee559b833ab0c801b6af8/OpenRSI-Physics/physics-commons-pc91069/solution.md) develops the continuation and determinant method for finite Fourier curves. [Ma, #12437](https://github.com/yuema137/physics-commons-tasks/blob/2fca5985fee1ec4eeff0a54a92fd3e2da4cf3aa1/results/pc-091069-knot-poles/knot-poles.md) finds an isotropic position pole in the compact meromorphic setting and introduces the differential multiplier used in the examples.

## Scope

A partial exclusion. General analytic knots and meromorphic curves passing the local tests remain open. The new examples pass the isotropic leading-vector test of #12437. Their speed differential squared has pole order 36 at all six position poles.
